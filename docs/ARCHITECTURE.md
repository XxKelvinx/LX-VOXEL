# LX-VOXEL architecture (v0.65.0)

This document describes how LX-VOXEL v0.65.0 works. It is written from the source code, not from older design notes.
Numbers are taken from the code; rate-dependent values come from `src/release_defaults.hpp`. Section 13 lists the
main design decisions with the reasons and measurements behind them.

LX-VOXEL is an offline file codec. The bitstream carries 48 kHz stereo; input at other rates or in mono is
converted before encoding (section 10). The encoder sees the whole track before it spends a bit. It allocates bits
across the complete file and codes it in one pass; with `--exact-fbr` the coding pass is repeated until the file
hits the requested size.

## Source map

| Path | Content |
|---|---|
| `src/encoder/main.cpp` | CLI entry, stereo mode, mono and width detection, PS analysis, rate loop, INF pass, Writer setup |
| `src/encoder/encode_core_part1.inl` | block planning, MDCT, FEAR analysis, variable overlap, stereo decisions, global allocation |
| `src/encoder/encode_core_part2.inl` | intensity stereo, step codes, quantisation, entropy coding per superframe |
| `src/release_defaults.hpp` | rate profile and stereo-mode thresholds (`lxvoxel_release_env()`); force-included into every translation unit |
| `src/io/audio_input.cpp` | reads the input (file or stdin), recognises FLAC, WAV and AIFF by their first bytes, raw `.f32`, conversion to 48 kHz stereo |
| `src/io/flac_decoder.cpp`, `src/io/wav_aiff.cpp` | the codec's own FLAC decoder and WAV/AIFF readers (`pcm_input.hpp`), no library, same on every platform |
| `src/io/wav_writer.hpp`, `tools/decoder_cli.cpp` | WAV output of the decoder tool (float32 or 16/24/32-bit PCM, RF64 above 4 GiB) |
| `src/io/lxsrc/` | LXSRC spectral resampler (`lxsrc.c/h`) and its FFT (`lxfft.c/h`) |
| `src/MDCT/` | Fold-MDCT (`mdct.hpp`), block sizes, ERB layout, transient features (`block_switch.hpp`) |
| `src/FEAR/fear.hpp` | FEAR-v4 feature analysis (perceptual utility) |
| `src/FBR/rate_model.hpp`, `src/rate/laplace_entropy.hpp` | rate model and Laplace entropy forecast |
| `src/quant/tile.hpp` | TCQ, tiling geometry of the directly coded coefficients (with the mono switch), coefficient coder |
| `src/rANS/rans.hpp` | 4-lane static rANS; encoder only, its step-code streams are empty in the current syntax (flag 0x0400) |
| `src/ext/sidecoder.hpp` | adaptive binary range coder for side information |
| `src/ext/inf.hpp`, `src/decoder/inf_fill.hpp` | INF trailer: format, noise fill (INF), band energy correction (BEC), TNS parameters |
| `src/ext/tns.hpp` | TNS analysis and synthesis |
| `src/ext/ps.hpp` | parametric stereo: analysis, coding, upmix |
| `src/synthesis/sfc.hpp` | SFC (Spectral Form Continuation), anti-collapse gains |
| `src/decoder/decoder_core.cpp` | the decoder (compiled once per ISA) |
| `src/decoder/dispatch.cpp` | ISA selection, INF setup from the trailer, PS upmix (`decode_file`) |
| `src/dsp/` | DSP kernels, CPU detection (`cpu_dispatch.hpp`), large-page allocation on Linux (`huge_alloc.cpp`) |
| `src/bitstream/format.hpp`, `src/metadata/` | LX header, superframe framing, tags; the Writer puts them into the container |
| `src/container/` | the `.voxel` container (v0.65): packets (`container`), covers (`cover`: JPEG XL header; `picture_decode`: PNG and BMP reader; `cover_jxl`: libjxl), LX tracks, old layout and running decoder (`lx_track`), byte sources, TCP and demultiplexer (`stream`) |
| `src/api/lxvoxel_c.cpp`, `include/lxvoxel/` | C API of the decoder library, version numbers |
| `tools/` | command-line front ends of encoder and decoder (ISA dispatch, `--cpu-info`), `lxvoxel-mux`, `lxvoxel-serve`, `lxvoxel-play` |

## 1. Signal path

Encoder:

```
 FLAC, WAV or AIFF (own readers, at the file's rate; LXSRC to 48 kHz stereo) or raw 48 kHz stereo .f32
   -> 48 kHz stereo float, whole file in memory
   |
   v
 mono core (mono + PS below 32 kbit/s, --mono / --ps, or mono input): PS analysis on L/R (if PS), then L = R = (L+R)/2
   |
   v
 block planning, frame by frame (look-ahead 1024 + 128 samples): 1024 / 768 / 512 samples
   |
   v
 MDCT of L and R (128-sample overlap)  +  per frame: ERB energies, masking threshold,
   |                                       forward masking, FEAR-v4 utility, stereo statistics,
   |                                       TNS analysis (coefficients filtered in place)
   v
 variable overlap: boundaries between stationary 1024-blocks get a 512-sample transition (re-transform)
   |
   v
 stereo per frame: M/S or L/R (mono core: M/S only); SGC rotation (above 88 kbit/s);
   |               top bands 40-47: SFC (above 112 kbit/s), anti-collapse gains (AC) for empty bands
   v
 FBR: one global allocation over all (frame, band) cells of the file -> step codes (1/16 octave)
   |   -> entropy forecast, temporal equalisation, rounding to the 1/2-octave grid
   v
 per superframe (32 frames): 8-state TCQ trellis -> adaptive binary rANS (coefficients)
   |                         side information -> adaptive binary range coder
   v
 .voxel writer --(in-memory pipe)--> in-process decoder (second thread) --> INF analysis against the
   |                                                                      original spectra -> INF trailer
   v
 default: done after this one pass. --exact-fbr: repeat with a corrected common scale until core + INF + PS is
 within [-0.3 %, 0] of the target
```

Decoder, per frame:

```
 side stream + step codes -> TCQ indices from the coefficient stream -> dequantise (step, M/S or L/R)
   -> intensity stereo (in the syntax; the encoder uses it only where it loses nothing, section 13)
   -> top bands 40-47: SFC continuation, anti-collapse noise (AC) in empty bands
   -> INF trailer: TNS parameters, band energy correction (BEC), noise fill with temporal envelope (up to 88 kbit/s)
   -> mono core: R = L
   -> floor fill -> TNS synthesis -> mirror 20 -> 21 kHz
   -> inverse MDCT with overlap-add -> interleaved float PCM
```

After the last frame, `decode_file` applies the parametric stereo upmix if the trailer carries one (section 12).

## 2. Transform

**Fold-MDCT.** Each frame is a critically sampled MDCT with a sparse Princen-Bradley window: a sine crossfade over the
overlap region, flat elsewhere. Hop size equals block length N; the support of a frame is `[pos - 64, pos + N + 64)`
for the standard 128-sample overlap (the value is `OVERLAP` in `MDCT/mdct.hpp` and `dsp/core.hpp`). The window is applied only to the boundary samples, the interior is a signed
fold, followed by an orthonormal DCT-IV computed through an N/2-point complex FFT (512, 384, 256, 192 points;
radix-4, mixed radix-2/4 and 3*2^n). Because the overlap operator does not depend on the block length, any sequence
of block sizes reconstructs perfectly without transition windows or transition syntax.

**Block sizes.** The syntax has four sizes, coded with two bits per frame: 1024, 768, 512 and 384 samples. In the
release profile (`LX_DISABLE_256=1`) the encoder does not choose 384; it only appears at the end of a file, where the
largest block that still fits is used. (Internal names such as `Long2048`, `K_1024`, `Micro256` are historical and do
not denote the lengths.) Why there is nothing shorter than 512: section 13.

**Bands.** 48 ERB-like bands, defined on a 2048-bin master grid and projected exactly onto each block length. The
coded range ends at about 20.0 kHz (854 of 1024 bins for a 1024-block). Band 33 starts at 4.9 kHz, band 40 at 9.4 kHz.
These 48 bands are the unit of every decision: FEAR computes masking threshold and utility per band and frame, FBR
turns them into one quantiser step per band and frame (section 3), and BEC, INF, anti-collapse and SFC work on the
same bands (section 7).

**Block decision** (encoder only, `encode_core_part1.inl`). For each frame the encoder looks at the next 1024 + 128
samples in cells of 128 samples (energy and high-pass energy):

- *Novelty gate (v0.49):* an attack counts only as far as its loudest adjacent cell pair rises above the loudest pair
  of the preceding 1024 samples. The gate is 0 below a ratio of 1.1 and 1 from 1.5 (`LX_NOV_LO`, `LX_NOV_HI`). This
  keeps pulse trains of low, overtone-rich tones (brass, bowed strings, voice, saw bass) in long blocks.
- *Certified short:* a purely temporal certificate (peak, rise, duty cycle, balance, times the novelty gate) above 2
  selects 512 directly.
- *Otherwise:* an attack term A and a stationarity term B from the same features and a long-window spectral analysis;
  the level is 1024 if 9A < 16B, 768 if 9A < 64B, else 512.
- An onset-alignment rule exists but is off (`LX_ONS_THR=0`).

**Variable overlap (v0.46, header flag 0x0100).** After the block plan is fixed, every boundary between two
1024-blocks gets a 512-sample sine transition (half-overlap 256, stored in `reserved[1]`) if the energy of 16 cells of
128 samples around it (first difference of the mid signal) varies by less than 10 dB, or if the loudest adjacent cell
pair matches within 3 dB on both sides (`LX_OVL_PAIR`, for pulse trains). The affected frames are transformed again;
their psychoacoustic statistics are kept from the first transform. The release profile uses this at every rate.
Stream boundaries always use the standard 128-sample transition. One bit per frame signals a long transition at its right
boundary.

**Tonal overlap (v0.60).** Before coding, the encoder measures the tonality of the whole file: -10 log10 of the
spectral flatness of the mid signal between 100 Hz and 4 kHz (1024-sample frames, hop 1024), averaged in dB with the
frame power as weight, frames more than 60 dB below the loudest left out (`lx_ps::tonality_db`). Noise gives about
2.5 dB, music 5 to 16 dB, sustained synthetic tones 19 dB and more. From 18 dB the long transition doubles to 1024
samples (half-overlap 512, a full sine window with no flat part). The header field and the decoder were already able
to carry it.

## 3. Psychoacoustics (FEAR) and global allocation (FBR)

**Masking threshold.** Per frame and channel, 48 band energies are spread with a symmetric, level-independent kernel
`1 / (1 + u^2)^4`, `u = 2 (f_d - f_s) / ERB(f_s)` (about -30 / -52 / -66 dB at 1 / 2 / 3 Bark), and combined with the
threshold in quiet (ISO 226:2023, full scale = 100 dB SPL).

**Forward masking (v0.53).** The full excitation of each band is carried forward with an exponential decay, time
constant `1 x (8 ms + 100 Hz / f x 22 ms)` (the excitation smearing of ITU-R BS.1387). Where the carried excitation
exceeds the present one, the excess is added to the threshold, capped at a factor of 4 (`LX_FM_TAU=1`, `LX_FM_CAP=4`).
Detail after a strong hit is quantised more coarsely, not removed. Nothing changes in a stationary signal.

**FEAR-v4 utility.** A second analysis works on a fixed 46.875 Hz grid of 427 cells built directly from the MDCT
coefficients (no extra FFT). Six feature families (geometry, harmonic, periodic, masking, temporal, stereo) are fused
into a zero-mean "pressure" per ERB band, which is added to the log-utility of the cell (the masking-based importance
plus a signed temporal term). A tonality output of the same analysis feeds the tonal-line protection and the trellis
weights. Further zero-sum weightings: a per-band utility normalisation (exponent -0.3 at 41-80 kbit/s, +0.3 above
244, otherwise off), a low-frequency tilt up to 80 kbit/s and extra weight for 16.6-20.1 kHz above 244 kbit/s. A
frame pressure compares each frame with its neighbours; frames of digital silence exert and receive no pressure
(v0.49 fix).

**FBR allocation.** Every (frame, band) cell has a dimension, a log-utility and a slope beta of the model
`D(r) = A exp(-beta r)` (beta = 2 ln 2 per bit, modified by FEAR). One solve over the whole file gives
`r_i = (h_i - mu) / beta_i` with `h_i = log A_i + ln beta_i` and mu chosen so that the total equals the bit budget.
The code contains the classic water-filling with the clamp `r >= 0`; the release profile uses the unclamped solution
(`LX_KKT_NOCLAMP=1`) with a floor of -2 octaves at or below 112 kbit/s and 0 above. The relative allocation is then
frozen; rate control only moves a common scale.

**From allocation to step codes.** `r` becomes a step code in 1/16 octave. A Laplace entropy forecast adjusts the codes
by Newton steps towards the frame-rate schedule. Temporal equalisation (v0.53): where the forecast entropy per sample,
averaged over +-12 frames, is below 0.9 of the track mean (sparse, quiet passages such as intros), all bands get
finer steps, up to one octave (`LX_TEQ_*`). Finally codes are rounded to the transmitted grid of 1/2 octave
(multiples of 8, range 0..480). Code 448 and above marks a silent band.

**File rate.** The target is the size of core stream plus INF and PS trailer entries; tags and cover art are
not counted. The INF share is first estimated from a table (1 to 10.5 kbit/s depending on the rate); the PS share is
known exactly before the encode. The core target is reduced by both. The first pass starts with a calibrated offset
of the common scale (two tables in `main.cpp`: mono core 16..256, stereo core 32..512 kbit/s,
fitted on the development excerpts). Since v0.64.2 that one pass is the default encode; it lands within 2 to 4 % of
the target on average. With `--exact-fbr`: if the file rate is outside `[0.997, 1.0] x target`,
the common scale (`g_rate_fine_oct`, a continuous shift of `base_delta` in the header) is moved by secant steps with
bisection, up to 12 passes, aiming at 0.9985. The step codes stay the same between passes. Transparent material that
cannot use more bits stops the loop early. There is no per-superframe rate feedback (off since v0.52).

CLI modes: one pass (default) and `--exact-fbr` (the loop described above). v0.64.3 removed `--fbr` (up to two
additional whole-track probes before the exact loop) and the old alias `--fast-fbr` of the default.

## 4. Quantisation

The quantiser is **trellis coded quantisation (TCQ) exactly as specified in JPEG 2000 Part 2** (ITU-T T.801 (08/2002) |
ISO/IEC 15444-2, Annex D; value 4 in the quantiser field of the header flags). Up to v0.63 it was a 4-state trellis quantiser.

- Step of band b: `Delta = base_delta x 2^(code/16)`; TCQ works on an integer grid of step `Delta / 2`.
- Two union quantisers (Figure D.2), levels in units of `Delta / 2`: A0 = `{..., -4, -2, 0, 1, 3, 5, ...}` (index q
  gives `2q - [q > 0]`), A1 = `{..., -5, -3, -1, 0, 2, 4, ...}` (`2q + [q < 0]`). Eight states; states 0, 1, 4, 5 use
  A0 and states 2, 3, 6, 7 use A1 (Table D.4). The state moves on the parity of the index by Table D.5,
  `S = {{0,4},{4,0},{1,5},{5,1},{6,2},{2,6},{7,3},{3,7}}` (even | odd), starts at 0 and restarts at every segment. In
  A1 the indices +1 and -1 are swapped before coding (Table D.3).
- The encoder runs a Viterbi search over the eight states that minimises `w e^2 + lambda R`, where R is the exact
  code length under the current adaptive entropy model, sign included (the standard leaves the search to the
  encoder). With AVX2 the eight states are the eight lanes of one vector; candidates and cost rows are computed ahead
  of the recursion, 8 coefficients at a time (23 cycles per coefficient). Without AVX2 a 128-bit search
  (SSE4.1, or NEON on AArch64; one source over a small set of vector operations) keeps the eight states in two
  vectors ordered by union quantiser and reads the cost rows at the neighbourhood slot of every state with byte
  shuffles (40 cycles per coefficient with SSE4.1; the scalar search, which 32-bit ARM uses, needs 169). All
  searches give the same result on one build. Since v0.64.3 the vector searches cut a zero tail: if every
  remaining input of the segment is below half a step, the search computes the cost of the eight all-zero paths
  from here to the end with the float operations of the full search, and a lower bound for every path that leaves
  them (cheapest state now + cheapest zeros + cheapest non-zero symbol of any context, and the cheapest path into
  a state that only reaches the zero slot later). If the best zero path is below the bound by more than the
  rounding margin, the tail is zero and the trace-back starts at the cut; otherwise the search continues. The
  result is the one of the full search (16 to 21 cycles per coefficient with AVX2 in the encoder; 58 % of the
  coefficients are skipped at 16 kbit/s, 5 % at 96). lambda = (ln 2 / 6) x multiplier; the multiplier
  is 0 at or below 40 kbit/s, 0.5 in M/S frames and 0 in L/R frames at 41-80, 1 at 81-244, 0 above 244. Below
  81 kbit/s a per-band price from the Laplace slope is added.
- TCQ reconstruction points are used as decoded (reconstruction parameter r = 0); there is no decoder-side gain
  correction of the reconstruction.

**Dead bands.** In a band at step code >= 448 in which no coefficient reaches half a step, the input is set to zero
and every non-zero candidate gets a prohibitive penalty (v0.48, narrowed in v0.49). Without this, the trellis with a
rate price could pick a non-zero index in digital silence to change its state, decoded with an absurd amplitude.
Since v0.64.6 a band whose input is exactly zero is treated the same way at every step code: one channel in digital
silence beside a loud one has the step of the loud one, and the trellis took non-zero indices there too.

**Range of the trellis input.** The searches form their candidate levels in float and need them exact, parity
included: a level of the wrong parity is not on the grid of its state and cannot be coded. The input is therefore
limited to 2^23 half steps. So that the limit never clips real input, the common scale of the file is bounded
beforehand: the largest line of every band, divided by the band's final step (step code and, in L/R frames, the
step ratio of the channel), may not exceed 2^21. Only sparse material reaches the bound (a click in digital
silence gets nearly all the bits of the file); the file then stays below the requested rate.

## 5. Entropy coding

**Coefficients** (`src/quant/tile.hpp`). The directly coded bins of each channel are gathered in two segments, bands
0-39 and 40-47, and cut into tiles of 64 coefficients plus the binary decomposition of the remainder. Not directly
coded are SFC bands, the second channel of intensity bands, bands above 16.59 kHz up to 144 kbit/s (anti-collapse,
section 7) and, in the mono core, the whole S channel. Per tile one adaptive zero flag (context: tile size, temporal
state, band group, channel). Per coefficient: |q| unary with 6 context-coded bins and an Exp-Golomb-0 escape in
bypass bits, then the sign with an adaptive bit (context: union quantiser and min(|q|, 3); the levels of A0 and A1 are
not symmetric around zero, so the two signs are not equally likely). Contexts of the magnitude: union quantiser (A0
or A1), magnitude of the two previous values in the tile
(6 buckets), temporal state from the same bin and its neighbour in the previous frame of equal block size (n/a, zero,
small, large), band group (band / 8). The coder is a binary adaptive rANS with 12-bit probabilities and two
interleaved states on one byte stream; each probability mixes a fast (1/16) and a slow (1/128) estimate. Models
persist over the whole file.

**Side information (v0.54, flags 0x0200 and 0x0400).** Everything except coefficients and the trailer entries goes
through one adaptive binary range coder per superframe (LZMA style: 32-bit range, carry through a cache byte, 16-bit
probabilities with count-based adaptation settling at 1/61.5, integer only). The stream starts with the sizes of the
raw escape streams. Per frame: block size, overlap bit, M/S bit, IS flag and angles, SFC mask and parameters, SGC
flags and angles, and a tonal-line flag that must be 0. Then the step codes of all frames as zigzag residuals against
a median edge predictor (left, top, top-left), and the L/R step ratios of L/R frames. Residuals that do not fit a
byte continue as ULEB128 in raw escape streams. Then the anti-collapse gains, read by the decoder during coefficient
decoding. Encoder and decoder call the same template functions, so they cannot drift apart. Models and predictors
persist over the whole file.

## 6. Stereo

- **M/S or L/R per frame.** A joint score from stereo statistics and an entropy comparison of the two
  representations; L/R is chosen only when the evidence for it exceeds a bias of 0.5 (`LX_STEREO_BIAS`). M/S uses
  `(L +- R) / sqrt 2`. The mono core codes every frame as M/S (section 12).
- **L/R step ratios.** In L/R frames each band group (16 groups for 1024-blocks, down to 2 for 384) carries a step
  ratio between the channels in 1/16 octave. A group in which one channel has no energy at all gets ratio 0
  (v0.64.6).
- **SGC** (above 88 kbit/s, M/S frames): pairs of bands below the SFC / IS range share an energy-preserving rotation
  angle (3 bits).
- **Intensity stereo** is in the syntax and the decoder still reads it (bands 40-47, 9.4-20 kHz: one channel is
  coded, the other follows from a 6-bit angle per pair of bands), but the encoder has not used it since v0.61
  (`LX_IS_QRATIO=0` at every rate). It measured worse in Zimtohrli at every rate and lost up to 8 dB of energy
  above 11 kHz on dense stereo highs.
- **Parametric stereo** for the mono core: section 12.

## 7. Extensions

Six tools deal with what the quantiser leaves empty or gets wrong in level. Who does what:

| Tool | Works on | Does | Side information |
|---|---|---|---|
| BEC (Band Energy Correction) | every group of directly coded bands | scales the group to the energy of the original | one index per frame, channel and group |
| INF noise fill | holes inside partly coded groups, from 3 to 8 kHz up, up to 88 kbit/s | noise at the missing energy, following the original in time and stereo position | the BEC index, plus 4 slot levels per frame and channel |
| AC (anti-collapse) | bands 40-47 in which nothing is coded | flat noise at a transmitted gain | one gain per band |
| SFC (Spectral Form Continuation) | up to 4 of the bands 40-47 per frame, above 112 kbit/s | the decoder continues the spectrum instead of decoding coefficients | gain, mode, and AR(2) + tilt in prediction mode |
| Floor fill | zeros that are left after INF: from 1.5 kHz up to 88 kbit/s, from 9.5 kHz above | noise far below the quantisation noise | none |
| Mirror | 20 to 21 kHz | copy of the band below 20 kHz | none (two header bytes) |

### INF trailer

INF (Intelligent Noise Fill) is a binary entry (type 0x200) in the metadata trailer. It carries the noise fill, the
band energy correction (BEC) and the TNS parameters. It is produced in a second pass: the encoder decodes its
own core stream in-process, compares the decoded spectra with the original ones and range-codes corrections (adaptive
frequency models, context from the previous index in time, the group below and the share of holes in the group). In
the mono core INF codes one channel.

- **BEC, Band Energy Correction:** per frame, channel and group of directly coded bands one index in `[-K, K]`,
  `K = max / q`. The decoder scales the group energy by `10^(idx q / 10)`. Above 88 kbit/s there is no noise in
  the holes, only BEC.
- **Noise fill:** for idx > 0 above `fillmin`, the missing energy goes into the holes (coefficients quantised to zero)
  as noise instead of scaling the group. Level, time course and stereo position of this fill are INF proper (v0.63). Up to 88 kbit/s the fill has a temporal envelope of 4 slots per block (a DCT-IV over the group's
  coefficients gives its time course), 3 dB steps; up to v0.62 only from 41 kbit/s. The analysis in the encoder
  uses the exact DCT-IV of the group width. The synthesis (decoder, and the encoder's own decode) draws the noise
  in time, weights it with the slot levels and transforms it with a fast DCT-IV of the next power of two (one
  complex FFT of half that size), keeping the first coefficients of the group width (v0.64.2; before, a full matrix
  DCT-IV of the group width). The noise of the two channels
  is as correlated as the decoded coefficients of the band: per frame the decoder takes the cross-correlation of
  the decoded L and R coefficients band by band (sums that decay by one half per band, so a band with nothing coded
  leans on the ones below), seeds one noise stream per frame and group for both channels and mixes the right
  channel as `rho * shared + sqrt(1 - rho^2) * own`. No bits.
- **TNS parameters** travel in the same stream (INF version 4); no INF means no TNS. Version 4 with
  `tns_lo >= 48` carries the time slots without TNS (below 41 kbit/s).
- **Holes from the integers (v0.56, bit 7 of the version byte, required):** symbol presence and contexts depend on
  the holes. They come from the integer quantiser output and the fill frequency test is integer arithmetic, so every
  ISA path finds the same holes. (Up to v0.55 the decoder tested `X == 0` on the float spectrum; on the AVX2 path FMA
  left rounding residues in M/S bands where the integers cancel, and the range decoder desynchronised.) The decoder
  accepts only version 2 or 4 with bit 7.

| Rate (kbit/s) | step | range | group | noise fill |
|---|---|---|---|---|
| <= 40 | 2 dB | +-6 dB | 3 bands | from 3 kHz, 4-slot envelope (v0.63) |
| 41-88 | 1 dB | +-9 dB | 2 bands (<= 72), 1 band | from 4.5 / 5 / 8 kHz (<= 56 / 72 / 88), 4-slot envelope |
| 89-144 | 1 dB | +-6 dB | 1 band | none (gain only) |
| > 144 | 0.5 dB | +-6 dB | 1 band | none (gain only) |

### TNS (v0.47)

Frequency-domain LPC above 40 kbit/s, no upper limit. Two regions: bands 33-39 (4.9-9.4 kHz) and 40-47 (from
9.4 kHz). Order 2, 4-bit reflection coefficients (arcsine quantisation), one filter for both channels or one per
channel, lag window. The encoder filters the coefficients (FIR) before quantisation when the prediction gain in bits
exceeds the side cost; the decoder applies the inverse (IIR) after all fills, so TNS also shapes the fill noise in
time. No filter in blocks whose high-pass envelope repeats within the block (periodicity >= 0.6) unless the block's
novelty is >= 2.0 (v0.50): a pulse train has several events per block and an order-2 filter shapes it wrongly. Cost
about 0.2 kbit/s.

### Mirror 20 -> 21 kHz (v0.51)

Bit-free. The decoder copies the top of the coded range upwards (bin `20 kHz + x` = bin `20 kHz - x`) up to 21 kHz,
with a dB-linear attenuation ramp. The encoder measures on the original, over the whole file, how much quieter the
inner and outer halves of 20-21 kHz are than their mirror images and stores both attenuations in 0.5 dB steps in
`reserved[2]`. If the original has nothing there (more than 30 dB below), the mirror stays off. Active whenever INF is.

### Floor fill (v0.51; at every rate since v0.64.5)

Bit-free. Coefficients that are still zero after INF get pseudo-noise of 1/16 band step (about 13 dB below the
quantisation noise of a coded coefficient). The settings are stored in `reserved[3]`:

| | up to 88 kbit/s (v0.64.5) | above 88 kbit/s (v0.51) |
|---|---|---|
| lower limit | 1.5 kHz | 9.5 kHz |
| level | 1/16 step | 1/16 step |
| level in a band without any coefficient of that channel | 1/8 step | no noise |
| channel balance taken from | the band and 2 bands on each side | the band itself |

Rules at every rate: only directly coded bands; not in silent bands (step code >= 448) or next to one in time
(previous or next frame); not in frames without any coefficient; each channel weighted by its share of the decoded
energy of the bands named above, so a hard-panned source gets no noise on the empty side. Applied after INF and
before TNS synthesis. The INF symbols do not depend on it (they are derived before it).

Up to 88 kbit/s it is there because INF decides per group of 1 to 3 bands: a group whose energy is already right
from the lines of one band gets no noise, and without the floor fill its other bands stay empty (section 13).

### Top bands: anti-collapse (AC) and SFC

**Anti-collapse (AC).** A band from 40 to 47 (9.4 kHz and up) in which no coefficient is coded in either channel
would decode to a hole. For every such band the encoder sends one gain, the RMS of the source band, as an 8-bit
index (0 = silence, 1 to 255 = -70 to 0 dBFS in equal dB steps), coded adaptively in the side stream. The decoder
writes deterministic noise into the band (a hash of frame, channel and bin, so there is no state to keep; the two
channels are independent, the noise is flat over the block) and scales it so that the stereo energy of the band
equals the gain. With gain 0 the band stays empty and its bins count as holes. Up to 144 kbit/s the bins above
16.59 kHz are never coded directly and rely on AC; above 144 kbit/s they are coded like all other bins. BEC then
corrects the energy of the band per channel like in any other band.

AC and INF share the work. INF fills the holes inside bands that are partly coded and takes its level from what is
coded there; AC fills bands with nothing coded and brings its own level. Letting INF fill the empty bands as well
(level estimated from the band step, tried during v0.64.3) measured 1.3 to 1.8 LXP worse at 48 to 96 kbit/s and
sounded clearly worse, so the two stay separate.

**SFC (Spectral Form Continuation)**, above 112 kbit/s. The encoder may hand up to 4 of the bands 40-47 per frame
to the decoder instead of coding them. Such a band carries a gain and one mode bit:

- *Prediction (mode 0):* an AR(2) model continues the decoded spectrum below the band. The encoder fits it with
  Burg's method and sends two 4-bit reflection coefficients, shared by both channels. The prediction-error energy
  of the model drives a deterministic excitation, so a tonal context continues coherently and a diffuse one
  diffusely. A 3-bit tilt shapes the energy inside the band.
- *Folding (mode 1):* the stereo shape of the band directly below is resampled onto the band. No further
  parameters, 11 bits less than prediction.

Either mode can be followed by IFC (Innovation Filter Correction), a small local correction: one of four Gabor
shapes at one of 16 positions in the band with a 3-bit amplitude. The band is then scaled to the transmitted gain.

## 8. File format

Since v0.65 a `.voxel` file is a sequence of packets (`src/container/container.hpp`). The same bytes work as a file,
through a pipe and as a live TCP stream, and one file can hold several tracks that play without a gap (an album).

```
STREAM                    stream information: album or playlist name, live flag
TRACK                     a track begins: LX setup, exact length, tags, number of covers
COVER       x covers      the pictures of the track
AUDIO       x superframes one LX superframe each
TRACK_END                 the track is complete
TRACK ... TRACK_END       further tracks, without a gap
END
```

Every packet is a 16-byte header, the payload and the CRC-32 of the payload (20 bytes per packet, little-endian):

| Offset | Type | Field |
|---|---|---|
| 0 | u32 | sync `"VOXL"` |
| 4 | u8 | type: 1 STREAM, 2 TRACK, 3 COVER, 4 AUDIO, 5 TRACK_END, 6 END; unknown types are skipped |
| 5 | u8 | flags: 1 = catch-up (live: the listener joined in the middle of this track) |
| 6 | u16 | packet number within the track, 0 at TRACK |
| 8 | u32 | payload bytes (at most 64 MiB; AUDIO at most 2^17 + 64) |
| 12 | u16 | low half of the CRC-32 of bytes 0 to 11 |
| 14 | u16 | 0 |

A reader looks for the sync word, checks both CRCs and after damage skips to the next valid packet. A gap in the
packet numbers marks the rest of that track as lost: the entropy models run over the whole track, so it cannot be
decoded past the gap. Every other track is intact and keeps its place (`lxvoxel-dec` puts silence of the lost
track's length there, the player plays the lost track up to the gap).

**TRACK** (`TrackInfo`): running number, codec (1 = LX), channels, sample rate, exact samples per channel, delay
(always 0: LX-VOXEL has no encoder delay, sample n of a decoded track is sample n of its input), bit rate, number
and bytes of the AUDIO packets, `play_from` (live catch-up: the first sample to play, else 0), the tags as
Vorbis-comment pairs in UTF-8 (TITLE, ARTIST, ALBUM, TRACKNUMBER, ...), the number of covers, and the setup: the
LX header (below), the INF entry and the PS entry, each with its length. A player plays exactly `samples` of every
track and starts the next one on the following sample.

**COVER**: index, picture type (ID3v2/FLAC numbering, 3 = front cover), compression (lossless or lossy), a zero
byte, width, height, description and the bytes of a JPEG XL picture (bare codestream or container). JPEG XL is the
only picture format; a reader refuses a COVER packet whose bytes do not start like JPEG XL. The compression comes
from the image header: an image that is not XYB-coded is lossless (libjxl at distance 0, or a recompressed JPEG,
which gives back the original JPEG file). The encoder and `lxvoxel-mux` convert every picture (section 10).

### LX header (`src/bitstream/format.hpp`, inside TRACK, little-endian, packed)

| Offset | Type | Field | Value / meaning |
|---|---|---|---|
| 0 | u32 | magic | `"VOX\0"` |
| 4 | u16 | major | 0 |
| 6 | u16 | minor | 48 |
| 8 | u32 | header_bytes | 56 |
| 12 | u32 | sample_rate | 48000 |
| 16 | u16 | channels | 2 (also for the mono core) |
| 18 | u16 | flags | see below |
| 20 | u64 | total_samples_per_channel | |
| 28 | u32 | frame_count | |
| 32 | u16 | erb_bands | 48 |
| 34 | u16 | superframe_frames | 32 |
| 36 | f32 | base_delta | common step, `sqrt(12/1024) x 2^-bpc` |
| 40 | u32 | reserved[0] | 0 (formerly the size of a pitch payload; non-zero is rejected) |
| 44 | u32 | reserved[1] | half-overlap of the long transition, 256 |
| 48 | u32 | reserved[2] | mirror: top in 100 Hz (bits 0-7), attenuation at 20 kHz / at the top in 0.5 dB (bits 8-15 / 16-23) |
| 52 | u32 | reserved[3] | floor fill: level in 1/64 step (bits 0-7), lower limit in 100 Hz (bits 8-15), bit 16 long blocks only, bands on each side for the channel balance (bits 17-19), level in a band without any coefficient in 1/64 step, 0 = the level of bits 0-7 (bits 20-27) |

| Flag bits | Meaning |
|---|---|
| 0x0001 | beta marker, always set |
| 0x000E (bits 1-3) | quantiser: 4 = TCQ, the only accepted value |
| 0x0100 | variable overlap (v0.46), always set |
| 0x0200 | adaptive side information (v0.54), always set |
| 0x0400 | step codes and L/R ratios in the side stream (v0.54), always set |
| 0x0800 | mono core (v0.57; default 16-31 kbit/s, `--mono`, `--ps`, or mono input): all blocks M/S, S carries no coefficients, INF for one channel |
| 0xF000 | must be zero |

A stereo-core file carries flags 0x0709, a mono-core file 0x0F09. The decoder accepts no other value.

### Superframes

Frames have variable length, so a superframe of 32 frames covers 12288 to 32768 samples. The superframe header is a
17-bit payload size, then the size of the side stream as a 4-bit length n and n-1 mantissa bits, padded to a byte.
The payload follows: side stream, coefficient stream, then the raw escape streams of the step codes and the L/R
ratios. Their sizes are the first symbols of the side stream; the syntax also has a raw stream for coefficient
magnitudes, which must be empty. Entropy models are not reset at superframe boundaries, so there is no random access
inside a track. Each superframe is one AUDIO packet; tools split the LX stream into packets by the superframe
header alone, without decoding.

### Files from before v0.65

Up to v0.64.6 a `.voxel` was one LX stream: the header above, the superframes, then a metadata block `"LXMD"` with
typed entries (text fields 1-14, cover art 0x100, INF 0x200, PS 0x201) and a 32-byte footer `"LXMF"` with its
offset, size and CRC-32. The decoder still reads these files, `lxvoxel-dec --info` shows them as "single LX stream
(before v0.65)", and `lxvoxel-mux` turns them into the container without decoding (one track). The encoder writes
only the container.

### Compatibility

The decoder reads both layouts. Inside, it accepts LX major 0 with minor 48 (since v0.64.5) or 47 (v0.64 to
v0.64.4; the two differ only in bits 17 to 27 of `reserved[3]`, which are zero in minor 47), flags exactly 0x0709
or 0x0F09, `reserved[0]` = 0, an INF entry of version 2 or 4 with bit 7 set, and a PS entry of version 1. An INF
entry of another version makes the file fail to open; a PS entry of version 2 (hybrid files of v0.59 to v0.64.2) is
refused with an error. Inside the superframes a set tonal-line flag or a non-empty raw magnitude stream is rejected.
Files of encoders before v0.64 fail the minor check and are refused. The LX bitstream inside the container is that
of v0.64.6, so the minor stayed at 48; a decoder before v0.65 refuses a container file at its first four bytes
(`"VOXL"` instead of `"VOX\0"`). The format is still changing: the minor goes up whenever old decoders could not
read new files correctly.

## 9. CPU dispatch and threads

Encoder and decoder are each compiled twice on x86, once with SSE4.1 (`-O2`) and once with AVX2+FMA (`-O3`), and once
with NEON on ARM. The path is chosen at run time (`--cpu-info` prints it; `LXVOXEL_FORCE_BASELINE=1` forces SSE4.1).
The linker keeps one copy of each inline function, usually the SSE4.1 one, for both paths, unless the two copies
have different names. Since v0.65.2 the headers with SIMD code (`dsp/core.hpp`, `MDCT/mdct.hpp`,
`MDCT/block_switch.hpp`, `FEAR/fear.hpp`, `quant/tile.hpp`, `rANS/rans.hpp`, `synthesis/sfc.hpp`,
`decoder/inf_fill.hpp`) put their content in an inline namespace per instruction set (`isa_avx2`, `isa_sse41`,
`isa_neon`; `LX_ISA_BEGIN` in `dsp/compiler.hpp`), which the source does not see and the linker does: with every
compiler, each path keeps its own copy. Before, MSVC ran the SSE4.1 trellis search on the AVX2 data layout and
crashed. On MinGW, `cmake/lx_isolate_isa.py` also renames the COMDAT sections of the AVX2 objects, which covers the
inline code of the remaining headers. The AVX2 decoder is built with a GCC inlining
budget (`--param=large-function-growth=400`). It was introduced to keep the FMA-contracted output bit-identical to
the v0.57 decoder; later versions changed the decoder output on purpose, the option stayed.

The two encoder paths are not guaranteed to produce identical files (different optimisation levels, FMA
contraction). For decoding, what matters is that the entropy decoders never depend on float values: the core streams
are parsed with integer state only, and the INF trailer is too (holes from the integers, section 7). A file written
on one path therefore decodes without desynchronisation on another. Decoded PCM may still differ between paths at
float-rounding level.

The INF analysis decode does not run the entropy decoder (v0.64.3): the encoder hands the trellis output of every
frame to it directly (`lx_inf::Control::qfeed`), everything else of the decode is the normal decoder code.

Threads: `LX_THREADS` (1 or 2, default 2) is read in release builds. With 2, the INF analysis decode runs in a second
thread on the superframes as they are written, and the long-overlap re-transform is split in two. The CMake option
`LXVOXEL_SINGLE_THREAD` (default ON) removes the persistent MDCT and FEAR worker threads. Output is identical for 1
and 2 threads. The LXSRC resampler in front of the encoder uses its own threads (section 10). `--verify` decodes the
finished file once more and compares it with the encoder's own decode.

## 10. Input, output and API

- Input: FLAC, WAV or AIFF, read by the codec's own code on every platform (`src/io/flac_decoder.cpp`,
  `src/io/wav_aiff.cpp`; since v0.64.4, before that FLAC went through Media Foundation and needed Windows). The
  whole input is read into memory, from a file or from stdin (`-`), and the format is taken from its first bytes:
  `fLaC` (an ID3v2 tag in front of it is skipped), `RIFF`/`RF64`/`BW64` with `WAVE`, `FORM` with `AIFF`/`AIFC`.
  - FLAC (RFC 9639): constant, verbatim, fixed and LPC subframes up to order 32, the three stereo decorrelations,
    wasted bits, both Rice codings with escape partitions, 4 to 32 bits per sample, any block size. The CRC-8 of
    every frame header and the CRC-16 of every frame are checked; a damaged or truncated file is refused. A stream
    without a length in its header (written to a pipe) is decoded to its end.
  - WAV: PCM of 8 (unsigned), 16, 24 and 32 bits and 32/64-bit float, also as `WAVE_FORMAT_EXTENSIBLE`; RF64/BW64
    with a `ds64` chunk; open length fields (a WAV written to a pipe) mean "to the end of the data".
  - AIFF and AIFF-C: big-endian PCM of 8 to 32 bits, `sowt` (little-endian), `fl32`/`fl64` float.
  - Integer samples become float by a division by full scale (exact up to 24 bits). Mono or stereo at 8 to
    384 kHz; more channels are refused.
  - Tags (`src/metadata/metadata.cpp`), in this order, a later source only filling keys that are still missing:
    every FLAC `VORBIS_COMMENT` entry and every `PICTURE` block; ID3v2.2/2.3/2.4 from a WAV `id3 `/`ID3 ` chunk, an
    AIFF `ID3 ` chunk, or in front of a FLAC that has neither (text frames mapped to Vorbis keys, v2.4 multiple
    values, TXXX under its description, COMM, APIC/PIC as pictures, unsynchronisation and extended headers); WAV
    `LIST/INFO`; AIFF `NAME`, `AUTH`, `(c) ` and `ANNO`. "x/y" in TRACKNUMBER or DISCNUMBER is split into the
    number and TRACKTOTAL/DISCTOTAL, empty values and the input's ENCODER are dropped, and `ENCODER=LX-VOXEL
    <version>` is added. The front cover goes first. `--no-metadata` skips all of it.
  - Anything else is raw interleaved 48 kHz stereo float32 (no header, not resampled) if its name ends in `.f32`,
    `.raw`, `.pcm`, `.bin`, `.dat` or has no extension, or if it comes from stdin; other names are refused.
  Mono is copied to both channels. Any rate other than 48 kHz is converted
  with LXSRC (`src/io/lxsrc/`), the author's spectral resampler: each block is reconstructed exactly through a DFT
  with a C-infinity Planck transition 250 Hz wide below the lower Nyquist frequency, using its own mixed-radix FFT
  (`lxfft`). The codec builds it in 32-bit precision (`LXSRC_F32`, about 135 dB). The blocks are independent and are
  spread over N-1 `std::thread`s (N = hardware threads, at least one thread) through `lxsrc_offline_range()`; the
  result does not depend on the thread count. Output length is `floor(N_in x 48000 / fs_in)` frames.
- Output: `.voxel`, by default next to a FLAC, WAV or AIFF input under the same name. The encoder can also write
  its own reconstruction (`--recon FILE`, raw float32).
- Decoder tool: WAV when the output name ends in `.wav` (or with `--wav`; without an output name it writes
  `INPUT.wav` and never replaces an existing file that way), raw interleaved 48 kHz stereo float32 otherwise.
  The WAV is 32-bit float by default, the decoder's own output; `--bits 16|24|32` rounds to integer PCM and clips
  at full scale, 16 bit with triangular dither of one step (`--no-dither` turns it off). Above 4 GiB the file is
  RF64. Title, artist, album, date, genre, track number, comment and copyright go into a `LIST/INFO` chunk.
  `--info` prints length, bit rate and tags.

```
lxvoxel-enc INPUT --kbps RATE [OUTPUT.voxel | -o OUTPUT.voxel] [--exact-fbr] [--mono|--ps|--stereo] [--no-metadata] [--verify]
            [--cover FILE [--cover-type N]]... [--no-cover] [--cover-as jxl-lossless|jxl-lossy] [--jxl-distance D]
lxvoxel-enc INPUT.f32 --kbps RATE [RECON.f32|-] [OUTPUT.voxel]       (raw input and stdin: no file unless named)
lxvoxel-dec INPUT.voxel [OUTPUT.wav | OUTPUT.f32 | -] [--bits 16|24|32] [--no-dither] [--wav|--raw] [--track N]
lxvoxel-dec --info INPUT.voxel        lxvoxel-dec INPUT.voxel --covers DIR
lxvoxel-mux -o ALBUM.voxel [--name TEXT] [--cover-as FMT] [--album-cover FILE [--replace-covers]]
            IN.voxel [--track N] [--cover FILE] [--no-cover] [--tag KEY=VALUE]... [IN.voxel ...]
lxvoxel-serve [--port 7480] [--name TEXT] [--loop] [--lead S] IN.voxel [IN.voxel ...]
lxvoxel-play INPUT.voxel | - | tcp://HOST:PORT [--track N] [--no-window] [--pcm-out FILE|-]   (Windows)
lxvoxel-enc --cpu-info        lxvoxel-dec --cpu-info
```

Albums, covers and streaming (v0.65):

- `lxvoxel-dec` decodes every track of a container back to back (`--track N` one of them); `--info` lists the
  tracks with their first sample, tags and covers; `--covers DIR` writes the pictures (`.jxl`).
- `lxvoxel-mux` joins `.voxel` files (any layout, every track in them) into one container without decoding, sets
  tags per track, adds or replaces covers and takes single tracks out (`-o one.voxel album.voxel --track 3`).
  Inputs can be files, `-` or `tcp://HOST:PORT`, so it can also record a live stream.
- Covers: `--cover` and the pictures of the input can be JPEG, PNG, BMP or JPEG XL; everything is stored as JPEG
  XL by libjxl, linked into `lxvoxel-enc`, `lxvoxel-mux` and `lxvoxel-play` (`src/container/cover_jxl.cpp`, build
  option `LXVOXEL_LIBJXL`, effort 7, N-1 threads):
  - JPEG: lossless JPEG recompression (the DCT coefficients are kept, with the data to rebuild the original file);
  - PNG and BMP: decoded by `src/container/picture_decode.cpp` (own inflate; PNG colour types 0/2/3/4/6 at every
    bit depth, palette, tRNS, Adam7, iCCP; BMP 1/4/8-bit palette, 24 and 32 bit, alpha only with an alpha mask)
    and coded losslessly (modular, 8 or 16 bits, alpha and ICC profile kept, sRGB otherwise);
  - JPEG XL: stored as it is.
  `--cover-as jxl-lossy` (`--jxl-distance`, default 1.0) codes the pixels at that distance; a lossy result that is
  larger than a JPEG's lossless repack, or than a lossless JPEG XL input, is not used. In `lxvoxel-mux` it also
  applies to the covers already in the inputs. A picture of the input that cannot be converted is left out with a
  warning; a `--cover` that cannot is an error. Without libjxl only JPEG XL pictures are taken over. A file from
  before v0.65 may hold a JPEG or PNG cover in its trailer: the decoder and the C API do not hand it out, and
  `lxvoxel-mux` (with libjxl) converts it to JPEG XL when it turns the file into the container.
- `lxvoxel-serve` sends a playlist in real time over TCP, `--lead` seconds (default 3) ahead of the playing
  position, every listener with its own send queue. A listener who joins in the middle gets STREAM, the current
  track with the catch-up flag and `play_from` = the sample playing now, its covers and every superframe sent so
  far. The player decodes up to there at once (decoding runs at many times real time) and joins the others on the
  same sample.
- `lxvoxel-play` decodes every track while its packets arrive (`container::Decoder`: one thread per track, the PS
  upmix done step by step, `DecodedAudio::progress` reporting the samples that are final) and starts as soon as the
  first ones are; the next track follows on the next sample (waveOut, float32). Its window shows the cover, decoded
  by the linked libjxl (without it through Windows Imaging Component, which needs the JPEG XL image extension). Keys: space pause, N next track, Q quit. `--pcm-out` writes the samples instead of playing
  them (the tests use it).
- Checked: one song cut at samples 300001 and 650007 into three tracks decodes to exactly the length of the input,
  every track at lag 0, with the error at the seams as at the same place in a one-piece encode; the player puts
  out the same samples as `lxvoxel-dec`, bit for bit, at 96 kbit/s and at 24 kbit/s with PS. Two listeners who
  joined a live stream after 1 and 9 s got exactly the file decode from their joining sample on. Covers: 48 PNG
  variants (every colour type and bit depth, with and without tRNS and Adam7, random filters, sizes from 1x1) and
  5 BMPs (1 and 8-bit palette, 24 bit, 32 bit, 32 bit with an alpha mask) decode from the stored JPEG XL to the
  same pixels as the input; the ICC profile of a PNG is kept; the lossless/lossy flag matches the header.

`--kbps` must follow the input path and is required: a whole number of at least 16: kbit/s of the LX audio (superframes, INF and PS data),
without the container framing, the LX header, tags and covers (v0.65.1; v0.65.0 counted the framing and the LX header in).

C API (`include/lxvoxel/lxvoxel.h`, shared library `lxvoxel`), decoder only:

| Function | Purpose |
|---|---|
| `lxvoxel_decoder_open_file` / `_open_file_w` | open and decode a file (UTF-8 / wide path on Windows) |
| `lxvoxel_decoder_close` | free the decoder |
| `lxvoxel_decoder_get_info` | sample rate, channels, samples per channel |
| `lxvoxel_decoder_read_f32` | pull interleaved float PCM in chunks |
| `lxvoxel_decoder_seek` | set the read position (sample frame index) |
| `lxvoxel_decoder_get_metadata_text` | text field by `lxvoxel_metadata_field` |
| `lxvoxel_decoder_get_cover_art` | the first cover: JPEG XL bytes, MIME type, description, size |
| `lxvoxel_decoder_get_average_bitrate` | average bitrate of the audio part |
| `lxvoxel_decoder_last_error`, `lxvoxel_version_string` | diagnostics |
| `lxvoxel_decoder_get_track_count`, `_get_track_info` | tracks of a container: first frame in the PCM, length, number of covers (a file before v0.65 is one track) |
| `lxvoxel_decoder_get_track_text` | text field of one track |
| `lxvoxel_decoder_get_track_cover` | one cover of a track: JPEG XL bytes, MIME type, lossless/lossy, size |
| `lxvoxel_decoder_get_stream_name` | album or playlist name |

Decoding is eager: `open` decodes the whole file into memory (including the PS upmix); read and seek work on that
buffer.

## 11. Known limitations

- The bitstream is 48 kHz stereo only; the decoder always outputs 48 kHz stereo. Other rates and mono files are
  converted before encoding; raw `.f32` input must already be 48 kHz stereo.
- Input is FLAC, WAV or AIFF with one or two channels. Surround files, FLAC inside Ogg and compressed WAV or
  AIFF-C variants are refused.
- The encoder holds the whole file in memory and runs the analysis, one coding pass and the INF pass over it (more
  coding passes with `--exact-fbr`). There is no streaming encoder.
- The decoder has no random access inside a track (entropy models run over the whole track); a track of a
  container can be decoded alone (`--track`). The C API decodes everything at open.
- The LX decoder keeps process-wide state, so a process decodes one track at a time; the player's next track waits
  until the current one is decoded (decoding is many times faster than real time).
- Pictures other than JPEG XL are taken over only in builds with libjxl (`LXVOXEL_LIBJXL`, the default). A JPEG
  that libjxl cannot recompress (rare coding features) is left out. BMP with 16 bits or RLE compression and
  animated pictures (only the first frame of an APNG) are not supported. `lxvoxel-play` is Windows only (the other tools build on Linux as well). Live streaming is TCP only.
- The decoder keeps large arrays on the stack, and the encoder runs the decoder in-process. On Windows the default
  1 MiB stack is not enough: MinGW builds need `-Wl,--stack,268435456` (MSVC `/STACK:268435456`). The repository
  CMake file adds it for both tools. Without it the programs exit with code 127 and no message.
- Music in one channel with very quiet noise in the other (-80 dB) is coded clearly worse than with digital
  silence there: the L/R step ratio runs to its limit (SNR 14 dB against 19 at 48 kbit/s, 5 songs). One pass lands
  about 20 % below the rate on one-channel files; `--exact-fbr` hits it.
- The encoder takes all tuning from the fixed profile table (`lxvoxel_release_env()` in `src/release_defaults.hpp`);
  no environment variable overrides it. The only environment variables read are `LX_THREADS` (does not change the
  output) and `LXVOXEL_FORCE_BASELINE` (selects the SSE4.1 path, whose files may differ, section 9).
- For files from before v0.65 `lxvoxel_decoder_get_average_bitrate` counts only the audio part before the trailer,
  so it excludes INF and PS; for container files it is the rate of the first track with its LX header, INF and PS.
- The profile was tuned against two full-reference metrics (LXP and Zimtohrli) and informal listening, not a formal
  listening test.

## 12. Stereo modes: mono core and parametric stereo

Below 32 kbit/s full stereo is too expensive, so the encoder codes a mono core with parametric stereo. Thresholds
in `src/release_defaults.hpp`: `min_kbps()` = 16, `ps_min_kbps()` = 16, `stereo_min_kbps()` = 25,
`mono_max_kbps()` = 32. The hybrid of v0.59 to v0.64.2 (stereo core below 2.1 kHz, PS above, PS payload version 2)
was removed in v0.64.3.

| Mode | Chosen by | Core | Trailer |
|---|---|---|---|
| mono core + PS | default at 16-31 kbit/s, or `--ps` (also `--mono --ps`) | mono (flag 0x0800) | INF + PS v1 |
| stereo core | default from 32 kbit/s, or `--stereo` (25 kbit/s or more) | stereo | INF |
| mono core | `--mono` without `--ps`, or mono input without a mode option | mono (flag 0x0800) | INF |

- **Rates.** `--kbps` takes whole numbers only; the encoder refuses rates below 16 kbit/s and
  `--stereo` below 25 kbit/s. `--mono` and `--ps` apply at any rate.
- **Mono input.** After reading (and converting) the input, the encoder compares the energy of L - R with that of
  L + R over the whole file. If the side energy is at most 1e-6 of the mid energy (60 dB below), which includes every
  mono file, and no mode option was given, it uses the mono core without PS at any rate.
- **Mono core (flag 0x0800).** The encoder forms M = (L+R)/2 and codes every block as M/S with an empty S channel: the
  tiling geometry has a mono switch, so S costs no coefficients, there are no L/R step ratios, and INF runs for one
  channel only. The decoder copies L to R after INF.
- **Parametric stereo (metadata entry 0x201, `src/ext/ps.hpp`).**
  - Analysis on the original L/R before the downmix: STFT with 1024-sample sine windows and hop 512, 20 ERB bands.
  - Parameters per band: level ratio (2.5 dB steps, +-30 dB) and correlation (8 steps), every 4 hops (43 ms).
  - Smoothing: triangular time window, hysteresis of 0.25 steps.
  - Coding: time deltas through an adaptive binary range coder. The size is known before the core encode and is
    subtracted from the core target. Payload version 1 codes all 20 bands.
  - Upmix after the whole core decode (`apply_ps` in `src/decoder/dispatch.cpp`, called by `decode_file` and thus by
    the C API): L = aM + bD, R = (2-a)M - bD, so L + R = 2M stays exact. D is M three hops earlier with a fixed phase
    sequence, never louder than M. The decoder interpolates the parameters linearly between parameter frames.
- **Compatibility.** Decoders before v0.57 reject mono-core files. Decoders from v0.64.3 refuse PS payload version 2
  (hybrid files of v0.59 to v0.64.2) with an error.

## 13. Design decisions and the reasons behind them

Nothing in this codec is there because other codecs have it. The parts described here were measured against their
alternatives on songs that were never used for tuning (the hold set, 40 songs; LXP and Zimtohrli MOS at the same
rate, see `docs/BENCHMARKS.md`), and where the metrics and the ear disagreed, the ear decided. This section collects the main
decisions with what was tried instead. "LXP / MOS" always means the change in LXP (0 to 100) and Zimtohrli MOS
(0 to 5); the changelog has the full numbers for every version.

**A file codec with a global bit allocation.** The encoder sees the whole track, so it does not have to guess. FBR
solves one allocation over every (frame, band) cell of the file and then freezes it; rate control only moves one
common scale. A regulator that corrected the rate per superframe was removed in v0.52: the adaptive entropy models
cost more than predicted while they are still learning, and the regulator answered by coarsening the start of every
file by about 9 step levels. Without it the first seconds at 48 kbit/s went from 68.6 / 4.263 to 74.0 / 4.503
(Opus 72.5 / 4.475). The price is that there is no streaming and no random access; that is accepted (section 11).

**Builds with GCC, Clang and MSVC, results only from GCC.** The measurements in this repository come from the
MinGW (GCC) build. MSVC is supported since v0.65.2 so that people on Visual Studio can build it without a second
tool chain; its files differ from the GCC files in the last bits of the floating-point arithmetic (no fast-math,
other rounding of transcendental functions), which moves the file size by up to 0.03 % and the quality by nothing
measurable. Making MSVC bit-identical would mean giving up `-ffast-math` in the GCC build, which costs speed.

**One pass by default.** Hitting the size within 0.3 % needs 2.5 passes on average. A single pass from a calibrated
start lands within 2 to 4 % on average, and the quality per bit is the same. So the default is
one pass, and `--exact-fbr` is there for when the size matters (comparisons, fixed budgets).

**No blocks shorter than 512 samples.** Most transform codecs switch to very short blocks around attacks. LX-VOXEL
does not, on purpose. The syntax has 384-sample blocks; switching them on changed LXP by -0.03 / -0.05 / -0.03 and
MOS by -0.002 / -0.001 / 0.000 at 48 / 96 / 160 kbit/s, which is nothing, while they cost frequency resolution and
side information. Pre-echo is kept down by other means: the 128-sample window transition (2.7 ms) around attacks,
the block decision that puts a 512-block on a real attack, TNS in the highs, and a noise fill that follows
the time course of the original. Measured on synthetic attacks after silence at 64 kbit/s, the error in the 15 ms
before the attack is 56.7 dB below the attack (57.6 dB with 384-blocks, Opus 49.0 dB), and no pre-echo is audible.

**A short window transition, long only where the signal is stationary.** The standard transition is 128 samples.
160 samples measured better by an amount inside the noise and smeared attacks (plucked notes after silence: 14.5 ms
of smear instead of 3.0 ms). Between two stationary 1024-blocks the transition grows to 512 samples, because short
overlap leaks between neighbouring bins on sustained sounds: +0.28 / +0.33 / +0.25 LXP at 48 / 96 / 160 kbit/s
against 128 everywhere, and MOS lower on none of the 40 songs. A full 1024 overlap everywhere was worse (-0.41 LXP
at 48). Only very tonal files (tonality of the whole file from 18 dB; music measures 5 to 16 dB) get 1024: on
plucked tones at 160 kbit/s the noise below 1 kHz was audibly modulated, and with the long transition it is gone
(LXP 86.6 -> 94.3).

**Block switching on novelty, not on energy jumps.** Low, overtone-rich tones (brass, bowed strings, voice, saw
bass) are pulse trains: their energy jumps from cell to cell although nothing new happens. An energy-based detector
read them as attacks and coded them over 90 % in short blocks. Since v0.49 an attack only counts as far as it rises
above the loudest part of the preceding 1024 samples. Held brass chords at 48 kbit/s went from LXP 25 to 55,
a cello-like tone from 23 to 53, voice from 61 to 74.

**Scalar quantisation with a trellis, not vector quantisation.** The codec started with pyramid vector quantisation
and then spent months on lattices (Barnes-Wall in 16, 32 and 64 dimensions, whole frames as one vector). Larger
vectors did not keep paying off: at normal bitrates most coefficients of a large vector are zero, and a lattice
spends its strength on points that sparse vectors almost never use. What survived is coding the coefficients
directly, without a shape/gain split. The trellis gets back part of what the lattices promised. The 8-state TCQ of
JPEG 2000 Part 2 replaced an own 4-state design in v0.64: +0.39 / +0.44 LXP at 32 / 64 kbit/s, MOS up at every rate
up to 128, and a search of 23 instead of 65 cycles per coefficient because eight states fit one AVX2 vector. The
rate term of the search is on only where it measured better: not in L/R frames (on uncorrelated stereo it cost
4.8 LXP at 48 kbit/s) and not at the lowest and highest rates.

**No intensity stereo.** It is in the syntax and the decoder reads it, but the encoder has not used it since v0.61,
except where it loses nothing at all: an L/R frame whose top bands lie in one channel alone (since v0.64.6 for the
right channel as well; before, a rounding error of the angle table kept it away). There it puts the top-band noise
into the channel that has the music.
On dense, wide highs (hi-hats, reverb) it lost up to 8 dB of energy above 11 kHz, visible as holes in the
spectrogram. Off against on over the hold set: MOS better at every rate from 24 to 144 kbit/s (+0.069 at 32), LXP
better from 32 kbit/s on with one exception (96: -0.14). The bits it saved are better spent on coding both
channels and letting the noise tools fill the rest with the right stereo position.

**Mono core with parametric stereo below 32 kbit/s.** Full stereo spends too many bits on the side channel there.
The metrics would put the switch at about 26 kbit/s (at 24 mono + PS is ahead of the stereo core in Zimtohrli and
behind in LXP, at 28 it is behind in both). It sits at 32 by ear: at these rates artefacts matter more than the width of the stage, and PS has more reserve.
`--stereo` is there from 25 kbit/s for whoever hears it the other way.

**Noise that follows the original, not just its level (INF).** Up to v0.62 the fill noise had the right level per
band and nothing else below 41 kbit/s: a hi-hat became a hiss that started early and stood too long, and because
the two channels got independent noise, centred highs came out wide (side 1 to 4 dB too loud above 8 kHz). INF
gives the fill a temporal envelope of 4 slots per block and the stereo correlation of the decoded band, which the
decoder estimates itself, so it costs no bits. Against v0.62: 16 kbit/s +3.3 / +0.39, 24 +1.2 / +0.07. Eight slots
measured worse than four at every rate. Two other answers to the same problem were tried and dropped: intensity
stereo (-0.4 to -0.7 LXP at 32 to 56 kbit/s) and moving bits from bass and mids into 4.5 to 13 kHz (1 to 2 dB less
error up there, but -0.8 to -1.2 LXP and worse by ear).

**Two noise tools for two jobs (INF and AC).** INF fills holes in bands that are partly coded and takes its level
from what is coded around them. A band with nothing coded has no such anchor, so AC sends its energy explicitly.
Both merges were tried in v0.64.3. INF filling the empty bands with an estimated level: -1.3 to -1.8 LXP at 48 to
96 kbit/s and clearly worse by ear. AC keeping its gain but taking the time and stereo shape of INF: equal within
noise (32 kbit/s +0.21 / +0.022, 48 to 80 kbit/s within 0.07 LXP). AC stays flat: the one envelope per frame and
channel fits the INF bands better the fewer bands share it, and flat plus shaped noise together is more robust
than one model for everything.

**Floor fill below 88 kbit/s as well (v0.64.5).** INF sends one energy index per group of bands (3 bands up to
40 kbit/s, 2 up to 72, 1 above) and fills the holes of a group only when the group as a whole lacks energy. When
the lines of one band already carry the group, the index is 0 and the other bands of the group stay empty. On one
test song at 32 kbit/s the range 5.25 to 6.5 kHz was more than 10 dB too quiet 10 % of the time, in stretches of
about 100 ms. Finer groups close the holes but cost bits (2-band and 1-band groups at 32 kbit/s: LXP -0.6 and
-1.5 on four songs). The floor fill costs none: noise of 1/16 step in every coefficient that is still zero from
1.5 kHz, 1/8 step in a band without any coefficient. Hold against v0.64.4, LXP / MOS: 16 kbit/s +1.9 / +0.17,
24 +0.6 / +0.03, 32 +1.1 / +0.04, 48 +0.5 / +0.01, 64 and 80 +0.2 / 0; LXP better on all 40 songs up to
48 kbit/s. Other settings on 8 development songs: 3/32 or 1/8 step everywhere gain more MOS but lose LXP on
single songs; a lower limit of 3 kHz gains 0.4 instead of 1.7 LXP at 16 kbit/s; 800 Hz or no limit add little to
1.5 kHz and lose on one song at 32 kbit/s. The price is on artificial tonal signals, where the noise sits between
the partials: a 220 Hz sawtooth loses 2.3 / 1.9 / 0.8 LXP at 24 / 32 / 64 kbit/s with MOS unchanged.

**A silent channel stays silent, and costs nothing (v0.64.6).** Music in one channel with digital silence in the
other was coded badly up to v0.64.5: the L/R step ratio divided by zero energy and ran to its limit (on x86 with
the wrong sign, because the conversion of infinity to an integer is undefined), the trellis put non-zero indices
into the silent channel, and music in the right channel alone got the two-channel top-band noise in both channels.
Now a channel without energy gets no step ratio, a band whose input is exactly zero is coded as zero, and both
sides use intensity stereo in the top bands. On 10 hold songs with one channel placed left or right, MOS went from
2.0 to 3.5 up to 4.7 to 5.0 between 32 and 96 kbit/s, and the SNR is that of the same music as a mono file (15.5 /
19.5 / 28.6 / 38.3 dB at 32 / 48 / 96 / 160 kbit/s). A limit on the step ratio in general was tried and dropped:
it helps when the quiet channel is noise at -80 dB, but with real music 30 to 50 dB down in one channel a limit of
1 or 2 octaves cost up to 34 LXP, because the ratio is what keeps the quiet channel clean.

**No `thread_local` object with a destructor (v0.64.6).** The overlap tables of the MDCT sat in a `thread_local`
map. In the Windows build (MinGW, static) the local storage of a thread is released before the destructors of its
`thread_local` objects run, so the destructor of a helper thread walked released memory and freed blocks of other
threads. This was the rare crash with two threads known since v0.55 (4 of 600 runs under heavy load, every run
under a debug heap), and it also showed as random encoder errors. Tables are now built once per process behind a
mutex; per-thread scratch memory is plain arrays.

**No noise in the holes above 88 kbit/s.** From 96 kbit/s the codec uses BEC and a floor fill of 1/16 band step
from 9.5 kHz (about 13 dB below the quantisation noise, no bits). 1/8 step already cost 0.3 LXP on music and 2 on
clicks over a tone; 1/16 is neutral. A real noise fill up there was measured again in v0.64.3 (from 12 kHz, with
the time envelope): +1.1 LXP at 96 kbit/s with MOS unchanged, -0.1 at 128. It is not adopted until it has been
judged by ear; it would be an encoder-only change.

**A small TNS.** TNS was added because fast attacks in the highs sounded smeared (+0.5 to +1.4 LXP, +0.047 MOS at
48 kbit/s). It is order 2 in two regions above 4.9 kHz. Larger filters, more regions and a lower start frequency
were measured and gained nothing. Blocks whose envelope repeats within the block get no filter: a pulse train is
several events, and an order-2 filter shapes it wrongly (saw bass at 48 kbit/s +4.8 / +0.41 with the guard).

**Masking over time pays for quiet passages.** Forward masking (detail right after a loud hit is coded more
coarsely, not dropped) frees bits; temporal equalisation spends them on sparse passages such as intros. Together,
on whole songs at 48 kbit/s: the first seconds +1.08 / +0.037, the rest +0.02 / -0.004.

**The top of the spectrum.** Up to 144 kbit/s nothing above 16.59 kHz is coded directly; the bits are worth more
below, and AC keeps the energy there. Above 144 kbit/s those bands are coded like all others. The mirror from 20 to
21 kHz costs two header bytes and keeps the spectrum from ending in a wall at 20 kHz.

**Entropy coding that cannot drift.** Everything is coded with adaptive binary models that persist over the whole
file, which is what a file codec can afford and a streaming codec cannot. Both entropy decoders (core and INF
trailer) depend on integer state only, never on float values, so a file written on one CPU path decodes on any
other without desynchronisation (section 9).

**Its own file readers.** Up to v0.64.3 FLAC was decoded by Media Foundation, which tied the input to Windows and
left WAV and AIFF out. A library would have been the usual answer; the codec has no dependency anywhere else, and
one more would have to be found, built and kept the same on every platform. So the encoder decodes FLAC, WAV and
AIFF itself (about 700 lines), with the same result everywhere. Checked against ffmpeg, bit for bit: 839 FLAC files
(41 hours; 16 and 24 bit, 44.1 to 192 kHz) and 74 generated variants (8 to 64 bits, 8 to 352.8 kHz, every stereo
mode, block sizes from 16 to 65535, wasted bits, RF64, AIFF-C). The files the encoder writes from FLAC are byte
for byte those of the Media Foundation path (14 songs, 24 to 160 kbit/s), and the ARM64 Linux build reads all 74
variants like the Windows build. 84,000 damaged files (cut off or with bytes overwritten, each placed directly in
front of an unreadable memory page) were refused or decoded, none crashed or read outside its buffer. The FLAC
decoder runs at about 1500 times real time (16 bit, 44.1 kHz, one thread), so reading a FLAC costs about a tenth
of the encode time.

**Float WAV out of the decoder.** The decoder computes float, and decoded peaks go above full scale on loud
masters (1.3 on one test file at 96 kbit/s). Float keeps that for whatever plays or measures the file; integer PCM
has to clip, so it is an option and not the default.

**A packet container instead of a trailer (v0.65).** The metadata trailer of v0.64 sat at the end of the file: a
player had to read the whole file before it knew the INF and PS parameters, nothing could be streamed, and one file
held one song. The container puts everything a track needs in front of its audio (the TRACK packet carries the LX
header, INF and PS), so decoding starts with the first AUDIO packet, a live listener can join at any track, and an
album is several tracks without a gap. Gapless needs no priming or trimming fields: LX-VOXEL has no encoder delay,
so a decoded track is exactly as long as its input and starts on its first sample. One AUDIO packet per superframe
matches the unit the decoder works in; smaller packets would only add headers, because there is no random access
inside a superframe anyway. The sync word with a CRC on the header and on the payload lets a reader find its way
after damage, and the packet number per track tells it which track is lost. Cost on 20-second excerpts: +0.22 % of
the file at 128 kbit/s, +0.55 % at 48, +1.7 % at 16 (20 bytes per packet plus the tag keys); whole songs pay less.
In v0.65.0 the rate still counted the framing, so the audio paid for it; since v0.65.1 `--kbps` and `--exact-fbr`
count the LX audio only (superframes, INF and PS), and the container comes on top, as Ogg does for Opus.
The decoded audio is that of v0.64.6, bit for bit, at 128 kbit/s; at low rates it differs by at most 3.6e-7,
because the PS upmix now runs step by step and the compiler's fast-math code rounds the moved code differently,
less than the AVX2 and SSE4.1 paths differ from each other. The decoder library links no image library; covers
are handed out as JPEG XL bytes.

**Covers in JPEG XL only (v0.65).** One picture format means one image decoder in every player, and JPEG XL can hold
both kinds of cover without loss. Most covers in music files are JPEGs. Decoding them and storing the pixels
losslessly made four real covers 3.3 to 4.6 times larger, because the JPEG noise has to be kept exactly. JPEG XL can
instead take over the JPEG's DCT coefficients and code them better: the same pixels, 191980 -> 168384 bytes (-12 %)
on a 1400x1400 cover, and the original JPEG can be rebuilt. PNG and BMP are pixel pictures, so they become lossless
JPEG XL; the PNG and BMP reader is the codec's own (about 330 lines with the inflate) because a picture library
would be larger than the job. libjxl is about 6.5 MB, which is why it is a build option; linked statically it sits
in each program that has it, and the Windows release (v0.65.3) ships it once as shared libraries next to the tools
(`LXVOXEL_LIBJXL_SHARED`, built for the baseline instruction set only with `LXVOXEL_LIBJXL_SMALL`). Lossy JPEG XL is never chosen by default: a cover is decoded once per play, it is small next to
the audio, and a second lossy step would only lose detail. A picture that cannot be converted is left out instead of
stopping the encode, because the audio is the point of the file. The audio is not touched: a FLAC, a WAV and an AIFF
encoded before and after this change decode to the same samples.

**Where the design loses.** Very dense low impulse trains (solo sawtooth bass, a buzzy cello) at 48 to 64 kbit/s:
there is no pitch pre-filter, and Opus is better there. And live input: the encoder needs the whole track before it writes
the first superframe. A finished file streams live (section 10); a microphone does not.
