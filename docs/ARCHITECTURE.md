# LX-VOXEL architecture (v0.57)

This document describes how the codec works in v0.56, plus the low-rate mono mode added in v0.57 (section 12). It is written from the source code, not from older design
notes. Where the code still contains paths that the release profile does not use, they are labelled "legacy" or
"research". Numbers are taken from the code; rate-dependent values come from `src/release_defaults.hpp`.

LX-VOXEL is an offline file codec for 48 kHz stereo. The encoder sees the whole track before it spends a bit. It
allocates bits across the complete file and repeats the encode until the file hits the requested size.

## Source map

| Path | Content |
|---|---|
| `src/encoder/main.cpp` | CLI entry, rate loop, EFX pass, Writer setup |
| `src/encoder/encode_core_part1.inl` | block planning, MDCT, FEAR analysis, variable overlap, stereo decisions, global allocation |
| `src/encoder/encode_core_part2.inl` | intensity stereo, step codes, quantisation, entropy coding per superframe |
| `src/MDCT/` | Fold-MDCT (`mdct.hpp`), block sizes, ERB layout, transient features (`block_switch.hpp`) |
| `src/FEAR/fear.hpp` | FEAR-v4 feature analysis (perceptual utility) |
| `src/FBR/rate_model.hpp`, `src/rate/` | rate model and Laplace entropy forecast |
| `src/quant/` | TCQ trellis and coefficient coder (`bw_coset_coder.hpp`), tiling (`bw_tile.hpp`), legacy lattices |
| `src/rANS/` | 4-lane static rANS for the older step-code syntax |
| `src/ext/sidecoder.hpp` | adaptive binary range coder for side information |
| `src/ext/efx.hpp`, `src/decoder/fill_research.hpp` | EFX trailer: gain correction, noise fill, TNS parameters |
| `src/research/tns.hpp` | TNS analysis and synthesis |
| `src/synthesis/` | SFC spectral continuation, anti-collapse gains |
| `src/decoder/decoder_core.cpp` | the decoder |
| `src/bitstream/format.hpp`, `src/metadata/` | file header, superframe framing, metadata trailer |
| `src/release_defaults.hpp` | rate profile; force-included into every translation unit |

## 1. Signal path

Encoder:

```
 .flac (Windows, Media Foundation) or raw .f32 -> 48 kHz stereo float, whole file in memory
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
 stereo per frame: M/S or L/R; intensity stereo in bands 40-47; SGC rotation; SFC / anti-collapse in the top bands
   |
   v
 FBR: one global allocation over all (frame, band) cells of the file -> step codes (1/16 octave)
   |   -> entropy forecast, temporal equalisation, rounding to the 1/2-octave grid
   v
 per superframe (32 frames): 4-state TCQ trellis -> adaptive binary rANS (coefficients)
   |                         side information -> adaptive binary range coder
   v
 .vox writer --(in-memory pipe)--> in-process decoder (second thread) --> EFX analysis against the
   |                                                                      original spectra -> EFX trailer
   v
 exact-rate loop: repeat with a corrected common scale until core + EFX is within [-0.3 %, 0] of the target
```

Decoder, per frame:

```
 side stream + step codes -> TCQ indices from the coefficient stream -> dequantise (step, M/S or L/R)
   -> intensity stereo -> SFC / anti-collapse noise in empty top bands
   -> EFX: per-group gain correction, noise fill with temporal envelope (low rates)
   -> floor fill (above 88 kbit/s) -> TNS synthesis -> mirror 20 -> 21 kHz
   -> inverse MDCT with overlap-add -> interleaved float PCM
```

## 2. Transform

**Fold-MDCT.** Each frame is a critically sampled MDCT with a sparse Princen-Bradley window: a sine crossfade over the
overlap region, flat elsewhere. Hop size equals block length N; the support of a frame is `[pos - 64, pos + N + 64)`
for the standard 128-sample overlap. The window is applied only to the boundary samples, the interior is a signed
fold, followed by an orthonormal DCT-IV computed through an N/2-point complex FFT (512, 384, 256, 192 points;
radix-4, mixed radix-2/4 and 3*2^n). Because the overlap operator does not depend on the block length, any sequence
of block sizes reconstructs perfectly without transition windows or transition syntax.

**Block sizes.** The syntax has four sizes, coded with two bits per frame: 1024, 768, 512 and 384 samples. In the
release profile (`LX_DISABLE_256=1`) the encoder does not choose 384; it only appears at the end of a file, where the
largest block that still fits is used. (Internal names such as `Long2048`, `K_1024`, `Micro256` are historical and do
not denote the lengths.)

**Bands.** 48 ERB-like bands, defined on a 2048-bin master grid and projected exactly onto each block length. The
coded range ends at about 20.0 kHz (854 of 1024 bins for a 1024-block). Band 33 starts at 4.9 kHz, band 40 at 9.4 kHz.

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
Stream boundaries always use the 128-sample transition. One bit per frame signals a long transition at its right
boundary.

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

**Exact file rate.** The target is the size of core stream plus EFX trailer; tags and cover art are not counted.
The EFX share is first estimated from a table (1 to 10.5 kbit/s depending on the rate), and the core target is
reduced by it. The first
pass starts with a calibrated offset of the common scale (table for 32..512 kbit/s in `main.cpp`). If the file rate
is outside `[0.997, 1.0] x target`, the common scale (`g_rate_fine_oct`, a continuous shift of `base_delta` in the
header) is moved by secant steps with bisection, up to 12 passes, aiming at 0.9985. The step codes stay the same
between passes. Transparent material that cannot use more bits stops the loop early. Typical encodes take 2-3 passes.
The per-superframe rate feedback of older versions is off (`LX_FBR_SF_FEEDBACK=0`, v0.52); it made the start of
every file coarser.

CLI modes: `--fast-fbr` (default, described above), `--fbr` (additional whole-track probes), `--tfbr` (track-level
envelope, default +-2 %).

## 4. Quantisation

The default quantiser, and the only one the release encoder uses, is **4-state dependent scalar quantisation (TCQ)**,
in the style of VVC dependent quantisation (header lattice family 4).

- Step of band b: `Delta = base_delta x 2^(code/16)`; TCQ works on an integer grid of step `Delta / 2`.
- Two quantisers: Q0 = even integers `2k`, Q1 = `{2k - sgn k}` (odd values plus zero). The state moves by
  `T = {{0,2},{2,0},{1,3},{3,1}}` on the parity of k; states 0-1 use Q0, 2-3 use Q1. The state restarts at every
  segment.
- The encoder runs a Viterbi search (4 lanes in SSE4.1) that minimises `w e^2 + lambda R`, where R is the exact code
  length under the current adaptive entropy model plus the sign bit. lambda = (ln 2 / 6) x multiplier; the multiplier
  is 0 at or below 40 kbit/s, 0.5 in M/S frames and 0 in L/R frames at 41-80, 1 at 81-244, 0 above 244. Below
  81 kbit/s a per-band price from the Laplace slope is added.
- The conditional-mean gain correction of the older lattice path is not applied to TCQ: TCQ reconstruction points
  are already decision centroids.

**Dead bands.** In a band at step code >= 448 in which no coefficient reaches half a step, the input is set to zero
and every non-zero candidate gets a prohibitive penalty (v0.48, narrowed in v0.49). Without this, the trellis with a
rate price could pick a non-zero index in digital silence to change its state, decoded with an absurd amplitude.

**Legacy quantisers.** `--lattice bw|d|z|pl` selects Barnes-Wall / Construction-D tiles (BW64 down to D4, coset-coded
over Reed-Muller codes), the checkerboard lattice D_N, plain Z^N or an AAC-style power-law quantiser. The decoder
supports all of them; the release encoder writes TCQ.

## 5. Entropy coding

**Coefficients.** The directly coded bins of each channel are gathered in two segments, bands 0-39 and 40-47, and
cut into tiles of 64 coefficients plus the binary decomposition of the remainder. Per tile one adaptive zero flag
(context: tile size, temporal state, band group, channel). Per coefficient: |k| unary with 6 context-coded bins and an
Exp-Golomb-0 escape in bypass bits, sign in bypass. Contexts: quantiser (Q0 or Q1), magnitude of the two previous
values in the tile (6 buckets), temporal state from the same bin and its neighbour in the previous frame of equal
block size (n/a, zero, small, large), band group (band / 8). The coder is a binary adaptive rANS with 12-bit
probabilities and two interleaved states on one byte stream; each probability mixes a fast (1/16) and a slow (1/128)
estimate. Models persist over the whole file.

**Side information (v0.54, flags 0x0200 and 0x0400).** Everything except coefficients and the EFX trailer goes
through one adaptive binary range coder per superframe (LZMA style: 32-bit range, carry through a cache byte, 16-bit
probabilities with count-based adaptation settling at 1/61.5, integer only). Per frame: block size, overlap bit, M/S
bit, IS flag and angles, SFC mask and parameters, SGC flags and angles, tonal-line fields of older files. Then the
step codes of all frames as zigzag residuals against a median edge predictor (left, top, top-left), and the L/R step
ratios of L/R frames (flag 0x0400). Then the anti-collapse gains, read by the decoder during coefficient decoding. The
sizes of the other streams of the superframe are coded at the start. Encoder and decoder call the same template
functions, so they cannot drift apart. Models and predictors persist over the whole file.

**Older syntax.** Without 0x0200, the control byte (2 bytes/frame including packed IS angles), block planes and SFC
payload are raw bit fields, step codes and L/R ratios go through a 4-lane static rANS with one model per superframe,
and escapes go to raw ULEB128 streams. The decoder still reads this.

## 6. Stereo

- **M/S or L/R per frame.** A joint score from stereo statistics and an entropy comparison of the two
  representations; L/R is chosen only when the evidence for it exceeds a bias of 0.5 (`LX_STEREO_BIAS`). M/S uses
  `(L +- R) / sqrt 2`.
- **L/R step ratios.** In L/R frames each band group (16 groups for 1024-blocks, down to 2 for 384) carries a step
  ratio between the channels in 1/16 octave.
- **SGC** (above 88 kbit/s, M/S frames): pairs of bands below the SFC / IS range share an energy-preserving rotation
  angle (3 bits).
- **Intensity stereo** in bands 40-47 (9.4-20 kHz): one channel is coded, the other follows from a 6-bit angle per
  pair of bands. A frame uses IS when its perceptually weighted structural error stays below `qratio` times the
  quantisation noise it saves. `qratio` is 4 up to 112 kbit/s, 1 up to 144 and 0 above, which disables IS there.

## 7. Extensions

### EFX trailer

EFX is a binary entry (type 0x200) in the metadata trailer. It is produced in a second pass: the encoder decodes its
own core stream in-process, compares the decoded spectra with the original ones and range-codes corrections (adaptive
frequency models, context from the previous index in time, the group below and the share of zeros in the group).

- **Gain correction:** per frame, channel and group of directly coded bands one index in `[-K, K]`, `K = max / q`.
  The decoder scales the group energy by `10^(idx q / 10)`.
- **Noise fill:** for idx > 0 above `fillmin`, the missing energy goes into the holes (coefficients quantised to zero)
  as noise. From 41 to 88 kbit/s the fill has a temporal envelope of 4 slots per block (a DCT-IV over the group's
  coefficients gives its time course), 3 dB steps.
- **TNS parameters** travel in the same stream (EFX version 4); no EFX means no TNS.
- **Robust holes (v0.56, bit 7 of the version byte):** symbol presence and contexts depend on the holes. Up to v0.55
  the decoder found them as `X == 0` on the float spectrum; on the AVX2 path FMA leaves rounding residues in M/S bands
  where the integers cancel, and the range decoder desynchronised. With the flag, holes come from the integer
  quantiser output and the fill frequency test is integer arithmetic.

| Rate (kbit/s) | step | range | group | noise fill |
|---|---|---|---|---|
| <= 40 | 2 dB | +-6 dB | 3 bands | from 3 kHz |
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
`reserved[2]`. If the original has nothing there (more than 30 dB below), the mirror stays off. Active whenever EFX is.

### Floor fill above 88 kbit/s (v0.51)

Bit-free. Coefficients from 9.5 kHz up that decoded to zero get pseudo-noise of 1/16 band step (about 13 dB below the
quantisation noise of a coded coefficient). Level and lower limit are stored in `reserved[3]`. Rules: only directly
coded bands; not in silent bands (step code >= 448) or next to one in time (previous or next frame); not in frames
without any coefficient; each channel weighted by its share of the decoded band energy, so a hard-panned source gets
no noise on the empty side. Applied after EFX and before TNS synthesis.

### Top bands: anti-collapse and SFC

Bands 40-47 that decode to all zeros receive deterministic noise at a transmitted gain ("anti-collapse"). Up to
144 kbit/s the bins above 16.59 kHz are never coded directly and rely on this; above 144 kbit/s they are coded like
all other bins. Above 112 kbit/s SFC can replace a top band by a decoder-side continuation: an AR(2) model fitted by
Burg's method to the decoded spectral context, or folding from the band below, scaled to a transmitted gain.

### Decoder-side conditional gain

For the legacy lattice families the decoder infers a Laplace width from the received integer magnitudes of each band
and applies a conditional-mean gain without side information. For TCQ (the release default) and the power-law
quantiser it is skipped; the gain is 1.

## 8. File format

```
Header                56 bytes
Superframe 0..S-1     32 frames each (the last may be shorter)
Pitch payload         reserved[0] bytes (empty: the pitch prefilter is off in the release profile)
Metadata block        "LXMD" + entries
Footer                "LXMF", 32 bytes at end of file
```

### Header (`src/bitstream/format.hpp`, little-endian, packed)

| Offset | Type | Field | Value / meaning |
|---|---|---|---|
| 0 | u32 | magic | `"VOX\0"` |
| 4 | u16 | major | 0 |
| 6 | u16 | minor | 43 |
| 8 | u32 | header_bytes | 56 |
| 12 | u32 | sample_rate | 48000 |
| 16 | u16 | channels | 2 |
| 18 | u16 | flags | see below |
| 20 | u64 | total_samples_per_channel | |
| 28 | u32 | frame_count | |
| 32 | u16 | erb_bands | 48 |
| 34 | u16 | superframe_frames | 32 |
| 36 | f32 | base_delta | common step, `sqrt(12/1024) x 2^-bpc` |
| 40 | u32 | reserved[0] | size of the pitch payload |
| 44 | u32 | reserved[1] | half-overlap of the long transition (with 0x0100), 256 |
| 48 | u32 | reserved[2] | mirror: top in 100 Hz (bits 0-7), attenuation at 20 kHz / at the top in 0.5 dB (bits 8-15 / 16-23) |
| 52 | u32 | reserved[3] | floor fill: level in 1/64 step (bits 0-7), lower limit in 100 Hz (bits 8-15), bit 16 long blocks only |

| Flag bits | Meaning |
|---|---|
| 0x0001 | beta marker, always set |
| 0x000E (bits 1-3) | quantiser family: 0 BW, 1 D, 2 Z, 3 power law, 4 TCQ (release: 4) |
| 0x0100 | variable overlap (v0.46) |
| 0x0200 | adaptive side information (v0.54) |
| 0x0400 | step codes and L/R ratios in the side stream (v0.54, only with 0x0200) |
| 0x0800 | mono core (v0.57, below 26 kbit/s): all blocks M/S, S carries no coefficients, EFX for one channel |
| 0xF000 | must be zero |

A v0.56 file at normal rates carries flags 0x0709.

### Superframes

Frames have variable length, so a superframe of 32 frames covers 12288 to 32768 samples. With flag 0x0200 the
superframe header is a 17-bit payload size, then the size of the side stream as a 4-bit length n and n-1 mantissa
bits, padded to a byte. The payload follows: side stream, coefficient stream, and raw escape streams (plus scale and
L/R rANS streams without 0x0400). The older framing has a 17-bit size, 3 reserved bits and ULEB128 sizes of each
stream. Entropy models are not reset at superframe boundaries, so there is no random access inside a file.

### Metadata and cover art

The trailer is a block `"LXMD"` (version 1, entry count) with typed entries, followed by a 32-byte footer `"LXMF"`
holding the offset and size of the block and a CRC-32. The footer is always written, so the size of the audio part
is known. Entries: UTF-8 text fields 1-14 (title, artist, album, album artist, genre, date, track / track total,
disc / disc total, composer, comment, copyright, encoder), cover art 0x100 (picture type, size, depth, MIME type,
description, image bytes), EFX 0x200. The encoder copies FLAC Vorbis comments and PICTURE blocks unchanged
(`--no-metadata` skips them; EFX is still written). A damaged trailer never invalidates the audio, but it does drop
EFX: the file then decodes as core only. Tools that rewrite tags must keep entry 0x200.

### Compatibility

The decoder accepts major 0, minor 43 only; everything since bitstream 0.43 is versioned through header flags, the
`reserved` fields and the EFX version byte. A current decoder reads older minor-43 files as their own decoder did
(checked bit-exactly for v0.53 and v0.55 files). Older
decoders behave as follows: unknown header flags are rejected (a v0.53 decoder rejects 0x0200); `reserved[2]` and
`reserved[3]` are ignored by decoders before v0.51 (no mirror, no floor fill); an EFX entry with the v0.56 robust bit
is rejected by v0.55 and older, which then decode the core without EFX and TNS. One known gap: a v0.46 decoder reads
files with TNS without an error, but wrongly.

## 9. CPU dispatch and threads

Encoder and decoder are each compiled twice on x86, once with SSE4.1 (`-O2`) and once with AVX2+FMA (`-O3`), and once
with NEON on ARM. The path is chosen at run time (`--cpu-info` prints it; `LXVOXEL_FORCE_BASELINE=1` forces SSE4.1).
On MinGW, `cmake/lx_isolate_isa.py` renames the COMDAT sections of the AVX2 objects; otherwise the linker keeps one
copy of each inline function, usually the SSE4.1 one, for both paths.

The two encoder paths are not guaranteed to produce identical files (different optimisation levels, FMA
contraction). For decoding, what matters is that the entropy decoders never depend on float values: the core streams
are parsed with integer state only, and since v0.56 the EFX trailer is too (robust holes, section 7). A file written
on one path therefore decodes without desynchronisation on another. Decoded PCM may still differ between paths at
float-rounding level.

Threads: `LX_THREADS` (1 or 2, default 2) is read in release builds. With 2, the EFX analysis decode runs in a second
thread on the superframes as they are written, and the long-overlap re-transform is split in two. The CMake option
`LXVOXEL_SINGLE_THREAD` (default ON) removes the persistent MDCT and FEAR worker threads. Output is identical for 1
and 2 threads. `--verify` (or `LX_VERIFY=1`) decodes the finished file once more and compares it with the encoder's
own decode.

## 10. Input, output and API

- Input: raw interleaved 48 kHz stereo float32 (`.f32`, no header) on every platform; FLAC on Windows only, decoded
  and resampled to 48 kHz stereo float through Media Foundation.
- Output: `.vox`; the decoder CLI writes raw interleaved float32. The encoder can also write its own reconstruction
  (`--recon FILE`).

```
lxvoxel-enc INPUT.flac --kbps RATE [-o OUTPUT.vox] [--no-metadata] [--verify]
lxvoxel-enc INPUT.f32  --kbps RATE [RECON.f32|-] [OUTPUT.vox]
lxvoxel-dec INPUT.vox OUTPUT.f32
```

C API (`include/lxvoxel/lxvoxel.h`, shared library `lxvoxel`), decoder only:

| Function | Purpose |
|---|---|
| `lxvoxel_decoder_open_file` / `_open_file_w` | open and decode a file (UTF-8 / wide path on Windows) |
| `lxvoxel_decoder_close` | free the decoder |
| `lxvoxel_decoder_get_info` | sample rate, channels, samples per channel |
| `lxvoxel_decoder_read_f32` | pull interleaved float PCM in chunks |
| `lxvoxel_decoder_seek` | set the read position (sample frame index) |
| `lxvoxel_decoder_get_metadata_text` | text field by `lxvoxel_metadata_field` |
| `lxvoxel_decoder_get_cover_art` | cover image bytes, MIME type, description, size |
| `lxvoxel_decoder_get_average_bitrate` | average bitrate of the audio part |
| `lxvoxel_decoder_last_error`, `lxvoxel_version_string` | diagnostics |

Decoding is eager: `open` decodes the whole file into memory; read and seek work on that buffer.

## 11. Known limitations

- 48 kHz stereo only. The header fields are fixed and the decoder rejects anything else.
- The encoder holds the whole file in memory and runs several complete passes. There is no streaming encoder.
- The decoder has no random access (entropy models run over the whole file); the C API decodes everything at open.
- The decoder keeps large arrays on the stack, and the encoder runs the decoder in-process. On Windows the default
  1 MiB stack is not enough: MinGW builds need `-Wl,--stack,268435456` (MSVC `/STACK:268435456`). The repository
  CMake file adds it for both tools. Without it the programs exit with code 127 and no message.
- Rare encoder crash with 2 threads: about 1 in 300 runs under load end with 0xC0000005. Not seen with
  `LX_THREADS=1` or in v0.54. Workaround: `LX_THREADS=1` (bit-identical output, slower).
- Tuning switches (`LX_*`) of the encoder are read from the environment only in builds with
  `-DLXVOXEL_RESEARCH_ENV`; release builds use the fixed profile. Exceptions read in release builds:
  `LX_THREADS`, `LX_VERIFY`, `LX_OVERLAP`, `LX_EFX`, `LXVOXEL_FORCE_BASELINE`, and several diagnostic hooks in the
  decoder (`LX_DEC_NF*`, `LX_FILL*`, `LX_CLEAN`, `LX_DUMP_*`). Some of them change the output when set.
- `lxvoxel_decoder_get_average_bitrate` counts only the audio part before the trailer, so it excludes EFX, while
  the encoder's target rate includes it.
- `LXVOXEL_BITSTREAM_MINOR` in `version.h` (37) is stale; the decoder checks the header minor, 43.
- The profile was tuned against two full-reference metrics (LXP and Zimtohrli) and informal listening, not a formal
  listening test.

## 12. Low rates: mono core and parametric stereo (v0.57)

Below 26 kbit/s two channels are too expensive, so the encoder switches to a mono core.

- **Mono core (16-25 kbit/s, flag 0x0800).** The encoder forms M = (L+R)/2 and codes every block as M/S with an empty
  S channel: the tiling geometry has a mono switch, so S costs no coefficients, and EFX runs for one channel only. The
  decoder copies L to R. Measured on a 32 kbit/s file, a stereo core fed with L = R still spent about 4.2 kbit/s on side
  information and twice the EFX; the mono core saves all of that.
- **Parametric stereo (24-25 kbit/s, metadata entry 0x201, `src/ext/ps.hpp`).**
  - Analysis: STFT with 1024-sample sine windows and hop 512, 20 ERB bands.
  - Parameters per band: level ratio (2.5 dB steps, +-30 dB) and correlation (8 steps), every 4 hops (43 ms).
  - Smoothing: triangular time window, hysteresis of 0.25 steps.
  - Coding: time deltas through an adaptive binary range coder, about 0.8 kbit/s.
  - Upmix in the decoder (`apply_ps` in `src/decoder/dispatch.cpp`): L = aM + bD, R = (2-a)M - bD, so L + R = 2M
    stays exact. D is M three hops earlier with a fixed phase sequence, never louder than M.
- **Limits.** The encoder refuses rates below 16 kbit/s. From 26 kbit/s up nothing changes: the output is bit-identical
  to v0.56. Decoders before v0.57 reject mono-core files.

