# Changelog

Newest first. "Hold" means the 40-song check set, 20-second excerpts at 48 kHz stereo. "vs Opus" is LX-VOXEL minus
Opus at the same rate. LXP is my own perceptual model (0–100), MOS is Zimtohrli MOS. Rates are listed as
48 / 64 / 80 / 96 / 128 / 160 / 192 / 256 kbit/s unless noted. Method and full tables: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## v0.64.1 (2026-12-06)

- **Trellis search for CPUs without AVX2 and for ARM.** v0.64 had a vector search for AVX2 only; on the SSE4.1 path
  and on ARM the search was scalar and the encoder slower than v0.63. There is now a 128-bit search, written once
  over a small set of vector operations that exists for SSE4.1 and for AArch64 NEON. The eight states sit in two
  vectors ordered by union quantiser (states 0,1,4,5 use A0, states 2,3,6,7 use A1), so the butterfly is two
  interleaves, and the cost rows are read at the neighbourhood slot of every state with byte shuffles
  (PSHUFB, TBL). Same result as the scalar search bit for bit; no bitstream change.
  - SSE4.1: 40 cycles per coefficient against 169 for the scalar search (Core Ultra 7 270K Plus, performance core;
    54 against 230 on an efficiency core; the AVX2 search needs 21 to 23).
  - Encoder on the SSE4.1 path, 6 hold songs, times real time, v0.63 -> v0.64 -> v0.64.1: 32 kbit/s 53 -> 42 -> 51,
    64 44 -> 35 -> 43, 96 43 -> 32 -> 42, 160 44 -> 30 -> 44. The AVX2 path is unchanged.
  - NEON: checked as AArch64 Linux code (GCC 14.2) under the emulator qemu-user 10.0, not on ARM hardware, so
    there are no speed numbers. The NEON search gives the result of the scalar search on the test bench
    (1536 cases) and byte-identical files in the whole encoder (2 hold songs, 16 / 32 / 64 / 96 / 160 kbit/s). On
    AArch64 the multiply-adds of the search are fused, in the scalar search and in the NEON search alike. 32-bit
    ARM keeps the scalar search.
- Fix: the ARM build did not compile. The worker threads of the encoder used `_mm_pause`, and the NEON pre-rotation
  of the MDCT used a `std::array` as a pointer. Encoder and decoder now build for AArch64 Linux (GCC 14.2) and run
  under qemu: the files are within 0.2 % of the size of the x86 files at the same signal-to-noise ratio (they are
  not byte-identical, GCC contracts multiply-adds on AArch64), and the ARM decoder is within 1.1e-6 of the x86
  decoder on files of either encoder. The C++ sources also compile with clang 19 for arm64-pc-windows-msvc.
- CMake: `LXVOXEL_SINGLE_THREAD` now also applies to the ARM encoder object (it was honoured on x86 only).

## v0.64 (2026-12-06)

- **The quantiser is now TCQ exactly as specified in JPEG 2000 Part 2** (ITU-T T.801 (08/2002) | ISO/IEC 15444-2,
  Annex D): eight states, the union quantisers A0 and A1 of Figure D.2, the state table of Table D.5, the A1 negation
  of Table D.3, reconstruction parameter r = 0. It replaces the 4-state trellis quantiser
  that v0.41 to v0.63 used. Only the entropy coding of the index is LX-VOXEL's own: the magnitude as before, the
  sign with an adaptive bit (6 contexts), because the two signs of an index are not equally likely in these
  quantisers.
  - Against v0.63, every fourth hold song (10 songs), LXP / Zimtohrli MOS: 16 kbit/s -0.05 / +0.016,
    32 +0.39 / +0.019, 64 +0.44 / +0.012, 96 -0.27 / +0.003, 128 +0.08 / +0.001, 192 -0.02 / -0.002. Not judged by
    ear yet.
  - The trellis search is new: with AVX2 the eight states are the eight lanes of one vector and everything that does
    not depend on the state is computed ahead of the recursion, 8 coefficients at a time. 23 cycles per coefficient
    against 65 for the 4-lane search of v0.63 (Core Ultra 7 270K Plus, performance core).
  - Encoder with AVX2, 6 hold songs, times real time, v0.63 -> v0.64: 32 kbit/s 74 -> 73, 64 54 -> 60, 96 49 -> 54,
    160 50 -> 54. Without AVX2 (SSE4.1 baseline, also ARM) the search is scalar and the encoder is slower than v0.63:
    32 kbit/s 53 -> 42, 64 45 -> 35, 96 43 -> 32, 160 45 -> 30.
  - Decoder 1 to 3 % slower (one adaptive bit per non-zero coefficient instead of a bypass bit).
- Bitstream changed: bitstream minor 47. Older decoders reject the files; v0.64 decoders do not read older files.
- Removed: the three 4-state searches (`tcq_quantize`, `tcq_quantize_price`, `tcq_quantize_fear`); one
  `tcq_quantize` with an optional per-coefficient rate price takes their place. The weighted search behind
  `LX_FEAR_TCQ` modes 1 to 5 and 7 was not reachable in a release build.

## v0.63 (2026-12-06)

- **INF, Intelligent Noise Fill.** The noise system (called EFX in the code) now shapes the fill in time and in
  stereo position at every rate up to 88 kbit/s. What the codec cannot afford to code in the highs is replaced by
  noise; up to v0.62 that noise had the right level per band and, below 41 kbit/s, nothing else.
  - Time: the fill follows the temporal envelope of the original in 4 slots per block at every rate up to
    88 kbit/s (was 41 to 88). A hi-hat stays a hit instead of a hiss that starts early and stands too long. Costs
    0.3 to 0.5 kbit/s (0.6 to 1.8 % of the rate); 8 slots measured worse at every rate.
  - Stereo: the fill noise of the two channels is as correlated as the decoded coefficients of the band (the decoder
    estimates it, no bits). Before, the two channels always got independent noise, so centred highs came out wide and
    the side signal was 1 to 4 dB too loud above 8 kHz.
  - Against v0.62, every fourth hold song (10 songs), LXP / Zimtohrli MOS: 16 kbit/s +3.3 / +0.39, 20 +1.1 / +0.16,
    24 +1.2 / +0.07, 32 +0.1 / +0.03, 40 +0.1 / +0.01, 48 +0.2 / 0, 64 +0.1 / 0, unchanged from 96. By ear the gain
    is larger than these numbers say, from 16 to 48 kbit/s: both metrics underrate the time course of noise in the
    highs.
  - Tried and dropped for the same problem: the old intensity stereo (LXP -0.4 to -0.7 at 32 to 56 kbit/s) and
    moving bits from bass and mids into 4.5 to 13 kHz (1 to 2 dB less error up there, LXP -0.8 to -1.2, and worse
    by ear than the shaped fill alone).
- Bitstream changed: bitstream minor 46. Older decoders reject the files; v0.63 decoders do not read older files.
  The EFX trailer version 4 now also carries the time slots without TNS (below 41 kbit/s).
- Fix: clicks in digital silence crashed the encoder from 192 kbit/s (access violation). The scale stages after the
  rate solution could make single bands so fine that the trellis input left the int32 range. The common scale is
  now bounded from the final step codes and the trellis input is clamped.
- Fix: the reference of the band step codes was taken after the low-band merge of the 256 block instead of before
  it. No change on the files checked (the 256 block only ends a file); it mattered as soon as such a block held the
  largest cell.
- Against xHE-AAC (exhale 1.2.2, decoded with FDK) at the rate exhale used per song, 10 hold songs, LXP / MOS:
  preset a, 41 kbit/s: xHE-AAC 65.7 / 4.27, LX-VOXEL 71.4 / 4.40, Opus 68.8 / 4.40; preset b, 52: 69.0 / 4.44,
  78.3 / 4.66, 72.7 / 4.56; preset 2, 82: 73.2 / 4.72, 87.2 / 4.85, 83.3 / 4.79. exhale has no low-rate tools and
  does not go below 36 kbit/s stereo; other xHE-AAC encoders were not tested.
- `include/lxvoxel/version.h` follows the release again (it still said 0.61).

## v0.62 (2026-12-06)

- Standard window transition 128 samples (2.7 ms), the long transitions 512 and, for very tonal files, 1024.
- Bitstream changed: bitstream minor 45. Older decoders reject the files; v0.62 decoders do not read older files.
- Pipes: `-` as input or output. `lxvoxel-enc - --kbps N -o -` reads raw f32 stereo from stdin and writes the .vox
  to stdout (statistics go to stderr); the encoder keeps the file in memory for its internal re-decodes too.
  `lxvoxel-dec - -` reads the .vox from stdin and writes f32 to stdout. Benchmarks need no temporary files. The
  file path writes exactly the same bytes as before.

## v0.61 (2026-12-05)

- Bitstream changed: bitstream minor 44. Older decoders reject the files; v0.61 decoders do not read older files.
- The transition length was defined twice (`MDCT/mdct.hpp` and `dsp/core.hpp`) and the encoder's frame buffer had the
  half-transition 64 written out. Both now follow one value (`OVL/2`); the output is bit-identical.
- Intensity stereo is off at every rate (encoder profile only; the bitstream still carries it and the decoder still
  reads it). Up to 112 kbit/s it lost up to 8 dB of energy above 11 kHz on dense, wide highs (hi-hats, reverb), visible
  as holes in the spectrogram. Off against on, mean over hold 40 (LXP / Zimtohrli MOS): 24 kbit/s -0.25 / +0.035,
  32 +0.58 / +0.069, 40 +0.52 / +0.030, 48 +0.48 / +0.016, 64 +0.28 / +0.005, 80 +0.23 / +0.002, 96 -0.14 / +0.005,
  112 +0.49 / +0.006, 128 +0.04 / +0.001, 144 +0.11 / +0.001; dev 24: 96 0.00 / +0.004, 112 +0.59 / +0.006.

## v0.60 (2026-12-05)

- Long overlap for very tonal files: the encoder measures the tonality of the whole file (spectral flatness of the
  mid signal between 100 Hz and 4 kHz, power-weighted mean in dB). From 18 dB the transition between two stationary
  1024-blocks is 1024 samples long (half-overlap 512) instead of 512. Attacks keep the 128-sample transition.
- Reason: on plucked tones at 160 kbit/s the noise below 1 kHz was audibly modulated (heard against Opus 192). With
  the long transition the modulation is gone by ear. LXP at 160 kbit/s: plucked tones 86.6 -> 94.3, sawtooth lead
  85.7 -> 95.4.
- Music measures 5 to 16 dB and stays bit-identical to v0.59 (hold set, dev set, whole songs). Sawtooth bass (17.1 dB)
  stays below the threshold on purpose: it loses MOS at 48 kbit/s with the long transition.
- Encoder only, bitstream unchanged: the half-overlap was already stored in the header (`reserved[1]`, up to 512).
- Checked and left as they are: 384-sample blocks (hold set, 48 / 96 / 160 kbit/s: LXP -0.03 / -0.05 / -0.03,
  MOS -0.002 / -0.001 / 0.000) and forward masking as the cause of the modulation (switching it off changes LXP by
  less than 0.7). Long transitions between stationary blocks against 128 everywhere: LXP +0.28 / +0.33 / +0.25,
  MOS +0.016 / +0.004 / +0.001, MOS lower on none of the 40 songs.

## v0.59 (2026-12-05)

- New stereo mode **hybrid** (`--hybrid`, from 20 kbit/s): the stereo core is forced to M/S and the side channel is
  low-passed at 2.1 kHz (STFT bin 45) before coding, so S only costs bits where it is cheap. Above that, parametric
  stereo from band 10 rebuilds the image.
- PS payload version 2: bands below the first PS band are not coded at all. The decoder passes the decoded L/R through
  there. PS for the hybrid shrinks from about 1.7 to 0.6–0.8 kbit/s. Version 1 payloads (plain mono + PS) are
  unchanged.
- Automatic choice below 32 kbit/s: the encoder measures the stereo width W = 10 log10(E_S / E_M) of the whole song.
  From 22 kbit/s it takes the hybrid if W ≥ −8 dB at 22, −11 dB at 24 and −14 dB from 26 kbit/s (linear in between),
  otherwise mono + PS. Below 22 kbit/s always mono + PS. The info line on stderr shows the width and the chosen mode.
- Hold set (40 songs), against mono + PS only, LXP / MOS: 22 kbit/s +0.44 / −0.004, 24 kbit/s +1.70 / +0.027,
  28 kbit/s +3.34 / +0.152. The hybrid on every song: 21 kbit/s −0.20 / −0.174 (worse on 39 of 40 songs in MOS),
  28 kbit/s +3.62 / +0.151 (better on 37 of 40). Song width and hybrid advantage correlate at +0.6 to +0.7.
- Six whole-song excerpts at 28 kbit/s: hybrid LXP 61.59, MOS 3.836, stereo core 64.56 / 3.822, mono + PS
  58.46 / 3.674. At 31 kbit/s: hybrid 62.81 / 3.944, stereo core 66.30 / 4.008.
- From 32 kbit/s, below 22 kbit/s and with `--mono` / `--ps` / `--stereo` the files are bit-identical to v0.58.
- Tried and dropped: an adaptive PS rate (0–2 kbit/s) to hold LXP Raum at a target. More PS bits do not bring Raum
  back (see v0.58).

## v0.58 (2026-12-05)

- Mono core + parametric stereo is now the default from 16 to 31 kbit/s (before: mono up to 23, PS at 24–25, stereo
  core from 26). From 32 kbit/s the output is bit-identical to v0.56/v0.57. Reason: below 32 kbit/s artefacts matter
  more than the stage. Six songs at 28 kbit/s, mono + PS against the stereo core: LXP −6.1 (Raum −7 to −16,
  Sauberheit +3 to +8), MOS −0.15 (two of six songs better with PS). At 25 kbit/s: LXP −4.0, MOS +0.015.
- New options `--ps`, `--stereo` (from 25 kbit/s) and `--mono`. `--kbps` must be a whole number.
- Mono songs (side signal at least 60 dB below the mid, or a mono FLAC) get the mono core without PS at every rate.
- FLAC input at any sample rate from 8 to 384 kHz, mono or stereo: converted to 48 kHz stereo with LXSRC
  (`src/io/lxsrc`, spectral resampler, 32-bit build, about −134 dB, 1540× realtime on one thread; spread over N−1
  threads, the result does not depend on the thread count).
- Clean-up: the lattice quantisers (Barnes–Wall, Dn), the pitch predictor, the older side-info syntax, the research
  switches and dead encoder modes are gone (about 5200 lines, 28 %). The decoder only accepts the current bitstream
  (v0.56 and newer files); older files are rejected with a message. Only `LX_THREADS` and `LXVOXEL_FORCE_BASELINE` are
  read from the environment. Checked bit-identical to v0.57 on 158 encodes and decodes (16–480 kbit/s, `--fbr`, SSE4.1
  path) before the new modes went in.
- Tried: more bits for PS (finer time grid, 32 bands, finer level steps, up to 7 kbit/s) brings back at most 3 of the
  11 lost Raum points at 28 kbit/s. The loss comes from PS itself, not from too few bits.

## v0.57 (2026-12-05)

- New mode below 26 kbit/s: **mono core**. The encoder codes M = (L+R)/2 only (header flag 0x0800: all blocks M/S, the
  S channel carries no coefficients, EFX for one channel). The decoder outputs L = R.
- From 24 kbit/s the mono core gets **parametric stereo** (metadata entry 0x201, `src/ext/ps.hpp`): STFT 1024/512,
  20 ERB bands, per band a level ratio (2.5 dB steps) and a correlation (8 steps) every 43 ms, smoothed with a
  triangular window and hysteresis, time-delta coded with an adaptive range coder (about 0.8 kbit/s). Upmix keeps
  L + R = 2M; the decorrelated part is M three hops earlier with a fixed phase sequence.
- Minimum rate 16 kbit/s; below that the encoder refuses.
- From 26 kbit/s up, encoder output is bit-identical to v0.56 (55 of 55 test files), and the decoder reads old files
  unchanged. Old decoders reject mono-core files (unknown flag 0x0800).
- Hold vs Opus (LXP / MOS): 16 −5.20 / −0.667, 24 −3.52 / −0.380, 28 +0.77 / −0.287, 32 +1.02 / −0.180,
  40 +1.03 / −0.114. Against v0.56: 16 kbit/s +0.12 / +0.462 (MOS better on 40 of 40 songs), 24 kbit/s
  −4.04 / +0.100. The switch point 26 kbit/s is where mono + PS and the stereo core cross in Zimtohrli.
- Tried and dropped: mono + PS at 28–40 kbit/s (−6.7 to −10.5 LXP against the stereo core), a hybrid with real S below
  2–6 kHz plus PS above (emulated, still behind the stereo core at 32 kbit/s).

## v0.56 (2026-12-04)

- Fixed a decode mismatch between CPU paths. A file encoded on the AVX2 path and decoded on the SSE4.1 path (or the
  reverse) could decode to noise (one test file at 48 kbit/s: SNR −23.8 dB). Cause: EFX counted holes as `X == 0` on
  the float spectrum; the AVX2 build fuses the M/S reconstruction into an FMA and can leave a tiny rounding rest
  instead of 0, so the EFX range decoder went out of sync.
- EFX now takes the hole mask from the integer quantiser output and does its frequency test in integers.
- Bitstream: new files set a flag in the EFX version byte (`| 0x80`). Old files decode bit-identically to v0.55.
  Old decoders reject only the EFX trailer of new files and still decode the core.
- Cross test, each file decoded on both paths: 381 hold/dev files at 48–256 kbit/s, six whole songs at 48–256 kbit/s,
  and 249 of 250 stress files (silence, tonal, wide stereo, shifted). Largest SNR difference 0.0000 dB (v0.55 build:
  up to 47.7 dB).
- Quality unchanged: hold vs v0.55 at 48 / 64 / 96 / 128 kbit/s: LXP +0.00 / −0.00 / −0.00 / −0.01, MOS 0. vs Opus:
  LXP +5.36 / +5.02 / +3.86 / +2.91.
- Still open: the encoder crashes rarely under heavy load with two threads (access violation, about 5 in 2500 encodes
  with 23 parallel processes). Present since v0.55, not in v0.54. With one thread (`LX_THREADS=1`, bit-identical
  output) it did not occur (0 of 1152).

## v0.55 (2026-12-04)

- Encoder speed. The EFX analysis decode runs in a second thread through a pipe while the encoder quantises. The
  re-transform for long overlaps runs on two threads. AVX2 path built with -O3 and isolated COMDAT copies so the linker
  keeps the AVX2 code. Fewer log/exp calls in hot loops.
- Rate loop: the first pass starts from a calibrated fine offset per rate (table in the encoder,
  `bench/rate_calib.py`). Exact-rate encoding needs 2.3–2.7 passes instead of 2.7–3.3.
- Bitstream unchanged. One and two threads give bit-identical files.
- Exact-rate encoding at 48 / 96 / 128 kbit/s: 66.6 / 77.5 / 68.3× realtime (before 24.8 / 30.6 / 27.7×). Single
  pass (research build): about 189× realtime against about 191× for Opus via ffmpeg.
- Quality on hold at 48–128 kbit/s unchanged (LXP ±0.02).

## v0.54 (2026-12-04)

- All side information except the coefficients and the EFX trailer now goes through an adaptive binary range coder
  (one stream per superframe, models run over the whole file): control fields, block sizes, intensity-stereo angles,
  levels of parametric bands, SGC/SFC/IFC fields, step codes and L/R ratios. Superframe header 4 instead of 13 bytes.
- Bitstream changed (header flags `0x0200` and `0x0400`). The decoder reads all older files. Older decoders reject new
  files with an error message.
- Side information on one whole song (bits per block) at 48 / 96 / 128 kbit/s: 169.6 → 120.2 / 158.1 → 111.1 /
  156.9 → 104.3. At 48 kbit/s coefficients now take 75.0 % of the file instead of 69.7 %.
- Hold vs v0.53 at 48 / 64 / 96 / 128 kbit/s: LXP +1.24 / +0.75 / +0.56 / +0.18, MOS +0.037 / +0.017 / +0.006 / +0.003.
- Hold vs Opus at 48 / 64 / 96 / 128 / 192 / 256 kbit/s: LXP +5.35 / +5.02 / +3.88 / +2.90 / +2.30 / +2.56,
  MOS +0.112 / +0.088 / +0.058 / +0.043 / +0.029 / +0.016.
- Whole songs at 48 kbit/s vs v0.52: first window +1.95 LXP / +0.067 MOS, rest +1.05 / +0.023. Windows behind Opus in
  LXP: 2 of 115 (v0.52: 11).

## v0.53 (2026-12-04)

- Forward (post-)masking in the psychoacoustic model: excitation decays into the following blocks with the time
  constants of ITU-R BS.1387. Capped at four times the threshold, so details after an attack are coded more coarsely,
  not dropped.
- Time equalisation: sparse passages get finer steps, paid for by the masking above.
- Encoder only, bitstream unchanged.
- Whole songs at 48 kbit/s vs v0.52: first window +1.08 LXP / +0.037 MOS, rest +0.02 / −0.004.
- Hold vs v0.52 at 48 / 64 / 96 / 128 / 192 kbit/s: LXP +0.27 / +0.10 / +0.06 / +0.05 / +0.05, MOS −0.002 / −0.004 /
  −0.003 / −0.001 / 0.

## v0.52 (2026-12-03)

- Removed the per-superframe rate regulator. It coarsened the start of every file by about 9 step levels, because the
  adaptive entropy models cost more than predicted while they are still learning.
- The rate loop now moves a continuous global scale (secant steps plus bisection, up to 12 passes). Real rate / nominal
  rate on hold: 0.9971 to 1.0004.
- Encoder only, bitstream unchanged. A v0.51 decoder reads v0.52 files.
- Whole songs, first window at 48 kbit/s: 68.6 / 4.263 (v0.51) → 74.0 / 4.503; Opus 72.5 / 4.475.
- Hold vs v0.51: LXP +0.62 / +0.22 / +0.28 / +0.22 / +0.08 / +0.08 / +0.04 / +0.05. At 48 kbit/s 38 of 40 songs are
  better in both metrics.
- Hold vs Opus: LXP +3.84 / +4.17 / +4.09 / +3.26 / +2.67 / +2.08 / +2.20 / +2.51, MOS +0.076 / +0.075 / +0.070 /
  +0.055 / +0.042 / +0.036 / +0.028 / +0.016.

## v0.51 (2026-12-03)

- Bit-free mirror from 20 to 21 kHz in the decoder. The encoder measures two attenuation values on the original and
  stores them in the file header.
- Bit-free gap fill above 88 kbit/s: zeroed coefficients from 9.5 kHz get noise at 1/16 of the band step. Not next to
  digital silence, and per channel weighted by that channel's share of the decoded band energy.
- Removed CPM line coding from the encoder (measured benefit 0.00 LXP / 0.0000 MOS). The decoder still reads CPM lines
  in older files.
- Bitstream: two previously unused header fields, no new flag. A v0.50 decoder decodes v0.51 files without mirror and
  gap fill.
- Hold vs v0.50: LXP +0.15 / +0.08 / +0.08 / +0.11 at 96 / 128 / 160 / 192 kbit/s, otherwise 0.00; MOS ±0.
- Empty spectrogram cells on one song at 96 kbit/s (10–12 / 12–14 / 14–16.6 kHz): 2.7 / 7.4 / 10.9 % → 1.5 / 3.6 /
  5.2 % (Opus 0.7 / 4.7 / 5.1 %).

## v0.50 (2026-12-03)

- No TNS in blocks whose high-band envelope repeats periodically (low harmonic-rich tones), as long as nothing new
  starts in the block. A second-order TNS filter shaped such blocks wrongly.
- Encoder only, bitstream unchanged.
- Sawtooth bass at 48 / 64 / 96 kbit/s: LXP +4.8 / +4.5 / +2.6, MOS +0.41 / +0.07 / +0.02. Cello-like tone: LXP
  +1.2 / +1.3 / +8.1.
- Music unchanged (hold and dev: LXP ±0.03, MOS −0.001).
- Still behind Opus at 48 / 64 kbit/s: sawtooth bass (−13 / −5 LXP) and cello-like tone (−7 / −3).

## v0.49 (2026-12-03)

- Block switching uses novelty: an attack only counts as far as its loudest cell pair exceeds that of the previous
  1024 samples. Low harmonic-rich tones were read as a series of attacks and ran over 90 % in short blocks. Long
  overlap also allowed for such pulse trains.
- Fixed a bug present since v0.44: the first frame after digital silence got almost no bits (at 160 kbit/s one output
  peak reached 133000 times full scale).
- The dead-band fix from v0.48 is narrower: it only applies when no coefficient in the band reaches half a step.
- Encoder only, bitstream unchanged.
- Synthetic sounds at 48 kbit/s, LXP v0.48 → v0.49: held brass chords 25 → 55 (Opus 55), cello-like 23 → 53 (Opus
  61), voice 61 → 74. Music with silence gaps at 48 / 96 / 160 / 256 kbit/s: LXP 68.9 / 73.0 / 54.5 / 76.7 → 75.3 /
  86.8 / 92.4 / 96.3.
- Hold vs v0.48: LXP +0.29 / +0.22 / +0.20 / +0.12 / +0.15 / +0.02 / +0.12 / +0.01, MOS +0.009 at 48 kbit/s,
  otherwise unchanged.

## v0.48 (2026-12-01)

- High-rate profile: above 144 kbit/s bands above 16.6 kHz are coded directly and EFX uses 0.5 dB steps; above
  244 kbit/s no rate term in the trellis, more weight on 16.6–20 kHz, and TNS, long overlap and the stereo threshold
  apply there as well.
- Fixed a bug present since v0.44: the encoder left values above the coded range, so encoder and decoder went out of
  sync as soon as the top band was coded directly in short blocks.
- Fixed silent blocks (since v0.45): at 41–88 kbit/s the trellis could put a non-zero value into a band at the
  coarsest step, which decoded at up to 400 times full scale. Such bands are now forced to zero.
- vs ULX-VOXEL at 256 / 320 / 480 kbit/s: LXP 98.53 / 99.56 / 99.96 against 97.39 / 98.69 / 100.00 (v0.47: 97.6 /
  97.8 at 320 / 480).
- Hold vs Opus: LXP +2.92 / +3.70 / +3.58 / +2.77 / +2.34 / +1.91 / +2.01 / +2.36, MOS +0.048 / +0.071 / +0.067 /
  +0.054 / +0.041 / +0.036 / +0.028 / +0.016.

## v0.47 (2026-12-01)

- TNS (prediction over frequency) shapes quantisation and fill noise in time. Two ranges (4.9–9.4 kHz and above
  9.4 kHz), order 2. Active at 41–244 kbit/s. Added because fast high-frequency attacks sounded smeared.
- Bitstream changed: TNS parameters in the EFX stream (EFX version 4), about 0.2 kbit/s. A v0.46 decoder reads such
  files without an error but decodes them wrongly. A v0.44 decoder cannot decode v0.47 files.
- vs v0.46 on hold: LXP +0.5 to +1.4, MOS +0.047 at 48 and +0.037 at 64 kbit/s.
- Hold vs Opus: LXP +2.9 / +3.7 / +3.6 / +2.8 / +2.3 / +1.8 / +1.7 / +0.6, MOS +0.048 / +0.071 / +0.067 / +0.054 /
  +0.041 / +0.034 / +0.027 / +0.016. First version ahead of Opus at all eight rates in both metrics.

## v0.46 (2026-12-01)

- Variable window overlap: 512 instead of 128 samples between stationary 1024-sample blocks. Active up to 244 kbit/s.
  Full 1024 overlap was worse in LXP.
- Rate term in the trellis only in M/S blocks (on uncorrelated stereo it cost 4.8 LXP at 48 kbit/s).
- Bitstream changed: header flag `0x0100`. Files without the flag are read as before.
- Hold vs Opus: LXP +2.4 / +2.9 / +2.2 / +1.8 / +1.5 / +0.9 / +0.9 / +0.6, MOS +0.001 / +0.033 / +0.037 / +0.037 /
  +0.035 / +0.031 / +0.025 / +0.016.
- Open, non-blind listening at 48 and 64 kbit/s (four songs): clearly preferred over Opus.

## v0.45 (2026-11-30)

- Exact file rate: the encoder repeats the pass until core plus EFX trailer land in [nominal − 0.3 %, nominal]. Before,
  48 kbit/s files were really 50.2 kbit/s, and at high rates 1–1.5 % stayed unused.
- EFX (per-band level correction) at all rates instead of only up to 80 kbit/s; from 96 kbit/s level correction only,
  no noise. Temporal envelope for the noise fill (4 segments per block) up to 88 kbit/s.
- Profile changes at 41–88 kbit/s (rate term in the trellis, low-frequency tilt from 250 Hz, transient threshold 1) and
  96–244 kbit/s; L/R stereo only with clear evidence.
- Bitstream changed: EFX trailer versions 2 and 3. The decoder still reads version 1.
- Hold vs Opus (v0.45c): LXP +2.4 / +2.7 / +2.2 / +1.6 / +1.3 / +0.9 / +1.0 / +0.6, MOS −0.015 / +0.024 / +0.031 /
  +0.033 / +0.033 / +0.030 / +0.025 / +0.016.

## v0.44 (low-rate source)

- Starting point: `LX_VOXEL_v044_lowrate_src.zip` (BW64-native).
- At an honest rate it was 1 to 4.5 LXP behind Opus at 96–160 kbit/s and 0.02 to 0.14 MOS behind at 48–80 kbit/s.
- It overshot the rate at 48 kbit/s by 4.6 %, because the EFX trailer was not counted.
- Hold vs Opus at 48 / 64 / 80 / 96 / 128 / 160 / 192 / 256 kbit/s: LXP +2.18 (at 50.1 kbit/s) / +1.59 (at 65.2) /
  +0.52 / −3.62 / −3.24 / −0.96 / +0.30 / +0.62.
