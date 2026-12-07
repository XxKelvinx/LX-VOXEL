# LX-VOXEL benchmarks

This file collects the measurements I use to tune LX-VOXEL and to compare it with Opus and with ULX-VOXEL.
All numbers come from two full-reference metrics. There has been no blind listening test. Read the tables as
"what the metrics say", not as proof that LX-VOXEL sounds better.

Version history and per-version effects: [CHANGELOG.md](../CHANGELOG.md).

## Method

### Material

- 20-second excerpts from my own music playlist.
- Songs and start positions are drawn with a fixed random seed. Each excerpt starts somewhere between 25 % and 65 %
  of the song.
- Two sets:
  - **dev**: 24 songs. Used for tuning.
  - **hold**: 40 other songs. Used only for checking. All tables below use this set unless noted.
- Reference: 48 kHz, 16-bit, stereo. Both codecs get exactly the same samples.

### Opus

- libopus through ffmpeg 8.1.
- VBR, complexity 10, 20 ms frames, `application audio`.
- The requested rate is re-adjusted per file until the Opus packets alone (without the Ogg container) carry at least
  the nominal rate and at most 1 % more.

### LX-VOXEL

- The rate counts the LX audio: the superframes (with their side information) and the INF and PS data. Since v0.65.1
  the container is not counted (packet framing, LX header, tags), just as the Opus rate leaves out Ogg, OpusHead and
  OpusTags. Up to v0.65.0 the whole file was counted, which gave LX-VOXEL slightly fewer audio bits than Opus.
- The encoder runs with `--exact-fbr` (the default mode up to v0.64.1): the FBR allocation over the whole file,
  then the coding pass is repeated with only the common scale moved until the size fits (v0.65.1 run: 3 files with
  1 pass, 152 files with 2 passes, 165 files with 3 passes, 2.5 on average). The one-pass default of v0.64.2 is not
  used for the tables, because it does not hit the size exactly.
- It aims at the nominal rate from below. In the v0.65.1 run LX-VOXEL has fewer audio bits than Opus on every one of
  the 320 files, by 0.04 to 2.86 kbit/s (on average 47.93 against 48.18 kbit/s at 48 and 255.60 against 256.71 at
  256), and none is above the nominal rate. Counted as whole files (`.voxel` against `.opus`, both without tags),
  LX-VOXEL is smaller too: 48.27 against 48.86 kbit/s at 48, 255.94 against 258.25 at 256.
- The decoder runs without any experimental switches.

### Metrics

- **LXP**: my own perceptual quality model, 0 to 100, higher is better. LXP is not public and not part of this
  repository, so for now nobody else can reproduce the LXP columns. The Zimtohrli columns and the rate matching can
  be reproduced with the scripts in `bench/`.
- **Zimtohrli MOS**: Google's perceptual similarity metric, mapped to MOS 1 to 5. I use a local C++ build. At high
  rates the MOS saturates near 5, so the ULX table uses the Zimtohrli distance instead (smaller is better).

Both are full-reference metrics: they compare the decoded signal with the original. LX-VOXEL was tuned against
these two metrics, so a lead in them is not independent evidence of better sound.

**Listening.** No blind test has been done. In my own open, non-blind comparison (four songs from the hold set,
v0.46, 48 and 64 kbit/s) I clearly preferred LX-VOXEL over Opus. The one exception was fast high-frequency attacks
in one song, which were less smeared in Opus; TNS was added in v0.47 for that case.

**Single songs.** One song varies by about ±0.02–0.03 Zimtohrli MOS just from where the block grid falls. Claims
about a single song need several time-shifted versions of it.

## Main result: hold set against Opus

Version: **v0.65.1**, measured on 2026-12-07 (`bench/results/hold_v0651.csv`, script `bench/forschung/hold_v0651.py`).
Both codecs were scored in the same run: LX-VOXEL was encoded and decoded fresh, Opus was decoded from the stored
rate-matched files. The Opus scores reproduce the earlier runs to the last digit.

Diff = LX-VOXEL minus Opus, ± standard error over 40 songs. "Songs better" = songs where LX-VOXEL scores higher
(LXP / Zimtohrli), out of 40.

| kbit/s | Opus LXP | LX LXP | LXP diff | Opus MOS | LX MOS | MOS diff | Songs better (LXP / MOS) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 48 | 70.88 | 77.83 | +6.95 ± 0.21 | 4.488 | 4.632 | +0.144 ± 0.011 | 40 / 40 |
| 64 | 76.71 | 82.84 | +6.13 ± 0.21 | 4.659 | 4.761 | +0.103 ± 0.007 | 40 / 40 |
| 80 | 81.83 | 87.73 | +5.90 ± 0.20 | 4.768 | 4.852 | +0.084 ± 0.005 | 40 / 40 |
| 96 | 85.74 | 89.32 | +3.59 ± 0.29 | 4.835 | 4.901 | +0.065 ± 0.004 | 39 / 40 |
| 128 | 91.01 | 94.09 | +3.08 ± 0.22 | 4.906 | 4.951 | +0.045 ± 0.002 | 40 / 40 |
| 160 | 93.55 | 95.86 | +2.30 ± 0.19 | 4.938 | 4.974 | +0.036 ± 0.001 | 38 / 40 |
| 192 | 94.67 | 96.95 | +2.29 ± 0.19 | 4.957 | 4.985 | +0.028 ± 0.001 | 39 / 40 |
| 256 | 96.18 | 98.81 | +2.63 ± 0.13 | 4.977 | 4.994 | +0.016 ± 0.001 | 39 / 40 |

Worst single song (LXP diff): +4.15 / +3.76 / +3.27 / −0.15 / +0.08 / −0.42 / −0.36 / −0.05 at 48 / 64 / 80 / 96 / 128 / 160 / 192 / 256 kbit/s.

**Against v0.64.2** (the previous full run, same songs, same Opus files): LXP diff +6.48 / +5.90 / +5.66 / +3.59 /
+3.08 / +2.23 / +2.38 / +2.63, MOS diff +0.137 / +0.101 / +0.084 / +0.065 / +0.045 / +0.036 / +0.028 / +0.016. The
gain at 48 to 80 kbit/s comes from v0.64.5 (the floor fill) and from v0.65.1, where the container framing (about
0.24 kbit/s) no longer comes out of the audio budget; from 96 kbit/s the changes are within the noise of the metrics.

**Earlier versions.** v0.54 was the last version before v0.64.2 with a full hold run: LXP diff +5.35 / +5.02 /
+3.88 / +2.90 / +2.30 / +2.56 and MOS diff +0.112 / +0.088 / +0.058 / +0.043 / +0.029 / +0.016 at 48 / 64 / 96 / 128 /
192 / 256 kbit/s (80 and 160 were last measured with v0.52: +4.09 / +2.08 LXP, +0.070 / +0.036 MOS). Against that,
v0.64.2 is higher in LXP at every rate except 96 kbit/s (+3.59 against +3.88); in MOS it is higher up to 128 kbit/s
and within 0.001 of the old values from 160. The per-version steps are in the
[changelog](../CHANGELOG.md).

## High rates: against ULX-VOXEL

ULX-VOXEL is my low-latency codec. Here: encoder SDK 2.1.1, float decoder 0.8.0, constant bit rate; its rate is the
size of the `.ulf` file (`bench/hi_compare.py`). Hold set, 40 songs. Zimtohrli is given as distance × 1e5 (smaller is
better), because the MOS is above 4.99 for both codecs.

Latest measurement: **v0.52**. v0.53 and v0.54 were not re-measured at 320 and 480 kbit/s.

| kbit/s | ULX LXP | LX LXP | LX better / worse (LXP) | ULX Zimtohrli dist. | LX Zimtohrli dist. | LX better / worse (Zimtohrli) |
|---:|---:|---:|---:|---:|---:|---:|
| 256 | 97.39 | 98.68 | 38 / 2 | 3.46 | 2.42 | 40 / 0 |
| 320 | 98.69 | 99.48 | 38 / 0 | 1.17 | 0.99 | 31 / 9 |
| 480 | 100.00 | 100.00 | 0 / 1 (39 equal) | 0.09 | 0.18 | 2 / 37 |

- At 256 and 320 kbit/s LX-VOXEL is ahead in both metrics.
- At 480 kbit/s both are at the LXP ceiling. Zimtohrli puts ULX very slightly ahead (MOS 4.9998 against 4.9995).
  LX codes up to 20 kHz (20–21 kHz is a bit-free mirror since v0.51), ULX codes up to 21 kHz, and ULX keeps the low
  end about 15 dB more accurate at this rate.
- v0.47 was clearly behind ULX at 320 and 480 kbit/s (LXP 97.60 / 97.79). The high-rate profile of v0.48 fixed that.

## Whole songs

The 20-second excerpts come from the middle of songs. They contain no intros. To see what happens over a whole song I
encode six complete songs and score them in 10-second windows (115 windows in total; windows of the original below
−70 dBFS RMS are skipped). Scripts: `bench/make_full_songs.py`, `bench/window_scores.py`, `bench/win_summary.py`,
`bench/win_rest.py`. Opus is rate-adjusted over the whole song in the same way as above.

v0.54 against v0.52 and Opus (LXP / Zimtohrli MOS; `bench/results/verify_v054.txt`):

| | kbit/s | All windows | First window | Weakest tenth | Windows behind Opus (LXP / MOS) |
|---|---:|---:|---:|---:|---:|
| Opus | 48 | 73.31 / 4.536 | 72.50 / 4.475 | 68.02 / 4.261 | – |
| v0.52 | 48 | 76.37 / 4.597 | 74.01 / 4.503 | 71.48 / 4.416 | 11 / 20 of 115 |
| v0.54 | 48 | 77.47 / 4.622 | 75.96 / 4.570 | 72.65 / 4.474 | 2 / 11 of 115 |
| Opus | 64 | 78.09 / 4.683 | 78.91 / 4.665 | 72.40 / 4.511 | – |
| v0.52 | 64 | 82.11 / 4.744 | 79.81 / 4.700 | 77.17 / 4.638 | 7 / 11 of 115 |
| v0.54 | 64 | 82.79 / 4.757 | 81.46 / 4.729 | 77.88 / 4.679 | 1 / 7 of 115 |

### The song intro finding (v0.52)

Listening to whole songs showed a problem the excerpt sets could not show. The quiet, sparse intro of one song
(CYPARISS – REDMIST) was full of spectral holes in LX-VOXEL at 48 kbit/s, while Opus at 48 kbit/s kept it intact.
Opus at 48 even beat LX-VOXEL at 64 there.

The cause was not the quiet content but the start of the file:

- A per-superframe rate regulator compared written bits with predicted bits.
- The adaptive entropy models are still learning at the start of a file, so symbols cost more than predicted there
  (ratio 1.31 at the start of REDMIST, 0.71 at the end).
- The regulator read this as "too expensive" and coarsened the start of every file by about 9 step levels
  (1/16 octave each) in the first 10 seconds.
- Test: the same music (REDMIST 60–70 s) placed at the start of a file got 28 % fewer non-zero coefficients and
  68.9 instead of 74.6 LXP.

v0.52 removed the regulator and hits the rate with a continuous global scale instead. First window at 48 kbit/s:

| | First window, 48 kbit/s (LXP / MOS) |
|---|---:|
| Opus | 72.5 / 4.475 |
| v0.51 | 68.6 / 4.263 |
| v0.52 | 74.0 / 4.503 |

The excerpt sets gained as well (+0.62 LXP at 48 kbit/s on hold), because every 20-second excerpt is its own file and
also had a coarsened start.

What remained after v0.52: the REDMIST intro itself is still behind Opus at 48 kbit/s (71.6 / 4.38 against
74.7 / 4.69). Opus spends 53 kbit/s on that intro. Zeroed coefficients below the noise-fill limit (4.5 kHz at
48 kbit/s) stay holes in LX-VOXEL, while Opus fills them by folding. v0.53 (forward masking with time equalisation)
and v0.54 (entropy-coded side information) raised the first windows further, as the table above shows. One window of
REDMIST (110–120 s) drops in Zimtohrli for all LX versions measured, although LXP is 4 points ahead of Opus there.
The cause is not known.

The whole-song set is small (six songs). Other kinds of intro, such as speech or silence with reverb, are not in it.

## Speed

### v0.65.1

One thread pinned to a performance core, 240 s of music (12 hold songs, read from memory), times real time, best of
3 runs (`bench/results/tempo_forum_v0651.json`, script `bench/forschung/tempo_v0651.py`). Opus: libopus through
ffmpeg 8.1, complexity 10, with the start-up of ffmpeg subtracted. This is the table of the README picture.

| kbit/s | Enc AVX2 | Enc SSE4.1 | Enc Opus | `--exact-fbr` AVX2 | `--exact-fbr` SSE4.1 | Dec AVX2 | Dec SSE4.1 | Dec Opus |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 186 | 143 | 277 | 97 | 80 | 984 | 856 | 834 |
| 64 | 175 | 134 | 242 | 63 | 48 | 708 | 633 | 711 |
| 96 | 178 | 137 | 208 | 63 | 49 | 615 | 565 | 619 |
| 128 | 160 | 122 | 187 | 78 | 62 | 527 | 496 | 552 |
| 160 | 148 | 118 | 172 | 76 | 61 | 461 | 452 | 505 |
| 256 | 135 | 111 | 169 | 71 | 58 | 381 | 369 | 454 |

Against the same measurement with v0.64.3 the encoder is within the run-to-run spread. The decoder is 3 to 10 %
slower (AVX2 1089 / 773 / 642 / 550 / 485 / 393 then), with the largest step at the low rates; reading the v0.65
container (packets with checksums) is new on that path, the cause has not been looked into further.

### v0.64.3

Encoder, one pass, one thread pinned to a performance core, 240 s of music (12 hold songs), times real time. The
files are byte for byte those of v0.64.2, except at 24 kbit/s, where v0.64.2 chose the hybrid for most songs.

| kbit/s | AVX2 v0.64.2 | AVX2 v0.64.3 | SSE4.1 v0.64.2 | SSE4.1 v0.64.3 |
|---:|---:|---:|---:|---:|
| 16 | 203 | 210 | 155 | 163 |
| 24 | 147 | 205 | | |
| 32 | 179 | 190 | 135 | 148 |
| 48 | 155 | 170 | | |
| 64 | 148 | 164 | 119 | 128 |
| 96 | 146 | 166 | 119 | 136 |
| 128 | 129 | 152 | | |
| 160 | 123 | 145 | 107 | 124 |
| 256 | 108 | 138 | 96 | 117 |
| 320 | 102 | 130 | | |

Where the gain comes from: the analysis decode no longer runs the entropy decoder (+4 % at 16 kbit/s to +25 % at
256), and the trellis search cuts zero tails (-21 % search time at 16 kbit/s, -18 % at 32, -8 % at 64). The decoder
is unchanged.

### v0.64.2

Intel Core Ultra 7 270K Plus, one thread pinned to a performance core, times real time.

Encoder, 6 hold songs of 20 s:

| kbit/s | AVX2, one pass (default) | AVX2, `--exact-fbr` | SSE4.1, one pass | SSE4.1, `--exact-fbr` |
|---:|---:|---:|---:|---:|
| 16 | 185 | 57 | 145 | 45 |
| 32 | 164 | 77 | 130 | 59 |
| 64 | 143 | 62 | 115 | 49 |
| 96 | 140 | 54 | 114 | 43 |
| 160 | 123 | 55 | 101 | 44 |
| 256 | 108 | 59 | 92 | 46 |

Decoder, 240 s of music, output discarded:

| kbit/s | AVX2 | SSE4.1 |
|---:|---:|---:|
| 16 | 536 | 495 |
| 24 | 485 | 452 |
| 32 | 1108 | 942 |
| 48 | 844 | 752 |
| 64 | 782 | 697 |
| 96 | 633 | 573 |
| 128 | 547 | 510 |
| 160 | 488 | 460 |
| 256 | 398 | 382 |
| 320 | 370 | 359 |

- 16 and 24 kbit/s are slower than 32 because of the parametric stereo upmix (about 70 % of the decoding time there).
- v0.64.1 decoded at 846 / 605 / 388 (AVX2) and 554 / 535 / 370 (SSE4.1) times real time at 32 / 96 / 256 kbit/s.
- Timing noise is about 2 %.

One pass against the target, 40 hold songs (deviation of the file size in %):

| kbit/s | Mean | Median | Lowest | Highest | Mean absolute |
|---:|---:|---:|---:|---:|---:|
| 16 | +4.08 | +5.20 | -8.29 | +19.57 | 5.71 |
| 24 | +1.36 | +1.05 | -8.43 | +8.30 | 3.22 |
| 32 | +1.54 | +1.35 | -8.56 | +15.55 | 3.61 |
| 48 | +0.15 | -0.18 | -7.08 | +9.11 | 2.65 |
| 64 | -0.32 | -0.17 | -4.79 | +5.28 | 1.97 |
| 96 | -1.07 | -0.70 | -8.49 | +3.85 | 2.20 |
| 128 | -1.48 | -0.49 | -11.22 | +2.43 | 2.80 |
| 160 | -2.42 | -1.28 | -12.13 | +1.62 | 3.07 |
| 256 | -1.89 | -0.71 | -14.98 | +1.48 | 2.25 |
| 320 | -0.96 | -0.23 | -12.85 | +2.61 | 1.77 |

### v0.55 (older measurement)

Measured on an Intel Core Ultra 7 270K Plus with the AVX2 build of v0.55, six whole songs, one after another
(`bench/tempo_vs_opus.py`, `bench/speed_check.py`). Times are wall-clock, best of several runs.

| Mode | Encoding speed (× realtime) |
|---|---:|
| Opus via ffmpeg (complexity 10) | about 191× |
| LX-VOXEL, single pass, 2 threads | about 189× (CPU time 140×) |
| LX-VOXEL, single pass, 1 thread | about 129× |
| LX-VOXEL, exact rate (the default then), 48 / 96 / 128 kbit/s | 66.6 / 77.5 / 68.3× |

- **Exact rate** is what the release encoder always did up to v0.64.1 (now `--exact-fbr`): it repeats the pass until the whole file lands in
  [nominal − 0.3 %, nominal]. With v0.55 this takes 2.3–2.7 passes on average. Before v0.55 it took 2.7–3.3 passes and
  ran at 24.8 / 30.6 / 27.7× realtime.
- **Single pass** (`LX_EXACT_RATE=0`) existed only in the research build at that time. Its first pass starts from a calibrated
  offset per rate and lands within ±0.4 % of the nominal rate on average (single songs ±3 %).
- Both thread counts produce bit-identical files.

## Below 48 kbit/s

The rate range from 48 kbit/s up is the one I have tuned. The profile below 41 kbit/s is still the one from v0.44.

At 32 kbit/s (v0.54, six whole songs, `bench/results/vergleich_spectrostream_32k.txt`) LX-VOXEL is only on par with
Opus in LXP and behind it in Zimtohrli. Zimtohrli is given as distance here (smaller is better). SpectroStream was run
as two independent mono channels.

| Codec | LXP | Zimtohrli distance |
|---|---:|---:|
| Opus 48 | 72.75 | 0.0021 |
| LX-VOXEL v0.54, 48 | 76.99 | 0.0015 |
| Opus 32 | 66.68 | 0.0035 |
| LX-VOXEL v0.54, 32 | 66.99 | 0.0041 |
| SpectroStream 32 | 67.53 | 0.0026 |

At 32 kbit/s LX-VOXEL is behind Opus in LXP on two of the six songs (REDMIST and Cutting Crew).

### v0.57: mono core and parametric stereo

v0.57 codes 16–25 kbit/s with a mono core (parametric stereo from 24 kbit/s) and keeps the stereo core from 26 kbit/s
up. Hold set, 40 songs, LX-VOXEL minus Opus (`bench/results/verify_v057.txt`):

| kbit/s | Mode | LXP diff | Zimtohrli MOS diff | vs v0.56 (LXP / MOS) |
|---:|---|---:|---:|---:|
| 16 | mono | −5.20 | −0.667 | +0.12 / +0.462 |
| 24 | mono + PS | −3.52 | −0.380 | −4.04 / +0.100 |
| 28 | stereo core | +0.77 | −0.287 | identical |
| 32 | stereo core | +1.02 | −0.180 | identical |
| 40 | stereo core | +1.03 | −0.114 | identical |
| 48 | stereo core | +5.36 | +0.113 | identical |

LXP and Zimtohrli disagree about mono + PS: Zimtohrli prefers it up to about 26 kbit/s, LXP prefers the stereo core
from about 17 kbit/s. The switch point follows Zimtohrli. Mono + PS forced at 28 / 32 / 40 kbit/s would lose
6.7 / 8.4 / 10.5 LXP and 0.14 / 0.28 / 0.40 MOS against the stereo core.

Stress cases at 24 kbit/s (LXP / MOS, mono + PS against the stereo core): two unrelated channels 44.1 / 2.64 against
38.7 / 2.05, panned sources 51.5 / 3.10 against 49.8 / 2.63, very wide stereo (S +9 dB) 42.5 / 2.81 against
59.7 / 3.39. Very wide material is the weak case of parametric stereo, as expected.

### v0.58: parametric stereo up to 31 kbit/s

v0.58 moves the switch point to 32 kbit/s (a listening decision, not a metric one). No hold run yet; six whole-song
excerpts (30 s) from the listening samples, averages:

| kbit/s | Mode | LXP | Raum | Sauberheit | Zimtohrli MOS |
|---:|---|---:|---:|---:|---:|
| 25 | stereo core | 61.96 | | | 3.588 |
| 25 | mono + PS | 57.95 | | | 3.603 |
| 25 | Opus | 62.82 | | | 4.009 |
| 28 | stereo core | 64.56 | 87.69 | 85.24 | 3.822 |
| 28 | mono + PS | 58.46 | 76.76 | 89.93 | 3.674 |
| 28 | Opus | 64.95 | | | 4.143 |

More PS bits at 28 kbit/s (same six songs): time grid 21 ms 3.4 kbit/s Raum 77.9; 11 ms 4.8 kbit/s 78.6; 32 bands
3.2 kbit/s 77.4; everything finer 7.2 kbit/s 79.8 (MOS 3.587). Without decorrelator 0.7 kbit/s: Raum 74.9, MOS 3.762.

### v0.61: intensity stereo off

Off against the v0.60 setting (ratio 4 up to 112 kbit/s, 1 up to 144), mean change, hold 40 songs:

| kbit/s | LXP | Zimtohrli MOS | Zimtohrli distance x1e4 |
|---:|---:|---:|---:|
| 24 | -0.25 | +0.035 | -2.16 |
| 32 | +0.58 | +0.069 | -3.50 |
| 40 | +0.52 | +0.030 | -1.44 |
| 48 | +0.48 | +0.016 | -0.68 |
| 64 | +0.28 | +0.005 | -0.19 |
| 80 | +0.23 | +0.002 | -0.09 |
| 96 | -0.14 | +0.005 | -0.20 |
| 112 | +0.49 | +0.006 | -0.25 |
| 128 | +0.04 | +0.001 | -0.03 |
| 144 | +0.11 | +0.001 | -0.02 |

Dev 24 songs: 96 kbit/s 0.00 / +0.004 / -0.14, 112 kbit/s +0.59 / +0.006 / -0.22. Found through spectrograms against
MULE and Opus at 96 kbit/s: with intensity stereo the band 11.5-16.5 kHz of a dense hi-hat track came out 7.6 dB too
quiet, without it 0.6 dB.

### Overlap lengths (2026-12-05)

Every combination against 128 / 512 / 1024 (standard / long / very tonal files). Score = mean LXP change + 50 x mean
Zimtohrli MOS change over 48 / 96 / 160 kbit/s. Hold set 40 songs:

| standard / long | score | 48 (LXP / MOS) | 96 | 160 |
|---|---:|---:|---:|---:|
| 160 / 512 | +0.039 | -0.00 / +0.0011 | +0.02 / +0.0003 | +0.02 / +0.0001 |
| 192 / 512 | +0.005 | +0.01 / +0.0020 | +0.03 / +0.0005 | -0.16 / +0.0001 |
| 160 / 640 | +0.003 | -0.05 / +0.0025 | -0.03 / -0.0001 | -0.03 / 0.0000 |
| 128 / 512 | 0 | | | |
| 144 / 512 | -0.017 | -0.01 / +0.0005 | 0.00 / -0.0001 | -0.06 / +0.0001 |
| 128 / 384 | -0.054 | +0.01 / -0.0026 | 0.00 / -0.0003 | -0.02 / -0.0001 |
| 128 / 640 | -0.056 | -0.08 / +0.0005 | -0.05 / -0.0004 | -0.04 / -0.0001 |
| 112 / 512 | -0.082 | -0.07 / -0.0015 | -0.03 / -0.0005 | -0.04 / -0.0001 |
| 128 / 768 | -0.100 | -0.15 / +0.0011 | -0.09 / -0.0013 | -0.04 / -0.0002 |
| 96 / 512 | -0.138 | -0.05 / -0.0026 | -0.06 / -0.0009 | -0.12 / -0.0002 |
| 80 / 512 | -0.169 | -0.08 / -0.0035 | -0.08 / -0.0013 | -0.09 / -0.0003 |
| 128 / 1024 | -0.366 | -0.41 / -0.0031 | -0.25 / -0.0044 | -0.02 / -0.0008 |

Check of the best on other material (score): dev set 24 songs: 192 / 512 +0.061, 160 / 512 +0.032, 160 / 640 -0.007.
Synthetic tonal items: 160 / 640 +0.52, 160 / 512 +0.45, 192 / 512 +0.32; 768 instead of 1024 for very tonal files
-0.63 (with 160) and -1.10 (with 128). Pre-echo (error 1-15 ms before attacks after silence, dB below the attack) at
48 / 96 / 160 kbit/s: 128: -58.9 / -61.9 / -70.7, 160: -57.6 / -61.9 / -70.3.

128 / 512 / 1024 stays: the gain of 160 is within noise, and 160 smears attacks. Time precision on short-STFT envelopes
(128-sample window, 1 ms hop; attacks where the energy from 2 to 16 kHz jumps 12 dB above the previous 20 ms), hold 40
at 48 kbit/s, 128 / 160 / Opus: error before attacks -17.7 / -17.3 / -22.5 dB below the attack, smear (ms before the
attack with more than 6 dB too much energy above 4 kHz) 3.6 / 3.9 / 0.6. Plucked notes after silence: -31.9 / -28.2 /
-28.6 dB, smear 3.0 / 14.5 / 14.9 ms. At 96 and 160 kbit/s 128 and 160 differ by less than 1 dB.

### v0.60: long overlap for very tonal files

Synthetic tonal items, LXP with half-overlap 256 against 512 at 160 kbit/s: plucked tones 86.6 -> 94.3, sawtooth
lead 85.7 -> 95.4. Below 1 kHz the plucked item had about 2 dB less error with 512 at every stage after the attack
(SNR 44.0 / 42.0 / 39.0 / 37.5 dB at 0-20 / 20-60 / 60-150 / 150-300 ms, against 42.1 / 39.4 / 37.2 / 35.6 with 256;
Opus 192: 38.9 / 38.8 / 38.8 / 36.8). Items below the 18 dB threshold that would also gain at 48 / 96 kbit/s (brass
chords +2.5 / +2.0, voice pulses +2.6 / +2.5 LXP) stay at 256 because sawtooth bass loses 0.18 MOS at 48.

Hold set (40 songs), 128 everywhere (`LX_OVL=0`) against the release overlap:

| kbit/s | LXP | songs better / worse | MOS | songs better / worse |
|---:|---:|---:|---:|---:|
| 48 | 75.96 -> 76.24 | 25 / 11 | 4.585 -> 4.601 | 35 / 0 |
| 96 | 89.26 -> 89.59 | 29 / 6 | 4.889 -> 4.893 | 16 / 0 |
| 160 | 95.56 -> 95.82 | 25 / 13 | 4.974 -> 4.975 | 0 / 0 |

384-sample blocks on (`LX_DISABLE_256=0`), same set: LXP -0.03 / -0.05 / -0.03, MOS -0.002 / -0.001 / 0.000 at
48 / 96 / 160 kbit/s. Synthetic attacks after silence at 64 kbit/s, error in the 15 ms before the attack relative to
the attack level: LX -56.7 dB, with 384-blocks -57.6 dB, Opus -49.0 dB. No pre-echo audible in LX.

### v0.64.3: hybrid removed

10 hold songs, old automatic choice (hybrid on the wide songs) against mono + PS for every song, and the stereo
core, LXP / Zimtohrli MOS (`bench/results/hybrid_raus_v0643.json`):

| kbit/s | v0.64.2 automatic (songs with hybrid) | v0.64.3 mono + PS | stereo core (`--stereo`) |
|---:|---:|---:|---:|
| 22 | 57.07 / 3.578 (2 of 10) | 56.60 / 3.556 | |
| 24 | 58.79 / 3.663 (6) | 57.10 / 3.608 | |
| 28 | 60.43 / 3.855 (7) | 57.87 / 3.740 | 65.39 / 4.000 |
| 31 | 61.33 / 3.949 (7) | 58.43 / 3.800 | 66.89 / 4.121 |

### v0.59: hybrid and automatic choice (removed in v0.64.3)

Hold set (40 songs), mono + PS against the hybrid on every song (LXP / Zimtohrli MOS, songs where the hybrid is ahead):

| kbit/s | mono + PS | hybrid | hybrid ahead (MOS / LXP) |
|---:|---:|---:|---:|
| 21 | 54.96 / 3.346 | 54.76 / 3.172 | 1 / 21 of 40 |
| 22 | 55.46 / 3.428 | 56.12 / 3.317 | 11 / 29 of 40 |
| 24 | 56.22 / 3.533 | 58.15 / 3.524 | 24 / 35 of 40 |
| 28 | 57.06 / 3.648 | 60.68 / 3.799 | 37 / 40 of 40 |

Song width W = 10 log10(E_S / E_M) on the hold set spans −18.5 to −3.7 dB (median −9.5) and correlates with the MOS
advantage of the hybrid at +0.6 to +0.7. The automatic rule (hybrid if W ≥ −8 dB at 22, −11 at 24, −14 from 26
kbit/s) gives, against mono + PS only: 22 kbit/s LXP +0.44 MOS −0.004, 24 kbit/s +1.70 / +0.027 (MOS 3.568, above
both fixed modes), 28 kbit/s +3.34 / +0.152.

Six whole-song excerpts (as in v0.58), LXP / MOS:

| kbit/s | mono + PS | hybrid | stereo core |
|---:|---:|---:|---:|
| 20 | 56.05 / 3.367 | 54.50 / 3.071 | |
| 22 | 57.04 / 3.463 | 57.46 / 3.367 | |
| 24 | 57.62 / 3.576 | 59.31 / 3.590 | |
| 28 | 58.46 / 3.674 | 61.59 / 3.836 | 64.56 / 3.822 |
| 31 | 58.89 / 3.734 | 62.81 / 3.944 | 66.30 / 4.008 |

## Known weak spots

- **Dense low pulse trains at 48–64 kbit/s.** A low, harmonic-rich solo tone (sawtooth bass, cello-like tone) is a
  regular train of pulses in time. LX-VOXEL replaces most of its content above 3 kHz with shaped noise. Noise cannot
  carry pulses, even with an ideal envelope. In music the high band is mostly noise-like and masked, which is why music
  does well and an isolated low tone does not. Opus has a pitch pre-filter; the existing pitch switch in LX-VOXEL
  did not help.
  Synthetic test signals, LX-VOXEL minus Opus at 48 / 64 / 96 kbit/s (v0.50, `bench/tonal_check.py synth`; not
  re-measured since):

  | Signal | LXP diff | Zimtohrli MOS diff |
  |---|---:|---:|
  | Sawtooth bass | −13.0 / −5.4 / +3.9 | −1.70 / −0.82 / −0.17 |
  | Cello-like tone | −7.2 / −3.0 / +16.7 | −0.18 / −0.03 / +0.05 |

- **Noise hi-hat over a bass** is also behind Opus: LXP −2.8 / −3.6 / −2.5 and MOS −0.21 / −0.18 / −0.10 at
  48 / 64 / 96 kbit/s (v0.50).
- **Quiet, sparse passages at 48 kbit/s** keep more holes between 1 and 6 kHz than Opus (see the intro finding).
- **End of file in loud material.** If a file ends in the middle of loud signal, the last ~1000 samples have a worse
  signal-to-noise ratio. This has been the case since v0.44.
- **Onsets just behind a block boundary** (250–500 samples) are not seen by the transient detector.

## How to reproduce

The scripts are Python 3 (numpy, scipy, soundfile) and are run from the workspace folder with `python -I`. They
expect:

- a local music folder (environment variable `LX_PLAYLIST`). The audio is not in this repository, so your excerpts
  and results will differ from mine;
- ffmpeg with libopus on the `PATH`;
- the Zimtohrli executable (`LX_ZIMTOHRLI`). LXP is not public; the scripts skip it when `lxp.exe` is not there
  and print `nan` in the LXP columns;
- a build of the encoder and decoder (see the main README).

Steps:

```
python -I bench/prepare.py                                   # draw dev/hold excerpts, encode and score Opus
python -I bench/run.py mytag --build build --set hold
python -I bench/run.py --report mytag                        # table against Opus
python -I bench/run.py --report mytag --base othertag        # table against another LX run
```

Other scripts used above. The ones for whole songs, ULX and the 32 kbit/s comparison depend on my local setup and
are not in the repository; the rest are in `bench/` (see [bench/README.md](../bench/README.md)):

- `bench/hi_compare.py`: LX-VOXEL against ULX-VOXEL at 256 / 320 / 480 kbit/s.
- `bench/make_full_songs.py`, `bench/window_scores.py`, `bench/win_summary.py`, `bench/win_rest.py`: whole songs in
  10-second windows. One Zimtohrli run on a whole song can use about 8.6 GB of RAM; run at most two at once.
- `bench/tempo_vs_opus.py`, `bench/speed_check.py`: encoding speed.
- `bench/tonal_check.py synth`: synthetic test signals.
- `bench/vergleich_32k.py`: the 32 kbit/s comparison.

Results are written to `bench/results/`.
