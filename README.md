![LX-VOXEL](LX-VOXEL-Logo.png)

# LX-VOXEL

LX-VOXEL is a lossy audio codec I've been building for files: music you encode once and play many times. It is not a
streaming codec. The encoder looks at the whole track before it decides where the bits go, and that is a big part of
why it sounds the way it does.

The goal I set myself was simple to say and hard to do: beat Opus at the same bitrate. From 48 up to 256 kbit/s it
has done that since v0.58, in both metrics I measure with, on songs I never tuned on. Below 48 kbit/s the metrics
stop being useful and I judge by ear: there LX-VOXEL is very good, ahead of xHE-AAC and far ahead of Opus (see
[Below 48 kbit/s](#below-48-kbits)). Details and the honest caveats are below and in
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

It is still experimental. The current version is v0.65.3. The file format still changes between versions, and a
decoder reads only the files of its own format version (the v0.65 decoder reads files from v0.64 on; older
files are rejected).

## How it compares to Opus

Hold set (40 songs), LX-VOXEL v0.65.1 against Opus, both codecs measured in one run on 2026-12-07. The bitrates are
matched per file on the audio alone, Opus VBR against LX-VOXEL FBR: the Opus rate is re-adjusted until its packets
(without Ogg) carry at least the nominal rate, and the LX audio (without the `.voxel` container) lands just below it
with `--exact-fbr` (1 to 3 passes for the exact size, 2.5 on average). On every one of the 320 files LX-VOXEL has
fewer audio bits than Opus, and as whole files it is smaller too. Diff is LX minus Opus.

![LX-VOXEL against Opus: LXP and Zimtohrli MOS at 48 to 256 kbit/s, 40 songs](docs/img/lx_voxel_vs_opus.png)

The same numbers as text, with confidence intervals, are in [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

At 256 and 320 kbit/s it is also ahead of ULX-VOXEL, my low-latency codec, and level with it at 480 (measured
with v0.48).

Speed against Opus on one thread (v0.65.1, Core Ultra 7 270K Plus): the encoder runs at 135 to 186 times real time
with AVX2 and at 111 to 143 times on CPUs that only have SSE4.1 (one pass, the default), with `--exact-fbr` at 63 to
97 and 48 to 80 times. The decoder runs at 381 to 984 times real time with AVX2 and at 369 to 856 times with SSE4.1.

![LX-VOXEL speed against Opus: encoder and decoder, times real time, 32 to 256 kbit/s](docs/img/lx_voxel_speed.png)

A few things you should know about these numbers:

- They come from 40 songs (20-second excerpts) that I kept aside and never tuned on. 24 other songs were used for tuning.
- Opus is libopus through ffmpeg 8.1, VBR, complexity 10, 20 ms frames. I re-adjust its rate per file until the Opus
  packets alone carry at least the nominal bitrate, without the Ogg container. LX-VOXEL is measured the same way
  since v0.65.1: the LX audio alone (superframes, noise fill and stereo parameters), without the `.voxel` container.
  Before, the whole file was counted, so LX got slightly fewer audio bits than Opus.
- LXP is my own perceptual model (0–100); it is not public yet. Zimtohrli is Google's perceptual metric (MOS 1–5). Both compare against the
  original, and tuning against metrics is not the same thing as sounding better.
- I haven't done a blind listening test yet. In my own open listening at 48 and 64 kbit/s LX was clearly better than
  Opus, and the quality is more predictable from song to song. That's my ears, not a study.

Where Opus still wins: very dense low impulse trains, like a solo sawtooth bass or a buzzy cello, at 48–64 kbit/s. Opus
has a pitch pre-filter for that and I don't (yet).

### Below 48 kbit/s

Below 48 kbit/s I no longer compare codecs with the metrics, and I took the metric tables out of this section. At
these rates every codec replaces part of the signal with something synthetic (noise fill, band replication,
parametric stereo). LXP and Zimtohrli measure how close the result is to the original, not how good the
replacement sounds. Two things made me stop trusting them down here:

- Both metrics put Opus ahead of xHE-AAC at about 40 and 50 kbit/s. By ear it is clearly the other way round.
- The noise fill of v0.63 (INF) was a large step by ear from 16 to 48 kbit/s. The metrics saw much less of it, at
  32 to 48 kbit/s almost nothing.

So this is a rating by ear:

| Codec | Below 48 kbit/s |
|---|---|
| **LX-VOXEL** | **Very good** |
| xHE-AAC | Good |
| Opus | Bad |

This is my own open listening, not a blind test: 10 songs at about 38 and 49 kbit/s, xHE-AAC encoded with exhale
1.2.2 and decoded with FDK, Opus as libopus through ffmpeg. LX-VOXEL keeps mids, lows and voices better and is a
little better in the highs. xHE-AAC keeps far more detail than Opus, but its energy fluctuates too much. exhale
does not go below 36 kbit/s stereo and has no low-rate speech tools; other xHE-AAC encoders were not tested.

LX-VOXEL goes down to 16 kbit/s:

- **16–31 kbit/s:** mono core plus parametric stereo (PS). Only the mid channel is coded, and a small parametric
  stereo layer (about 1–2 kbit/s) adds the stereo image back: a smoothed level and correlation curve in 20 bands.
- **From 32 kbit/s:** the normal stereo core.
- **Under 16 kbit/s** the encoder refuses.

Why not the stereo core below 32: at these rates I care more about artefacts than about the stage, and full stereo
spends too many bits on the side channel. You can force a mode with `--ps`, `--stereo` (from 25 kbit/s) or `--mono`.
From v0.59 to v0.64.2 there was a third mode at 22–31 kbit/s, the hybrid (stereo core below 2.1 kHz, PS above);
v0.64.3 removed it, see the [changelog](CHANGELOG.md).

Up to 88 kbit/s the highs that the codec cannot afford to code are filled with noise that follows the original in
level, in time (4 slots per block) and in stereo position (INF, since v0.63). That is most of what makes the low
rates sound the way they do.

## How it works (short version)

- **Transform.** An adaptive MDCT with block sizes of 1024, 768 and 512 samples (the format also has 384, but the
  encoder only uses it at the very end of a file right now). The overlap is short (128 samples) around transients and
  grows to 512 between stationary blocks (1024 in very tonal files, since v0.60). Short overlap keeps pre-echo
  tight, long overlap keeps tonal sounds clean.
- **Bands.** The spectrum is split into 48 ERB-like bands, narrow in the bass and wide in the highs, like the ear.
  Everything below is decided per band and frame.
- **FEAR** (Fast Ear Auditory Rate-Model) is the psychoacoustic model. It works out how much noise each of the 48
  bands can hide in every frame, including the masking that lingers after loud hits, and so steers how finely each
  band is quantised.
- **FBR** (FEAR Bit Rate) takes those numbers for the *whole file* and water-fills the bit budget across it. The file
  lands on the target size almost exactly, and a quiet intro is judged on its own instead of being starved because a
  loud chorus comes later.
- **Quantisation** is trellis coded (TCQ as specified in JPEG 2000 Part 2, eight states). Before this I spent months on lattice vector
  quantisation (Barnes–Wall, Dn, very large vectors), and a lot of what I learned there ended up in the trellis version.
- **Entropy coding** uses rANS for the coefficients and an adaptive binary range coder for all the side information.
- **Stereo** picks L/R or M/S per block (intensity stereo is in the format but off since v0.61: it measured worse).
- **Noise tools.** INF (Intelligent Noise Fill) fills the holes inside partly coded bands with noise that follows
  the original in level, time and stereo position (up to 88 kbit/s). AC (anti-collapse) takes care of the bands
  from 9.4 kHz up that got no bits at all: the encoder sends their energy and the decoder fills them with noise, so
  the highs never collapse into holes. Above 112 kbit/s SFC (Spectral Form Continuation) can hand a top band to
  the decoder altogether, which continues the spectrum with an AR(2) predictor or with the structure of the band
  below. BEC (Band Energy Correction) keeps the energy of every coded band right.
- **Extras:** a little TNS for sharp high-frequency hits, a bit-free mirror of the 20–21 kHz band, and bit-free gap filling
  far below the quantisation noise (from 1.5 kHz up to 88 kbit/s, from 9.5 kHz above).

The long version, including the file format, is in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

### Where it came from

LX-VOXEL started as PULSAR, an Opus-inspired experiment with pyramid vector quantisation. That didn't go where I
wanted. The first VOXEL prototypes used scalar quantisation with a trellis, then I went deep into lattices: the
16-dimensional Barnes–Wall lattice, then 32 and 64 dimensions, even whole frames as a single vector. I expected bigger
vectors to keep paying off, but they ran into sparsity: at normal bitrates most coefficients in a large vector are
zero, and a lattice spends its strength on points that sparse vectors almost never use. For that kind of data scalar
quantisation is still the best choice. What did survive from the lattice days is quantising the coefficients
directly, without splitting them into shape and gain.

So LX-VOXEL went back to scalar quantisation and puts a trellis on top of it, which gets back part of what the
lattices promised without their problems. The "LX" (low complexity) part was about making all of that fast. Along the
way the psychoacoustics got a lot smarter and the bit allocation went global. The [changelog](CHANGELOG.md) tells the story
from v0.44 on, with numbers for every step.

## Building

You need CMake 3.16 or newer and a C++20 compiler. On Windows I build with MinGW-w64 (GCC) and Ninja:

```
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

That gives you `lxvoxel-enc`, `lxvoxel-dec`, `lxvoxel-mux`, `lxvoxel-serve`, `lxvoxel-play` (Windows) and the decoder library `lxvoxel` (DLL or shared library, C API in
[include/lxvoxel/lxvoxel.h](include/lxvoxel/lxvoxel.h)). Linux builds the same way. If Python 3 is around, the MinGW
build uses it for a small step that keeps the AVX2 code path from being swapped for the SSE one by the linker.

With Visual Studio 2022 (MSVC, since v0.65.2):

```
cmake -S . -B build -G "Visual Studio 17 2022" -A x64
cmake --build build --config Release
```

The programs land in `build/Release`. MSVC rounds floating point a little differently from GCC, so its encoder
writes files that are not byte-identical to those of the MinGW build (sizes within 0.03 %, same quality), and its
decoder output differs from the GCC decoder's by less than 1e-6 (about -120 dB) on the same file. Both decoders
read every file. A Debug configuration builds as well.

The encoder, `lxvoxel-mux` and `lxvoxel-play` link libjxl 0.11.1 for the covers (statically by default). CMake downloads it
(with its submodules) on the first configure, unless `-DLXVOXEL_LIBJXL_SOURCE_DIR=PATH` or `external/libjxl` points
to a copy. brotli comes from the system (MSYS2: `mingw-w64-x86_64-brotli`). `-DLXVOXEL_LIBJXL=OFF` builds without
it; then only covers that are JPEG XL already are taken over. `-DLXVOXEL_LIBJXL_SHARED=ON` builds libjxl as shared
libraries next to the tools instead of a copy in each of them (the Windows release does this). GCC and Clang Release
builds leave the symbol tables out of the programs (`-DLXVOXEL_STRIP=OFF` keeps them). The Windows release also uses
`-DLXVOXEL_LIBJXL_SMALL=ON` (libjxl for the baseline instruction set only, much smaller, covers convert a little
slower) and, with MinGW, `-DLXVOXEL_STATIC_RUNTIME=OFF` (the C++ runtime DLLs once next to the tools instead of
inside each of them).

On x86, encoder and decoder pick SSE4.1 or AVX2+FMA at run time; SSE4.1 is the minimum, so CPUs without AVX2 work
and since v0.64.1 they encode as fast as with v0.63 again. On 64-bit ARM both use NEON: built with GCC and checked
under the qemu emulator, not yet run on ARM hardware. Files written on different paths are not byte-identical, but
every decoder reads all of them.

## Using it

```
lxvoxel-enc song.flac --kbps 96
lxvoxel-dec song.voxel
```

The first line writes `song.voxel` next to the input, the second `song.wav`. `-o FILE` (encoder) or a second name
(decoder) puts the output somewhere else; `--help` lists everything.

- Input is FLAC, WAV (RF64 too) or AIFF: mono or stereo, 8 to 384 kHz, integer PCM of 8 to 32 bits or float. The
  encoder reads all three with its own code, no library and nothing from the operating system, so the same files
  work on Windows and Linux (since v0.64.4; before that FLAC needed Windows). It goes by the first bytes of the
  file, not by the name. Raw 48 kHz stereo float32 (`.f32`, interleaved) still works, and `-` reads any of the four
  from a pipe.
- Whatever is not 48 kHz stereo is converted with LXSRC, my own resampler ([src/io/lxsrc](src/io/lxsrc)), which
  takes about 30 ms for a four-minute song. Tags and covers are copied into the `.voxel` file without any option:
  every Vorbis comment and every picture of a FLAC, ID3v2 tags with their pictures from WAV and AIFF (and in front
  of a FLAC that has none of its own), and the WAV `LIST/INFO` and AIFF text fields. Album, title, artist, track
  and disc number, date, genre, ReplayGain and the rest arrive as they are; `--no-metadata` leaves them out.
- The decoder writes WAV, 32-bit float by default. That is exactly what it computes, and it keeps peaks above full
  scale, which a loud master can have after lossy coding (1.3 in one of my tests); integer PCM clips them.
  `--bits 16`, `24` or `32` gives integer PCM (16 bit with dither). A name that does not end in `.wav` gets raw
  float32 as before, `-` writes to a pipe, and `--info` prints length, bit rate and tags without writing audio.
- `--kbps` is the audio rate, as a whole number from 16 up: the LX stream itself (superframes, noise fill and stereo
  parameters). The container (about 0.24 kbit/s of packet framing), tags and covers come on top, as Ogg, OpusTags
  and pictures do for Opus (since v0.65.1; before, the framing was counted in).
- Stereo mode: `--ps` (mono core + parametric stereo; `--mono --ps` is the same), `--stereo` (the stereo core, default from 32, allowed from
  25) or `--mono`. Without an option the encoder uses PS below 32 kbit/s. A mono song (left = right) gets the mono
  core automatically.
- `--kbps` is the target size. By default the encoder makes one pass and lands near it: within 2 to 4 % on
  average, single songs up to 15 % below at high rates (music that does not need the bits) or 20 % above at
  16 kbit/s.
- `--exact-fbr` repeats the pass (1 to 3 times, 2.5 on average) until the file is within 0.3 % of the target, nearly
  always just below (in 10 of 320 test encodes up to 0.04 % above). It takes about 2.5 times as long.
- `--verify` decodes the finished file once more and checks it against the encoder's own decode.

### Albums, covers and streaming (v0.65)

**Cover art in LX-VOXEL is JPEG XL, nothing else.** The encoder converts what it gets (see below); a `.voxel` file
never contains a JPEG, PNG or any other picture format, so a player needs exactly one image decoder.

A `.voxel` file is a container of tracks that play without a gap, with their tags and cover pictures, and the same
bytes can be sent as a live stream.

```
lxvoxel-enc 01.flac --kbps 128 --cover front.jpg
lxvoxel-mux -o album.voxel --name "My Album" 01.voxel 02.voxel 03.voxel
lxvoxel-play album.voxel
lxvoxel-serve --loop album.voxel            (another machine: lxvoxel-play tcp://HOST:7480)
```

- The encoder reads covers from JPEG, PNG, BMP and JPEG XL files and stores all of them as JPEG XL, with the
  built-in libjxl, no other program needed:
  - a JPEG is repacked through JPEG XL's lossless JPEG recompression: the same pixels, about 12 % smaller, and the
    original JPEG file can be restored from it;
  - a PNG or BMP is decoded (own code: every PNG colour type and bit depth, palettes, transparency, interlacing,
    colour profiles) and coded as lossless JPEG XL, pixel for pixel, 16 bits stay 16 bits;
  - a JPEG XL stays as it is.
- `--cover-as jxl-lossy` (with `--jxl-distance`, default 1.0) codes the pictures lossily instead; a JPEG keeps its
  lossless repack when that is smaller. `lxvoxel-mux` can add, replace and convert covers and set tags of finished
  files without touching the audio.
- `lxvoxel-dec album.voxel` decodes all tracks back to back, `--track 2` one of them, `--info` lists them.
- `lxvoxel-serve` plays a playlist in real time over TCP; whoever connects in the middle of a song hears it from
  where it is playing. `lxvoxel-play` (Windows) plays files and streams while they arrive and shows the cover.
- Files from v0.64 still decode; `lxvoxel-mux` turns them into the new layout without re-encoding.

## Status and known issues

- **Input** is mono or stereo only; surround files are refused. FLAC inside Ogg, MP3 and other compressed formats
  are not read: convert them to FLAC or WAV first. Raw `.f32` input has to be 48 kHz stereo.
- **Linux:** the file readers and both command-line tools are checked on an ARM64 Linux build under emulation
  (qemu). x86-64 Linux uses the same code but has not been run for this version.
- **One channel only:** music in one channel with digital silence in the other is coded like a mono file since
  v0.64.6. With very quiet noise in the other channel instead of silence it is still clearly worse.
- **Below 48 kbit/s** the comparison with other codecs is by ear only (see above).
- **Old files:** v0.65 reads its own files and those of v0.64 to v0.64.6; older files need their own decoder.
  Decoders before v0.65 cannot read v0.65 files.
- **ARM:** builds and passes its checks under emulation; the speed on real hardware has not been measured.
- The only environment variables are `LX_THREADS` (1 or 2) and `LXVOXEL_FORCE_BASELINE` (forces the SSE4.1 path).
  All tuning is a fixed profile in [src/release_defaults.hpp](src/release_defaults.hpp).

## Repository layout

| Folder | What's in it |
|---|---|
| `src/` | the codec: transform, psychoacoustics, quantisers, entropy coding, encoder and decoder |
| `include/lxvoxel/` | public C API of the decoder |
| `tools/` | command-line encoder and decoder, album mux, live server and player |
| `docs/` | how it works and how it was measured |
| `bench/` | the scripts I measure with; they need your own music and the metric tools, see [bench/README.md](bench/README.md) |
| `tests/` | a small encode/decode smoke test |

## License

LX-VOXEL is released under the **LX-VOXEL Source License 1.2**, see [LICENSE](LICENSE).

## Thanks

To the people behind Opus and CELT, whose work I learned a lot from, and to the Zimtohrli authors at Google for a metric
I could actually tune against.

I won't pretend I did this alone: a lot of the code, the measurements and these docs were done together with AI
assistants (GPT 5.6 Sol early on, Claude for the later versions). The ideas, the direction and the listening are mine.
