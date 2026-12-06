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

It is still experimental. The current version is v0.64.1. The file format still changes between versions, and a
decoder reads only the files of its own format version (older files are rejected).

## How it compares to Opus

Hold set (40 songs), LX-VOXEL against Opus, measured with v0.54. I have not re-run the full table since. Each
version up to v0.64 moved LX-VOXEL by less than half an LXP point at these rates, mostly upwards (see the
[changelog](CHANGELOG.md)). Diff is LX minus Opus.

| kbit/s | Opus LXP | LX LXP | Diff | Opus Zimtohrli | LX Zimtohrli | Diff | Songs where LX wins (LXP / Zimtohrli) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 48 | 70.88 | 76.23 | **+5.35** | 4.488 | 4.599 | **+0.112** | 40 / 39 |
| 64 | 76.71 | 81.73 | **+5.02** | 4.659 | 4.746 | **+0.088** | 40 / 40 |
| 96 | 85.74 | 89.61 | **+3.88** | 4.835 | 4.893 | **+0.058** | 40 / 40 |
| 128 | 91.01 | 93.90 | **+2.90** | 4.906 | 4.949 | **+0.043** | 39 / 40 |
| 192 | 94.67 | 96.97 | **+2.30** | 4.957 | 4.986 | **+0.029** | 39 / 40 |
| 256 | 96.18 | 98.73 | **+2.56** | 4.977 | 4.994 | **+0.016** | 40 / 40 |

At 256 and 320 kbit/s it is also ahead of ULX-VOXEL, my low-latency codec, and level with it at 480 (measured
with v0.48). The encoder runs at 53 to 73 times real time with AVX2 and at 42 to 51 times on CPUs that only have
SSE4.1 (v0.64.1, exact-rate default, one thread, Core Ultra 7 270K Plus).

A few things you should know about these numbers:

- They come from 40 songs (20-second excerpts) that I kept aside and never tuned on. 24 other songs were used for tuning.
- Opus is libopus through ffmpeg 8.1, VBR, complexity 10, 20 ms frames. I re-adjust its rate per file until the Opus
  packets alone carry at least the nominal bitrate. LX-VOXEL is measured on the size of the whole `.vox` file, so if
  anything LX is the one that gets slightly fewer bits.
- LXP is my own perceptual model (0–100). Zimtohrli is Google's perceptual metric (MOS 1–5). Both compare against the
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

- **16–21 kbit/s:** mono core plus parametric stereo (PS). Only the mid channel is coded, and a small parametric
  stereo layer (about 1–2 kbit/s) adds the stereo image back: a smoothed level and correlation curve in 20 bands.
- **22–31 kbit/s:** the encoder picks per song between mono + PS and the **hybrid**: real stereo below 2.1 kHz, where
  it is cheap and carries a lot of the stage, and parametric stereo above (only 0.6–0.8 kbit/s, because PS skips the
  bands the core already has). Wide songs get the hybrid. The width threshold is −8 dB side-to-mid energy at 22 kbit/s
  and falls to −14 dB from 26 kbit/s, so at 28 kbit/s almost every stereo song gets the hybrid.
- **From 32 kbit/s:** the normal stereo core.
- **Under 16 kbit/s** the encoder refuses.

Why not the stereo core below 32: at these rates I care more about artefacts than about the stage, and full stereo
spends too many bits on the side channel. The hybrid keeps the stage where it matters most and leaves the rest to PS.
You can force a mode with `--ps`, `--hybrid` (from 20 kbit/s), `--stereo` (from 25 kbit/s) or `--mono`. How the
switch points were found is in the [changelog](CHANGELOG.md) (v0.59).

Up to 88 kbit/s the highs that the codec cannot afford to code are filled with noise that follows the original in
level, in time (4 slots per block) and in stereo position (INF, since v0.63). That is most of what makes the low
rates sound the way they do.

## How it works (short version)

- **Transform.** An adaptive MDCT with block sizes of 1024, 768 and 512 samples (the format also has 384, but the
  encoder only uses it at the very end of a file right now). The overlap is short (128 samples) around transients and
  grows to 512 between stationary blocks (1024 in very tonal files, since v0.60). Short overlap keeps pre-echo
  tight, long overlap keeps tonal sounds clean.
- **FEAR** (Fast Ear Auditory Rate-Model) is the psychoacoustic model. It works out how much noise each band can hide,
  including the masking that lingers after loud hits.
- **FBR** (FEAR Bit Rate) takes those numbers for the *whole file* and water-fills the bit budget across it. The file
  lands on the target size almost exactly, and a quiet intro is judged on its own instead of being starved because a
  loud chorus comes later.
- **Quantisation** is trellis coded (TCQ as specified in JPEG 2000 Part 2, eight states). Before this I spent months on lattice vector
  quantisation (Barnes–Wall, Dn, very large vectors), and a lot of what I learned there ended up in the trellis version.
- **Entropy coding** uses rANS for the coefficients and an adaptive binary range coder for all the side information.
- **Stereo** picks L/R or M/S per block (intensity stereo is in the format but off since v0.61: it measured worse).
- **Extras:** per-band level correction and a noise fill that follows the original in level, time and stereo
  position (INF, Intelligent Noise Fill; `EFX` in the code), a little TNS for sharp high-frequency hits, a
  bit-free mirror of the 20–21 kHz band, and gap filling above 9.5 kHz at higher rates.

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

That gives you `lxvoxel-enc`, `lxvoxel-dec` and the decoder library `lxvoxel` (DLL or shared library, C API in
[include/lxvoxel/lxvoxel.h](include/lxvoxel/lxvoxel.h)). Linux builds the same way. If Python 3 is around, the MinGW
build uses it for a small step that keeps the AVX2 code path from being swapped for the SSE one by the linker.

On x86, encoder and decoder pick SSE4.1 or AVX2+FMA at run time; SSE4.1 is the minimum, so CPUs without AVX2 work
and since v0.64.1 they encode as fast as with v0.63 again. On 64-bit ARM both use NEON: built with GCC and checked
under the qemu emulator, not yet run on ARM hardware. Files written on different paths are not byte-identical, but
every decoder reads all of them.

## Using it

```
lxvoxel-enc song.flac --kbps 96 -o song.vox
lxvoxel-dec song.vox song.f32
```

- Input is FLAC (Windows only for now, through Media Foundation) or raw 48 kHz stereo float32 (`.f32`, interleaved).
  FLAC can have any sample rate from 8 to 384 kHz, mono or stereo. It is converted to 48 kHz stereo with LXSRC, my
  own resampler ([src/io/lxsrc](src/io/lxsrc)), which takes about 30 ms for a four-minute song.
  FLAC tags and cover art are copied into the `.vox` file.
- The decoder writes raw 48 kHz stereo float32. To listen to it:
  `ffmpeg -f f32le -ar 48000 -ac 2 -i song.f32 song.wav`
- `--kbps` is the rate of the whole file, everything included, as a whole number from 16 up.
- Stereo mode: `--ps` (mono core + parametric stereo), `--hybrid` (stereo below 2.1 kHz + PS above, from 20 kbit/s),
  `--stereo` (the stereo core, default from 32, allowed from 25) or `--mono`. Without an option the encoder picks PS
  or the hybrid below 32 kbit/s by itself. A mono song (left = right) gets the mono core automatically.
- `--kbps` is hit from below: the file ends up within 0.3 % under the target. For that the encoder runs its
  pass 1 to 3 times (53 to 73 times real time with AVX2). `--fbr` adds whole-track probes on top and is slower.
- `--verify` decodes the finished file once more and checks it against the encoder's own decode.

## Status and known issues

- **No WAV in or out yet**, and FLAC input needs Windows. Raw `.f32` input has to be 48 kHz stereo.
- **Rare encoder crash with 2 threads**, roughly 1 in 300 runs under heavy load. With `LX_THREADS=1` it doesn't happen
  and the output is bit-identical. I'm hunting it.
- **Below 48 kbit/s** the comparison with other codecs is by ear only (see above).
- **Old files:** a decoder reads only the files of its own format version; v0.64 files need a v0.64 decoder.
- **ARM:** builds and passes its checks under emulation; the speed on real hardware has not been measured.
- The only environment variables are `LX_THREADS` (1 or 2) and `LXVOXEL_FORCE_BASELINE` (forces the SSE4.1 path).
  All tuning is a fixed profile in [src/release_defaults.hpp](src/release_defaults.hpp).

## Repository layout

| Folder | What's in it |
|---|---|
| `src/` | the codec: transform, psychoacoustics, quantisers, entropy coding, encoder and decoder |
| `include/lxvoxel/` | public C API of the decoder |
| `tools/` | command-line encoder and decoder |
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
