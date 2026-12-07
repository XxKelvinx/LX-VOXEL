# Changelog

Newest first. "Hold" means the 40-song check set, 20-second excerpts at 48 kHz stereo. "vs Opus" is LX-VOXEL minus
Opus at the same rate. LXP is my own perceptual model (0–100), MOS is Zimtohrli MOS. Rates are listed as
48 / 64 / 80 / 96 / 128 / 160 / 192 / 256 kbit/s unless noted. Method and full tables: [docs/BENCHMARKS.md](docs/BENCHMARKS.md).

## v0.65.3 (2026-12-07)

- **Smaller Windows release: 12.5 MB unpacked instead of 42.4 MB (zip 5.3 MB instead of 13.1 MB).** Packaging
  changes only, no change to the code:
  (1) GCC/Clang Release builds leave the symbol tables out (`LXVOXEL_STRIP`, on by default; about 2 MB of every
  MinGW program).
  (2) `-DLXVOXEL_LIBJXL_SHARED=ON` builds libjxl as shared libraries next to the tools (`libjxl.dll`,
  `libjxl_threads.dll`, `libjxl_cms.dll`) instead of a copy inside each of `lxvoxel-enc`, `lxvoxel-mux` and
  `lxvoxel-play`.
  (3) `-DLXVOXEL_LIBJXL_SMALL=ON` builds libjxl for the baseline instruction set only (Highway
  `HWY_COMPILE_ONLY_STATIC`): libjxl.dll 4.2 MB instead of 5.9 MB, a cover converts about 5 % slower, the JPEG XL
  cover is byte-identical.
  (4) `-DLXVOXEL_STATIC_RUNTIME=OFF` (MinGW) puts the C++ runtime (`libstdc++-6.dll`, `libgcc_s_seh-1.dll`,
  `libwinpthread-1.dll`, 2.7 MB together) once next to the tools instead of about 1.5 MB inside each of the six
  programs; the Explorer property handler keeps it inside, because Explorer would not find the DLLs.
  The Windows release uses all four; the defaults stay as before (static, one file per tool), apart from the strip.
  The runtime licenses (GPL-3.0 with the GCC Runtime Library Exception, winpthreads MIT) are in the package.
- Same output as v0.65.2: the encoder writes the same file apart from the version tag (a FLAC with a JPEG cover
  decodes to the same samples with both versions), a PNG cover muxes to the same bytes, `lxvoxel-play --pcm-out`
  equals `lxvoxel-dec`, and the tools run from the package folder with only Windows on the path.

## v0.65.2 (2026-12-07)

- **Builds with MSVC (Visual Studio 2022).** `cmake -G "Visual Studio 17 2022"` builds every program, the DLL and
  libjxl, in Release and in Debug. GCC/Clang-only spellings (`__attribute__`, `__builtin_clz`, `__builtin_fmaf`)
  went into `dsp/compiler.hpp`; MSVC gets the `__SSE4_1__` / `__FMA__` macros the code asks for, `NOMINMAX` and
  `/utf-8`.
- **Two real bugs found on the way, both silent in the GCC build until now.** (1) The SIMD headers are compiled once
  per instruction set, and the linker merged the inline functions of both copies; MSVC then ran the SSE4.1 trellis
  search on the AVX2 data and wrote past its buffer (heap corruption, random crashes). The MinGW build had a
  workaround (`cmake/lx_isolate_isa.py`), Linux builds had none. The headers now use one inline namespace per
  instruction set, so every compiler keeps the copies apart. (2) Two over-aligned work buffers of the encoder were
  allocated with `new[]` and freed through `unique_ptr<T[]>`; now `std::vector`.
- **LXSRC without C99 complex numbers.** The FFT of the resampler used `float complex`, which MSVC's C compiler does
  not have. It now works on `{re, im}` pairs with the same arithmetic.
- GCC output unchanged: every file of the test (44.1, 48 and 96 kHz input, 48 and 128 kbit/s, AVX2 and SSE4.1
  path) is byte-identical to v0.65.1. MSVC files differ in the last bits (sizes within 0.03 %, the same quality);
  the MSVC decoder reads GCC files with a difference below 1e-6. AddressSanitizer (MSVC) finds nothing in mono,
  stereo, PS, `--exact-fbr` and resampled input on both paths.

## v0.65.1 (2026-12-07)

- **`--kbps` counts the audio only.** The rate (and `--exact-fbr`) now counts the LX audio: the superframes with
  their side information plus the INF and PS data. The `.voxel` container comes on top (packet framing of 20 bytes
  per superframe, about 0.24 kbit/s, the LX header, tags and covers), as Ogg, OpusHead, OpusTags and pictures do for
  Opus. In v0.65.0 the framing and the LX header were taken out of the audio budget, so against Opus, whose rate
  counts only its packets, LX-VOXEL had slightly fewer audio bits (0.55 % at 48 kbit/s on 20-second excerpts).
  The bitstream and the file format are unchanged, and so is the one-pass default (the count only steers the
  `--exact-fbr` loop); `--exact-fbr` files get those 0.24 kbit/s more audio.
- Hold vs Opus re-measured, all eight rates, both codecs in one run (Opus files and scores unchanged): LXP +6.95 /
  +6.13 / +5.90 / +3.59 / +3.08 / +2.30 / +2.29 / +2.63, MOS +0.144 / +0.103 / +0.084 / +0.065 / +0.045 / +0.036 /
  +0.028 / +0.016 (v0.64.2: +6.48 / +5.90 / +5.66 / +3.59 / +3.08 / +2.23 / +2.38 / +2.63). LX-VOXEL has fewer audio
  bits than Opus on all 320 files and is ahead on 38 to 40 of the 40 songs in both metrics at every rate. README
  picture and docs/BENCHMARKS.md carry the new table.
- Speed re-measured (README picture and docs/BENCHMARKS.md): the encoder as before; the decoder is 3 to 10 % slower
  than v0.64.3, most at the low rates.

## v0.65.0 (2026-12-07)

The `.voxel` file becomes a container for music: several tracks without a gap, streamable, with covers. The LX
bitstream inside is that of v0.64.6 (minor 48); what changed is the layout around it.

- **Container.** A `.voxel` is now a sequence of packets: STREAM, then per track TRACK (LX header, INF and PS
  parameters, exact length, tags), its COVER packets, one AUDIO packet per superframe and TRACK_END; END at the end.
  20 bytes per packet, sync word and CRC-32 on header and payload, so a reader finds its way after damage and only
  the damaged track is lost. Cost on 20-second excerpts: +0.22 % at 128 kbit/s, +0.55 % at 48, +1.7 % at 16.
  `--exact-fbr` still hits the size of the whole file. Details: docs/ARCHITECTURE.md, section 8.
- **Gapless albums.** Tracks play one after the other on the next sample; LX-VOXEL has no encoder delay, so a
  decoded track is exactly its input. A song cut at samples 300001 and 650007 into three tracks and joined again
  decodes to its exact length, every track at lag 0, with no more error at the seams than a one-piece encode.
- **Covers, JPEG XL only.** The container stores pictures as JPEG XL and nothing else, so a player needs one image
  decoder; the C API hands out JPEG XL only (the JPEG or PNG cover of a file from before v0.65 is not passed on,
  `lxvoxel-mux` converts it), and the code that wrote the old trailer is gone. Encoder: `--cover FILE` (JPEG, PNG, BMP or JPEG XL), `--cover-type N`, `--no-cover`, `--cover-as
  jxl-lossless|jxl-lossy` with `--jxl-distance`. See the cover entry below.
- **New tools.** `lxvoxel-mux` joins `.voxel` files into an album, sets tags, adds, replaces and converts covers and
  takes tracks out, without decoding. `lxvoxel-serve` streams a playlist live over TCP; a listener who joins in the
  middle of a song hears it from the sample that is playing. `lxvoxel-play` (Windows) plays files, pipes and live
  streams while they arrive, decoding each track as its packets come in, and shows the cover.
- **Decoder.** `lxvoxel-dec` decodes all tracks back to back, `--track N` one of them; `--info` lists tracks, tags
  and covers, `--covers DIR` writes the pictures. A damaged track in an album becomes silence of its length.
  New C API calls for tracks, per-track tags, covers with size and lossless/lossy, and the album name.
- **Old files** of v0.64 to v0.64.6 still decode; `lxvoxel-mux` converts them without re-encoding. Decoders before
  v0.65 refuse the new files. Decoded audio is that of v0.64.6, bit for bit at 128 kbit/s; at low rates within
  3.6e-7 (the PS upmix now runs step by step).
- **Tags and covers from the input, without options.** Every Vorbis comment and every picture of a FLAC (before,
  only a fixed set of fields and one picture), ID3v2.2 to 2.4 in WAV and AIFF chunks and in front of a FLAC that
  has no tags of its own (text frames, TXXX under their own name, COMM, multiple values, pictures), then WAV
  `LIST/INFO` and AIFF text fields for what is still missing. "5/12" in a track or disc number becomes
  TRACKNUMBER 5 and TRACKTOTAL 12. The input's ENCODER tag is replaced by `LX-VOXEL 0.65.0`.
- **Every cover becomes lossless JPEG XL, without ffmpeg.** libjxl is linked into the encoder, `lxvoxel-mux` and
  `lxvoxel-play`. A JPEG is repacked through JPEG XL's lossless JPEG recompression: the same pixels, a 1400x1400
  cover 191980 -> 168384 bytes (-12 %), and the original JPEG can be restored. (Decoding a JPEG and storing its
  pixels losslessly made four real covers 3.3 to 4.6 times larger, so that is not done.) PNG and BMP are decoded by
  the codec's own reader (every PNG colour type and bit depth, palettes, tRNS, Adam7, iCCP; BMP with palettes, 24
  and 32 bit) and coded losslessly; 48 PNG variants and 5 BMPs come back pixel for pixel. `jxl-lossy` keeps a JPEG's
  lossless repack when that is smaller. A picture that cannot be converted is left out with a warning; a `--cover`
  that cannot is an error. Build option `LXVOXEL_LIBJXL` (ON; libjxl 0.11.1 is downloaded unless a copy is given);
  without it only JPEG XL pictures are taken over.
- `bench/voxel_layout.py` reads the container.

## v0.64.6 (2026-12-06)

Fixes only. The bitstream is that of v0.64.5 (minor 48), and music with sound in both channels is coded exactly as
before: 1280 encodes (64 excerpts, 16 to 320 kbit/s, one pass and `--exact-fbr`) are byte-identical to v0.64.5.

- **Fix: clicks in digital silence stopped the encoder** ("TCQ coordinate is off its trellis grid", from 48 kbit/s).
  The trellis forms its candidate levels in float and needs them exact, parity included: a level of the wrong parity
  is not on the grid of its state. A click in silence gets nearly all the bits of the file, the steps become
  extremely fine and the coordinates went above 2^24, where a float loses its last bit. The bound on the common
  scale was still 2^27, the int32 range of the lattice quantiser that the trellis replaced in v0.64, and it did not
  see the L/R step ratio. It is now 2^21 with the ratio included, and the trellis input is limited to 2^23. The
  largest input on 16 synthetic signals (clicks, a noise burst, tones, one channel only) at 24 to 320 kbit/s in both
  rate modes is 2^22; all of them encode, also on the SSE4.1 path.
- **Fix: the rare encoder crash with two threads** (0xC0000005, known since v0.55). It also appeared as a random
  "TCQ coordinate is off its trellis grid" on ordinary music. The overlap tables of the MDCT sat in a `thread_local`
  map. Its destructor runs when a helper thread ends, and in the Windows build (MinGW, static) the thread's local
  storage has been released by then: the destructor walked released memory and freed blocks that belonged to
  someone else. v0.64.5 failed in 4 of 600 runs of one excerpt with `--exact-fbr` while 46 encoders shared 24
  hardware threads, and in every run under a debug heap. Now 0 of 2900, and 0 of 560 under the debug heap. The
  tables are process-wide behind a mutex, and no `thread_local` object with a destructor is left in the code.
  `LX_THREADS=1` is no longer needed as a workaround.
- **Fix: music in one channel with digital silence in the other.** Three faults met here.
  - The L/R step ratio divided by zero energy. For a loud left channel the ratio became infinite and its
    conversion to an integer is undefined: x86 builds took the most negative value, ARM builds the most positive.
    On x86 a non-zero index in the silent right channel was decoded with a huge step (up to 400 times full scale at
    96 kbit/s). In both directions the ratio ran to its limit and made the steps of the channel that carries the
    music much coarser. A group in which one channel has no energy now gets no ratio.
  - The trellis took non-zero indices in bands whose input is exactly zero. Such a band is now forced to zero at
    every step code (before: only at the coarsest codes).
  - Music in the right channel alone missed intensity stereo in the top bands by a rounding error of 1e-15 (the
    left channel alone got it), and the two-channel path put the same noise into both channels: up to 0.23 of full
    scale at 16 to 20 kHz in the silent left channel. A loss at rounding level now counts as none in L/R frames.
  - 10 hold songs, one channel of each placed left or right, `--exact-fbr`, v0.64.5 -> v0.64.6:

    | kbit/s | left only: MOS | SNR (dB) | right only: MOS | SNR (dB) |
    |---|---|---|---|---|
    | 32 | 3.05 -> 4.74 | -6.6 -> 15.5 | 1.97 -> 4.74 | 10.1 -> 15.5 |
    | 48 | 3.16 -> 4.92 | 0.4 -> 19.5 | 2.42 -> 4.92 | 14.1 -> 19.5 |
    | 96 | 2.34 -> 4.99 | 8.9 -> 28.6 | 3.53 -> 4.99 | 21.5 -> 28.6 |
    | 160 | 2.91 -> 5.00 | 17.8 -> 38.3 | 5.00 -> 5.00 | 31.6 -> 38.3 |

    The silent channel is now exactly zero (left only) or below 2e-8 (right only), and the two sides give the same
    result. The SNR is that of the same music as a mono file.
- Checked: smoke test, `--verify` on the synthetic signals, the ARM64 Linux build under emulation (clicks, a tone
  and music in one channel at 48, 128 and 256 kbit/s in both rate modes, with `--verify`).
- Known and open: music in one channel with very quiet noise in the other (-80 dB) is still coded clearly worse
  than with digital silence there, because the step ratio runs to its limit (SNR 14 dB against 19 at 48 kbit/s, 5
  songs). One pass lands about 20 % below the rate on one-channel files (one excerpt at 128 and 256 kbit/s);
  `--exact-fbr` hits it.

## v0.64.5 (2026-12-06)

- **Floor fill at every rate.** Up to 88 kbit/s single bands between 1.5 and 8 kHz could fall silent for about
  100 ms at a time. The INF noise fill decides per group of bands (3 bands up to 40 kbit/s, 2 up to 72): when the
  lines of one band already give the group the right energy, the group gets no noise and its other bands stay
  empty. On one test song at 32 kbit/s the range 5.25 to 6.5 kHz was more than 10 dB too quiet 10 % of the time;
  now 0 %.
  - The decoder already had a floor fill for the rates above 88 kbit/s (noise far below the quantisation noise in
    coefficients that decoded to zero). It now also runs up to 88 kbit/s: from 1.5 kHz, 1/16 band step, 1/8 step
    in a band without any coefficient, and the channel balance is taken from 2 bands on each side so that an empty
    band gets noise at all. No bits; the file sizes do not change.
  - Hold against v0.64.4, LXP / MOS: 16 kbit/s +1.9 / +0.17, 24 +0.6 / +0.03, 32 +1.1 / +0.04, 48 +0.5 / +0.01,
    64 +0.2 / 0, 80 +0.2 / 0. LXP is better on all 40 songs up to 48 kbit/s and on 38 at 64 and 80.
  - Tried instead: finer INF groups at 32 kbit/s (2 or 1 band). They close the holes too but cost bits: LXP -0.6
    and -1.5 on four songs.
  - What it costs: on artificial tonal signals the noise between the partials is counted against it. A 220 Hz
    sawtooth loses 2.3 / 1.9 / 0.8 LXP at 24 / 32 / 64 kbit/s with MOS unchanged, clicks over a tone lose 1.8 / 1.2
    / 0.2 LXP and gain 0.04 / 0.09 / 0.01 MOS. Digital silence stays digital silence, and a hard-panned source
    still gets no noise on the empty side.
  - Above 88 kbit/s nothing changes: the same settings gained nothing at 96 and 128 kbit/s.
- Bitstream minor 48. Decoders up to v0.64.4 refuse the new files. The v0.64.5 decoder still reads the files of
  v0.64 to v0.64.4 (minor 47) and decodes them as before; the new header bits are zero there.
- Checked: self-check decode (`--verify`) at 16 to 96 kbit/s, smoke test, the ARM64 Linux build under emulation
  (encode, decode, and its decode against the x86 decode of the same file: within 5e-7).
- Known and not new: single-sample clicks in digital silence make the encoder stop with "TCQ coordinate is off its
  trellis grid" from 48 kbit/s (mono content) or from 72 to 128 kbit/s (stereo). v0.64.3 and v0.64.4 do the same;
  v0.63 encodes these signals.

## v0.64.4 (2026-12-06)

No change to the codec: the bitstream and the files are those of v0.64.3. This version is about getting audio in
and out.

- **FLAC, WAV and AIFF input on every platform.** The encoder now decodes all three with its own code
  (`src/io/flac_decoder.cpp`, `src/io/wav_aiff.cpp`), no library and no operating-system decoder. Up to v0.64.3
  FLAC went through Media Foundation and needed Windows, and WAV and AIFF were not read at all.
  - FLAC: every subframe type, all stereo modes, 4 to 32 bits, any block size; frame checksums are verified and a
    damaged file is refused. WAV: PCM of 8 to 32 bits and float, RF64. AIFF and AIFF-C: PCM of 8 to 32 bits,
    `sowt`, float.
  - Mono or stereo, 8 to 384 kHz; everything that is not 48 kHz stereo goes through LXSRC as before.
  - The format is taken from the first bytes of the file, not from its name. `-` reads FLAC, WAV or AIFF from a
    pipe as well (for example straight out of ffmpeg); raw float32 on stdin works as before.
  - Tags of WAV (`LIST/INFO`) and AIFF (`NAME`, `AUTH`, ...) are copied like FLAC tags. An ID3v2 tag in front of a
    FLAC stream no longer stops the import.
  - Checked: 839 FLAC files (41 hours) and 74 generated format variants decode bit for bit like ffmpeg; FLAC
    encodes are byte-identical to v0.64.3 (14 songs); the ARM64 Linux build reads all variants like the Windows
    build; 84,000 damaged files, none crashed. The FLAC decoder runs at about 1500 times real time.
- **The decoder writes WAV.** `lxvoxel-dec song.voxel` writes `song.wav`: 32-bit float by default (the decoder's
  own output), `--bits 16|24|32` for integer PCM (16 bit with dither), RF64 above 4 GiB, with title, artist and
  the other common tags. A name not ending in `.wav` still gets raw float32, so existing scripts keep working.
  `--info` prints length, bit rate and tags. On Windows the decoder now takes Unicode file names like the encoder.
- **Command line.** A FLAC, WAV or AIFF input without an output name is written next to itself as `.voxel`. The
  help texts of both tools are rewritten (the encoder's still described the hybrid mode removed in v0.64.3).
  A file that is neither FLAC, WAV, AIFF nor named like raw float32 (`.f32`, `.raw`, `.pcm`) is refused instead
  of being read as raw samples.
- Windows builds no longer link Media Foundation.
- `tests/smoke.sh` also runs a WAV through encoder and decoder.

## v0.64.3 (2026-12-06)

- **The hybrid stereo mode is removed.** From v0.59 to v0.64.2 wide songs at 22 to 31 kbit/s got a stereo core
  below 2.1 kHz with parametric stereo above it. Below 32 kbit/s the encoder now codes the mono core with plain
  parametric stereo for every song. `--hybrid` is refused with a message; `--ps`, `--stereo` (from 25 kbit/s) and
  `--mono` are unchanged. The decoder refuses hybrid files (PS payload version 2) with a message that names the
  versions; the bitstream minor stays 47, because every other file is unchanged (16 to 21 kbit/s and from 32 the
  encoder writes the same files as before).
  - What it costs, 10 hold songs, old automatic choice -> mono + PS, LXP / MOS (songs that had the hybrid):
    22 kbit/s 57.07 / 3.578 -> 56.60 / 3.556 (2 of 10), 24 58.79 / 3.663 -> 57.10 / 3.608 (6), 28 60.43 / 3.855 ->
    57.87 / 3.740 (7), 31 61.33 / 3.949 -> 58.43 / 3.800 (7). The stereo core (`--stereo`) on the same songs:
    28 kbit/s 65.39 / 4.000, 31 66.89 / 4.121. The default below 32 stays PS (listening decision of v0.58).
  - The encoder is 39 % faster at 24 kbit/s as a side effect (one channel instead of two).
- **Faster encoder, same files.** One pass, one thread, 240 s of music, times real time, v0.64.2 -> v0.64.3:
  AVX2 16 kbit/s 203 -> 210, 32 179 -> 190, 48 155 -> 170, 64 148 -> 164, 96 146 -> 166, 128 129 -> 152,
  160 123 -> 145, 256 108 -> 138, 320 102 -> 130; SSE4.1 16 kbit/s 155 -> 163, 32 135 -> 148, 64 119 -> 128,
  96 119 -> 136, 160 107 -> 124, 256 96 -> 117. The files of one pass are byte for byte those of v0.64.2
  (240 files compared on the final code: 16 to 320 kbit/s, AVX2 and SSE4.1, 1 and 2 threads).
  - The encoder decodes its own stream once to measure the noise fill (INF analysis). That decode read the
    coefficients back through the entropy decoder. It now gets them from the encoder directly; at 256 kbit/s the
    entropy decode alone was an eighth of the encode time.
  - Trellis search: when the rest of a segment is below half a step (the usual case in the highs at low rates and
    above the cut-off at high rates), the search stops and proves that the all-zero tail wins. The proof compares
    the exact cost of the zero paths, computed with the same float operations as the full search, against a lower
    bound for every other path; if it does not hold, the search runs on as before. A check build compared about
    170,000 cut segments (AVX2) and 90,000 (SSE4.1 and NEON source) with the full search: no difference. Share of
    coefficients skipped: 58 % at 16 and 24 kbit/s, 39 % at 32, 19 % at 48, 13 % at 64, 5 % at 96 and 128, 11 % at
    256. Time in the search: -21 % at 16, -18 % at 32, -8 % at 64 kbit/s.
  - The search is now about a tenth of the encode time (16 to 21 cycles per coefficient with AVX2). Stepping the
    two channels alternately in one loop was tried and is 3 to 5 % slower: the recursion is bound by throughput.
- **`--fbr` is removed.** It ran up to two whole-track probes before the exact loop. It lands in the same size
  window as `--exact-fbr` and measures the same (10 hold songs, `--exact-fbr` / `--fbr`, LXP: 24 kbit/s
  57.10 / 56.84, 48 77.34 / 77.18, 96 89.02 / 89.07, 160 95.94 / 96.01; MOS within 0.014), but takes 1.5 to 2.5
  times as long (AVX2, times real time: 68 / 49 at 16 kbit/s, 102 / 38 at 32, 59 / 40 at 96, 74 / 43 at 256). The
  encoder refuses the switch with a message. The rate control is now: one pass (default) or `--exact-fbr`. The old
  alias `--fast-fbr` of the default is gone as well.
- `--mono --ps` in any order means the same as `--ps` (mono core with parametric stereo); before, the later switch
  won. `--stereo` together with `--mono` or `--ps` is an error.
- **The file extension is `.voxel`.** Only the name changed: the encoder writes `INPUT.voxel` by default, the
  format is the same, and the decoder reads a file under any name, so files with the older, shorter extension still
  decode if they have the same format version. Docs and scripts use `.voxel` throughout, older changelog entries
  included.
- **One name for the noise system: INF.** The low-rate extension (trailer entry 0x200) is called INF, Intelligent
  Noise Fill, everywhere now: namespace `lx_inf`, `src/ext/inf.hpp`, `src/decoder/inf_fill.hpp`, the statistics
  fields `inf_frames`, `inf_symbols`, `inf_kbps`, and in this changelog, older entries included. The part of it that
  scales a coded band to the energy of the original has its own name, **BEC, Band Energy Correction**. Names only:
  the encoder writes the same files.
- Decoder output against v0.64.2 on the same file: identical from 96 kbit/s; up to 88 kbit/s single samples differ at
  float rounding level (at most 3e-7 of full scale), because the noise fill was compiled anew.
- Fix: `--verify` failed with the stereo core from 28 to 88 kbit/s ("INF self-check failed", since v0.63). The
  noise stream of the right channel kept running from one decode to the next in the same process; it now starts
  every stream at the same value. The files were always decodable. Side effect: `--exact-fbr` files up to
  88 kbit/s differ slightly from v0.64.2 when more than one pass was needed (the analysis of the later passes sees
  the reset stream).
- Docs: `docs/ARCHITECTURE.md` brought up to date with the code (it still said v0.58): header minor 47, frame
  support of the 128-sample overlap, intensity stereo off since v0.61, one pass as the default, compatibility
  rules, and a longer section on the top bands (anti-collapse, SFC = Spectral Form Continuation) with a table of
  which tool fills what. New section 13, "Design decisions and the reasons behind them": what was tried instead
  and what it measured (no short blocks, no intensity stereo, window transitions, INF and AC, and more). The
  README short version names the 48 ERB bands and AC.

## v0.64.2 (2026-12-06)

- **One pass is now the default, `--exact-fbr` hits the rate.** Up to v0.64.1 the encoder always repeated its pass
  until the file was within 0.3 % of the target (1 to 3 passes, 2.5 on average). The default is now a single pass:
  it starts from a calibrated offset of the common scale and takes the size that comes out. The offset has one
  table per core (mono core with PS, hybrid, stereo core), fitted on the 24 development excerpts. `--exact-fbr` is
  the old behaviour. `--fbr` (whole-track probes plus the exact loop) is unchanged; `--fast-fbr` is still accepted
  and means the default.
  - How close one pass lands, 40 hold songs, mean deviation from the target / mean of the absolute deviation:
    16 kbit/s +4.1 % / 5.7 %, 24 +1.4 / 3.2, 32 +1.5 / 3.6, 48 +0.2 / 2.7, 64 -0.3 / 2.0, 96 -1.1 / 2.2,
    128 -1.5 / 2.8, 160 -2.4 / 3.1, 256 -1.9 / 2.3, 320 -1.0 / 1.8. Single songs are between -15 % (256 kbit/s) and
    +20 % (16 kbit/s). `--exact-fbr` on the same songs: -0.00 to -0.16 % on average.
  - Encoder speed, one thread, 6 hold songs, times real time, one pass / `--exact-fbr`: AVX2 16 kbit/s 185 / 57,
    32 164 / 77, 64 143 / 62, 96 140 / 54, 160 123 / 55, 256 108 / 59; SSE4.1 145 / 45, 130 / 59, 115 / 49,
    114 / 43, 101 / 44, 92 / 46 (Core Ultra 7 270K Plus, performance core).
  - The benchmarks keep using exact files (`--exact-fbr`), so the tables compare at the same size as before.
- **Faster decoder.** One thread, 240 s of music, times real time, v0.64.1 -> v0.64.2: AVX2 32 kbit/s 846 -> 1108,
  96 605 -> 633, 256 388 -> 398; SSE4.1 32 kbit/s 554 -> 942, 96 535 -> 573, 256 370 -> 382. All rates with
  v0.64.2, AVX2 / SSE4.1: 16 kbit/s 536 / 495, 24 485 / 452, 32 1108 / 942, 48 844 / 752, 64 782 / 697,
  96 633 / 573, 128 547 / 510, 160 488 / 460, 256 398 / 382, 320 370 / 359.
  - The noise fill (INF) was the largest single cost at low rates: 41 % of the decoding time at 32 kbit/s. The
    time-shaped fill (up to 88 kbit/s) ran a DCT-IV as a full matrix product per band group (40 to 210 coefficients
    wide). It now uses a fast DCT-IV of the next power of two (one complex FFT of half the size) and keeps the first
    coefficients. The noise is drawn 4 or 8 values at a time (the same generator, the same numbers), the hole scan
    and the energy sums are vectorised, and the level steps come from tables instead of `pow`. The fill is now
    15 % of the decoding time at 32 kbit/s (12 to 17 % from 16 to 96 kbit/s, 6 % at 256); the noise itself is
    about 6 %, the rest is reading the level symbols and per-group bookkeeping.
  - The entropy decoder keeps its two coder states in registers for the length of a frame (about 2 % at high
    rates, same output).
  - At 16 and 24 kbit/s about 70 % of the decoding time is the parametric stereo upmix; that part is unchanged.
- **The fill noise up to 88 kbit/s is a different draw.** Level, time envelope and stereo correlation are the same,
  the single noise samples are not, because the fast transform has another length than the group. Old decoder
  against new decoder on the same files, 40 hold songs, 16 to 80 kbit/s: LXP differs by -0.03 to +0.01 on average
  (single songs up to 0.25), Zimtohrli MOS by at most 0.007. From 96 kbit/s the output is the same to -153 dB.
  Not judged by ear yet. Because the encoder measures on its own decode, files up to 88 kbit/s differ slightly from
  v0.64.1 files; from 96 kbit/s `--exact-fbr` writes the same bytes as v0.64.1.
- No bitstream change (minor 47): v0.64 and v0.64.1 files decode, and older decoders of the 0.64 line read the new
  files.
- Hold vs Opus re-measured with this version (`--exact-fbr`, 40 songs, all eight rates): LXP +6.48 / +5.90 / +5.66 /
  +3.59 / +3.08 / +2.23 / +2.38 / +2.63, MOS +0.137 / +0.101 / +0.084 / +0.065 / +0.045 / +0.036 / +0.028 / +0.016.
  From 96 kbit/s the numbers are those of v0.64.1; below, the new noise draw moves them by at most 0.02 LXP and
  0.001 MOS.
- ARM: the AArch64 build with the new decoder code passes its checks under qemu again (NEON search equal to the
  scalar one, ARM decoder within 1.1e-6 of the x86 decoder). The fill uses the scalar path there.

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
- Hold vs Opus re-measured with this version, all eight rates, both codecs in one run (40 songs; LX-VOXEL has fewer
  bits than Opus on every file): LXP +6.49 / +5.89 / +5.67 / +3.59 / +3.08 / +2.23 / +2.38 / +2.63, MOS +0.137 / +0.102 / +0.085 / +0.065 / +0.045 / +0.036 / +0.028 / +0.016.
  LX-VOXEL is ahead on 39 or 40 of the 40 songs in both metrics at every rate. README and docs/BENCHMARKS.md carry
  the new table; the previous one was from v0.54.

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

- **INF, Intelligent Noise Fill.** The noise system now shapes the fill in time and in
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
  The INF trailer version 4 now also carries the time slots without TNS (below 41 kbit/s).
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
- Pipes: `-` as input or output. `lxvoxel-enc - --kbps N -o -` reads raw f32 stereo from stdin and writes the .voxel
  to stdout (statistics go to stderr); the encoder keeps the file in memory for its internal re-decodes too.
  `lxvoxel-dec - -` reads the .voxel from stdin and writes f32 to stdout. Benchmarks need no temporary files. The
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
  S channel carries no coefficients, INF for one channel). The decoder outputs L = R.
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
  reverse) could decode to noise (one test file at 48 kbit/s: SNR −23.8 dB). Cause: INF counted holes as `X == 0` on
  the float spectrum; the AVX2 build fuses the M/S reconstruction into an FMA and can leave a tiny rounding rest
  instead of 0, so the INF range decoder went out of sync.
- INF now takes the hole mask from the integer quantiser output and does its frequency test in integers.
- Bitstream: new files set a flag in the INF version byte (`| 0x80`). Old files decode bit-identically to v0.55.
  Old decoders reject only the INF trailer of new files and still decode the core.
- Cross test, each file decoded on both paths: 381 hold/dev files at 48–256 kbit/s, six whole songs at 48–256 kbit/s,
  and 249 of 250 stress files (silence, tonal, wide stereo, shifted). Largest SNR difference 0.0000 dB (v0.55 build:
  up to 47.7 dB).
- Quality unchanged: hold vs v0.55 at 48 / 64 / 96 / 128 kbit/s: LXP +0.00 / −0.00 / −0.00 / −0.01, MOS 0. vs Opus:
  LXP +5.36 / +5.02 / +3.86 / +2.91.
- Still open: the encoder crashes rarely under heavy load with two threads (access violation, about 5 in 2500 encodes
  with 23 parallel processes). Present since v0.55, not in v0.54. With one thread (`LX_THREADS=1`, bit-identical
  output) it did not occur (0 of 1152).

## v0.55 (2026-12-04)

- Encoder speed. The INF analysis decode runs in a second thread through a pipe while the encoder quantises. The
  re-transform for long overlaps runs on two threads. AVX2 path built with -O3 and isolated COMDAT copies so the linker
  keeps the AVX2 code. Fewer log/exp calls in hot loops.
- Rate loop: the first pass starts from a calibrated fine offset per rate (table in the encoder,
  `bench/rate_calib.py`). Exact-rate encoding needs 2.3–2.7 passes instead of 2.7–3.3.
- Bitstream unchanged. One and two threads give bit-identical files.
- Exact-rate encoding at 48 / 96 / 128 kbit/s: 66.6 / 77.5 / 68.3× realtime (before 24.8 / 30.6 / 27.7×). Single
  pass (research build): about 189× realtime against about 191× for Opus via ffmpeg.
- Quality on hold at 48–128 kbit/s unchanged (LXP ±0.02).

## v0.54 (2026-12-04)

- All side information except the coefficients and the INF trailer now goes through an adaptive binary range coder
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

- High-rate profile: above 144 kbit/s bands above 16.6 kHz are coded directly and INF uses 0.5 dB steps; above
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
- Bitstream changed: TNS parameters in the INF stream (INF version 4), about 0.2 kbit/s. A v0.46 decoder reads such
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

- Exact file rate: the encoder repeats the pass until core plus INF trailer land in [nominal − 0.3 %, nominal]. Before,
  48 kbit/s files were really 50.2 kbit/s, and at high rates 1–1.5 % stayed unused.
- INF (with the band energy correction, BEC) at all rates instead of only up to 80 kbit/s; from 96 kbit/s BEC only,
  no noise. Temporal envelope for the noise fill (4 segments per block) up to 88 kbit/s.
- Profile changes at 41–88 kbit/s (rate term in the trellis, low-frequency tilt from 250 Hz, transient threshold 1) and
  96–244 kbit/s; L/R stereo only with clear evidence.
- Bitstream changed: INF trailer versions 2 and 3. The decoder still reads version 1.
- Hold vs Opus (v0.45c): LXP +2.4 / +2.7 / +2.2 / +1.6 / +1.3 / +0.9 / +1.0 / +0.6, MOS −0.015 / +0.024 / +0.031 /
  +0.033 / +0.033 / +0.030 / +0.025 / +0.016.

## v0.44 (low-rate source)

- Starting point: `LX_VOXEL_v044_lowrate_src.zip` (BW64-native).
- At an honest rate it was 1 to 4.5 LXP behind Opus at 96–160 kbit/s and 0.02 to 0.14 MOS behind at 48–80 kbit/s.
- It overshot the rate at 48 kbit/s by 4.6 %, because the INF trailer was not counted.
- Hold vs Opus at 48 / 64 / 80 / 96 / 128 / 160 / 192 / 256 kbit/s: LXP +2.18 (at 50.1 kbit/s) / +1.59 (at 65.2) /
  +0.52 / −3.62 / −3.24 / −0.96 / +0.30 / +0.62.
