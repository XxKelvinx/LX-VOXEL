# Benchmark scripts

These are the scripts behind the numbers in [docs/BENCHMARKS.md](../docs/BENCHMARKS.md). They are not plug-and-play:
the music isn't in the repo (for obvious reasons), you need Zimtohrli yourself, and LXP is not public.

What you need:

- Python 3 with `numpy`, `scipy` and `soundfile`
- ffmpeg with libopus (for the Opus side of the comparison)
- a folder with music (FLAC or WAV): `LX_PLAYLIST`
- Zimtohrli: `LX_ZIMTOHRLI` = path to `zimtohrli.exe`
- LXP is my own perceptual model and not public. Without it the scripts still run: they skip LXP and print `nan`
  in its columns. (`LX_LXP` = path to `lxp.exe` is how my own setup finds it.)

The usual round:

```
python -I bench/prepare.py                 # pick the dev/hold excerpts, write references and Opus files
python -I bench/run.py mytag --build build --set hold
python -I bench/run.py --report mytag
```

| Script | What it does |
|---|---|
| `common.py` | paths, rates, Ogg payload size, scoring helpers |
| `prepare.py` | picks the 20-second excerpts (fixed seed) and makes the Opus files at the exact payload rate |
| `run.py` | encodes with an LX-VOXEL build, scores it, compares with Opus and with an older run |
| `sweep.py`, `per_song.py` | compact tables, per-song differences |
| `wide_test.py` | uncorrelated and one-sided stereo, the cases where M/S tricks break |
| `silence_test.py` | digital silence between music, checks the first frames after a pause |
| `tonal_check.py` | synthetic tonal sounds (sawtooth bass, brass, bells, …) |
| `voxel_layout.py` | where the bits in a `.voxel` file go |
| `speed_check.py`, `tempo_vs_opus.py` | encoder speed against Opus |
| `rate_calib.py` | calibrates the one-pass rate offset per bitrate |

Results go to `bench/results/`, temporary files to `bench/tmp/` (both ignored by git).
