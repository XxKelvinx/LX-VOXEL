"""Builds the test material and the Opus baseline.

    python -I bench/prepare.py            (run from the workspace folder)
    python -I bench/prepare.py --rates 16,24,32,40   (only these Opus rates; their rows in opus.csv are replaced)

Songs      drawn with a fixed seed from the playlist: set "dev" (24 songs, for tuning) and set "hold" (40 other songs,
           only for the final check). 20 s from a seeded position between 25 % and 65 % of the song.
Reference  48 kHz / 16 bit stereo WAV (TPDF dither when the source is not 16 bit / 48 kHz) and the same samples as
           float32 (.f32) for the LX-VOXEL encoder. Both codecs get the same samples.
Opus       libopus through ffmpeg: VBR, complexity 10, 20 ms frames, application audio. The requested bit rate is
           adjusted per file until the Opus packets alone (without Ogg container) carry at least the nominal rate and
           at most 1 % more. Decoded with ffmpeg to float WAV.
Output     bench/data/<set>/<nnn>/..., bench/data/songs.csv, bench/results/opus.csv (scores of the Opus files)
"""
import csv
import glob
import os
import sys
from multiprocessing import Pool

import numpy as np
import soundfile as sf
from scipy import signal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, DUR, FS, PLAYLIST, RATES, RESULTS, WORKERS, ogg_payload_bytes, run, score_pairs

SETS = (("dev", 24), ("hold", 40))


def pick():
    files = sorted(glob.glob(os.path.join(PLAYLIST, "**", "*.flac"), recursive=True))
    files = [f.replace("\\", "/") for f in files if "/Codec Test/" not in f.replace("\\", "/")]
    rng = np.random.default_rng(20261130)
    order = rng.permutation(len(files))
    jobs, pos = [], 0
    for name, n in SETS:
        k = 0
        while k < n:
            f = files[order[pos]]
            pos += 1
            try:
                info = sf.info(f)
            except Exception:
                continue
            if info.frames / info.samplerate < 60 or info.channels < 2:
                continue
            jobs.append((name, k, f, float(rng.uniform(0.25, 0.65))))
            k += 1
    return jobs


def opus_encode(ref, out, kbps, vbr="on"):
    return run(["ffmpeg", "-v", "error", "-y", "-i", ref, "-c:a", "libopus", "-b:a", f"{kbps:.3f}k", "-vbr", vbr,
                "-compression_level", "10", "-application", "audio", "-frame_duration", "20", "-map_metadata", "-1", out])


def prepare(job):
    name, k, path, frac, rates = job
    d = os.path.join(DATA, name, f"{k:03d}")
    os.makedirs(d, exist_ok=True)
    ref = os.path.join(d, "ref.wav")
    if not os.path.exists(ref):
        info = sf.info(path)
        n = int(DUR * info.samplerate)
        st = max(0, min(int(frac * info.frames), info.frames - n))
        x = sf.read(path, start=st, frames=n, dtype="float64", always_2d=True)[0].T[:2]
        if info.samplerate != FS:
            x = signal.resample_poly(x, FS, info.samplerate, axis=1)
        x = x[:, :int(DUR * FS)]
        x = x * min(1.0, 0.98 / max(np.abs(x).max(), 1e-9))
        if info.subtype != "PCM_16" or info.samplerate != FS:
            rng = np.random.default_rng(700 + k)
            x = x + (rng.random(x.shape) - rng.random(x.shape)) / 32768.0
        q = np.clip(np.round(x * 32768.0), -32768, 32767).astype(np.int16).T
        sf.write(ref, q, FS, subtype="PCM_16")
        (q.astype(np.float32) / 32768.0).tofile(os.path.join(d, "ref.f32"))
    rows = []
    for r in rates:
        o, w = os.path.join(d, f"opus_{r}.opus"), os.path.join(d, f"opus_{r}.wav")
        done = os.path.exists(o) and os.path.getsize(o) > 0 and r <= ogg_payload_bytes(o) * 8 / DUR / 1000 <= r * 1.01
        if not done:
            if os.path.exists(w):
                os.remove(w)
            lo, hi, req, best = None, None, float(r), None
            for _ in range(12):                       # payload rate in [nominal, nominal * 1.01]
                ok, m = opus_encode(ref, o, req)
                assert ok, m
                real = ogg_payload_bytes(o) * 8 / DUR / 1000
                if r <= real <= r * 1.01:
                    best = req
                    break
                if real < r:
                    lo = req
                else:
                    hi = req
                req = min(500.0, req * r / real) if (lo is None or hi is None) else 0.5 * (lo + hi)
                if hi is None and lo is not None and lo >= 500.0:
                    break
            if best is None and hi is not None:       # no request lands in the window: smallest request at or above nominal
                ok, m = opus_encode(ref, o, hi)
                assert ok, m
            elif best is None:                        # VBR never reaches the nominal rate on this material: constant bit rate
                ok, m = opus_encode(ref, o, float(r), "off")
                assert ok, m
        if not os.path.exists(w):
            ok, m = run(["ffmpeg", "-v", "error", "-y", "-i", o, "-ar", str(FS), "-ac", "2", "-c:a", "pcm_f32le", w])
            assert ok, m
        n = sf.info(w).frames
        rows.append(dict(set=name, song=k, name=os.path.basename(path), rate=r, real_kbps=ogg_payload_bytes(o) * 8 / DUR / 1000,
                         file_kbps=os.path.getsize(o) * 8 / DUR / 1000, frames=n, test=w, ref=ref))
    return rows


if __name__ == "__main__":
    only = None
    if len(sys.argv) > 2 and sys.argv[1] == "--rates":
        only = tuple(int(x) for x in sys.argv[2].split(","))
    rates = only or RATES
    jobs = [j + (rates,) for j in pick()]
    os.makedirs(DATA, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(DATA, "songs.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["set", "song", "path", "position"])
        w.writerows([j[:4] for j in jobs])
    with Pool(WORKERS) as pool:
        rows = [r for part in pool.map(prepare, jobs) for r in part]
    scores = score_pairs([(r["test"], r["ref"]) for r in rows], "opus")
    for r, s in zip(rows, scores):
        r.update(s)
    keys = list(rows[0].keys())
    old = []
    if only and os.path.exists(os.path.join(RESULTS, "opus.csv")):   # keep the rows of the other rates
        old = [r for r in csv.DictReader(open(os.path.join(RESULTS, "opus.csv"), encoding="utf-8")) if int(r["rate"]) not in only]
    with open(os.path.join(RESULTS, "opus.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(old)
        w.writerows(rows)
    for r in rows:                                    # the decoded Opus files are only needed for scoring
        os.remove(r["test"])
    for name, _ in SETS:
        print(name)
        for r in rates:
            sel = [x for x in rows if x["set"] == name and x["rate"] == r]
            print(f"  {r:3d} kbit/s: Opus real {np.mean([x['real_kbps'] for x in sel]):7.2f} (max {max(x['real_kbps'] for x in sel):7.2f}), "
                  f"LXP {np.mean([x['lxp'] for x in sel]):6.2f}, Zimtohrli {np.mean([x['zim_dist'] for x in sel]):.5f} / MOS {np.mean([x['zim_mos'] for x in sel]):.3f}, "
                  f"frames {set(x['frames'] for x in sel)}")
