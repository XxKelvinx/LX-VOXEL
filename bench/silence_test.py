"""Digital silence: music with gaps, an attack after silence, pure silence. Checks level, attack fidelity and both metrics.

    python -I bench/silence_test.py RATES BUILD [BUILD ...]

Items: "luecke_k"  dev song k with 0.25 s of digital silence every 1.5 s (hard cut, as after a stop or before a drop)
       "intro"     2 s of digital silence, then dev song 0 from its start
       "stille"    20 s of digital silence
Reported per build and rate: LXP and Zimtohrli (mean over the gap items and the intro), the signal-to-noise ratio in the
first 1024 samples after each gap (the attack after silence), the largest output sample and the level inside the gaps.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import soundfile as sf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, DUR, FS, HERE, WORK, WORKERS, score_pairs, write_f32_as_wav

rates = [int(r) for r in sys.argv[1].split(",")]
builds = sys.argv[2:]
d0 = os.path.join(DATA, "silence")
n = int(DUR * FS)
items = {}
gap_on = np.ones(n, bool)
starts = []
for g in np.arange(1.0, DUR - 0.5, 1.5):
    i0 = int(g * FS)
    gap_on[i0:i0 + int(0.25 * FS)] = False
    starts.append(i0 + int(0.25 * FS))
for k in range(6):
    a = sf.read(os.path.join(DATA, "dev", f"{k:03d}", "ref.wav"), dtype="float64")[0][:n]
    items[f"luecke_{k}"] = (a * gap_on[:, None], starts)
a = sf.read(os.path.join(DATA, "dev", "000", "ref.wav"), dtype="float64")[0][:n]
items["intro"] = (np.concatenate([np.zeros((2 * FS, 2)), a[:n - 2 * FS]]), [2 * FS])
items["stille"] = (np.zeros((n, 2)), [])
for name, (x, _) in items.items():
    d = os.path.join(d0, name)
    os.makedirs(d, exist_ok=True)
    q = np.clip(np.round(x * 32768.0), -32768, 32767).astype(np.int16)
    sf.write(os.path.join(d, "ref.wav"), q, FS, subtype="PCM_16")
    (q.astype(np.float32) / 32768.0).tofile(os.path.join(d, "ref.f32"))
tmp = os.path.join(HERE, "tmp", "silence")
os.makedirs(tmp, exist_ok=True)
jobs = [(b, name, r) for b in builds for name in items for r in rates]


def one(job):
    b, name, r = job
    d = os.path.join(d0, name)
    base = os.path.join(tmp, f"{os.path.basename(b)}_{name}_{r}")
    p = subprocess.run([os.path.join(WORK, b, "lxvoxel-enc.exe"), os.path.join(d, "ref.f32"), "--kbps", str(r), "-", base + ".voxel"], capture_output=True, text=True, timeout=900)
    if p.returncode != 0:
        return None
    p = subprocess.run([os.path.join(WORK, b, "lxvoxel-dec.exe"), base + ".voxel", base + ".f32"], capture_output=True, text=True, timeout=900)
    if p.returncode != 0:
        return None
    ref = np.fromfile(os.path.join(d, "ref.f32"), np.float32).reshape(-1, 2).astype(np.float64)
    dec = np.fromfile(base + ".f32", np.float32).reshape(-1, 2).astype(np.float64)
    m = min(len(ref), len(dec))
    ref, dec = ref[:m], dec[:m]
    st = items[name][1]
    num = sum((ref[s:s + 1024] ** 2).sum() for s in st)
    den = sum(((ref[s:s + 1024] - dec[s:s + 1024]) ** 2).sum() for s in st)
    quiet = np.abs(ref).sum(1) == 0
    quiet[1:] &= quiet[:-1]
    inner = np.convolve(quiet.astype(float), np.ones(4097), "same") > 4096.5          # at least 2048 samples from any signal
    write_f32_as_wav(base + ".f32", base + ".wav")
    os.remove(base + ".f32")
    return dict(wav=base + ".wav", ref=os.path.join(d, "ref.wav"), peak=float(np.abs(dec).max()), att=10 * np.log10((num + 1e-30) / (den + 1e-30)) if st else None,
                gap=10 * np.log10((dec[inner] ** 2).mean() + 1e-30) if inner.any() else None)


with ThreadPoolExecutor(WORKERS) as ex:
    res = list(ex.map(one, jobs))
ok = [(j, r) for j, r in zip(jobs, res) if r is not None and j[1] != "stille"]
sc = score_pairs([(r["wav"], r["ref"]) for _, r in ok], "silence")
for (j, r), s in zip(ok, sc):
    r.update(lxp=s["lxp"], zim=s["zim_mos"])
print("Build          kbit/s |   LXP   Zim-MOS | SNR im Einsatz nach Stille | groesster Ausgangswert | Pegel in den Luecken")
for b in builds:
    for rt in rates:
        rr = [(j, r) for j, r in zip(jobs, res) if j[0] == b and j[2] == rt]
        fail = [j[1] for j, r in rr if r is None]
        good = [r for j, r in rr if r is not None]
        mus = [r for j, r in rr if r is not None and j[1] != "stille"]
        gaps = [r["gap"] for r in good if r["gap"] is not None]
        print(f"{b:14s} {rt:5d}  | {np.mean([r['lxp'] for r in mus]):6.2f}  {np.mean([r['zim'] for r in mus]):.3f}  | {np.mean([r['att'] for r in mus]):18.1f} dB     | {max(r['peak'] for r in good):14.3f}         | {max(gaps):8.1f} dB"
              + (f"   FEHLER: {fail}" if fail else ""))
for _, r in ok:
    os.remove(r["wav"])
