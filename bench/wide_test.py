"""Stress test for stereo decisions: material that is not centre-heavy.

    python -I bench/wide_test.py BUILD RATES  name1:K=V,K=V  name2:  ...

Items (made from the dev set): "dual"  left = song A (mono), right = song B (mono), uncorrelated channels
                               "pan"   song A hard left plus song B at 30 % right
                               "wide"  the original with the side channel raised by 9 dB
Each setting is encoded and scored with LXP and Zimtohrli; no Opus comparison.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import soundfile as sf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, DUR, FS, HERE, WORK, WORKERS, score_pairs, write_f32_as_wav

build, rates = sys.argv[1], [int(r) for r in sys.argv[2].split(",")]
specs = [a.split(":", 1) for a in sys.argv[3:]]
d0 = os.path.join(DATA, "wide")
items = []
for k in range(8):
    a = sf.read(os.path.join(DATA, "dev", f"{k:03d}", "ref.wav"), dtype="float64")[0]
    b = sf.read(os.path.join(DATA, "dev", f"{k + 8:03d}", "ref.wav"), dtype="float64")[0]
    am, bm = a.mean(1), b.mean(1)
    m, s = a.mean(1), 0.5 * (a[:, 0] - a[:, 1])
    kinds = {"dual": np.stack([am, bm], 1), "pan": np.stack([am + 0.35 * bm, 0.65 * bm], 1), "wide": np.stack([m + 2.8 * s, m - 2.8 * s], 1)}
    for kind, x in kinds.items():
        d = os.path.join(d0, f"{kind}_{k}")
        os.makedirs(d, exist_ok=True)
        if not os.path.exists(os.path.join(d, "ref.f32")):
            x = x * min(1.0, 0.98 / np.abs(x).max())
            q = np.clip(np.round(x * 32768.0), -32768, 32767).astype(np.int16)
            sf.write(os.path.join(d, "ref.wav"), q, FS, subtype="PCM_16")
            (q.astype(np.float32) / 32768.0).tofile(os.path.join(d, "ref.f32"))
        items.append((kind, d))
enc, dec = os.path.join(WORK, build, "lxvoxel-enc.exe"), os.path.join(WORK, build, "lxvoxel-dec.exe")
tmp = os.path.join(HERE, "tmp", "wide")
os.makedirs(tmp, exist_ok=True)
jobs = [(name, envs, kind, d, r) for name, envs in specs for kind, d in items for r in rates]


def one(job):
    name, envs, kind, d, r = job
    env = dict(os.environ)
    for kv in filter(None, envs.split(",")):
        k, v = kv.split("=", 1)
        env[k] = v
    base = os.path.join(tmp, f"{name}_{os.path.basename(d)}_{r}")
    subprocess.run([enc, os.path.join(d, "ref.f32"), "--kbps", str(r), "-", base + ".voxel"], capture_output=True, env=env, check=True)
    subprocess.run([dec, base + ".voxel", base + ".f32"], capture_output=True, check=True)   # decoder without the experiment settings
    write_f32_as_wav(base + ".f32", base + ".wav")
    os.remove(base + ".f32")
    return base + ".wav", os.path.join(d, "ref.wav"), os.path.getsize(base + ".voxel") * 8 / DUR / 1000


with ThreadPoolExecutor(WORKERS) as ex:
    res = list(ex.map(one, jobs))
sc = score_pairs([(t, r) for t, r, _ in res], "wide")
for t, _, _ in res:
    os.remove(t)
print(f"{'':10s}" + "".join(f"{kind + ' ' + str(r):>22s}" for kind in ("dual", "pan", "wide") for r in rates) + "     (LXP / Zim-MOS / kbit/s)")
for name, _ in specs:
    cells = []
    for kind in ("dual", "pan", "wide"):
        for r in rates:
            idx = [i for i, j in enumerate(jobs) if j[0] == name and j[2] == kind and j[4] == r]
            cells.append(f"{np.mean([sc[i]['lxp'] for i in idx]):6.2f}/{np.mean([sc[i]['zim_mos'] for i in idx]):.3f}/{np.mean([res[i][2] for i in idx]):5.1f}")
    print(f"{name:10s}" + "".join(f"{c:>22s}" for c in cells))
