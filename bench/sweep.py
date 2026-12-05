"""Runs several encoder settings and prints one compact table (differences against Opus on the chosen set).

    python -I bench/sweep.py BUILD RATES SET  tag1:K=V,K=V  tag2:K=V ...     (a tag without settings: "tag:")

Each cell: LXP difference / Zimtohrli-MOS difference x1000 / real kbit/s of the LX-VOXEL files.
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run import load, paired

import numpy as np

build, rates, sset = sys.argv[1], sys.argv[2], sys.argv[3]
specs = [a.split(":", 1) for a in sys.argv[4:]]
here = os.path.dirname(os.path.abspath(__file__))
for tag, env in specs:
    if env == "=":                       # only report an existing result
        continue
    cmd = [sys.executable, "-I", os.path.join(here, "run.py"), tag, "--build", build, "--set", sset, "--rates", rates]
    if env:
        cmd += ["--env"] + env.split(",")
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or "FEHLER" in p.stdout:
        print(tag, "FEHLER", (p.stdout + p.stderr)[-300:])
o = load("opus")
rl = [int(r) for r in rates.split(",")]
print(f"{'':22s}" + "".join(f"{r:>20d}" for r in rl))
for tag, _ in specs:
    try:
        a = load(tag)
    except FileNotFoundError:
        continue
    cells = []
    for r in rl:
        l, z = paired(a, o, "lxp", (sset,), r), paired(a, o, "zim_mos", (sset,), r)
        if l is None:
            cells.append(f"{'-':>20s}")
            continue
        real = np.mean([a[k]["real_kbps"] for k in a if k[0] == sset and k[2] == r])
        cells.append(f"{l['mean']:+6.2f}/{z['mean'] * 1000:+5.0f}/{real:6.1f}")
    print(f"{tag:22s}" + "".join(f"{c:>20s}" for c in cells))
