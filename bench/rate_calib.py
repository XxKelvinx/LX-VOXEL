"""Ein-Durchlauf-Rate des Kerns gegen sein Ziel messen (Grundlage der rho-Tabelle in src/src/FBR/rate_model.hpp).

    python -I bench/rate_calib.py BUILD TAG [--sets dev,full] [--rates 32,48,...] [--env K=V ...]
    python -I bench/rate_calib.py --report TAG [TAG2 ...]

Je Lied und Rate ein Durchlauf (LX_EXACT_RATE=0, LX_TIME=1), aus der Zeile "rate:" des Encoders: Kernziel T, Kern C,
INF E und Datei F (kbit/s). Ergebnis: bench/results/rate_calib_<TAG>.tsv. --report zeigt je Rate das geometrische
Mittel von C/T und F/nominal samt Streuung (Spanne der mittleren 80 %).
"""
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, HERE, WORK

RATES = [32, 40, 48, 56, 64, 72, 80, 96, 112, 128, 144, 160, 192, 224, 256, 320, 384, 448, 512]
RES = os.path.join(HERE, "results")


def songs(sets):
    out = []
    for s in sets:
        if s == "full":
            for i in range(6): out.append(("full", i, os.path.join(HERE, "tmp", "full", str(i), "ref.f32")))
        else:
            d = os.path.join(DATA, s)
            for k in sorted(os.listdir(d)): out.append((s, int(k), os.path.join(d, k, "ref.f32")))
    return out


def report(tags):
    for tag in tags:
        rows = [l.split("\t") for l in open(os.path.join(RES, f"rate_calib_{tag}.tsv")).read().splitlines()[1:]]
        print(f"== {tag}")
        print(f"{'Rate':>5} {'n':>3} {'Kernziel':>9} {'C/T geo':>8} {'C/T 10..90 %':>15} {'Datei/nominal':>13} {'10..90 %':>15}")
        for r in sorted({int(x[0]) for x in rows}):
            rr = [x for x in rows if int(x[0]) == r]
            ct = sorted(float(x[4]) / float(x[3]) for x in rr); fn = sorted(float(x[6]) / r for x in rr)
            g = lambda v: math.exp(sum(map(math.log, v)) / len(v))
            q = lambda v, p: v[min(len(v) - 1, int(p * len(v)))]
            print(f"{r:5d} {len(rr):3d} {sum(float(x[3]) for x in rr) / len(rr):9.2f} {g(ct):8.4f} {q(ct, .1):7.4f}..{q(ct, .9):6.4f} {g(fn):13.4f} {q(fn, .1):7.4f}..{q(fn, .9):6.4f}")


def main():
    a = sys.argv[1:]
    if a[0] == "--report": report(a[1:]); return
    build, tag = a[0], a[1]; a = a[2:]
    sets, rates, env = ["dev", "full"], RATES, {}
    while a:
        k = a.pop(0)
        if k == "--sets": sets = a.pop(0).split(",")
        elif k == "--rates": rates = [int(x) for x in a.pop(0).split(",")]
        elif k == "--env": kk, vv = a.pop(0).split("=", 1); env[kk] = vv
    envx = dict(os.environ, LX_EXACT_RATE="0", LX_TIME="1", LX_THREADS="1", **env)
    exe = os.path.join(WORK, build, "lxvoxel-enc.exe")
    tmp = os.path.join(HERE, "tmp", "ratecal", tag); os.makedirs(tmp, exist_ok=True); os.makedirs(RES, exist_ok=True)
    jobs = [(r, s) for r in rates for s in songs(sets)]
    jobs.sort(key=lambda j: j[1][0] != "full")          # lange Lieder zuerst
    pat = re.compile(r"rate: target ([\d.]+)\s+core ([\d.]+)\s+inf ([\d.]+)\s+file ([\d.]+)")

    def one(j):
        r, (sset, k, src) = j
        out = os.path.join(tmp, f"{sset}_{k}_{r}.voxel")
        p = subprocess.run([exe, src, "--kbps", str(r), "-", out], capture_output=True, text=True, env=envx)
        m = pat.search(p.stderr)
        if p.returncode != 0 or not m: return None
        try: os.remove(out)
        except OSError: pass
        return (r, sset, k) + tuple(float(x) for x in m.groups())

    workers = 12   # ganze Lieder brauchen ~0,5 GB je Lauf
    with ThreadPoolExecutor(workers) as ex: res = [x for x in ex.map(one, jobs) if x]
    with open(os.path.join(RES, f"rate_calib_{tag}.tsv"), "w") as f:
        f.write("rate\tset\tsong\ttarget\tcore\tinf\tfile\n")
        for x in sorted(res): f.write("\t".join(str(v) for v in x) + "\n")
    print(f"{len(res)} von {len(jobs)} Laeufen"); report([tag])


if __name__ == "__main__":
    main()
