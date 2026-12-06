"""Encodes the test material with an LX-VOXEL build, scores it and compares with Opus.

    python -I bench/run.py TAG --build build_dir [--set dev|hold|all] [--rates 48,64] [--env KEY=VALUE ...]
                               [--base OTHER_TAG] [--keep]
    python -I bench/run.py --report TAG [--base OTHER_TAG] [--set dev]

The bit rate of an LX-VOXEL file is the size of the whole .voxel file (header, side information, extension trailer);
that of an Opus file counts only the Opus packets (see prepare.py). Results: bench/results/TAG.csv.
"""
import argparse
import csv
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, DUR, HERE, RATES, RESULTS, WORK, WORKERS, run, score_pairs, write_f32_as_wav


def load(tag):
    rows = list(csv.DictReader(open(os.path.join(RESULTS, tag + ".csv"), encoding="utf-8")))
    for r in rows:
        for k, v in r.items():
            if k not in ("set", "name", "test", "ref", "err"):
                try:
                    r[k] = float(v)
                except ValueError:
                    pass
        r["song"], r["rate"] = int(r["song"]), int(r["rate"])
    return {(r["set"], r["song"], r["rate"]): r for r in rows}


def paired(a, b, key, sets, rate):
    keys = [k for k in a if k in b and k[0] in sets and k[2] == rate]
    d = np.array([a[k][key] - b[k][key] for k in keys])
    d = d[np.isfinite(d)]
    if len(d) == 0:
        return None
    return dict(n=len(d), mean=d.mean(), se=d.std(ddof=1) / np.sqrt(len(d)) if len(d) > 1 else 0.0,
                better=int((d > 0).sum()), worse=int((d < 0).sum()), worst=d.min(),
                a=np.mean([a[k][key] for k in keys]), b=np.mean([b[k][key] for k in keys]))


def report(tag, base, sets):
    a, o = load(tag), load("opus")
    rates = sorted({k[2] for k in a if k[0] in sets})
    print(f"\n{tag} gegen Opus, Satz {'+'.join(sets)} (Differenz = {tag} minus Opus; besser/schlechter = Lieder)")
    print(" kbit/s | real LXV / Opus |  LXP LXV   Opus   Diff  +-SE   besser/schl. schlecht. |  Zim-MOS LXV  Opus    Diff  +-SE   besser/schl. | Zim-Dist LXV   Opus")
    for r in rates:
        rk = [k for k in a if k[0] in sets and k[2] == r and k in o]
        ra, ro = np.mean([a[k]["real_kbps"] for k in rk]), np.mean([o[k]["real_kbps"] for k in rk])
        l, z, zd = paired(a, o, "lxp", sets, r), paired(a, o, "zim_mos", sets, r), paired(a, o, "zim_dist", sets, r)
        print(f"   {r:4d} | {ra:7.2f} {ro:7.2f} | {l['a']:7.2f} {l['b']:6.2f} {l['mean']:+6.2f} {l['se']:5.2f}   {l['better']:3d}/{l['worse']:<3d} {l['worst']:+7.2f}   |"
              f"   {z['a']:6.3f} {z['b']:6.3f} {z['mean']:+7.3f} {z['se']:5.3f}   {z['better']:3d}/{z['worse']:<3d}  |  {zd['a']:.5f} {zd['b']:.5f}")
    if base:
        b = load(base)
        print(f"\n{tag} gegen {base}")
        print(" kbit/s | real neu / alt |  LXP neu    alt   Diff  +-SE   besser/schl. |  Zim-MOS neu   alt    Diff  +-SE   besser/schl.")
        for r in rates:
            rk = [k for k in a if k[0] in sets and k[2] == r and k in b]
            if not rk:
                continue
            ra, rb = np.mean([a[k]["real_kbps"] for k in rk]), np.mean([b[k]["real_kbps"] for k in rk])
            l, z = paired(a, b, "lxp", sets, r), paired(a, b, "zim_mos", sets, r)
            print(f"   {r:4d} | {ra:7.2f} {rb:7.2f} | {l['a']:7.2f} {l['b']:6.2f} {l['mean']:+6.2f} {l['se']:5.2f}   {l['better']:3d}/{l['worse']:<3d}  |"
                  f"   {z['a']:6.3f} {z['b']:6.3f} {z['mean']:+7.3f} {z['se']:5.3f}   {z['better']:3d}/{z['worse']:<3d}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("tag", nargs="?")
    ap.add_argument("--build")
    ap.add_argument("--set", default="dev")
    ap.add_argument("--rates", default=",".join(map(str, RATES)))
    ap.add_argument("--env", nargs="*", default=[])
    ap.add_argument("--base")
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--report")
    ap.add_argument("--opt", nargs="*", default=[], help="extra encoder options, e.g. --fbr")
    ap.add_argument("--input", default="ref.f32", help="encoder input file inside the song folder (scored against ref.wav)")
    args = ap.parse_args()
    sets = ("dev", "hold") if args.set == "all" else (args.set,)
    if args.report:
        report(args.report, args.base, sets)
        return
    rates = [int(x) for x in args.rates.split(",")]
    build = args.build if os.path.isabs(args.build) else os.path.join(WORK, args.build)
    enc, dec = os.path.join(build, "lxvoxel-enc.exe"), os.path.join(build, "lxvoxel-dec.exe")
    env = dict(os.environ)
    for kv in args.env:
        k, v = kv.split("=", 1)
        env[k] = v
    opus = load("opus")
    jobs = [(k, r) for k, r in opus.items() if k[0] in sets and k[2] in rates]
    tmp = os.path.join(HERE, "tmp", args.tag)
    os.makedirs(tmp, exist_ok=True)

    def one(job):
        (s, k, r), o = job
        base = os.path.join(tmp, f"{s}_{k:03d}_{r}")
        f32 = os.path.join(DATA, s, f"{k:03d}", args.input)
        ok, m = run([enc, f32, "--kbps", str(r), *args.opt, "-", base + ".voxel"], env)
        if ok:
            ok, m = run([dec, base + ".voxel", base + ".f32"])          # the decoder never sees the experiment settings
        row = dict(set=s, song=k, name=o["name"], rate=r, real_kbps=float("nan"), frames=0, test="",
                   ref=os.path.join(DATA, s, f"{k:03d}", "ref.wav"), err="")   # opus.csv still holds the old workspace path
        if not ok:
            row["err"] = m.replace("\n", " ")[-200:] or "Abbruch ohne Meldung"
            return row
        row["real_kbps"] = os.path.getsize(base + ".voxel") * 8 / DUR / 1000
        row["frames"] = write_f32_as_wav(base + ".f32", base + ".wav")
        os.remove(base + ".f32")
        row["test"] = base + ".wav"
        return row

    with ThreadPoolExecutor(WORKERS) as ex:
        rows = list(ex.map(one, sorted(jobs, key=lambda j: j[0])))
    bad = [r for r in rows if r["err"]]
    for r in bad[:5]:
        print("FEHLER", r["set"], r["song"], r["rate"], r["err"])
    good = [r for r in rows if not r["err"]]
    for r, s in zip(good, score_pairs([(r["test"], r["ref"]) for r in good], args.tag)):
        r.update(s)
    if not args.keep:
        for r in good:
            os.remove(r["test"])
    keys = list(good[0].keys())
    with open(os.path.join(RESULTS, args.tag + ".csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(good)
    print(f"{len(good)} Dateien, {len(bad)} Fehler; Laengen {sorted(set(r['frames'] for r in good))}")
    report(args.tag, args.base, sets)


if __name__ == "__main__":
    main()
