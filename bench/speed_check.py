"""Tempo und Bitgleichheit eines Encoder-Builds gegen einen Referenz-Build (ganze Lieder, nacheinander).

    python -I bench/speed_check.py BUILD [REFBUILD] [--rates 48] [--songs 0,1,2,3,4,5] [--exact] [--env K=V ...]

Ohne --exact: ein Durchlauf (LX_EXACT_RATE=0). Gibt je Lied Zeit, Echtzeitfaktor, Rate und ob die .voxel-Datei mit der
des Referenz-Builds bitgleich ist; die Referenz-Dateien werden einmal erzeugt und unter bench/tmp/speed/<ref>/ abgelegt.
Der Decoder des Builds wird ebenfalls gegen den Referenz-Decoder verglichen (PCM bitgleich).
"""
import hashlib
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import FS, HERE, WORK

a = sys.argv[1:]
build = a.pop(0)
ref = a.pop(0) if a and not a[0].startswith("--") else "build/build_v054s"
rates, songs, exact, env = [48], [0, 1, 2, 3, 4, 5], False, {}
while a:
    k = a.pop(0)
    if k == "--rates": rates = [int(x) for x in a.pop(0).split(",")]
    elif k == "--songs": songs = [int(x) for x in a.pop(0).split(",")]
    elif k == "--exact": exact = True
    elif k == "--env": kk, vv = a.pop(0).split("=", 1); env[kk] = vv
envx = dict(os.environ, **env)
if not exact: envx["LX_EXACT_RATE"] = "0"
envr = dict(os.environ)
if not exact: envr["LX_EXACT_RATE"] = "0"
tag = "exact" if exact else "one"
rdir = os.path.join(HERE, "tmp", "speed", os.path.basename(ref.rstrip("/\\")) + "_" + tag)
odir = os.path.join(HERE, "tmp", "speed", "test")
os.makedirs(rdir, exist_ok=True); os.makedirs(odir, exist_ok=True)
md5 = lambda f: hashlib.md5(open(f, "rb").read()).hexdigest()


def enc(b, f32, r, out, e):
    t = time.perf_counter()
    p = subprocess.run([os.path.join(WORK, b, "lxvoxel-enc.exe"), f32, "--kbps", str(r), "-", out], capture_output=True, text=True, env=e)
    assert p.returncode == 0, (p.stderr or p.stdout)[-400:]
    return time.perf_counter() - t


tot_t = tot_d = 0.0; same = 0; n = 0
for r in rates:
    for i in songs:
        f32 = os.path.join(HERE, "tmp", "full", str(i), "ref.f32")
        dur = os.path.getsize(f32) / 8 / FS
        rv = os.path.join(rdir, f"{i}_{r}.voxel")
        if not os.path.exists(rv): enc(ref, f32, r, rv, envr)
        ov = os.path.join(odir, f"{i}_{r}.voxel")
        t = min(enc(build, f32, r, ov, envx) for _ in range(2))
        kb = os.path.getsize(ov) * 8 / dur / 1000
        eq = md5(ov) == md5(rv)
        same += eq; n += 1; tot_t += t; tot_d += dur
        print(f"Lied {i} {r:3d} kbit/s: {t:6.3f} s = {dur / t:6.1f}x Echtzeit, Datei {kb:7.2f} kbit/s, {'bitgleich' if eq else 'ANDERS'}")
print(f"Gesamt: {tot_d / tot_t:.1f}x Echtzeit, {same}/{n} bitgleich")
# Decoder: PCM des Test-Decoders gegen Referenz-Decoder auf der ersten Testdatei
v = os.path.join(odir, f"{songs[0]}_{rates[0]}.voxel")
outs = []
for b in (build, ref):
    o = os.path.join(odir, f"dec_{os.path.basename(b.rstrip('/'))}.f32")
    t = time.perf_counter()
    subprocess.run([os.path.join(WORK, b, "lxvoxel-dec.exe"), v, o], capture_output=True, check=True)
    outs.append((md5(o), time.perf_counter() - t))
print(f"Decoder: {'bitgleich' if outs[0][0] == outs[1][0] else 'ANDERS'}, Zeit {outs[0][1]:.3f} s gegen {outs[1][1]:.3f} s")
