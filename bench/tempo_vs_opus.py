"""Kodiertempo LX-VOXEL (ein Durchlauf) gegen Opus (libopus ueber ffmpeg, complexity 10), ganze Lieder, nacheinander.

    python -I bench/tempo_vs_opus.py BUILD [--rate 48] [--songs 0,1,2,3,4,5] [--runs 3] [--env K=V ...]

Je Lied die beste Wandzeit aus --runs Laeufen, dazu die CPU-Zeit des Prozesses (Summe aller Threads). LX laeuft im
Ein-Durchlauf-Modus (LX_EXACT_RATE=0); Opus bekommt dieselbe Rohdatei (f32, 48 kHz, Stereo) ueber ffmpeg.
"""
import ctypes
import ctypes.wintypes as wt
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import FS, HERE, WORK

a = sys.argv[1:]
build = a.pop(0)
rate, songs, runs, env = 48, [0, 1, 2, 3, 4, 5], 3, {}
while a:
    k = a.pop(0)
    if k == "--rate": rate = int(a.pop(0))
    elif k == "--songs": songs = [int(x) for x in a.pop(0).split(",")]
    elif k == "--runs": runs = int(a.pop(0))
    elif k == "--env": kk, vv = a.pop(0).split("=", 1); env[kk] = vv
envx = dict(os.environ, LX_EXACT_RATE="0", **env)
odir = os.path.join(HERE, "tmp", "speed", "opusvgl"); os.makedirs(odir, exist_ok=True)
k32 = ctypes.WinDLL("kernel32")
k32.GetProcessTimes.argtypes = [wt.HANDLE] + [ctypes.POINTER(wt.FILETIME)] * 4


def run(cmd, e=None):
    t = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, env=e)
    _, err = p.communicate()
    wall = time.perf_counter() - t
    assert p.returncode == 0, err[-400:]
    c, x, kt, ut = (wt.FILETIME() for _ in range(4))
    k32.GetProcessTimes(int(p._handle), ctypes.byref(c), ctypes.byref(x), ctypes.byref(kt), ctypes.byref(ut))
    ft = lambda f: ((f.dwHighDateTime << 32) | f.dwLowDateTime) / 1e7
    return wall, ft(kt) + ft(ut)


tot = {"lx": [0.0, 0.0], "opus": [0.0, 0.0]}; dur_all = 0.0
print(f"{'Lied':>4} {'Dauer':>7} | {'LX Wand':>8} {'x Echtz':>8} {'LX CPU':>7} | {'Opus Wand':>9} {'x Echtz':>8} {'Opus CPU':>8}")
for i in songs:
    f32 = os.path.join(HERE, "tmp", "full", str(i), "ref.f32")
    dur = os.path.getsize(f32) / 8 / FS; dur_all += dur
    lx = [run([os.path.join(WORK, build, "lxvoxel-enc.exe"), f32, "--kbps", str(rate), "-", os.path.join(odir, f"{i}.voxel")], envx) for _ in range(runs)]
    op = [run(["ffmpeg", "-v", "error", "-y", "-threads", "1", "-f", "f32le", "-ar", str(FS), "-ac", "2", "-i", f32, "-c:a", "libopus",
               "-b:a", f"{rate}k", "-vbr", "on", "-compression_level", "10", "-frame_duration", "20", "-application", "audio",
               os.path.join(odir, f"{i}.opus")]) for _ in range(runs)]
    bl, bo = min(lx), min(op)
    tot["lx"][0] += bl[0]; tot["lx"][1] += bl[1]; tot["opus"][0] += bo[0]; tot["opus"][1] += bo[1]
    print(f"{i:>4} {dur:6.1f}s | {bl[0]:7.3f}s {dur / bl[0]:7.1f}x {bl[1]:6.2f}s | {bo[0]:8.3f}s {dur / bo[0]:7.1f}x {bo[1]:7.2f}s")
print(f"Gesamt: LX {dur_all / tot['lx'][0]:.1f}x Echtzeit (CPU {dur_all / tot['lx'][1]:.1f}x), "
      f"Opus {dur_all / tot['opus'][0]:.1f}x Echtzeit (CPU {dur_all / tot['opus'][1]:.1f}x)")
