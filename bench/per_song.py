"""Per-song difference between two result tags (which songs move, worst and best cases).

    python -I bench/per_song.py TAG BASE [SET] [RATES]
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run import load

tag, base = sys.argv[1], sys.argv[2]
sset = sys.argv[3] if len(sys.argv) > 3 else "dev"
a, b = load(tag), load(base)
rates = [str(r) for r in sys.argv[4].split(",")] if len(sys.argv) > 4 else sorted({k[2] for k in a}, key=int)
for r in rates:
    rows = []
    for k in a:
        if k[0] != sset or str(k[2]) != str(r) or k not in b:
            continue
        rows.append((float(a[k]["lxp"]) - float(b[k]["lxp"]), float(a[k]["zim_mos"]) - float(b[k]["zim_mos"]),
                     float(a[k]["lxp_sauberheit"]) - float(b[k]["lxp_sauberheit"]), k[1], a[k]["name"]))
    if not rows:
        continue
    rows.sort()
    n = len(rows)
    print(f"{r} kbit/s, {n} Lieder: LXP Mittel {sum(x[0] for x in rows) / n:+.2f}, Zim {sum(x[1] for x in rows) / n * 1000:+.1f} mMOS, "
          f"unveraendert {sum(1 for x in rows if x[0] == 0 and x[1] == 0)}, LXP schlechter um >0,3: {sum(1 for x in rows if x[0] < -0.3)}, "
          f"Zim schlechter um >10 mMOS: {sum(1 for x in rows if x[1] < -0.010)}")
    for x in rows[:3] + rows[-3:]:
        print(f"    LXP {x[0]:+6.2f}  Zim {x[1] * 1000:+7.1f}  Sauberkeit {x[2]:+6.2f}   {x[3]:>3} {x[4][:50]}")
