"""Shared helpers of the LX-VOXEL benchmark (paths, Ogg payload size, PCM I/O, scoring)."""
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import soundfile as sf

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.dirname(HERE)
DATA = os.path.join(HERE, "data")
RESULTS = os.path.join(HERE, "results")
PM = os.environ.get("LX_METRICS_DIR", os.path.join(WORK, "metrics"))   # LXP and Zimtohrli (shared with ULX-VOXEL)
LXP = os.environ.get("LX_LXP", os.path.join(PM, "LXP", "build", "lxp.exe"))
ZIM = os.environ.get("LX_ZIMTOHRLI", os.path.join(PM, "zimtohrli", "zimtohrli.exe"))
PLAYLIST = os.environ.get("LX_PLAYLIST", os.path.join(WORK, "music"))
RATES = (16, 24, 32, 40, 48, 64, 80, 96, 128, 160, 192, 256)   # 16..40 since v0.57 (mono core / parametric stereo)
DUR = 20.0
FS = 48000
WORKERS = max(1, (os.cpu_count() or 2) - 1)


def run(cmd, env=None):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=600)
    except subprocess.TimeoutExpired:
        return False, "Zeitlimit (600 s) ueberschritten"
    return p.returncode == 0, (p.stderr or p.stdout)[-400:]


def ogg_payload_bytes(path):
    """Bytes of the Opus packets in an Ogg file: all page payloads minus the two header packets (OpusHead, OpusTags)."""
    b = open(path, "rb").read()
    pos, total, pages = 0, 0, []
    while pos + 27 <= len(b) and b[pos:pos + 4] == b"OggS":
        nseg = b[pos + 26]
        lace = b[pos + 27:pos + 27 + nseg]
        size = sum(lace)
        pages.append(size)
        total += size
        pos += 27 + nseg + size
    assert pos == len(b), "trailing bytes in Ogg file"
    return total - pages[0] - pages[1]            # OpusHead and OpusTags each fill one page


def write_f32_as_wav(f32_path, wav_path, channels=2):
    x = np.fromfile(f32_path, dtype="<f4").reshape(-1, channels)
    sf.write(wav_path, x, FS, subtype="FLOAT")
    return len(x)


def score_pairs(pairs, tmp_tag):
    """pairs: list of (test_wav, ref_wav). Returns list of dicts with LXP total, part scores and Zimtohrli distance / MOS.
    LXP is not public: without lxp.exe its values are nan and only Zimtohrli is measured."""
    keep = ("lxp", "lxp_sauberheit", "lxp_details", "lxp_raum", "lxp_struktur", "lr_det_share", "lr_nmr_mean", "lr_adb", "lr_bwdiff_mean")
    if os.path.isfile(LXP):
        out = _lxp_scores(pairs, tmp_tag, keep)
    else:
        out = [{k: float("nan") for k in keep[:5]} for _ in pairs]
    return _add_zimtohrli(out, pairs)


def _lxp_scores(pairs, tmp_tag, keep):
    os.makedirs(os.path.join(HERE, "tmp"), exist_ok=True)
    pt = os.path.join(HERE, "tmp", f"pairs_{tmp_tag}.tsv")
    ot = os.path.join(HERE, "tmp", f"lxp_{tmp_tag}.tsv")
    with open(pt, "w", encoding="utf-8") as f:
        for t, r in pairs:
            f.write(f"{t}\t{r}\n")
    p = subprocess.run([LXP, "--batch", pt, "-o", ot, "--features", "-j", str(WORKERS)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-400:]
    import csv
    rows = list(csv.DictReader(open(ot, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == len(pairs)
    return [{k: float(r[k]) for k in keep if k in r and r[k] != ""} for r in rows]


def _add_zimtohrli(out, pairs):
    def zim(pair):
        q = subprocess.run([ZIM, pair[1], pair[0], "--json"], capture_output=True, text=True)
        try:
            j = json.loads(q.stdout)
            return j["distance"], j["mos"]
        except Exception:
            return float("nan"), float("nan")

    with ThreadPoolExecutor(WORKERS) as ex:
        z = list(ex.map(zim, pairs))
    for o, (d, m) in zip(out, z):
        o["zim_dist"], o["zim_mos"] = d, m
    return out
