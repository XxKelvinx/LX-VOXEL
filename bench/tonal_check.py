"""Does LX-VOXEL lose against Opus where the treble is tonal?

    python -I bench/tonal_check.py corr                      64 songs: treble flatness against the lead over Opus
    python -I bench/tonal_check.py synth BUILD [RATES] [ITEMS]   synthetic items, LX-VOXEL against Opus
    python -I bench/tonal_check.py gen [ITEMS]               only write the reference files of the synthetic items

corr   Spectral flatness of the reference in 4..12 kHz (geometric / arithmetic mean of the power spectrum per frame,
       median over the frames; 0 = tonal, 1 = noise-like) per song, correlated with (LX-VOXEL - Opus) in LXP and
       Zimtohrli from the stored results of v0.48.
synth  Five 20-s items: bright sawtooth lead, bells, plucked bright strings, sustained brass-like chords (all with
       tonal partials far above 4 kHz) and, as a control, noise hi-hats over a bass. Opus is rate-matched per file as
       in prepare.py. Since v0.49 also pulse-train items (saw bass, voice-like, cello-like: low pitched tones rich in
       overtones) and a control with clicks on top of such a tone.
"""
import os
import subprocess
import sys

import numpy as np
import soundfile as sf
from scipy import signal

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DATA, DUR, FS, HERE, WORK, ogg_payload_bytes, score_pairs, write_f32_as_wav


def flatness(path, lo=4000.0, hi=12000.0):
    x = sf.read(path, dtype="float64")[0].mean(1)
    f, _, Z = signal.stft(x, FS, nperseg=2048, noverlap=1024)
    P = np.abs(Z[(f >= lo) & (f < hi)]) ** 2 + 1e-14
    fl = np.exp(np.log(P).mean(0)) / P.mean(0)
    loud = P.mean(0) > P.mean() * 1e-3
    return float(np.median(fl[loud]))


def corr():
    from run import load
    a = {**load("v048"), **load("v048_hold")}
    o = load("opus")
    songs = sorted({(k[0], k[1]) for k in a})
    fl = np.array([flatness(os.path.join(DATA, s, f"{k:03d}", "ref.wav")) for s, k in songs])
    print(f"{len(songs)} Lieder; Flachheit der Hoehen 4-12 kHz: Minimum {fl.min():.2f}, Median {np.median(fl):.2f}, Maximum {fl.max():.2f}")
    print(" kbit/s | Korrelation Flachheit mit Vorsprung: LXP   Zimtohrli | Vorsprung im tonalsten Viertel: LXP  Zim x1000 | im rauschigsten Viertel: LXP  Zim x1000")
    q1, q3 = np.quantile(fl, [0.25, 0.75])
    for r in (48, 64, 96, 128):
        dl = np.array([a[(s, k, r)]["lxp"] - o[(s, k, r)]["lxp"] for s, k in songs])
        dz = np.array([a[(s, k, r)]["zim_mos"] - o[(s, k, r)]["zim_mos"] for s, k in songs])
        print(f"   {r:4d} |                                    {np.corrcoef(fl, dl)[0, 1]:+.2f}     {np.corrcoef(fl, dz)[0, 1]:+.2f}  |"
              f"                        {dl[fl <= q1].mean():+5.2f}  {dz[fl <= q1].mean() * 1000:+5.0f}    |               {dl[fl >= q3].mean():+5.2f}  {dz[fl >= q3].mean() * 1000:+5.0f}")
    worst = np.argsort(fl)[:5]
    print(" die fuenf tonalsten:", ", ".join(f"{songs[i][0]}{songs[i][1]} ({fl[i]:.2f}; 48 kbit/s LXP {a[(*songs[i], 48)]['lxp'] - o[(*songs[i], 48)]['lxp']:+.1f}, Zim {1000 * (a[(*songs[i], 48)]['zim_mos'] - o[(*songs[i], 48)]['zim_mos']):+.0f})" for i in worst))


def items():
    rng = np.random.default_rng(7)
    n = int(DUR * FS)
    t = np.arange(n) / FS

    def saw(f0, tt, detune=0.0, kmax_hz=19000.0):
        y = np.zeros_like(tt)
        k = 1
        while k * f0 < kmax_hz:
            y += np.sin(2 * np.pi * k * f0 * (1 + detune) * tt) / k
            k += 1
        return y

    def notes(freqs, dur, fn):
        y = np.zeros((n, 2))
        pos = 0
        i = 0
        while pos < n:
            m = min(int(dur * FS), n - pos)
            tt = np.arange(m) / FS
            l, r = fn(freqs[i % len(freqs)], tt)
            y[pos:pos + m, 0], y[pos:pos + m, 1] = l, r
            pos += m
            i += 1
        return y

    mel = [392.0, 523.3, 659.3, 784.0, 587.3, 440.0, 698.5, 880.0]
    env = lambda tt, a=0.01, d=3.0: np.minimum(tt / a, 1.0) * np.exp(-d * tt)
    out = {}
    out["saegezahn_lead"] = notes(mel, 0.5, lambda f, tt: (saw(f, tt) * np.minimum(tt / 0.005, 1) * np.minimum((tt[-1] - tt) / 0.02, 1),
                                                            saw(f, tt, 0.003) * np.minimum(tt / 0.005, 1) * np.minimum((tt[-1] - tt) / 0.02, 1)))
    def bell(f, tt):
        part = [(1.0, 1.0), (2.76, 0.6), (5.40, 0.4), (8.93, 0.3), (13.3, 0.2), (18.6, 0.12)]
        l = sum(a * np.sin(2 * np.pi * f * 2 * m * tt) * np.exp(-(2 + 0.3 * m) * tt) for m, a in part if f * 2 * m < 20000)
        return l, np.roll(l, 13) * 0.8
    out["glocken"] = notes(mel, 0.4, bell)
    out["gezupft_hell"] = notes(mel, 0.25, lambda f, tt: (saw(f * 0.5, tt) * env(tt, 0.002, 9.0), saw(f * 0.5, tt, 0.002) * env(tt, 0.002, 9.0)))
    def brass(f, tt):
        vib = 1 + 0.004 * np.sin(2 * np.pi * 5.5 * tt)
        y = sum(np.sin(2 * np.pi * k * f * 0.5 * np.cumsum(vib) / FS * 1.0) / k ** 0.6 for k in range(1, 60) if k * f * 0.5 < 18000)
        e = np.minimum(tt / 0.06, 1) * np.minimum((tt[-1] - tt) / 0.05, 1)
        return y * e, np.roll(y, 20) * e * 0.9
    out["blech_akkorde"] = notes([261.6, 329.6, 392.0, 349.2], 1.25, brass)
    hat = np.zeros(n)
    for p in np.arange(0, DUR, 0.125):
        i0 = int(p * FS)
        m = min(4000, n - i0)
        hat[i0:i0 + m] += rng.standard_normal(m) * np.exp(-np.arange(m) / 600.0)
    hat = signal.sosfilt(signal.butter(4, 6000, "hp", fs=FS, output="sos"), hat)
    bass = np.sin(2 * np.pi * 55 * t) * (0.5 + 0.5 * np.sign(np.sin(2 * np.pi * 2 * t)))
    out["kontrolle_rausch_hihat"] = np.stack([0.5 * bass + 0.3 * hat, 0.5 * bass + 0.3 * np.roll(hat, 7)], 1)

    # Low pitched, overtone-rich tones are pulse trains in the time domain (v0.49: block decision).
    def saw_bass(f, tt):
        y = saw(f, tt, kmax_hz=9000.0)
        cut = 900.0 + 2600.0 * (0.5 + 0.5 * np.sin(2 * np.pi * 0.7 * tt))            # slow filter sweep
        z = np.zeros_like(y)
        for lo in range(0, len(y), 2048):                                              # piecewise constant low-pass
            sos = signal.butter(2, float(cut[lo]), "lp", fs=FS, output="sos")
            seg = signal.sosfilt(sos, y[max(0, lo - 2048):lo + 2048])
            z[lo:lo + 2048] = seg[-len(y[lo:lo + 2048]):] if lo else seg[:2048]
        e = np.minimum(tt / 0.004, 1) * np.minimum((tt[-1] - tt) / 0.02, 1)
        return z * e, np.roll(z, 9) * e
    out["saegezahn_bass"] = notes([55.0, 65.4, 49.0, 73.4], 0.5, saw_bass)

    def voice(f, tt):
        vib = 1 + 0.01 * np.sin(2 * np.pi * 5.2 * tt) * np.minimum(tt / 0.3, 1)
        ph = np.cumsum(f * vib) / FS
        y = sum(np.sin(2 * np.pi * k * ph) / k for k in range(1, 120) if k * f < 12000)   # glottal-like pulse train
        for fc, bw, g in ((700, 110, 6.0), (1200, 130, 4.0), (2600, 180, 3.0), (3400, 250, 2.0)):
            b, a = signal.iirpeak(fc, fc / bw, fs=FS)
            y = y + g * signal.lfilter(b, a, y)
        y = y + 0.02 * np.abs(y).max() * rng.standard_normal(len(y))                       # a little breath
        e = np.minimum(tt / 0.05, 1) * np.minimum((tt[-1] - tt) / 0.08, 1)
        return y * e, np.roll(y, 5) * e * 0.95
    out["stimme_pulse"] = notes([110.0, 123.5, 146.8, 98.0, 130.8], 1.0, voice)

    def cello(f, tt):
        vib = 1 + 0.006 * np.sin(2 * np.pi * 5.8 * tt) * np.minimum(tt / 0.25, 1)
        ph = np.cumsum(f * vib) / FS
        y = sum(np.sin(2 * np.pi * k * ph + 0.3 * k) / k for k in range(1, 100) if k * f < 8000)
        b, a = signal.iirpeak(280, 2.0, fs=FS)
        y = y + 2.0 * signal.lfilter(b, a, y)
        e = np.minimum(tt / 0.08, 1) * np.minimum((tt[-1] - tt) / 0.1, 1)
        return y * e, np.roll(y, 31) * e * 0.85
    out["cello_saege"] = notes([98.0, 130.8, 146.8, 110.0], 1.5, cello)

    # Control: real attacks on top of a pulse-train tone must keep their time resolution.
    tone = notes([261.6, 329.6, 392.0, 349.2], 1.25, brass)
    tone = tone / np.abs(tone).max()
    clicks = np.zeros(n)
    for j, p0 in enumerate(np.arange(0.21, DUR - 0.1, 0.37)):
        i0 = int(p0 * FS)
        clicks[i0:i0 + 96] += (1.6 if j % 2 == 0 else 0.6) * rng.standard_normal(96) * np.exp(-np.arange(96) / 20.0)
    out["kontrolle_klicks_ueber_ton"] = tone * 0.5 + np.stack([clicks, np.roll(clicks, 3)], 1) * 0.5
    for k in out:
        out[k] = out[k] / np.abs(out[k]).max() * 0.5
    return out


def synth(build, rates, only=None, encode=True):
    d0 = os.path.join(DATA, "tonal")
    tmp = os.path.join(HERE, "tmp", "tonal")
    os.makedirs(tmp, exist_ok=True)
    enc, dec = os.path.join(WORK, build, "lxvoxel-enc.exe"), os.path.join(WORK, build, "lxvoxel-dec.exe")
    pairs, meta = [], []
    for name, x in items().items():
        if only and name not in only:
            continue
        d = os.path.join(d0, name)
        os.makedirs(d, exist_ok=True)
        ref = os.path.join(d, "ref.wav")
        q = np.clip(np.round(x * 32768.0), -32768, 32767).astype(np.int16)
        sf.write(ref, q, FS, subtype="PCM_16")
        (q.astype(np.float32) / 32768.0).tofile(os.path.join(d, "ref.f32"))
        if not encode:
            print("geschrieben:", d)
            continue
        fl = flatness(ref)
        for r in rates:
            base = os.path.join(tmp, f"{name}_{r}")
            subprocess.run([enc, os.path.join(d, "ref.f32"), "--kbps", str(r), "-", base + ".voxel"], capture_output=True, check=True, timeout=600)
            subprocess.run([dec, base + ".voxel", base + ".f32"], capture_output=True, check=True, timeout=600)
            write_f32_as_wav(base + ".f32", base + "_lx.wav")
            os.remove(base + ".f32")
            lo, hi, req, real = None, None, float(r), 0.0
            for _ in range(12):
                subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", ref, "-c:a", "libopus", "-b:a", f"{req:.3f}k", "-vbr", "on", "-compression_level", "10",
                                "-application", "audio", "-frame_duration", "20", "-map_metadata", "-1", base + ".opus"], check=True)
                real = ogg_payload_bytes(base + ".opus") * 8 / DUR / 1000
                if r <= real <= r * 1.01:
                    break
                if real < r:
                    lo = req
                else:
                    hi = req
                req = min(500.0, req * r / real) if (lo is None or hi is None) else 0.5 * (lo + hi)
            subprocess.run(["ffmpeg", "-v", "error", "-y", "-i", base + ".opus", "-ar", str(FS), "-ac", "2", "-c:a", "pcm_f32le", base + "_op.wav"], check=True)
            pairs += [(base + "_lx.wav", ref), (base + "_op.wav", ref)]
            meta.append((name, r, fl, os.path.getsize(base + ".voxel") * 8 / DUR / 1000, real))
    sc = score_pairs(pairs, "tonal")
    print("Stueck (Flachheit 4-12 kHz)        kbit/s  real LX / Opus |  LXP LX   Opus   Diff |  Zim-MOS LX   Opus    Diff")
    for i, (name, r, fl, kl, ko) in enumerate(meta):
        a, b = sc[2 * i], sc[2 * i + 1]
        print(f"  {name:24s} ({fl:.2f})   {r:4d}   {kl:5.1f} {ko:5.1f}  | {a['lxp']:6.2f} {b['lxp']:6.2f} {a['lxp'] - b['lxp']:+6.2f} |   {a['zim_mos']:.3f}  {b['zim_mos']:.3f}  {a['zim_mos'] - b['zim_mos']:+.3f}")
    for p, _ in pairs:
        os.remove(p)


if __name__ == "__main__":
    if sys.argv[1] == "corr":
        corr()
    elif sys.argv[1] == "gen":                         # only write the reference files
        synth("", [], sys.argv[2].split(",") if len(sys.argv) > 2 else None, encode=False)
    else:
        synth(sys.argv[2], [int(r) for r in sys.argv[3].split(",")] if len(sys.argv) > 3 else [48, 64, 96],
              sys.argv[4].split(",") if len(sys.argv) > 4 else None)
