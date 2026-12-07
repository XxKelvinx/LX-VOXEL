"""Where do the bits of a .voxel file go? Sizes of the streams, read from the container (lxv/src/bitstream/format.hpp).

    python -I bench/voxel_layout.py FILE.voxel [FILE.voxel ...]

Per file: share of the file and kbit/s of
  kopf        file header (56 bytes)
  sf-kopf     superframe headers (payload size, stream sizes; bit packed + ULEB128)
  steuer      "side": control byte and packed intensity-stereo angles per frame, plus escaped magnitudes (raw, not
              entropy coded; the two cannot be told apart from the container, escapes are rare)
  block       block-size / overlap bit planes (raw)
  sfc         bit-packed payload: SGC / SFC gains and flags (Rice codes, not adaptive)
  schritt     step codes of the bands (rANS) and their escapes
  lr          L/R step ratios (rANS) and their escapes
  klasse      coefficient classes (rANS)
  betrag      coefficient magnitudes / TCQ indices (rANS)
  anhang      everything after the audio part: INF trailer (band energy correction, noise-fill levels, TNS), metadata;
              for a v0.65 container everything but header and superframes (INF, PS, tags, covers, packet headers),
              first track only

Files with adaptive side information (header flag 0x0200, lxv/src/ext/sidecoder.hpp) have one range-coded stream per
superframe in place of steuer, block and sfc:
  seite       control fields, block sizes, intensity angles, SGC, SFC, anti-collapse gains, sizes of the other streams
Their superframe header holds only the payload size and the size of that stream; the sizes of schritt and lr are the
first symbols of the stream and are decoded here with the same adaptive model as in the decoder.
With flag 0x0400 the step codes and L/R ratios are part of seite as well; schritt and lr then only show their escapes.
(The encoder of a research build prints the cost per field class of seite with LX_SIDE_STATS=1.)
"""
import struct
import sys

HDR = struct.Struct("<IHHIIHHQIHHf4I")

LIMIT = 60  # lx_side::LIMIT
RECIP = [(2 * 65536) // (2 * n + 3) for n in range(LIMIT + 3)]


class SizeModel:
    """The part of lx_side::State that codes the stream sizes; it persists over the superframes."""

    def __init__(self):
        self.cls = [[[32768, 0] for _ in range(32)] for _ in range(5)]
        self.raw = [[32768, 0] for _ in range(3)]


class RangeDec:
    """lx_side::Dec: LZMA binary range decoder, zeros past the end of the stream."""

    def __init__(self, data, pos, end):
        self.d, self.p, self.e, self.range, self.code = data, pos, end, 0xFFFFFFFF, 0
        for _ in range(4):
            self.code = (self.code << 8) | self.next()

    def next(self):
        if self.p < self.e:
            self.p += 1
            return self.d[self.p - 1]
        return 0

    def norm(self):
        while self.range < (1 << 24):
            self.range = (self.range << 8) & 0xFFFFFFFF
            self.code = ((self.code << 8) | self.next()) & 0xFFFFFFFF

    def bit(self, pr):
        bound = (self.range >> 12) * min(4095, max(1, pr[0] >> 4))
        r = RECIP[pr[1]]
        if self.code < bound:
            self.range, b = bound, 0
            pr[0] += ((65536 - pr[0]) * r) >> 16
        else:
            self.code -= bound
            self.range -= bound
            b = 1
            pr[0] -= (pr[0] * r) >> 16
        if pr[1] < LIMIT:
            pr[1] += 1
        self.norm()
        return b

    def raw(self):
        self.range >>= 1
        b = 0
        if self.code >= self.range:
            self.code -= self.range
            b = 1
        self.norm()
        return b

    def size(self, tree):
        m = 1
        for _ in range(5):
            m = (m << 1) | self.bit(tree[m])
        n = m - 32
        if n <= 1:
            return n
        v = 1
        for _ in range(n - 1):
            v = (v << 1) | self.raw()
        return v


def lx_stream(d):
    """Header + superframes of the first track of a v0.65 container (packets "VOXL"), else the file itself."""
    if d[:4] != b"VOXL":
        return d
    hdr, frames, p = None, [], 0
    while p + 20 <= len(d):
        typ, n = d[p + 4], struct.unpack_from("<I", d, p + 8)[0]
        pay = d[p + 16:p + 16 + n]
        if typ == 2:                      # TRACK: the LX header is in its setup, as u32 56 + "VOX\0..."
            if hdr is not None:
                break                     # only the first track
            k = pay.find(struct.pack("<I", 56) + b"VOX\0")
            hdr = pay[k + 4:k + 60]
        elif typ == 4 and hdr is not None:
            frames.append(pay)
        p += 20 + n
    return hdr + b"".join(frames)


def layout(path):
    whole = open(path, "rb").read()
    d = lx_stream(whole)   # for a container, anhang = everything but header and superframes
    h = HDR.unpack_from(d, 0)
    flags, ns, frames, sff = h[6], h[7], h[8], h[10]
    pos = h[3]
    out = dict.fromkeys(["kopf", "sf-kopf", "steuer", "block", "sfc", "seite", "schritt", "lr", "klasse", "betrag", "anhang"], 0)
    adaptive, steps, model = bool(flags & 0x0200), bool(flags & 0x0400), SizeModel()
    out["kopf"] = pos
    left = frames
    planes = 2 if flags & 0x0100 else 1
    while left > 0:
        nf = min(sff, left)
        left -= nf
        acc, bits, p = 0, 0, pos

        def get(n):
            nonlocal acc, bits, p
            while bits < n:
                acc |= d[p] << bits
                p += 1
                bits += 8
            v = acc & ((1 << n) - 1)
            acc >>= n
            bits -= n
            return v

        def uleb():
            v, sh = 0, 0
            while True:
                b = get(8)
                v |= (b & 0x7F) << sh
                sh += 7
                if not b & 0x80:
                    return v

        payload = get(17)
        if adaptive:
            n = get(4)
            side = n if n <= 1 else (1 << (n - 1)) | get(n - 1)
            out["sf-kopf"] += p - pos
            rc = RangeDec(d, p, p + side)
            s_r, lr_r = (0, 0) if steps else (rc.size(model.cls[0]), rc.size(model.cls[1]))
            raw = [rc.size(model.cls[2 + i]) if rc.bit(model.raw[i]) else 0 for i in range(3)]
            rest = payload - (side + s_r + lr_r + sum(raw))
            assert rest >= 0, (path, rest)
            out["seite"] += side
            out["schritt"] += s_r + raw[0]
            out["lr"] += lr_r + raw[1]
            out["betrag"] += rest
            pos = p + payload
            continue
        get(3)
        sfc, s_r, lr_r, c_r, m_r, s_raw, lr_raw = [uleb() for _ in range(7)]
        out["sf-kopf"] += p - pos
        blk = planes * ((nf + 7) // 8)
        rest = payload - (blk + sfc + s_r + lr_r + c_r + m_r + s_raw + lr_raw)
        assert rest >= 0, (path, rest)
        out["steuer"] += rest
        out["block"] += blk
        out["sfc"] += sfc
        out["schritt"] += s_r + s_raw
        out["lr"] += lr_r + lr_raw
        out["klasse"] += c_r
        out["betrag"] += m_r
        pos = p + payload
    out["anhang"] = len(whole) - pos
    return out, len(whole), ns / 48000.0, frames


if __name__ == "__main__":
    tot = None
    for f in sys.argv[1:]:
        o, n, dur, frames = layout(f)
        k = n * 8 / dur / 1000
        print(f"{f}: {n} Bytes, {k:.2f} kbit/s, {frames} Bloecke")
        for a, b in o.items():
            print(f"   {a:8s} {100.0 * b / n:6.2f} %  {b * 8 / dur / 1000:7.3f} kbit/s  {b * 8 / frames:8.1f} Bit/Block")
