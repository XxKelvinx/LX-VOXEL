#!/usr/bin/env bash
set -euo pipefail
# A small deterministic PCM signal for exercising native encode/decode.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENC="${ENC:-$ROOT/build/lxvoxel-enc}"
DEC="${DEC:-$ROOT/build/lxvoxel-dec}"
PY="${PYTHON:-$(command -v python3 >/dev/null 2>&1 && python3 -c "" 2>/dev/null && echo python3 || echo python)}"
DIR="$(mktemp -d)"
trap 'rm -rf "$DIR"' EXIT
"$PY" - "$DIR/source.f32" <<'PYPCM'
import math, struct, sys
with open(sys.argv[1], 'wb') as out:
    for n in range(48000):
        l = 0.20 * math.sin(2 * math.pi * 440 * n / 48000)
        r = 0.15 * math.sin(2 * math.pi * 880 * n / 48000)
        out.write(struct.pack('ff', l, r))
PYPCM
"$ENC" "$DIR/source.f32" --kbps 160 "$DIR/reconstructed.f32" "$DIR/test.voxel"
"$DEC" "$DIR/test.voxel" "$DIR/decoded.f32"
test -s "$DIR/test.voxel"
test -s "$DIR/decoded.f32"
"$PY" - "$DIR/decoded.f32" <<'PYCHK'
import math, struct, sys
raw = open(sys.argv[1], 'rb').read()
assert len(raw) % 4 == 0 and len(raw) > 0
assert all(math.isfinite(x[0]) for x in struct.iter_unpack('f', raw)), 'nonfinite decoded sample'
print('Native encode/decode smoke test passed; decoded float samples:', len(raw)//4)
PYCHK

# WAV in (16 bit, 44.1 kHz, mono: decoded by the encoder, resampled with LXSRC), WAV out (16-bit PCM).
"$PY" - "$DIR/tone.wav" <<'PYWAV'
import math, struct, sys, wave
with wave.open(sys.argv[1], 'wb') as w:
    w.setnchannels(1); w.setsampwidth(2); w.setframerate(44100)
    w.writeframes(b''.join(struct.pack('<h', int(8000 * math.sin(2 * math.pi * 440 * n / 44100))) for n in range(44100)))
PYWAV
"$ENC" "$DIR/tone.wav" --kbps 64
"$DEC" "$DIR/tone.voxel" "$DIR/tone_decoded.wav" --bits 16
"$PY" - "$DIR/tone_decoded.wav" <<'PYCHK2'
import sys, wave
with wave.open(sys.argv[1], 'rb') as w:
    assert (w.getnchannels(), w.getsampwidth(), w.getframerate()) == (2, 2, 48000)
    assert w.getnframes() == 48000, w.getnframes()
print('WAV in, WAV out smoke test passed')
PYCHK2
