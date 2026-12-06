# LXSRC 1.0 – spektraler Audio-Resampler

Stand 2026-11-20. Reines C99, keine Fremdabhängigkeit (eigene FFT `lxfft`), Stereo-float32 interleaved.

## Prinzip
Jeder Block wird per DFT als trigonometrisches Polynom aufgefasst und auf dem Zielraster exakt neu abgetastet. Die Flanke unter Nyquist ist eine C∞-Planck-Stufe (Standard 250 Hz breit). Der äquivalente Zeitkern fällt schneller als jede Potenz; der Blockrand-Guard folgt aus der Flankenbreite. Stereo läuft in einer komplexen FFT (L = Re, R = Im). Raster sind rational ausgerichtet (p/q), also ohne Phasenrundung.

## Dateien
| Datei | Inhalt |
|---|---|
| `lxsrc.h` / `lxsrc.c` | Resampler: Streaming-API und Offline-Pfad (optional OpenMP, oder blockweise über `lxsrc_offline_range()`) |
| `lxfft.h` / `lxfft.c` | Komplexe Mixed-Radix-FFT (Stockham), Butterflies 2/3/4/5/7, generisch für andere Primfaktoren. Ohne Allokation beim Ausführen, Plan threadsicher |

Im LX-VOXEL-Repo liegen nur diese vier Dateien. Selbsttest (`test.c`) und `Makefile` gehören zum LXSRC-1.0-Paket und sind hier nicht enthalten.

## API
```c
#include "lxsrc.h"
lxsrc *s = lxsrc_create(44100, 48000, NULL);          /* NULL = Standard */
float *y = malloc(sizeof(float) * 2 * lxsrc_max_out(s, chunk));
long n = lxsrc_push(s, x, chunk, y);                   /* beliebige Chunkgröße, n fertige Frames */
...
long r = lxsrc_flush(s, y);                             /* Rest; Summe = floor(N_in * fo / fi) */
lxsrc_destroy(s);

/* Ganze Datei auf einmal, bitgleich zum Streaming: */
lxsrc_offline(44100, 48000, NULL, x, nin, y, 1 /* Threads */);
```
- Konfiguration `lxsrc_cfg`:
  - `passband_hz`: exakt bis hier. 0 = Nyquist − 250 Hz.
  - `guard_ms`: 0 = automatisch.
  - `core_out`: Frames je Block. 0 = 16384.
- **Puffergröße:** `lxsrc_flush` schreibt bis zu einem ganzen Block. Den Ausgabepuffer deshalb mindestens mit `lxsrc_max_out(s, 0)` Frames anlegen.
- **Modi:**
  - **Standard:** alles auf 0.
  - **Kurz / Live:** `passband_hz = 21000`, `core_out = 1024`. Latenz ~40 ms, im Hörband weiterhin ~150 dB.
  - **Max:** `passband_hz = fn − 40` (z. B. 22010 bei 44,1↔48). Genaueste Stufe, Vorschau ~1,4 s.

## Bauen
In LX-VOXEL baut CMake die beiden C-Dateien als eigene statische Bibliothek `lxvoxel_lxsrc` (Flags siehe „In LX-VOXEL“). Ein Makefile gibt es hier nicht.

Die Build-Varianten in den Messwerten unten stammen aus dem LXSRC-1.0-Paket:
- `fast`: `-O3 -march=native -ffast-math`, schnellste Variante für den Host.
- `det`: `-O3 -ffp-contract=off`, kein fast-math, bitgleich über Compiler und Befehlssätze.

Optional FFTW statt `lxfft`: `-DLXSRC_FFTW` plus `-lfftw3`, mit `-DLXSRC_F32` in Single. **Achtung:** FFTW steht unter GPL. In einem geschlossenen Produkt nur mit kommerzieller FFTW-Lizenz verwenden. LX-VOXEL nutzt FFTW nicht.

## Messwerte (Xeon 2,1 GHz VM, ganze Songs, Referenz = exakte bandbegrenzte Rekonstruktion)
| Richtung | Build | SNR ≤ 20 kHz | Echtzeit 1 Thread | 2 Threads |
|---|---|---:|---:|---:|
| 44,1→48 (Mr.Kitty, 259 s) | fast | 149,7 dB | 620–650× | 860–1.460× |
| 44,1→48 | det | 149,7 dB | 500–540× | 963× |
| 48→44,1 (Natori, 30 s) | fast | 150,1 dB | 761× | 1.304× |
| 48→44,1 (Natori, 30 s) | det | 150,1 dB | 313× | 641× |
| 96→48 (Sekai – spira, 179 s) | fast | – | 414× | 821× |
| 44,1→48 mit FFTW (Vergleich) | fast | 149,7 dB | 740–880× | 1.150–1.500× |

- 150 dB ist die Float32-Grenze der Ein- und Ausgabe.
- Vergleich auf denselben Songs: SoX VHQ 104–116 dB bei ~420×, Astral Quality 151 dB bei ~380×, Kaiser-FIR 150 dB 142 dB.
- Zimtohrli: MOS 4,99998–5,0, also nicht unterscheidbar.
- Streaming, Offline und 2 Threads: bitgleich.
- `det`-Build mit AVX-512 und generischer x86-64-Build: bitgleich.

## In LX-VOXEL
- **Aufruf:** `src/io/audio_input.cpp`. Die eigenen Leser des Codecs (`flac_decoder.cpp`, `wav_aiff.cpp`, auf jeder Plattform gleich) dekodieren FLAC, WAV und AIFF in der Rate und Kanalzahl der Datei (8–384 kHz, mono oder stereo). Mono wird zuerst auf beide Kanäle kopiert; jede Rate außer 48 kHz bringt LXSRC mit den Standardeinstellungen (`cfg = NULL`) auf 48 kHz. Rohes `.f32` geht nicht durch LXSRC.
- **32 Bit:** gebaut mit `-DLXSRC_F32`, also die eigene `lxfft` in float statt FFTW (laut Header ~135 dB, für den Codec genug). Die Drehfaktoren werden weiter in double berechnet und einmal gerundet. Die Messwerte oben gelten für den Double-Build.
- **Flags** (GCC/Clang): `-O3 -ffp-contract=off -fcx-limited-range -std=gnu11`, kein fast-math. `-ffp-contract=off` verhindert FMA-Kontraktion wie im `det`-Build; `-fcx-limited-range` rechnet komplexe Multiplikationen ohne die Inf/NaN-Sonderbehandlung von C99. Die Bibliothek wird ohne die Zwangs-Includes des Codecs übersetzt.
- **Threads:** statt OpenMP verteilt der Encoder die Blöcke mit `lxsrc_offline_blocks()` / `lxsrc_offline_range()` auf N−1 `std::thread`s (N = Hardware-Threads, mindestens ein Thread). Die Blöcke sind unabhängig; das Ergebnis ist bitgleich zu `lxsrc_offline()` und hängt nicht von der Threadzahl ab.
- **Speicher unter Windows:** `_aligned_malloc` / `_aligned_free`, weil MinGW und MSVC kein `aligned_alloc` haben.
- **Rationale Raten:** Die Blocklänge ist ein Vielfaches von q (fi/ggT). Für die Standardraten (44,1er- und 48er-Familie) passt das; exotische Raten mit großem q ergeben große Blöcke.

## Lizenz
Eigener Code des Projekts. Keine Fremdbibliothek enthalten.
