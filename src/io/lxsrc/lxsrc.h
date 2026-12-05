/* LXSRC – spektraler Resampler (trigonometrische Blockrekonstruktion mit Planck-Flanke).
 * Stereo-interleaved float32 I/O. Streaming mit beliebigen Chunkgrößen; Ergebnis ist
 * bitidentisch zur Offline-Verarbeitung. Mit -DLXSRC_F32 rechnet die FFT in Single
 * (schneller, ~135 dB), sonst in Double (~150 dB, Float32-Ausgabegrenze). */
#ifndef LXSRC_H
#define LXSRC_H
#ifdef __cplusplus
extern "C" {
#endif

typedef struct lxsrc lxsrc;

typedef struct {
    double passband_hz;   /* exakt bis hier; Planck-Flanke bis min(fs)/2. 0 = min(fs)/2 - 250 Hz */
    double guard_ms;      /* Blockrand-Schutz; 0 = aus Flankenbreite abgeleitet */
    long   core_out;      /* Ausgabeframes je Block (Latenz vs. Speed). 0 = 16384 */
} lxsrc_cfg;

lxsrc *lxsrc_create(long fs_in, long fs_out, const lxsrc_cfg *cfg);
void   lxsrc_destroy(lxsrc *s);
/* Schiebt nin Frames hinein, schreibt fertige Frames nach y (Platz: lxsrc_max_out). */
long   lxsrc_push(lxsrc *s, const float *x, long nin, float *y);
/* Beendet den Strom; Gesamtausgabe = floor(N_in * fs_out / fs_in). */
long   lxsrc_flush(lxsrc *s, float *y);
long   lxsrc_latency_in(const lxsrc *s);
long   lxsrc_max_out(const lxsrc *s, long nin);
/* Offline über eine ganze Datei, Blöcke auf 'threads' Threads verteilt. */
long   lxsrc_offline(long fs_in, long fs_out, const lxsrc_cfg *cfg, const float *x, long nin, float *y, int threads);
/* Offline in pieces, for callers that bring their own threads (LX-VOXEL: std::thread). The blocks are
 * independent: lxsrc_offline_range() for disjoint ranges [b0, b1) of 0 .. lxsrc_offline_blocks() may run at the
 * same time on one instance and together give exactly lxsrc_offline_frames() frames, bit-identical to
 * lxsrc_offline(). */
long   lxsrc_offline_frames(const lxsrc *s, long nin);
long   lxsrc_offline_blocks(const lxsrc *s, long nin);
void   lxsrc_offline_range(const lxsrc *s, const float *x, long nin, float *y, long b0, long b1);
#ifdef __cplusplus
}
#endif
#endif
