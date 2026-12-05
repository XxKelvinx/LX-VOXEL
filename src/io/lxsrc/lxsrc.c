/* LXSRC – spektraler Resampler. Siehe lxsrc.h.
 *
 * Mathematik je Block (Raster rational ausgerichtet, p/q = fs_out/fs_in):
 *   z[i]   = w[i] * (L[i] + j R[i])                    i < Nin   (Stereo als eine komplexe Folge)
 *   Z      = DFT_Nin(z)
 *   Y[k]   = H(|k|) * Z[k]  für |k| < K,  sonst 0      (Nyquist-Bin exakt 0)
 *   y      = IDFT_Nout(Y) / Nin                          (1/Nin in w eingerechnet)
 * Die Abbildung ist reell-linear, also bleiben Re (links) und Im (rechts) getrennt.
 * H = Planck-Stufe zwischen fp und fn = min(fs)/2 ist C-unendlich, der äquivalente Zeitkern
 * fällt schneller als jede Potenz. Der Guard muss nur dessen wirksame Länge abdecken.
 * w = 1 im Kern und in der inneren Guardhälfte, Hann-Flanke nur in der äußeren Hälfte. */
#include "lxsrc.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#if defined(_WIN32)
#include <malloc.h>   /* _aligned_malloc: MinGW and MSVC have no aligned_alloc */
#endif

/* FFT-Backend: Standard ist die eigene lxfft (double, keine Fremdlizenz, keine Allokation zur Laufzeit).
 * Optional FFTW mit -DLXSRC_FFTW (GPL bzw. kommerzielle FFTW-Lizenz!), dort auch -DLXSRC_F32. */
#ifdef LXSRC_FFTW
#ifdef LXSRC_F32
typedef float real;
#define LX(f) fftwf_##f
#else
typedef double real;
#define LX(f) fftw_##f
#endif
typedef struct LX(plan_s) *LX(plan);
LX(plan) LX(plan_dft_1d)(int n, real (*in)[2], real (*out)[2], int sign, unsigned flags);
void     LX(execute_dft)(const LX(plan) p, real (*in)[2], real (*out)[2]);
void     LX(destroy_plan)(LX(plan) p);
void    *LX(malloc)(size_t n);
void     LX(free)(void *p);
typedef LX(plan) fftplan;
#define FFT_MAKE(n, buf, sign) LX(plan_dft_1d)((int)(n), (real(*)[2])(buf), (real(*)[2])(buf), (sign), 1U << 6)
#define FFT_EXEC(p, b, w) LX(execute_dft)((p), (real(*)[2])(b), (real(*)[2])(b))
#define FFT_FREE(p) LX(destroy_plan)(p)
#define MEM_ALLOC(n) LX(malloc)(n)
#define MEM_FREE(p) LX(free)(p)
#else
#include "lxfft.h"
typedef lxfft_real real;   /* double, or float with -DLXSRC_F32 */
typedef lxfft *fftplan;
#define FFT_MAKE(n, buf, sign) lxfft_create((size_t)(n), (sign))
#define FFT_EXEC(p, b, w) lxfft_exec((p), (lxfft_cplx *)(b), (lxfft_cplx *)(w))
#define FFT_FREE(p) lxfft_destroy(p)
#if defined(_WIN32)
#define MEM_ALLOC(n) _aligned_malloc(((n) + 63) & ~(size_t)63, 64)
#define MEM_FREE(p) _aligned_free(p)
#else
#define MEM_ALLOC(n) aligned_alloc(64, ((n) + 63) & ~(size_t)63)
#define MEM_FREE(p) free(p)
#endif
#endif

/* Wirksame Länge des Planck-Kerns skaliert mit 1/df (df = Flankenbreite). Die Konstante
 * t*df ist das Präzisionsziel: gemessen auf Musik ergibt t*df = 13 einen Kernrest unter der
 * Float32-Ausgabegrenze (< -150 dB). Kleiner = schneller, aber ungenauer. */
#define PREC_CYCLES 13.0
/* Standardflanke direkt unter Nyquist: 250 Hz. Schmaler = näher an der idealen Brickwall-
 * Rekonstruktion (MSE), aber Guard = PREC_CYCLES/df wächst -> mehr Latenz. */
#define LXSRC_DEFAULT_TRANSITION_HZ 250.0

struct lxsrc {
    long p, q, Nin, Nout, Gi, Go, Li, Lo, K;
    real *w2, *Hp2, *Hn2;               /* duplizierte Tabellen -> reine elementweise Schleifen */
    real *zi, *zo, *wk;                 /* Arbeitspuffer (Streaming), wk = FFT-Scratch */
    fftplan fw, bw;
    float *buf; long have;              /* Streaming: Eingangsfenster Nin Frames */
    long tin, tout;                     /* gesamt eingegangen / ausgegeben */
};

static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }

lxsrc *lxsrc_create(long fi, long fo, const lxsrc_cfg *cfg)
{
    lxsrc *s = calloc(1, sizeof *s);
    double fn = 0.5 * (double)(fi < fo ? fi : fo);
    double fp = cfg && cfg->passband_hz > 0 ? cfg->passband_hz : fn - LXSRC_DEFAULT_TRANSITION_HZ;
    double gms = cfg && cfg->guard_ms > 0 ? cfg->guard_ms : 1e3 * PREC_CYCLES / (fn - fp);
    long core = cfg && cfg->core_out > 0 ? cfg->core_out : 16384;
    long d = gcdl(fi, fo); s->p = fo / d; s->q = fi / d;
    long gu = ((long)ceil(1e-3 * gms * fi) + s->q - 1) / s->q, n = 1;
    while (n < 4 * gu || s->p * n < core) n <<= 1;
    s->Nin = s->q * n; s->Nout = s->p * n; s->Gi = s->q * gu; s->Go = s->p * gu;
    s->Li = s->q * (n - 2 * gu); s->Lo = s->p * (n - 2 * gu);
    s->K = (s->Nin < s->Nout ? s->Nin : s->Nout) / 2;

    s->w2 = MEM_ALLOC(sizeof(real) * 2 * s->Nin);
    s->Hp2 = MEM_ALLOC(sizeof(real) * 2 * s->K);
    s->Hn2 = MEM_ALLOC(sizeof(real) * 2 * (s->K - 1));
    long Gt = s->Gi / 2;
    for (long i = 0; i < s->Nin; i++) {
        double a = (double)(i < s->Nin - 1 - i ? i : s->Nin - 1 - i);     /* Abstand zum Rand */
        double r = fmin((a + 0.5) / (double)(Gt > 0 ? Gt : 1), 1.0);
        double w = (0.5 - 0.5 * cos(M_PI * r)) / (double)s->Nin;
        s->w2[2 * i] = s->w2[2 * i + 1] = (real)w;
    }
    for (long k = 0; k < s->K; k++) {
        double u = fmin(fmax(((double)k * fi / s->Nin - fp) / (fn - fp), 1e-12), 1.0 - 1e-12);
        real h = (real)(1.0 / (1.0 + exp(1.0 / (1.0 - u) - 1.0 / u)));
        s->Hp2[2 * k] = s->Hp2[2 * k + 1] = h;
        if (k > 0) { long j = s->K - 1 - k; s->Hn2[2 * j] = s->Hn2[2 * j + 1] = h; }   /* Bins -K+1..-1 aufsteigend */
    }
    s->zi = MEM_ALLOC(sizeof(real) * 2 * s->Nin);
    s->zo = MEM_ALLOC(sizeof(real) * 2 * s->Nout);
    s->wk = MEM_ALLOC(sizeof(real) * 2 * (s->Nin > s->Nout ? s->Nin : s->Nout));
    s->fw = FFT_MAKE(s->Nin, s->zi, -1);
    s->bw = FFT_MAKE(s->Nout, s->zo, +1);
    s->buf = calloc(2 * s->Nin, sizeof(float));
    s->have = s->Gi;                                                  /* Vorlauf: Null-Guard */
    return s;
}

void lxsrc_destroy(lxsrc *s)
{
    FFT_FREE(s->fw); FFT_FREE(s->bw);
    MEM_FREE(s->w2); MEM_FREE(s->Hp2); MEM_FREE(s->Hn2); MEM_FREE(s->zi); MEM_FREE(s->zo); MEM_FREE(s->wk);
    free(s->buf); free(s);
}

long lxsrc_latency_in(const lxsrc *s) { return s->Nin - s->Gi; }
long lxsrc_max_out(const lxsrc *s, long nin) { return (nin / s->Li + 2) * s->Lo; }

/* Ein Block: Nin Eingangsframes xs -> Lo Ausgangsframes y. Keine Verzweigung auf Daten. */
static void block(const lxsrc *s, const float *restrict xs, real *restrict zi, real *restrict zo, real *restrict wk, float *restrict y)
{
    const long n2 = 2 * s->Nin, k2 = 2 * s->K, kn2 = 2 * (s->K - 1);
    const real *restrict w2 = s->w2, *restrict hp = s->Hp2, *restrict hn = s->Hn2;
    for (long i = 0; i < n2; i++) zi[i] = w2[i] * (real)xs[i];
    FFT_EXEC(s->fw, zi, wk);
    for (long i = 0; i < k2; i++) zo[i] = hp[i] * zi[i];
    memset(zo + k2, 0, sizeof(real) * (2 * s->Nout - k2 - kn2));
    real *restrict on = zo + 2 * s->Nout - kn2;
    const real *restrict in_ = zi + n2 - kn2;
    for (long i = 0; i < kn2; i++) on[i] = hn[i] * in_[i];
    FFT_EXEC(s->bw, zo, wk);
    const real *restrict src = zo + 2 * s->Go;
    const long l2 = 2 * s->Lo;
    for (long i = 0; i < l2; i++) y[i] = (float)src[i];
}

long lxsrc_push(lxsrc *s, const float *x, long nin, float *y)
{
    long made = 0;
    s->tin += nin;
    while (nin > 0) {
        long take = s->Nin - s->have < nin ? s->Nin - s->have : nin;
        memcpy(s->buf + 2 * s->have, x, sizeof(float) * 2 * take);
        s->have += take; x += 2 * take; nin -= take;
        long full = s->have == s->Nin;                                 /* Blockgrenze, kein Signalwert */
        if (full) {
            block(s, s->buf, s->zi, s->zo, s->wk, y + 2 * made);
            made += s->Lo;
            memmove(s->buf, s->buf + 2 * s->Li, sizeof(float) * 2 * (s->Nin - s->Li));
            s->have = s->Nin - s->Li;
        }
    }
    s->tout += made;
    return made;
}

long lxsrc_flush(lxsrc *s, float *y)
{
    long target = s->tin * s->p / s->q, made = 0;
    while (s->tout + made < target) {
        memset(s->buf + 2 * s->have, 0, sizeof(float) * 2 * (s->Nin - s->have));
        block(s, s->buf, s->zi, s->zo, s->wk, y + 2 * made);
        made += s->Lo;
        memmove(s->buf, s->buf + 2 * s->Li, sizeof(float) * 2 * (s->Nin - s->Li));
        s->have = s->Nin - s->Li;
    }
    made = target - s->tout;
    s->tout = target;
    return made;
}

long lxsrc_offline_frames(const lxsrc *s, long nin) { return (long)((long long)nin * s->p / s->q); }
long lxsrc_offline_blocks(const lxsrc *s, long nin) { return (lxsrc_offline_frames(s, nin) + s->Lo - 1) / s->Lo; }

void lxsrc_offline_range(const lxsrc *s, const float *x, long nin, float *y, long b0, long b1)
{
    const long nout = lxsrc_offline_frames(s, nin);
    /* Randblöcke lesen über Eingangsgrenzen hinaus -> nur dort in Null-gepolsterte Kopie */
    {
        real *zi = MEM_ALLOC(sizeof(real) * 2 * s->Nin), *zo = MEM_ALLOC(sizeof(real) * 2 * s->Nout);
        real *wk = MEM_ALLOC(sizeof(real) * 2 * (s->Nin > s->Nout ? s->Nin : s->Nout));
        float *stage = malloc(sizeof(float) * 2 * s->Nin), *yb = malloc(sizeof(float) * 2 * s->Lo);
        for (long b = b0; b < b1; b++) {
            long s0 = b * s->Li - s->Gi;                              /* erstes Eingangsframe des Blocks */
            long inside = s0 >= 0 && s0 + s->Nin <= nin;
            const float *xs = x + 2 * s0;
            if (!inside) {
                long a = s0 < 0 ? -s0 : 0, e = s0 + s->Nin > nin ? nin - s0 : s->Nin;
                memset(stage, 0, sizeof(float) * 2 * s->Nin);
                if (e > a) memcpy(stage + 2 * a, x + 2 * (s0 + a), sizeof(float) * 2 * (e - a));
                xs = stage;
            }
            long L = nout - b * s->Lo < s->Lo ? nout - b * s->Lo : s->Lo;
            float *dst = L == s->Lo ? y + 2 * b * s->Lo : yb;
            block(s, xs, zi, zo, wk, dst);
            if (dst == yb) memcpy(y + 2 * b * s->Lo, yb, sizeof(float) * 2 * L);
        }
        MEM_FREE(zi); MEM_FREE(zo); MEM_FREE(wk); free(stage); free(yb);
    }
}

long lxsrc_offline(long fi, long fo, const lxsrc_cfg *cfg, const float *x, long nin, float *y, int threads)
{
    lxsrc *s = lxsrc_create(fi, fo, cfg);
    const long nout = lxsrc_offline_frames(s, nin), nblk = lxsrc_offline_blocks(s, nin);
#if defined(_OPENMP)
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (long b = 0; b < nblk; b++) lxsrc_offline_range(s, x, nin, y, b, b + 1);
#else
    (void)threads;
    lxsrc_offline_range(s, x, nin, y, 0, nblk);
#endif
    lxsrc_destroy(s);
    return nout;
}
