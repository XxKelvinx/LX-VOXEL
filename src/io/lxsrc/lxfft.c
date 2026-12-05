/* lxfft – Stockham-Autosort, Zerlegung in Frequenz (DIF).
 *
 * Stufe mit Radix p, aktuelle Teillänge n, Schrittweite s (Produkt der bisherigen Radizes), m = n/p:
 *   a_j      = x[k + s*(q + m*j)],                      j = 0..p-1
 *   b_t      = sum_j a_j * W_p^{j t}                     (DFT der Länge p)
 *   y[k + s*(p*q + t)] = b_t * W_n^{q t}
 * für q < m, k < s. Danach n <- m, s <- s*p, Puffer tauschen. Ergebnis in natürlicher Reihenfolge.
 * Die innere Schleife über k ist zusammenhängend und vektorisierbar; Drehfaktoren je Stufe vorab. */
#include "lxfft.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define MAXST 64

typedef struct { int p; size_t n, s, m; lxfft_cplx *tw; lxfft_cplx *wp; } stage;

struct lxfft { size_t n; int ns, sign; stage st[MAXST]; };

static int next_factor(size_t n)
{
    static const int pref[] = { 4, 2, 3, 5, 7 };
    for (int i = 0; i < 5; i++) if (n % pref[i] == 0) return pref[i];
    for (size_t f = 11; f * f <= n; f += 2) if (n % f == 0) return (int)f;
    return (int)n;
}

lxfft *lxfft_create(size_t n, int sign)
{
    lxfft *P = calloc(1, sizeof *P);
    P->n = n; P->sign = sign;
    size_t len = n, s = 1;
    while (len > 1) {
        stage *S = &P->st[P->ns++];
        int p = next_factor(len);
        S->p = p; S->n = len; S->s = s; S->m = len / p;
        S->tw = malloc(sizeof(lxfft_cplx) * S->m * p);            /* W_n^{q t}, Index q*p + t */
        for (size_t q = 0; q < S->m; q++)
            for (int t = 0; t < p; t++) {
                double a = sign * 2.0 * M_PI * (double)((q * (size_t)t) % len) / (double)len;
                S->tw[q * p + t] = cos(a) + I * sin(a);
            }
        S->wp = malloc(sizeof(lxfft_cplx) * p * p);                /* W_p^{j t} für den generischen Pfad */
        for (int j = 0; j < p; j++)
            for (int t = 0; t < p; t++) {
                double a = sign * 2.0 * M_PI * (double)((j * t) % p) / (double)p;
                S->wp[j * p + t] = cos(a) + I * sin(a);
            }
        len /= p; s *= p;
    }
    return P;
}

void lxfft_destroy(lxfft *P)
{
    for (int i = 0; i < P->ns; i++) { free(P->st[i].tw); free(P->st[i].wp); }
    free(P);
}

/* Radix-spezifische Stufen. 'jr' = sign * i (Multiplikation mit +-i ohne Multiplikation). */
static void st2(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y)
{
    const size_t s = S->s, m = S->m;
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx w1 = S->tw[q * 2 + 1];
        const lxfft_cplx *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m);
        lxfft_cplx *restrict y0 = y + s * (2 * q), *restrict y1 = y + s * (2 * q + 1);
        for (size_t k = 0; k < s; k++) {
            const lxfft_cplx u = a0[k], v = a1[k];
            y0[k] = u + v; y1[k] = (u - v) * w1;
        }
    }
}

static void st4(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y, lxfft_real sg)
{
    const size_t s = S->s, m = S->m;
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx w1 = S->tw[q * 4 + 1], w2 = S->tw[q * 4 + 2], w3 = S->tw[q * 4 + 3];
        const lxfft_cplx *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m),
                             *restrict a2 = x + s * (q + 2 * m), *restrict a3 = x + s * (q + 3 * m);
        lxfft_cplx *restrict y0 = y + s * (4 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s;
        for (size_t k = 0; k < s; k++) {
            const lxfft_cplx t0 = a0[k] + a2[k], t1 = a0[k] - a2[k];
            const lxfft_cplx t2 = a1[k] + a3[k], d = a1[k] - a3[k];
            const lxfft_cplx t3 = sg * (-LXFFT_IM(d) + I * LXFFT_RE(d));       /* sg*i*d */
            y0[k] = t0 + t2;
            y1[k] = (t1 + t3) * w1;
            y2[k] = (t0 - t2) * w2;
            y3[k] = (t1 - t3) * w3;
        }
    }
}

static void st3(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y, lxfft_real sg)
{
    const size_t s = S->s, m = S->m;
    const lxfft_real c1 = -0.5, s1 = sg * 0.86602540378443864676;          /* W_3 = -1/2 + sg*i*sqrt(3)/2 */
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx w1 = S->tw[q * 3 + 1], w2 = S->tw[q * 3 + 2];
        const lxfft_cplx *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m);
        lxfft_cplx *restrict y0 = y + s * (3 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s;
        for (size_t k = 0; k < s; k++) {
            const lxfft_cplx u = a1[k] + a2[k], v = a1[k] - a2[k];
            const lxfft_cplx b = a0[k] + c1 * u, r = s1 * (-LXFFT_IM(v) + I * LXFFT_RE(v));
            y0[k] = a0[k] + u;
            y1[k] = (b + r) * w1;
            y2[k] = (b - r) * w2;
        }
    }
}

static void st5(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y, lxfft_real sg)
{
    const size_t s = S->s, m = S->m;
    const lxfft_real c1 = 0.30901699437494742410, c2 = -0.80901699437494742410;  /* cos(2pi/5), cos(4pi/5) */
    const lxfft_real s1 = sg * 0.95105651629515357212, s2 = sg * 0.58778525229247312917;
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx w1 = S->tw[q * 5 + 1], w2 = S->tw[q * 5 + 2], w3 = S->tw[q * 5 + 3], w4 = S->tw[q * 5 + 4];
        const lxfft_cplx *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m),
                             *restrict a3 = x + s * (q + 3 * m), *restrict a4 = x + s * (q + 4 * m);
        lxfft_cplx *restrict y0 = y + s * (5 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s, *restrict y4 = y3 + s;
        for (size_t k = 0; k < s; k++) {
            const lxfft_cplx p1 = a1[k] + a4[k], m1 = a1[k] - a4[k], p2 = a2[k] + a3[k], m2 = a2[k] - a3[k];
            const lxfft_cplx b1 = a0[k] + c1 * p1 + c2 * p2, b2 = a0[k] + c2 * p1 + c1 * p2;
            const lxfft_cplx e1 = s1 * m1 + s2 * m2, e2 = s2 * m1 - s1 * m2;
            const lxfft_cplx r1 = -LXFFT_IM(e1) + I * LXFFT_RE(e1), r2 = -LXFFT_IM(e2) + I * LXFFT_RE(e2);   /* i*e */
            y0[k] = a0[k] + p1 + p2;
            y1[k] = (b1 + r1) * w1;
            y2[k] = (b2 + r2) * w2;
            y3[k] = (b2 - r2) * w3;
            y4[k] = (b1 - r1) * w4;
        }
    }
}

/* Radix 7: Paare p_j = a_j + a_{7-j}, m_j = a_j - a_{7-j} (j = 1..3).
 * b_t = a0 + sum_j p_j cos(2pi jt/7) + sg*i * sum_j m_j sin(2pi jt/7),  b_{7-t} mit -i. */
static void st7(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y, lxfft_real sg)
{
    const size_t s = S->s, m = S->m;
    const lxfft_real C1 = 0.62348980185873353053, C2 = -0.22252093395631440429, C3 = -0.90096886790241912624;
    const lxfft_real S1 = sg * 0.78183148246802980871, S2 = sg * 0.97492791218182360702, S3 = sg * 0.43388373911755812048;
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx *restrict tw = S->tw + q * 7;
        const lxfft_cplx w1 = tw[1], w2 = tw[2], w3 = tw[3], w4 = tw[4], w5 = tw[5], w6 = tw[6];
        const lxfft_cplx *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m),
                             *restrict a3 = x + s * (q + 3 * m), *restrict a4 = x + s * (q + 4 * m),
                             *restrict a5 = x + s * (q + 5 * m), *restrict a6 = x + s * (q + 6 * m);
        lxfft_cplx *restrict y0 = y + s * (7 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s,
                       *restrict y4 = y3 + s, *restrict y5 = y4 + s, *restrict y6 = y5 + s;
        for (size_t k = 0; k < s; k++) {
            const lxfft_cplx p1 = a1[k] + a6[k], m1 = a1[k] - a6[k];
            const lxfft_cplx p2 = a2[k] + a5[k], m2 = a2[k] - a5[k];
            const lxfft_cplx p3 = a3[k] + a4[k], m3 = a3[k] - a4[k];
            const lxfft_cplx x0 = a0[k];
            const lxfft_cplx r1 = x0 + C1 * p1 + C2 * p2 + C3 * p3;      /* cos-Teile: jt mod 7 */
            const lxfft_cplx r2 = x0 + C2 * p1 + C3 * p2 + C1 * p3;
            const lxfft_cplx r3 = x0 + C3 * p1 + C1 * p2 + C2 * p3;
            const lxfft_cplx e1 = S1 * m1 + S2 * m2 + S3 * m3;          /* sin-Teile mit Vorzeichen */
            const lxfft_cplx e2 = S2 * m1 - S3 * m2 - S1 * m3;
            const lxfft_cplx e3 = S3 * m1 - S1 * m2 + S2 * m3;
            const lxfft_cplx i1 = -LXFFT_IM(e1) + I * LXFFT_RE(e1), i2 = -LXFFT_IM(e2) + I * LXFFT_RE(e2), i3 = -LXFFT_IM(e3) + I * LXFFT_RE(e3);
            y0[k] = x0 + p1 + p2 + p3;
            y1[k] = (r1 + i1) * w1; y6[k] = (r1 - i1) * w6;
            y2[k] = (r2 + i2) * w2; y5[k] = (r2 - i2) * w5;
            y3[k] = (r3 + i3) * w3; y4[k] = (r3 - i3) * w4;
        }
    }
}

/* Generischer Radix p (übrige Primfaktoren): b_t = sum_j a_j W_p^{jt}; Symmetrie a_j +- a_{p-j} halbiert die Arbeit. */
static void stg(const stage *S, const lxfft_cplx *restrict x, lxfft_cplx *restrict y)
{
    const size_t s = S->s, m = S->m; const int p = S->p;
    for (size_t q = 0; q < m; q++) {
        const lxfft_cplx *restrict tw = S->tw + q * p;
        for (int t = 0; t < p; t++) {
            lxfft_cplx *restrict yt = y + s * (p * q + t);
            const lxfft_cplx wt = tw[t];
            for (size_t k = 0; k < s; k++) yt[k] = 0;
            for (int j = 0; j < p; j++) {
                const lxfft_cplx c = S->wp[j * p + t] * wt;
                const lxfft_cplx *restrict aj = x + s * (q + m * j);
                for (size_t k = 0; k < s; k++) yt[k] += c * aj[k];
            }
        }
    }
}

void lxfft_exec(const lxfft *P, lxfft_cplx *x, lxfft_cplx *work)
{
    lxfft_cplx *a = x, *b = work;
    const lxfft_real sg = (lxfft_real)P->sign;
    for (int i = 0; i < P->ns; i++) {
        const stage *S = &P->st[i];
        switch (S->p) {                                      /* Verzweigung je Stufe, nicht je Sample */
            case 2: st2(S, a, b); break;
            case 3: st3(S, a, b, sg); break;
            case 4: st4(S, a, b, sg); break;
            case 5: st5(S, a, b, sg); break;
            case 7: st7(S, a, b, sg); break;
            default: stg(S, a, b); break;
        }
        lxfft_cplx *t = a; a = b; b = t;
    }
    if (a != x) memcpy(x, a, sizeof(lxfft_cplx) * P->n);
}
