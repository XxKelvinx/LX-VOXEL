/* lxfft – Stockham-Autosort, Zerlegung in Frequenz (DIF).
 *
 * Stufe mit Radix p, aktuelle Teillänge n, Schrittweite s (Produkt der bisherigen Radizes), m = n/p:
 *   a_j      = x[k + s*(q + m*j)],                      j = 0..p-1
 *   b_t      = sum_j a_j * W_p^{j t}                     (DFT der Länge p)
 *   y[k + s*(p*q + t)] = b_t * W_n^{q t}
 * für q < m, k < s. Danach n <- m, s <- s*p, Puffer tauschen. Ergebnis in natürlicher Reihenfolge.
 * Die innere Schleife über k ist zusammenhängend und vektorisierbar; Drehfaktoren je Stufe vorab.
 *
 * v0.65.2: Rechnung mit {re, im} von Hand statt C99 _Complex (MSVC kennt kein _Complex). Die Schritte sind
 * dieselben, die GCC mit -fcx-limited-range aus den komplexen Ausdrücken machte: (a+bi)(c+di) = (ac-bd) + (ad+bc)i,
 * reell mal komplex = beide Teile mal der reellen Zahl, Summen von links nach rechts. */
#include "lxfft.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#define restrict __restrict
#endif

#define MAXST 64

typedef lxfft_cplx C;
typedef lxfft_real R;

static inline C cadd(C a, C b) { C r; r.re = a.re + b.re; r.im = a.im + b.im; return r; }
static inline C csub(C a, C b) { C r; r.re = a.re - b.re; r.im = a.im - b.im; return r; }
static inline C cmul(C a, C b) { C r; r.re = a.re * b.re - a.im * b.im; r.im = a.re * b.im + a.im * b.re; return r; }
static inline C cscl(R s, C a) { C r; r.re = s * a.re; r.im = s * a.im; return r; }
static inline C cmi(C a) { C r; r.re = -a.im; r.im = a.re; return r; }          /* i*a */

typedef struct { int p; size_t n, s, m; C *tw; C *wp; } stage;

struct lxfft { size_t n; int ns, sign; stage st[MAXST]; };

static int next_factor(size_t n)
{
    static const int pref[] = { 4, 2, 3, 5, 7 };
    for (int i = 0; i < 5; i++) if (n % pref[i] == 0) return pref[i];
    for (size_t f = 11; f * f <= n; f += 2) if (n % f == 0) return (int)f;
    return (int)n;
}

static C unit(double a) { C r; r.re = (R)cos(a); r.im = (R)sin(a); return r; }   /* in double, einmal gerundet */

lxfft *lxfft_create(size_t n, int sign)
{
    lxfft *P = (lxfft *)calloc(1, sizeof *P);
    P->n = n; P->sign = sign;
    size_t len = n, s = 1;
    while (len > 1) {
        stage *S = &P->st[P->ns++];
        int p = next_factor(len);
        S->p = p; S->n = len; S->s = s; S->m = len / p;
        S->tw = (C *)malloc(sizeof(C) * S->m * p);                  /* W_n^{q t}, Index q*p + t */
        for (size_t q = 0; q < S->m; q++)
            for (int t = 0; t < p; t++)
                S->tw[q * p + t] = unit(sign * 2.0 * M_PI * (double)((q * (size_t)t) % len) / (double)len);
        S->wp = (C *)malloc(sizeof(C) * p * p);                      /* W_p^{j t} für den generischen Pfad */
        for (int j = 0; j < p; j++)
            for (int t = 0; t < p; t++)
                S->wp[j * p + t] = unit(sign * 2.0 * M_PI * (double)((j * t) % p) / (double)p);
        len /= p; s *= p;
    }
    return P;
}

void lxfft_destroy(lxfft *P)
{
    for (int i = 0; i < P->ns; i++) { free(P->st[i].tw); free(P->st[i].wp); }
    free(P);
}

/* Radix-spezifische Stufen. sg = Vorzeichen der Drehrichtung (Multiplikation mit +-i ohne Multiplikation). */
static void st2(const stage *S, const C *restrict x, C *restrict y)
{
    const size_t s = S->s, m = S->m;
    for (size_t q = 0; q < m; q++) {
        const C w1 = S->tw[q * 2 + 1];
        const C *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m);
        C *restrict y0 = y + s * (2 * q), *restrict y1 = y + s * (2 * q + 1);
        for (size_t k = 0; k < s; k++) {
            const C u = a0[k], v = a1[k];
            y0[k] = cadd(u, v); y1[k] = cmul(csub(u, v), w1);
        }
    }
}

static void st4(const stage *S, const C *restrict x, C *restrict y, R sg)
{
    const size_t s = S->s, m = S->m;
    for (size_t q = 0; q < m; q++) {
        const C w1 = S->tw[q * 4 + 1], w2 = S->tw[q * 4 + 2], w3 = S->tw[q * 4 + 3];
        const C *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m),
                *restrict a2 = x + s * (q + 2 * m), *restrict a3 = x + s * (q + 3 * m);
        C *restrict y0 = y + s * (4 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s;
        for (size_t k = 0; k < s; k++) {
            const C t0 = cadd(a0[k], a2[k]), t1 = csub(a0[k], a2[k]);
            const C t2 = cadd(a1[k], a3[k]), d = csub(a1[k], a3[k]);
            const C t3 = cscl(sg, cmi(d));                               /* sg*i*d */
            y0[k] = cadd(t0, t2);
            y1[k] = cmul(cadd(t1, t3), w1);
            y2[k] = cmul(csub(t0, t2), w2);
            y3[k] = cmul(csub(t1, t3), w3);
        }
    }
}

static void st3(const stage *S, const C *restrict x, C *restrict y, R sg)
{
    const size_t s = S->s, m = S->m;
    const R c1 = (R)-0.5, s1 = sg * (R)0.86602540378443864676;           /* W_3 = -1/2 + sg*i*sqrt(3)/2 */
    for (size_t q = 0; q < m; q++) {
        const C w1 = S->tw[q * 3 + 1], w2 = S->tw[q * 3 + 2];
        const C *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m);
        C *restrict y0 = y + s * (3 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s;
        for (size_t k = 0; k < s; k++) {
            const C u = cadd(a1[k], a2[k]), v = csub(a1[k], a2[k]);
            const C b = cadd(a0[k], cscl(c1, u)), r = cscl(s1, cmi(v));
            y0[k] = cadd(a0[k], u);
            y1[k] = cmul(cadd(b, r), w1);
            y2[k] = cmul(csub(b, r), w2);
        }
    }
}

static void st5(const stage *S, const C *restrict x, C *restrict y, R sg)
{
    const size_t s = S->s, m = S->m;
    const R c1 = (R)0.30901699437494742410, c2 = (R)-0.80901699437494742410;  /* cos(2pi/5), cos(4pi/5) */
    const R s1 = sg * (R)0.95105651629515357212, s2 = sg * (R)0.58778525229247312917;
    for (size_t q = 0; q < m; q++) {
        const C w1 = S->tw[q * 5 + 1], w2 = S->tw[q * 5 + 2], w3 = S->tw[q * 5 + 3], w4 = S->tw[q * 5 + 4];
        const C *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m),
                *restrict a3 = x + s * (q + 3 * m), *restrict a4 = x + s * (q + 4 * m);
        C *restrict y0 = y + s * (5 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s, *restrict y4 = y3 + s;
        for (size_t k = 0; k < s; k++) {
            const C p1 = cadd(a1[k], a4[k]), m1 = csub(a1[k], a4[k]), p2 = cadd(a2[k], a3[k]), m2 = csub(a2[k], a3[k]);
            const C b1 = cadd(cadd(a0[k], cscl(c1, p1)), cscl(c2, p2)), b2 = cadd(cadd(a0[k], cscl(c2, p1)), cscl(c1, p2));
            const C e1 = cadd(cscl(s1, m1), cscl(s2, m2)), e2 = csub(cscl(s2, m1), cscl(s1, m2));
            const C r1 = cmi(e1), r2 = cmi(e2);                           /* i*e */
            y0[k] = cadd(cadd(a0[k], p1), p2);
            y1[k] = cmul(cadd(b1, r1), w1);
            y2[k] = cmul(cadd(b2, r2), w2);
            y3[k] = cmul(csub(b2, r2), w3);
            y4[k] = cmul(csub(b1, r1), w4);
        }
    }
}

/* Radix 7: Paare p_j = a_j + a_{7-j}, m_j = a_j - a_{7-j} (j = 1..3).
 * b_t = a0 + sum_j p_j cos(2pi jt/7) + sg*i * sum_j m_j sin(2pi jt/7),  b_{7-t} mit -i. */
static void st7(const stage *S, const C *restrict x, C *restrict y, R sg)
{
    const size_t s = S->s, m = S->m;
    const R C1 = (R)0.62348980185873353053, C2 = (R)-0.22252093395631440429, C3 = (R)-0.90096886790241912624;
    const R S1 = sg * (R)0.78183148246802980871, S2 = sg * (R)0.97492791218182360702, S3 = sg * (R)0.43388373911755812048;
    for (size_t q = 0; q < m; q++) {
        const C *restrict tw = S->tw + q * 7;
        const C w1 = tw[1], w2 = tw[2], w3 = tw[3], w4 = tw[4], w5 = tw[5], w6 = tw[6];
        const C *restrict a0 = x + s * q, *restrict a1 = x + s * (q + m), *restrict a2 = x + s * (q + 2 * m),
                *restrict a3 = x + s * (q + 3 * m), *restrict a4 = x + s * (q + 4 * m),
                *restrict a5 = x + s * (q + 5 * m), *restrict a6 = x + s * (q + 6 * m);
        C *restrict y0 = y + s * (7 * q), *restrict y1 = y0 + s, *restrict y2 = y1 + s, *restrict y3 = y2 + s,
          *restrict y4 = y3 + s, *restrict y5 = y4 + s, *restrict y6 = y5 + s;
        for (size_t k = 0; k < s; k++) {
            const C p1 = cadd(a1[k], a6[k]), m1 = csub(a1[k], a6[k]);
            const C p2 = cadd(a2[k], a5[k]), m2 = csub(a2[k], a5[k]);
            const C p3 = cadd(a3[k], a4[k]), m3 = csub(a3[k], a4[k]);
            const C x0 = a0[k];
            const C r1 = cadd(cadd(cadd(x0, cscl(C1, p1)), cscl(C2, p2)), cscl(C3, p3));   /* cos-Teile: jt mod 7 */
            const C r2 = cadd(cadd(cadd(x0, cscl(C2, p1)), cscl(C3, p2)), cscl(C1, p3));
            const C r3 = cadd(cadd(cadd(x0, cscl(C3, p1)), cscl(C1, p2)), cscl(C2, p3));
            const C e1 = cadd(cadd(cscl(S1, m1), cscl(S2, m2)), cscl(S3, m3));             /* sin-Teile mit Vorzeichen */
            const C e2 = csub(csub(cscl(S2, m1), cscl(S3, m2)), cscl(S1, m3));
            const C e3 = cadd(csub(cscl(S3, m1), cscl(S1, m2)), cscl(S2, m3));
            const C i1 = cmi(e1), i2 = cmi(e2), i3 = cmi(e3);
            y0[k] = cadd(cadd(cadd(x0, p1), p2), p3);
            y1[k] = cmul(cadd(r1, i1), w1); y6[k] = cmul(csub(r1, i1), w6);
            y2[k] = cmul(cadd(r2, i2), w2); y5[k] = cmul(csub(r2, i2), w5);
            y3[k] = cmul(cadd(r3, i3), w3); y4[k] = cmul(csub(r3, i3), w4);
        }
    }
}

/* Generischer Radix p (übrige Primfaktoren): b_t = sum_j a_j W_p^{jt}. */
static void stg(const stage *S, const C *restrict x, C *restrict y)
{
    const size_t s = S->s, m = S->m; const int p = S->p;
    for (size_t q = 0; q < m; q++) {
        const C *restrict tw = S->tw + q * p;
        for (int t = 0; t < p; t++) {
            C *restrict yt = y + s * (p * q + t);
            const C wt = tw[t];
            for (size_t k = 0; k < s; k++) { yt[k].re = 0; yt[k].im = 0; }
            for (int j = 0; j < p; j++) {
                const C c = cmul(S->wp[j * p + t], wt);
                const C *restrict aj = x + s * (q + m * j);
                for (size_t k = 0; k < s; k++) yt[k] = cadd(yt[k], cmul(c, aj[k]));
            }
        }
    }
}

void lxfft_exec(const lxfft *P, lxfft_cplx *x, lxfft_cplx *work)
{
    C *a = x, *b = work;
    const R sg = (R)P->sign;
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
        C *t = a; a = b; b = t;
    }
    if (a != x) memcpy(x, a, sizeof(C) * P->n);
}
