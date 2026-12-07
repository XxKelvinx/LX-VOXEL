/* lxfft – eigene komplexe Mixed-Radix-FFT (Stockham, double) für LXSRC.
 * Beliebige Länge; schnelle Butterflies für 2, 3, 4, 5, 7, generischer Pfad für andere Primfaktoren.
 * Ausführung ohne Speicheranforderung: der Aufrufer stellt einen Arbeitspuffer der Länge n.
 * Ein Plan ist nach dem Erzeugen unveränderlich und darf von mehreren Threads gleichzeitig genutzt werden.
 * v0.65.2: komplexe Zahlen als Struktur {re, im} statt C99 _Complex, damit auch MSVC das übersetzt. Gleiches
 * Speicherlayout (zwei reelle Zahlen hintereinander) und dieselben Rechenschritte wie vorher. */
#ifndef LXFFT_H
#define LXFFT_H
#ifdef __cplusplus
extern "C" {
#endif
#include <stddef.h>

/* Precision: double by default, float with -DLXSRC_F32 (LX-VOXEL: float is plenty, about 135 dB). The twiddle
 * factors are always computed in double and rounded once. */
#ifdef LXSRC_F32
typedef float lxfft_real;
#else
typedef double lxfft_real;
#endif
typedef struct { lxfft_real re, im; } lxfft_cplx;

typedef struct lxfft lxfft;

lxfft *lxfft_create(size_t n, int sign);      /* sign = -1: e^{-2pi i jk/n} (vorwärts), +1: rückwärts */
void   lxfft_destroy(lxfft *p);
/* Unnormiert, in place in x; work muss n Elemente fassen. */
void   lxfft_exec(const lxfft *p, lxfft_cplx *x, lxfft_cplx *work);
#ifdef __cplusplus
}
#endif
#endif
