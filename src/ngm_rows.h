/*
 * ngm_rows.h - what the files of the modern physics share: columns are worked on in bunches, layer by layer, so
 * that the processor can do several of them at once
 */
#ifndef NGM_ROWS_H
#define NGM_ROWS_H
#include "ngm.h"

#define NZ NGM_NZMAX
#define BUNCH 64                    /* columns done together */
typedef float Row[BUNCH];           /* one number for each of them */

#if defined(__clang__)
#define EACH _Pragma("clang loop vectorize(assume_safety)") for (int i = 0; i < n; i++)
#elif defined(__GNUC__)
#define EACH _Pragma("GCC ivdep") for (int i = 0; i < n; i++)
#else
#define EACH for (int i = 0; i < n; i++)
#endif

/* exp, ln and the saturation humidity of ngm_qsat() in single precision, written out for the same reason */
static inline float exp1(float x)
{
    float two = x * 1.44269504f + 12582912.0f;       /* so large that only a whole number, n, fits into its last bits */
    const float n = two - 12582912.0f, r = (x - n * 0.693359375f) + n * 2.12194440e-4f;
    unsigned bits;
    __builtin_memcpy(&bits, &two, sizeof bits);
    bits = (bits << 23) + (127u << 23);
    __builtin_memcpy(&two, &bits, sizeof two);                 /* 2 to the power n */
    return two * (1 + r * (1 + r * (0.5f + r * (1.6666665e-1f + r * (4.1666646e-2f + r * (8.3339286e-3f + r * 1.3980956e-3f))))));
}
static inline float log1(float x)
{
    int bits;
    __builtin_memcpy(&bits, &x, sizeof bits);
    const int e = (bits - 0x3f3504f3) >> 23;
    bits -= e * (1 << 23);
    __builtin_memcpy(&x, &bits, sizeof x);
    const float t = (x - 1) / (x + 1), s = t * t;
    return 0.69314718f * (float)e + 2 * t * (1 + s * (3.3333333e-1f + s * (2.0000022e-1f + s * (1.4284e-1f + s * 1.1767e-1f))));
}
static inline float qsat1(float T, float p)
{
    float es = 611.2f * exp1(17.67f * (T - 273.15f) / (T - 29.65f));
    es = es > 0.5f * p ? 0.5f * p : es;
    return (float)NGM_EPS * es / (p - (float)(1.0 - NGM_EPS) * es);
}
/* the temperature of saturated air of moist static energy h (less its geopotential): one step of Newton's method from t */
static inline float saturated(float h, float t, float p)
{
    const float s = (float)NGM_LV * qsat1(t, p);
    return t - ((float)NGM_CP * t + s - h) / ((float)NGM_CP + s * (float)(NGM_LV / NGM_RV) / (t * t));
}
static inline float least(float a, float b) { return a < b ? a : b; }
static inline float most(float a, float b) { return a > b ? a : b; }

/* ngm_drag.c: the drag of the mountains within the grid squares of n columns, at the grid points at[], on u and v */
void ngm_mountain_drag(const NgmModel *M, const NgmGrid *g, const int *at, int n, float dt, const float *ps,
                       Row *z, Row *T, Row *q, Row *ex, Row *u, Row *v);
/* ngm_moist.c: each works on n columns, and changes their T and q */
void ngm_convection(const NgmModel *M, int n, float dt, const float *ps, Row *z, Row *T, Row *q, Row *sat, float *rain);
void ngm_rain_and_snow(const NgmModel *M, NgmGrid *g, const int *at, int n, const float *ps, Row *T, Row *q, float *rain, float *snow);

#endif
