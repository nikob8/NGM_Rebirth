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
static inline float share(float x) { return least(most(x, 0), 1); }

/* What the ground and the lowest layer of air exchange, by the wind and the stability of the air between them (Louis 1979).
 *
 *   zl            height of the middle of that layer (m)
 *   wind          its speed there (m/s, at least 1)
 *   air, ground   virtual potential temperature there and at the ground (K)
 *   solid         1 on land and ice, 0 on open water, whose roughness grows with the wind (Charnock)
 *   rough         roughness length of land or ice for the wind, the hills' share in it (m)
 *   hills         height of the hills within the grid square (m; 0 on ice), up to 1 km of which add a thousandth of it to that
 *   open          how open the land is: 0 in a forest, 1 in fields and on ice */
typedef struct {
    float drag, heat;           /* the exchange of wind, and of heat and moisture (m/s) */
    float rib;                  /* the stability of the air: its bulk Richardson number, below 0 where it is unstable */
    float nm, nh;               /* ln(zl / roughness length), for the wind and for heat */
    float bm, bh;               /* the same made longer by stable and shorter by unstable air, as Geleyn (1988) puts it */
} Exchange;
static inline __attribute__((always_inline)) Exchange exchange(float zl, float wind, float air, float ground, float solid, float rough, float hills, float open)
{
    const float G = (float)NGM_G, sea = 0.0144f / G * wind * wind;
    Exchange x;
    x.rib = G * zl * (air - ground) / (0.5f * (air + ground) * wind * wind);
    float cn = 0.4f / log1(zl * 1e4f);
    cn = 0.4f / log1(zl / (sea * cn * cn + 1.5e-5f));
    const float z0 = solid > 0 ? rough : sea * cn * cn + 1.5e-5f, lz = 0.4f / log1(zl / z0), up = most(-x.rib, 0), rs = most(x.rib, 0);
    cn = lz * lz;
    /* The ground is smoother for heat than for the wind: what holds the wind back at leaves and hills is the pressure of the
     * air on them, which has no counterpart for heat.  In a forest the roughness length of its trees is halved for heat, on
     * open land it is a hundredth of that of its plants, and hills do not count */
    const float plants = most(rough - 0.001f * least(hills, 1000), 0.01f), mu = solid > 0 ? least(log1(rough / plants) + 0.7f + 3.9f * open, 6) : 0;
    const float lh = 0.4f / (0.4f / lz + mu);
    /* unstable air: over smooth ground the exchange of heat grows less in light winds (Mascart et al. 1995) */
    const float s = 9.4f * cn * __builtin_sqrtf(zl / z0 * up);
    const float sh = solid > 0 ? 9.4f * cn * lh / lz * __builtin_sqrtf(up) * (3.2165f + mu * (4.3431f + mu * (0.5360f - 0.0781f * mu)))
                     * exp1((0.5802f + mu * (-0.1571f + mu * (0.0327f - 0.0026f * mu))) * (0.4f / lh)) : 5.3f * s;
    /* stable air: the drag on the wind lasts longer than the exchange of heat (Louis et al. 1982).  Among hills the winds that
     * run down the slopes at night and the waves above them keep the air stirred, which carries heat to the ground */
    const float stir = 0.02f * least(hills, 400) * share(0.5f * (air - ground)), more = 1 + stir * stir / (wind * wind), rh = rs / more, r = 1 + 4.7f * rh;
    const float fm = x.rib < 0 ? 1 - 9.4f * x.rib / (1 + 7.4f * s) : 1 / (1 + 10 * rs / __builtin_sqrtf(1 + 5 * rs));
    const float fw = x.rib < 0 ? fm : 1 / (1 + 10 * rh / __builtin_sqrtf(1 + 5 * rh));
    const float fh = x.rib < 0 ? 1 - 9.4f * x.rib / (1 + sh) : most(1 / (r * r), 0.03f);
    x.drag = cn * fm * wind;
    x.heat = lz * lh * fh / 0.74f * wind * __builtin_sqrtf(more);
    x.nm = 0.4f / lz;
    x.nh = 0.4f / lh;
    x.bm = x.nm / __builtin_sqrtf(fm);
    x.bh = x.nh * __builtin_sqrtf(fw) / fh;
    return x;
}

/* ngm_drag.c: the drag of the mountains within the grid squares of n columns, at the grid points at[], on u and v */
void ngm_mountain_drag(const NgmModel *M, const NgmGrid *g, const int *at, int n, float dt, const float *ps,
                       Row *z, Row *T, Row *q, Row *ex, Row *u, Row *v);
/* ngm_ground.c: the ground of n columns, at the grid points at[] */
void ngm_ground_cover(const NgmGrid *g, const int *at, int n, float *cover, float *bright);
void ngm_ground_wetness(const NgmGrid *g, const int *at, int n, const float *cover, const float *tg, const float *light, const float *air, float *wet);
void ngm_ground_step(NgmGrid *g, const int *at, int n, float dt, const float *cover, const float *gains, const float *loses);
void ngm_ground_snowfall(NgmGrid *g, int ij, double fallen, double T);
/* ngm_moist.c: each works on n columns, and changes their T and q */
void ngm_convection(const NgmModel *M, const NgmGrid *g, const int *at, int n, float dt, const float *ps, Row *z, Row *T, Row *q, Row *sat, float *rain);
void ngm_rain_and_snow(const NgmModel *M, NgmGrid *g, const int *at, int n, const float *ps, Row *T, Row *q, float *rain, float *snow);

#endif
