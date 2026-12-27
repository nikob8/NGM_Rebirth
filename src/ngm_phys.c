/*
 * ngm_phys.c - column physics of the kind the NGM carried
 *
 *   surface fluxes         bulk aerodynamic, stability dependent (Louis 1979)
 *   vertical mixing        K-theory, Richardson-number dependent, capped
 *   ground temperature     surface energy balance with a diurnal cycle
 *   radiation              simple solar and longwave with diagnosed cloud
 *   moist convection       Kuo scheme driven by column moisture convergence
 *   grid-scale rain        condensation above a relative-humidity criterion,
 *                          with evaporation of falling rain
 *   dry convective adjustment
 *
 * The columns are worked on in bunches, layer by layer, so that the processor can do several of them at once.
 */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("no-trapping-math")      /* without this, it leaves loops with conditions in them as they are */
#endif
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

static int day_of_year(int y, int m, int d)
{
    static const int cum[12] = { 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 };
    int n = cum[(m < 1 ? 1 : (m > 12 ? 12 : m)) - 1] + d;
    if (m > 2 && ((y % 4 == 0 && y % 100 != 0) || y % 400 == 0)) n++;
    return n;
}

/* the sun and the layers, the same for all columns */
typedef struct {
    double s0, sd, cd, sh, ch;      /* solar constant today; sine and cosine of the declination and of the hour angle at 0E */
    float lnr[NZ];                  /* ln of the pressure ratio between the middles of a layer and the one below it */
} Today;

/* Kuo convection in n columns, from the moisture tot (kg m-2) that each has gathered in this step.  before[] is the
 * humidity without it.  Works on T and q, and leaves the rain (kg m-2) in rain[], which is zero without convection. */
static void kuo(const NgmModel *M, int n, const float *restrict ps, const float *restrict tot, Row *restrict before,
                Row *restrict z, Row *restrict T, Row *restrict q, float *restrict rain)
{
    const int nz = M->nz, kb = nz - 1;
    const float G = (float)NGM_G, CP = (float)NGM_CP, LV = (float)NGM_LV, LCP = LV / CP;
    Row tc[NZ], in[NZ], hmax, src, pl, base, top, open, sh, sq, rhs, ws, bq;
#define P(k) ((float)M->sigf[k] * ps[i])

    /* the air that rises is the layer of the largest moist static energy near the ground */
    EACH { hmax[i] = -1e30f; src[i] = 0; pl[i] = 0; }
    Row Ts, qs, ps1;
    for (int k = kb; k >= 0 && M->sigf[k] > 0.80; k--) {
        const float level = (float)k;
        EACH {
            const float t = T[k][i], w = q[k][i], h = CP * t + G * z[k][i] + LV * w, p = P(k);
            const int best = h > hmax[i];
            hmax[i] = best ? h : hmax[i];
            src[i] = best ? level : src[i];
            Ts[i] = best ? t : Ts[i];
            qs[i] = best ? w : qs[i];
            ps1[i] = best ? p : ps1[i];
        }
    }
    /* cloud base by Bolton (1980) */
    EACH {
        const float rh = least(most(qs[i] / qsat1(Ts[i], ps1[i]), 0.05f), 1);
        const float tl = 1 / (1 / (Ts[i] - 55) - log1(rh) * (1.0f / 2840)) + 55;
        pl[i] = ps1[i] * exp1((float)(1.0 / NGM_KAPPA) * log1(tl / Ts[i]));
        base[i] = top[i] = -1;
        open[i] = 1;
        sh[i] = sq[i] = rhs[i] = ws[i] = 0;
    }
    /* up along the moist adiabat, for as long as the rising air is lighter than its surroundings */
    int kmin = nz;
    for (int k = kb - 1; k >= 1; k--) {
        const float level = (float)k;
        EACH {
            const float p = P(k), target = hmax[i] - G * z[k][i];
            const float t = saturated(target, saturated(target, saturated(target, T[k][i], p), p), p);
            const int reached = (open[i] > 0) & (level < src[i]) & (p <= pl[i]);
            const int light = reached & (t * (1 + 0.608f * qsat1(t, p)) > T[k][i] * (1 + 0.608f * q[k][i]));
            const float b = (light & (base[i] < 0)) ? level : base[i];
            tc[k][i] = t;
            in[k][i] = light ? 1.0f : 0.0f;
            base[i] = b;
            top[i] = light ? level : top[i];
            /* stop at the top of the cloud, or where there is too much inhibition above its base */
            open[i] = reached & !light & ((b >= 0) | (pl[i] - p > 1.5e4f)) ? 0 : open[i];
        }
        kmin = k;
        int c = 0;
        while (c < n && open[c] <= 0) c++;
        if (c == n) break;
    }
    /* heat and moisture go where the cloud is warmer and the air is drier */
    for (int k = kmin; k < kb; k++) EACH {
        const float dp = (float)M->dsig[k] * ps[i], s = qsat1(T[k][i], P(k)), r = least(q[k][i] / s, 1), w = in[k][i] * dp;
        rhs[i] += r * w; ws[i] += w;
        sh[i] += most(tc[k][i] - T[k][i], 0) * w;
        sq[i] += s * (1 - r) * w;
    }
    EACH {
        const float deep = base[i] >= 0 ? (float)M->sigf[(int)most(base[i], 0)] - (float)M->sigf[(int)most(top[i], 0)] : 0;
        const int go = deep * ps[i] > 2.5e4f && sh[i] > 0;
        open[i] = go ? 1.0f : 0.0f;
        bq[i] = go && sq[i] > 0 ? least(most(2 * (1 - rhs[i] / ws[i]), 0), 1) : 0;        /* share that moistens (Anthes 1977) */
        rain[i] = go ? (1 - bq[i]) * tot[i] : 0;
    }
    for (int k = 0; k < nz; k++) {
        const int may = k >= kmin && k < kb;
        EACH {
            const float s = qsat1(T[k][i], P(k)), w = may ? open[i] * in[may ? k : kmin][i] * tot[i] * G : 0;
            const float dry = s * (1 - least(q[k][i] / s, 1)), warm = most(tc[may ? k : kmin][i] - T[k][i], 0);
            q[k][i] = open[i] > 0 ? before[k][i] + (bq[i] > 0 ? bq[i] * w * dry / sq[i] : 0) : q[k][i];
            T[k][i] += open[i] > 0 ? LCP * (1 - bq[i]) * w * warm / sh[i] : 0;
        }
    }
#undef P
}

/* one step in the n columns at the grid points at[] */
static void bunch(const NgmModel *M, NgmGrid *g, const Today *D, const int *at, int n)
{
    const int nz = M->nz, kb = nz - 1, phys = M->cfg.physics;
    const size_t n2 = (size_t)g->nx * g->ny;
    const float dt = (float)g->dtp, rdt = 1 / dt, G = (float)NGM_G, RD = (float)NGM_RD, CP = (float)NGM_CP, LV = (float)NGM_LV;
    const float LCP = LV / CP;
    Row T[NZ], q[NZ], u[NZ], v[NZ], z[NZ], ex[NZ];
    Row ps, sk, tg, cl, cm, ch, sunlit, skylit, rain, conv;

    EACH {
        const double p = g->ps[at[i]];
        ps[i] = (float)p;
        sk[i] = (float)near_exp(NGM_KAPPA * near_log(p * (1.0 / NGM_P0)));
        tg[i] = (float)g->tg[at[i]];
        cl[i] = cm[i] = ch[i] = sunlit[i] = skylit[i] = rain[i] = conv[i] = 0;
    }
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const real *su = g->u + o, *sv = g->v + o, *st = g->th + o, *sq = g->q + o;
        const float ck = (float)M->ck[k];
        EACH {
            const int ij = at[i];
            ex[k][i] = ck * sk[i];
            T[k][i] = (float)st[ij] * ex[k][i];
            q[k][i] = most((float)sq[ij], 0);
            u[k][i] = (float)su[ij];
            v[k][i] = (float)sv[ij];
        }
    }
#define P(k) (sf[k] * ps[i])
#define TV(k) (T[k][i] * (1 + 0.608f * q[k][i]))
    float sf[NZ], ds[NZ];
    for (int k = 0; k < nz; k++) { sf[k] = (float)M->sigf[k]; ds[k] = (float)M->dsig[k]; }

    /* height of the layer mid-points above the ground */
    EACH z[kb][i] = RD * TV(kb) / G * D->lnr[kb];
    for (int k = kb - 1; k >= 0; k--) EACH z[k][i] = z[k + 1][i] + RD * 0.5f * (TV(k) + TV(k + 1)) / G * D->lnr[k];

    /* ---- cloud diagnosed from relative humidity ---- */
    for (int k = 1; k < nz; k++) {
        if (sf[k] < 0.15f || sf[k] > 0.97f) continue;
        const float r0 = sf[k] > 0.7f ? 0.80f : (sf[k] > 0.4f ? 0.65f : 0.60f), w = 1 / (1 - r0);
        float *c = sf[k] > 0.7f ? cl : (sf[k] > 0.4f ? cm : ch);
        EACH {
            const float x = least(most((q[k][i] / qsat1(T[k][i], P(k)) - r0) * w, 0), 1);
            c[i] = most(c[i], x * x);
        }
    }
    for (int i = 0; i < n; i++) g->cldfrac[at[i]] = 1.0 - (1.0 - cl[i]) * (1.0 - cm[i]) * (1.0 - ch[i]);

    /* ---- radiation ---- */
    if (phys & NGM_PHYS_RADIATION) {
        const float s0 = (float)D->s0, sd = (float)D->sd, cc = (float)(D->cd * D->ch), cs = (float)(D->cd * D->sh);
        Row warm;
        EACH {
            const int ij = at[i];
            const float cosz = most(g->fsun[ij] * sd + g->fsunc[ij] * cc - g->fsuns[ij] * cs, 0);
            sunlit[i] = (1 - (float)g->alb[ij]) * s0 * cosz * (0.60f + 0.20f * cosz) * (1 - 0.60f * cl[i]) * (1 - 0.45f * cm[i]) * (1 - 0.20f * ch[i]);
            const float qb = q[kb][i], Tb = T[kb][i], e = qb * P(kb) / ((float)NGM_EPS + 0.378f * qb) * 0.01f;      /* vapour pressure, hPa */
            const float clear = least(1.24f * exp1(log1(e / Tb + 1e-6f) * (1.0f / 7)), 0.95f);
            const float cover = 0.9f * cl[i] + (1 - cl[i]) * (0.6f * cm[i] + (1 - cm[i]) * 0.2f * ch[i]);
            skylit[i] = (float)NGM_SIGSB * Tb * Tb * Tb * Tb * (clear + (1 - clear) * cover);
            warm[i] = 0.11f * s0 * cosz * G / (CP * 0.8f * ps[i]);
        }
        /* tropospheric heating rates: longwave cooling and solar absorption.
         * cooling is weaker in cold, dry air: 0.6 K/day at 230 K rising to 1.6 K/day at 290 K */
        for (int k = 0; k < nz; k++) {
            const float w = dt * (sf[k] > 0.25f ? 1 : (sf[k] < 0.10f ? 0 : (sf[k] - 0.10f) / 0.15f));
            EACH T[k][i] += w * (warm[i] - (0.6f + least(most((T[k][i] - 230) * (1.0f / 60), 0), 1)) * (1.0f / 86400));
        }
    }

    /* ---- surface exchange and vertical mixing ---- */
    if (phys & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF)) {
        Row cond[NZ], thv[NZ];         /* conductance (Pa/s) at the interface below layer k */
        Row cs_m, cs_h, cs_q, ths, qss, solid;
        for (int k = 0; k < nz; k++) EACH thv[k][i] = TV(k) / ex[k][i];
        for (int k = 0; k < kb; k++) {
            const float si = (float)M->sigh[k + 1], rds = 1 / (sf[k + 1] - sf[k]);
            if (!(phys & NGM_PHYS_VDIFF)) { EACH cond[k][i] = 0; continue; }
            EACH {
                const float rdz = 1 / (z[k][i] - z[k + 1][i]), du = u[k][i] - u[k + 1][i], dv = v[k][i] - v[k + 1][i];
                const float sh2 = (du * du + dv * dv) * rdz * rdz + 1e-7f;
                const float ri = G * (thv[k][i] - thv[k + 1][i]) * rdz / (0.5f * (thv[k][i] + thv[k + 1][i]) * sh2);
                const float zi = 0.4f * 0.5f * (z[k][i] + z[k + 1][i]), l = zi / (1 + zi * (1.0f / 150)), s = 1 + 5 * most(ri, 0);
                const float f = ri < 0 ? __builtin_sqrtf(1 - 16 * least(ri, 0)) : 1 / (s * s);
                const float kd = least(l * l * __builtin_sqrtf(sh2) * f, 50) + 0.05f;       /* the NGM's cap on the exchange coefficient */
                const float rho = si * ps[i] / (RD * 0.5f * (T[k][i] + T[k + 1][i]));
                cond[k][i] = rho * rho * G * G * kd * rds / ps[i];
            }
        }
        /* surface layer */
        EACH {
            const int ij = at[i];
            solid[i] = g->land[ij] > 0.5 || g->ice[ij] > 0.5;
            ths[i] = tg[i] / sk[i];
            qss[i] = qsat1(tg[i], ps[i]);
            cs_m[i] = cs_h[i] = cs_q[i] = 0;
        }
        if (phys & NGM_PHYS_SURFACE) EACH {
            const float ub = u[kb][i], vb = v[kb][i], V = most(__builtin_sqrtf(ub * ub + vb * vb), 1), zl = z[kb][i], qb = q[kb][i];
            const float thva = thv[kb][i], thvs = ths[i] * (1 + 0.608f * (solid[i] > 0 ? qb : qss[i]));
            const float rib = G * zl * (thva - thvs) / (0.5f * (thva + thvs) * V * V);
            /* open water: roughness grows with the wind (Charnock) */
            float cn = 0.4f / log1(zl * 1e4f);
            cn = 0.4f / log1(zl / (0.0144f / G * cn * cn * V * V + 1.5e-5f));
            const float rough = (float)g->z0[at[i]], z0 = solid[i] > 0 ? rough : 0.0144f / G * cn * cn * V * V + 1.5e-5f;
            const float lz = 0.4f / log1(zl / z0);
            cn = lz * lz;
            const float s = 9.4f * cn * __builtin_sqrtf(zl / z0 * most(-rib, 0)), r = 1 + 4.7f * most(rib, 0), calm = most(1 / (r * r), 0.03f);
            const float fm = rib < 0 ? 1 - 9.4f * rib / (1 + 7.4f * s) : calm, fh = rib < 0 ? 1 - 9.4f * rib / (1 + 5.3f * s) : calm;
            const float c = P(kb) / (RD * T[kb][i]) * G * cn * V;
            cs_m[i] = c * fm;
            cs_h[i] = c * fh / 0.74f;
            const float wet = (float)g->wet[at[i]];
            cs_q[i] = cs_h[i] * (qss[i] < qb ? 1 : wet);      /* dew or frost forms freely */
        }
        /* original numerics: the winds live on staggered points and are mixed there
         * (friction_tendency in ngm_lw.c), with these exchange coefficients */
        if (g->cmix) {
            for (int k = 0; k < kb; k++) for (int i = 0; i < n; i++) g->cmix[(size_t)k * n2 + at[i]] = cond[k][i];
            for (int i = 0; i < n; i++) g->cmix[(size_t)kb * n2 + at[i]] = cs_m[i];
        }
        /* implicit solve for u, v, potential temperature and humidity, which differ in the lowest layer only */
        for (int k = 0; k < nz; k++) EACH T[k][i] /= ex[k][i];
        Row *x[4] = { u, v, T, q }, cp[NZ];
        for (int k = 0; k < kb; k++) {
            const float m = ds[k] * rdt;
            const int a = k > 0;
            EACH {
                const float up = a ? cond[k - a][i] : 0, w = 1 / (m * ps[i] + cond[k][i] + up * (1 - (a ? cp[k - a][i] : 0)));
                cp[k][i] = cond[k][i] * w;
                u[k][i] = (m * ps[i] * u[k][i] + up * u[k - a][i]) * w;
                v[k][i] = (m * ps[i] * v[k][i] + up * v[k - a][i]) * w;
                T[k][i] = (m * ps[i] * T[k][i] + up * T[k - a][i]) * w;
                q[k][i] = (m * ps[i] * q[k][i] + up * q[k - a][i]) * w;
            }
        }
        for (int f = 0; f < 4; f++) {
            const float *c = f < 2 ? cs_m : (f == 2 ? cs_h : cs_q), *xs = f == 2 ? ths : qss, still = f < 2 ? 0 : 1, m = ds[kb] * rdt;
            Row *y = x[f];
            EACH y[kb][i] = (m * ps[i] * y[kb][i] + cond[kb - 1][i] * y[kb - 1][i] + still * c[i] * xs[i]) /
                            (m * ps[i] + c[i] + cond[kb - 1][i] * (1 - cp[kb - 1][i]));
            for (int k = kb - 1; k >= 0; k--) EACH y[k][i] += cp[k][i] * y[k + 1][i];
        }
        for (int k = 0; k < nz; k++) EACH { T[k][i] *= ex[k][i]; q[k][i] = most(q[k][i], 0); }

        EACH {
            const int ij = at[i];
            const float shf = CP * cs_h[i] / G * (ths[i] * ex[kb][i] - T[kb][i]), lhf = LV * cs_q[i] / G * (qss[i] - q[kb][i]);
            /* ground temperature over land and ice */
            const float cg = 2.0e5f, wd = (float)(2.0 * NGM_PI / 86400.0), t = tg[i], sb = 0.97f * (float)NGM_SIGSB * t * t * t;
            const float net = sunlit[i] + skylit[i] - sb * t - shf - lhf - wd * cg * (float)(g->tg[ij] - g->tdeep[ij]);
            const float step = dt * net / (cg + dt * (4 * sb + CP * cs_h[i] / G + wd * cg));
            double now = g->tg[ij] + (solid[i] > 0 && (phys & NGM_PHYS_RADIATION) ? step : 0);
            if (solid[i] > 0 && g->alb[ij] > 0.5 && now > 273.15) now = 273.15;      /* snow and ice cannot warm past melting */
            g->tg[ij] = now;
            g->shf[ij] = shf;
            g->lhf[ij] = lhf;
        }
    }

    /* ---- Kuo convection ---- */
    if (phys & NGM_PHYS_KUO) {
        Row mt;
        EACH mt[i] = 0;
        for (int k = 0; k < nz; k++) {
            const real *q0 = g->q0 + (size_t)k * n2, *ps0 = g->ps0;
            const double w = M->dsig[k];
            EACH mt[i] += (float)(w * (g->ps[at[i]] * q[k][i] - ps0[at[i]] * q0[at[i]]));
        }
        /* the columns that gather enough of it (kg m-2 s-1), put together */
        int which[BUNCH], m = 0;
        for (int i = 0; i < n; i++) if (mt[i] * rdt / G > 2.0e-5f) which[m++] = i;
        if (m) {
            Row Tc[NZ], qc[NZ], zc[NZ], before[NZ], pc, tot, fell;
            for (int c = 0; c < m; c++) { pc[c] = ps[which[c]]; tot[c] = mt[which[c]] / G; }
            for (int k = 0; k < nz; k++) for (int c = 0; c < m; c++) {
                const int i = which[c], ij = at[i];
                Tc[k][c] = T[k][i]; qc[k][c] = q[k][i]; zc[k][c] = z[k][i];
                before[k][c] = (float)(g->q0[(size_t)k * n2 + ij] * g->ps0[ij] / g->ps[ij]);
            }
            kuo(M, m, pc, tot, before, zc, Tc, qc, fell);
            for (int c = 0; c < m; c++) conv[which[c]] = fell[c];
            for (int k = 0; k < nz; k++) for (int c = 0; c < m; c++) { T[k][which[c]] = Tc[k][c]; q[k][which[c]] = qc[k][c]; }
        }
    }

    /* ---- grid-scale condensation, with evaporation of the falling rain ---- */
    if (phys & NGM_PHYS_LSCOND) {
        const float evf = (float)(1.0 - exp(-g->dtp / 7200.0)), rhc = (float)M->cfg.rhcrit;
        for (int k = 2; k < nz; k++) EACH {
            const float thr = rhc * qsat1(T[k][i], P(k)), over = q[k][i] - thr, mass = ds[k] * ps[i] / G;
            const float w = 1 / (1 + (float)(NGM_LV / NGM_CP * (NGM_LV / NGM_RV)) * thr / (T[k][i] * T[k][i]));
            const float dq = over > 0 ? over * w : -least(-evf * over * w, rain[i] / mass);
            q[k][i] -= dq;
            T[k][i] += LCP * dq;
            rain[i] = most(rain[i] + dq * mass, 0);
        }
    }

    /* ---- dry convective adjustment ---- */
    if (phys & NGM_PHYS_DRYADJ) {
        for (int it = 0; it < 3; it++) {
            int changed = 0;
            for (int k = kb - 1; k >= 0; k--) {
                const float wu = (float)(M->ck[k] * M->dsig[k]), wl = (float)(M->ck[k + 1] * M->dsig[k + 1]), w = 1 / (wu + wl);
                EACH {
                    const float tu = T[k][i] / ex[k][i], tl = T[k + 1][i] / ex[k + 1][i], tm = (tu * wu + tl * wl) * w;
                    const int bad = tu < tl - 1e-3f;
                    T[k][i] = bad ? tm * ex[k][i] : T[k][i];
                    T[k + 1][i] = bad ? tm * ex[k + 1][i] : T[k + 1][i];
                    changed += bad;
                }
            }
            if (!changed) break;
        }
    }

    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        real *su = g->u + o, *sv = g->v + o, *st = g->th + o, *sq = g->q + o;
        for (int i = 0; i < n; i++) {
            const int ij = at[i];
            st[ij] = T[k][i] / ex[k][i];
            sq[ij] = q[k][i];
            su[ij] = u[k][i];
            sv[ij] = v[k][i];
        }
    }
    for (int i = 0; i < n; i++) {
        if (rain[i] + conv[i] <= 0) continue;
        double Tc[NZ], qc[NZ];
        for (int k = 0; k < nz; k++) { Tc[k] = T[k][i]; qc[k] = q[k][i]; }
        ngm_add_precip(M, g, at[i], rain[i], conv[i], Tc, qc);
    }
}

/* the columns whose physics each grid does itself, and what the sun needs to know of every point */
void ngm_phys_setup(NgmModel *M)
{
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const int nx = g->nx, ny = g->ny;
        const size_t n2 = (size_t)nx * ny;
        g->col = (int *)malloc(n2 * sizeof(int));
        for (int j = 2; j < ny - 2; j++)
            for (int i = 2; i < nx - 2; i++) {
                const int ij = j * nx + i;
                if (!(g->isghost && g->isghost[ij]) && !g->covered[ij]) g->col[g->ncol++] = ij;
            }
        g->fsun = (float *)malloc(n2 * sizeof(float));
        g->fsunc = (float *)malloc(n2 * sizeof(float));
        g->fsuns = (float *)malloc(n2 * sizeof(float));
        for (size_t ij = 0; ij < n2; ij++) {
            const double phi = g->lat[ij] * NGM_D2R, lam = g->lon[ij] * NGM_D2R;
            g->fsun[ij] = (float)sin(phi);
            g->fsunc[ij] = (float)(cos(phi) * cos(lam));
            g->fsuns[ij] = (float)(cos(phi) * sin(lam));
        }
    }
}

void ngm_physics(NgmModel *M, NgmGrid *g)
{
    if (M->cfg.package == NGM_PKG_ORIGINAL) { ngm_physics86(M, g); return; }
    const double hours = M->cfg.hour + g->time / 3600.0;
    const double doy = day_of_year(M->cfg.year, M->cfg.month, M->cfg.day) + hours / 24.0;
    const double decl = 0.4093 * sin(2.0 * NGM_PI * (doy - 81.0) / 365.0);
    const double utc = hours - 24.0 * floor(hours / 24.0), hour0 = (utc - 12.0) * 15.0 * NGM_D2R;
    Today D = { 1367.0 * (1.0 + 0.033 * cos(2.0 * NGM_PI * doy / 365.0)), sin(decl), cos(decl), sin(hour0), cos(hour0), { 0 } };
    D.lnr[M->nz - 1] = (float)-log(M->sigf[M->nz - 1]);
    for (int k = 0; k < M->nz - 1; k++) D.lnr[k] = (float)log(M->sigf[k + 1] / M->sigf[k]);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
    for (int c = 0; c < g->ncol; c += BUNCH) bunch(M, g, &D, g->col + c, g->ncol - c < BUNCH ? g->ncol - c : BUNCH);
}
