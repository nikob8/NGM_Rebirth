/*
 * ngm_phys.c - column physics of the kind the NGM carried
 *
 *   surface fluxes         bulk aerodynamic, stability dependent (Louis 1979)
 *   mountains              the drag of those within a grid square (ngm_drag.c)
 *   vertical mixing        K-theory, Richardson-number dependent, capped
 *   ground temperature     surface energy balance with a diurnal cycle
 *   radiation              simple solar and longwave with diagnosed cloud
 *   convection, clouds,    adjustment to observed profiles; ice, melting and
 *   rain and snow          evaporation on the way down (ngm_moist.c)
 *   dry convective adjustment
 *
 * The columns are worked on in bunches, layer by layer, so that the processor can do several of them at once.
 */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("no-trapping-math")      /* without this, it leaves loops with conditions in them as they are */
#endif
#include "ngm_rows.h"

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

/* one step in the n columns at the grid points at[] */
static void bunch(const NgmModel *M, NgmGrid *g, const Today *D, const int *at, int n)
{
    const int nz = M->nz, kb = nz - 1, phys = M->cfg.physics;
    const size_t n2 = (size_t)g->nx * g->ny;
    const float dt = (float)g->dtp, rdt = 1 / dt, G = (float)NGM_G, RD = (float)NGM_RD, CP = (float)NGM_CP, LV = (float)NGM_LV;
    const int rest = dt < 300 ? 2 : 1;                  /* convection takes its time: every 400 s will do */
    Row T[NZ], q[NZ], u[NZ], v[NZ], z[NZ], ex[NZ], sat[NZ];
    Row ps, sk, tg, cl, cm, ch, sunlit, skylit, rain, snow, conv;

    EACH {
        const double p = g->ps[at[i]];
        ps[i] = (float)p;
        sk[i] = (float)near_exp(NGM_KAPPA * near_log(p * (1.0 / NGM_P0)));
        tg[i] = (float)g->tg[at[i]];
        cl[i] = cm[i] = ch[i] = sunlit[i] = skylit[i] = rain[i] = snow[i] = conv[i] = 0;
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
    for (int k = 0; k < nz; k++) {
        EACH sat[k][i] = qsat1(T[k][i], P(k));
        if (k < 1 || sf[k] < 0.15f || sf[k] > 0.97f) continue;
        const float r0 = sf[k] > 0.7f ? 0.80f : (sf[k] > 0.4f ? 0.65f : 0.60f), w = 1 / (1 - r0);
        float *c = sf[k] > 0.7f ? cl : (sf[k] > 0.4f ? cm : ch);
        EACH {
            const float x = least(most((q[k][i] / sat[k][i] - r0) * w, 0), 1);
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
            /* how much a clear sky radiates (Prata 1996), which holds in the cold, dry air of the winter too */
            const float w = 46.5f * e / Tb, clear = 1 - (1 + w) * exp1(-__builtin_sqrtf(1.2f + 3 * w));
            const float cover = 0.9f * cl[i] + (1 - cl[i]) * (0.6f * cm[i] + (1 - cm[i]) * 0.2f * ch[i]);
            skylit[i] = (float)NGM_SIGSB * Tb * Tb * Tb * Tb * (clear + (1 - clear) * cover);
            warm[i] = 0.18f * s0 * cosz * G / (CP * 0.8f * ps[i]);
        }
        /* what the air of the troposphere loses by longwave radiation, and the 18% of the sunlight that it takes up.
         * Cold, dry air loses less: 1.0 K/day at 230 K, rising to 1.8 K/day at 290 K */
        for (int k = 0; k < nz; k++) {
            const float w = dt * (sf[k] > 0.25f ? 1 : (sf[k] < 0.10f ? 0 : (sf[k] - 0.10f) / 0.15f));
            EACH T[k][i] += w * (warm[i] - (1.0f + least(most((T[k][i] - 230) * (0.8f / 60), 0), 0.8f)) * (1.0f / 86400));
        }
    }

    if (phys & NGM_PHYS_SURFACE) ngm_mountain_drag(M, g, at, n, dt, ps, z, T, q, ex, u, v);

    /* ---- surface exchange and vertical mixing ---- */
    if (phys & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF)) {
        Row cond[NZ], conw[NZ], thv[NZ];        /* conductance (Pa/s) at the interface below layer k, for heat and moisture and for the wind */
        Row cs_m, cs_h, cs_q, ths, qss, solid;
        for (int k = 0; k < nz; k++) EACH thv[k][i] = TV(k) / ex[k][i];
        for (int k = 0; k < kb; k++) {
            const float si = (float)M->sigh[k + 1], rds = 1 / (sf[k + 1] - sf[k]);
            if (!(phys & NGM_PHYS_VDIFF)) { EACH cond[k][i] = conw[k][i] = 0; continue; }
            EACH {
                const float rdz = 1 / (z[k][i] - z[k + 1][i]), du = u[k][i] - u[k + 1][i], dv = v[k][i] - v[k + 1][i];
                const float sh2 = (du * du + dv * dv) * rdz * rdz + 1e-7f;
                const float ri = G * (thv[k][i] - thv[k + 1][i]) * rdz / (0.5f * (thv[k][i] + thv[k + 1][i]) * sh2);
                const float zi = 0.4f * 0.5f * (z[k][i] + z[k + 1][i]), l = zi / (1 + zi * (1.0f / 150)), s = 1 + 5 * most(ri, 0);
                const float f = ri < 0 ? __builtin_sqrtf(1 - 16 * least(ri, 0)) : 1 / (s * s);
                const float kd = least(l * l * __builtin_sqrtf(sh2) * f, 50) + 0.05f;       /* the NGM's cap on the exchange coefficient */
                const float rho = si * ps[i] / (RD * 0.5f * (T[k][i] + T[k + 1][i]));
                cond[k][i] = rho * rho * G * G * kd * rds / ps[i];
                conw[k][i] = cond[k][i] * least(1 + 2.1f * most(ri, 0), 4);    /* stable air passes on wind more easily than heat (Hong and Pan 1996) */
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
            const float s = 9.4f * cn * __builtin_sqrtf(zl / z0 * most(-rib, 0)), rs = most(rib, 0), r = 1 + 4.7f * rs;
            /* in still air the drag on the wind lasts longer than the exchange of heat (Louis et al. 1982) */
            const float fm = rib < 0 ? 1 - 9.4f * rib / (1 + 7.4f * s) : 1 / (1 + 10 * rs / __builtin_sqrtf(1 + 5 * rs));
            const float fh = rib < 0 ? 1 - 9.4f * rib / (1 + 5.3f * s) : most(1 / (r * r), 0.03f);
            const float c = P(kb) / (RD * T[kb][i]) * G * cn * V;
            cs_m[i] = c * fm;
            /* the roughness of land and ice for heat and moisture is a tenth of that for the wind */
            const float lh = solid[i] > 0 ? 0.4f / (0.4f / lz + 2.302585f) : lz;
            cs_h[i] = c * fh / 0.74f * lh / lz;
            const float wet = (float)g->wet[at[i]];
            cs_q[i] = cs_h[i] * (qss[i] < qb ? 1 : wet);      /* dew or frost forms freely */
        }
        /* original numerics: the winds live on staggered points and are mixed there
         * (friction_tendency in ngm_lw.c), with these exchange coefficients */
        if (g->cmix) {
            for (int k = 0; k < kb; k++) for (int i = 0; i < n; i++) g->cmix[(size_t)k * n2 + at[i]] = conw[k][i];
            for (int i = 0; i < n; i++) g->cmix[(size_t)kb * n2 + at[i]] = cs_m[i];
        }
        /* implicit solve, for the two winds and then for potential temperature and humidity: the two of a pair differ in
         * the lowest layer only */
        for (int k = 0; k < nz; k++) EACH T[k][i] /= ex[k][i];
        for (int pair = 0; pair < 2; pair++) {
            Row *x[2] = { pair ? T : u, pair ? q : v }, *con = pair ? cond : conw, cp[NZ];
            const float *c[2] = { pair ? cs_h : cs_m, pair ? cs_q : cs_m }, *xs[2] = { ths, qss }, still = (float)pair;
            for (int k = 0; k < kb; k++) {
                const float m = ds[k] * rdt;
                const int a = k > 0;
                Row *y0 = x[0], *y1 = x[1];
                EACH {
                    const float up = a ? con[k - a][i] : 0, w = 1 / (m * ps[i] + con[k][i] + up * (1 - (a ? cp[k - a][i] : 0)));
                    cp[k][i] = con[k][i] * w;
                    y0[k][i] = (m * ps[i] * y0[k][i] + up * y0[k - a][i]) * w;
                    y1[k][i] = (m * ps[i] * y1[k][i] + up * y1[k - a][i]) * w;
                }
            }
            for (int f = 0; f < 2; f++) {
                Row *y = x[f];
                const float *cs = c[f], *ys = xs[f], m = ds[kb] * rdt;
                EACH y[kb][i] = (m * ps[i] * y[kb][i] + con[kb - 1][i] * y[kb - 1][i] + still * cs[i] * ys[i]) /
                                (m * ps[i] + cs[i] + con[kb - 1][i] * (1 - cp[kb - 1][i]));
                for (int k = kb - 1; k >= 0; k--) EACH y[k][i] += cp[k][i] * y[k + 1][i];
            }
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
            if (solid[i] > 0 && g->alb[ij] > 0.5 && now > 273.15) now = 273.15;      /* snow and ice cannot warm past melting, trees above snow can */
            g->tg[ij] = now;
            g->shf[ij] = shf;
            g->lhf[ij] = lhf;
        }
    }

    /* ---- clouds, rain and snow (ngm_moist.c) ---- */
    if ((phys & NGM_PHYS_KUO) && (long)((g->time + 0.5 * g->dt) / g->dtp) % rest == rest - 1) ngm_convection(M, n, dt * rest, ps, z, T, q, sat, conv);
    if (phys & NGM_PHYS_LSCOND) ngm_rain_and_snow(M, g, at, n, ps, T, q, rain, snow);

    /* ---- dry convective adjustment, which carries moisture along ---- */
    if (phys & NGM_PHYS_DRYADJ) {
        for (int it = 0; it < 3; it++) {
            int changed = 0;
            for (int k = kb - 1; k >= 0; k--) {
                const float wu = (float)(M->ck[k] * M->dsig[k]), wl = (float)(M->ck[k + 1] * M->dsig[k + 1]), w = 1 / (wu + wl);
                EACH {
                    const float tu = T[k][i] / ex[k][i], tl = T[k + 1][i] / ex[k + 1][i], tm = (tu * wu + tl * wl) * w;
                    const float qm = (q[k][i] * ds[k] + q[k + 1][i] * ds[k + 1]) / (ds[k] + ds[k + 1]);
                    const int bad = tu < tl - 1e-3f;
                    T[k][i] = bad ? tm * ex[k][i] : T[k][i];
                    T[k + 1][i] = bad ? tm * ex[k + 1][i] : T[k + 1][i];
                    q[k][i] = bad ? qm : q[k][i];
                    q[k + 1][i] = bad ? qm : q[k + 1][i];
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
        if (rain[i] + snow[i] + conv[i] <= 0) continue;
        double Tc[NZ], qc[NZ];
        for (int k = 0; k < nz; k++) { Tc[k] = T[k][i]; qc[k] = q[k][i]; }
        ngm_add_rain_and_snow(M, g, at[i], rain[i], snow[i], conv[i], Tc, qc);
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
