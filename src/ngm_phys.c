/*
 * ngm_phys.c - column physics of the kind the NGM carried
 *
 *   surface fluxes         bulk aerodynamic, stability dependent (Louis 1979)
 *   mountains              the drag of those within a grid square (ngm_drag.c)
 *   vertical mixing        K-theory, Richardson-number dependent, capped
 *   ground                 snow, soil and plants, with a diurnal cycle (ngm_ground.c)
 *   radiation              simple solar and longwave with diagnosed cloud, fitted to ERA5's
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
    Row ps, sk, tg, cloud, high, middle, sunlit, skylit, light, rain, snow, conv, cover, bright;

    EACH {
        const double p = g->ps[at[i]];
        ps[i] = (float)p;
        sk[i] = (float)near_exp(NGM_KAPPA * near_log(p * (1.0 / NGM_P0)));
        tg[i] = (float)g->tg[at[i]];
        cloud[i] = high[i] = middle[i] = sunlit[i] = skylit[i] = light[i] = rain[i] = snow[i] = conv[i] = 0;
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

    /* ---- the water of the clouds (kg/m2), and how much of the sky high and middle ones cover, by relative humidity ---- */
    for (int k = 0; k < nz; k++) {
        EACH sat[k][i] = qsat1(T[k][i], P(k));
        if (k < 1 || sf[k] < 0.15f || sf[k] > 0.97f) continue;
        EACH {
            /* saturation over water, and over ice the more the colder it is from -5 to -20 C, as in ngm_moist.c.  The water of
             * the clouds begins where the air is at 76% of that, and at 95% they hold as much of it as the air does vapour.  The
             * part of the sky that high and middle clouds cover, for what leaves at the top, goes from none at 70% to all at 100% */
            const float c = T[k][i] - 273.15f, icy = share((-5 - c) * (1.0f / 15)), full = sat[k][i] * (1 - icy + icy * exp1(0.0098f * least(c, 0)));
            const float x = share((q[k][i] / (full * 0.95f) - 0.80f) * 5);
            cloud[i] += x * x * full * ds[k] * ps[i] / G;
            if (sf[k] < 0.55f) {
                const float part = share((q[k][i] / full - 0.7f) * (1 / 0.3f));
                float *most_of = sf[k] < 0.35f ? high : middle;
                most_of[i] = most(most_of[i], part * part);
            }
        }
    }

    /* ---- radiation, fitted to that of ERA5 in winter storms and from April to October ---- */
    ngm_ground_cover(g, at, n, cover, bright);
    if (phys & NGM_PHYS_RADIATION) {
        const float s0 = (float)D->s0, sd = (float)D->sd, cc = (float)(D->cd * D->ch), cs = (float)(D->cd * D->sh);
        Row vapour, dry, mid, upper, sun, loss, sum, from;
        int up = kb, near = kb;                 /* the lowest layers above 0.86 and 0.95 times the pressure at the ground */
        float taken = 0, half = 0, quarter = 0;
        while (sf[up] > 0.86f) up--;
        while (sf[near] > 0.95f) near--;
        EACH vapour[i] = dry[i] = mid[i] = upper[i] = sum[i] = 0;
        for (int k = 0; k < nz; k++) {
            /* what the air takes up and gives off begins at the tropopause: the stratosphere above is in balance with itself */
            const float w = share((sf[k] - 0.10f) * (1 / 0.15f)) * ds[k], above = sf[k] < 0.6f ? 1 : 0;
            const float m = sf[k] > 0.35f && sf[k] < 0.65f ? ds[k] : 0, h = sf[k] > 0.15f && sf[k] < 0.35f ? ds[k] : 0;
            EACH {
                const float water = q[k][i] * ds[k] * ps[i] / G;
                vapour[i] += water;
                dry[i] += above * water;
                mid[i] += m * T[k][i];
                upper[i] += h * T[k][i];
                sum[i] += w * (1 + 50 * q[k][i]);
            }
            half += m;
            quarter += h;
            taken += share((sf[k] - 0.20f) * (1 / 0.18f)) * ds[k];
        }
        EACH {
            const int ij = at[i];
            const float cosz = most(g->fsun[ij] * sd + g->fsunc[ij] * cc - g->fsuns[ij] * cs, 0), top = s0 * cosz;
            light[i] = top * (0.80f + 0.21f * cosz - 0.087f * exp1(0.3f * log1(vapour[i] + 0.1f))) / (1 + 0.26f * exp1(0.72f * log1(cloud[i] + 1e-6f)));
            sunlit[i] = (1 - bright[i]) * light[i];
            /* the sky is about as warm as the air near the ground, where most of the vapour is.  A quarter of what it sends
             * down comes from above the shallow cold layer of a clear night.  How much a clear sky radiates goes by all the
             * vapour above (Prata 1996), and how much clouds add by their water */
            const float Tb = 0.75f * (T[kb][i] + 0.25f * (tg[i] - T[kb][i])) + 0.25f * (T[up][i] + 4);
            const float w = 0.1f * vapour[i], clear = 1 - (1 + w) * exp1(-__builtin_sqrtf(0.81f + 3.06f * w));
            const float cloudy = 1 - exp1(-0.35f * __builtin_sqrtf(cloud[i] * exp1(-0.035f * (T[kb][i] - 273.15f))));
            skylit[i] = (float)NGM_SIGSB * Tb * Tb * Tb * Tb * (clear + (1 - clear) * cloudy);
            g->cldfrac[ij] = cloudy;
            /* sunlight that the vapour, the dust and the clouds take up, spread evenly over the troposphere.  Desert and
             * sea ice send some of it through the air once more.  Snow on land does so too, but in the fit to ERA5 that did not
             * show, and so the albedo here is the one without it */
            sun[i] = dt * top * (0.1076f + 0.0398f * exp1(0.3f * log1(vapour[i] + 1e-3f)) - 0.0307f * cosz + 0.1293f * (float)g->alb[ij]) * G / (CP * ps[i] * taken);
            /* The heat (W/m2) that the troposphere loses by longwave radiation.  What leaves it at the top comes from the ground
             * and, more of it, from halfway up; vapour holds some of it back, the most where the air high up is moist, and so do
             * clouds, the more the colder they are.  The sky's radiation goes down out of it, and the ground's into it.  Moist
             * layers lose more of it than dry ones */
#define GLOW(t) ((float)NGM_SIGSB * (t) * (t) * (t) * (t))
            const float ground = GLOW(tg[i]), air = GLOW(mid[i] / half), cold = GLOW(upper[i] / quarter);
            const float out = -8.47f + 0.3809f * ground + 0.6244f * air - 15.85f * log1(vapour[i] + 1) - 19.65f * log1(dry[i] + 0.05f)
                              - 0.1147f * high[i] * (ground - cold) - 0.1225f * middle[i] * (1 - high[i]) * (ground - air);
            loss[i] = dt * (out + 0.97f * (skylit[i] - ground) + 2 * (tg[i] - T[near][i])) * G / (CP * ps[i]) / sum[i];
#undef GLOW
            /* ground that is warmer than the air above it heats that as well, and colder ground cools it */
            from[i] = dt * 2 * (tg[i] - T[near][i]) * G / (CP * ps[i] * 0.01125f);
        }
        for (int k = 0; k < nz; k++) {
            const float a = share((sf[k] - 0.20f) * (1 / 0.18f)), b = share((sf[k] - 0.10f) * (1 / 0.15f)), c = most(sf[k] - 0.85f, 0);
            EACH T[k][i] += a * sun[i] - b * loss[i] * (1 + 50 * q[k][i]) + c * from[i];
        }
    }

    if (phys & NGM_PHYS_SURFACE) ngm_mountain_drag(M, g, at, n, dt, ps, z, T, q, ex, u, v);

    /* ---- surface exchange and vertical mixing ---- */
    if (phys & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF)) {
        Row cond[NZ], conw[NZ], thv[NZ];        /* conductance (Pa/s) at the interface below layer k, for heat and moisture and for the wind */
        Row cs_m, cs_h, cs_q, ths, qss, solid, hills;
        for (int k = 0; k < nz; k++) EACH thv[k][i] = TV(k) / ex[k][i];
        EACH hills[i] = g->land[at[i]] > 0.5 ? g->hills[at[i]] : 0;
        for (int k = 0; k < kb; k++) {
            const float si = (float)M->sigh[k + 1], rds = 1 / (sf[k + 1] - sf[k]);
            if (!(phys & NGM_PHYS_VDIFF)) { EACH cond[k][i] = conw[k][i] = 0; continue; }
            EACH {
                const float rdz = 1 / (z[k][i] - z[k + 1][i]), du = u[k][i] - u[k + 1][i], dv = v[k][i] - v[k + 1][i];
                const float sh2 = (du * du + dv * dv) * rdz * rdz + 1e-7f;
                const float ri = G * (thv[k][i] - thv[k + 1][i]) * rdz / (0.5f * (thv[k][i] + thv[k + 1][i]) * sh2);
                const float zi = 0.4f * 0.5f * (z[k][i] + z[k + 1][i]), l = zi / (1 + zi * (1.0f / 150)), s = 1 + 5 * most(ri, 0);
                const float f = ri < 0 ? __builtin_sqrtf(1 - 16 * least(ri, 0)) : 1 / (s * s);
                /* the winds that blow down the slopes at night, and the waves above, stir stable air up to about the tops of the hills */
                const float still = share(4 * ri), up = 0.5f * (z[k][i] + z[k + 1][i]) / most(hills[i], 100);
                const float stir = still * 0.005f * least(hills[i], 800) * exp1(-least(up, 30));
                const float kd = least(l * l * __builtin_sqrtf(sh2) * f, 50) + 0.05f + stir;       /* the NGM's cap on the exchange coefficient */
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
            /* over frost and snow the air is saturated with less vapour than over water */
            qss[i] = qsat1(tg[i], ps[i]) * (solid[i] > 0 ? exp1(0.0098f * least(tg[i] - 273.15f, 0)) : 1);
            cs_m[i] = cs_h[i] = cs_q[i] = 0;
        }
        if (phys & NGM_PHYS_SURFACE) {
            Row air, wet;
            EACH {
                const int ij = at[i];
                const float ub = u[kb][i], vb = v[kb][i], wind = most(__builtin_sqrtf(ub * ub + vb * vb), 1);
                const float ground = ths[i] * (1 + 0.608f * (solid[i] > 0 ? q[kb][i] : qss[i])), land = g->land[ij] > 0.5;
                const Exchange x = exchange(z[kb][i], wind, thv[kb][i], ground, solid[i], (float)g->z0[ij], hills[i], land > 0 ? g->open[ij] : 1);
                const float c = P(kb) / (RD * T[kb][i]) * G;
                air[i] = x.heat;
                cs_m[i] = c * x.drag;
                cs_h[i] = c * x.heat;
            }
            ngm_ground_wetness(g, at, n, cover, tg, light, air, wet);
            EACH cs_q[i] = cs_h[i] * (solid[i] > 0 && qss[i] >= q[kb][i] ? wet[i] : 1);      /* dew or frost forms freely */
            if (phys & NGM_PHYS_VDIFF) {
                /* the thermals of a mixed layer draw down air from above it, which is warmer and drier: that takes about a
                 * fifth of the buoyancy that they get from the ground (Tennekes 1973) */
                Row drive, in;
                EACH {
                    drive[i] = 0.2f * (cs_h[i] * (ths[i] - T[kb][i] / ex[kb][i]) + 0.608f * ths[i] * cs_q[i] * (qss[i] - q[kb][i]));
                    in[i] = drive[i] > 0;
                }
                for (int k = kb - 1; k > 1 && sf[k] > 0.4f; k--) EACH {
                    const float top = in[i] * (thv[k][i] > thv[kb][i] + 0.2f);
                    const float c = top * least(drive[i] / most(thv[k][i] - thv[k + 1][i], 0.5f), 0.5f * ds[k] * rdt * ps[i]);
                    cond[k][i] += c;
                    conw[k][i] += c;
                    in[i] -= top;
                }
            }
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

        Row gains, loses;
        for (int i = 0; i < n; i++) {
            const int ij = at[i];
            const float ch = CP * cs_h[i] / G, cq = LV * cs_q[i] / G, t = tg[i], up = 0.97f * (float)NGM_SIGSB * t * t * t;
            const float shf = ch * (ths[i] * ex[kb][i] - T[kb][i]), lhf = cq * (qss[i] - q[kb][i]);
            gains[i] = sunlit[i] + 0.97f * skylit[i] - up * t - shf - lhf;
            loses[i] = 4 * up + ch + cq * qss[i] * 5423 / (t * t);
            g->shf[ij] = shf;
            g->lhf[ij] = lhf;
        }
        if (phys & NGM_PHYS_RADIATION) ngm_ground_step(g, at, n, dt, cover, gains, loses);
    }

    /* ---- clouds, rain and snow (ngm_moist.c) ---- */
    if ((phys & NGM_PHYS_KUO) && (long)((g->time + 0.5 * g->dt) / g->dtp) % rest == rest - 1) ngm_convection(M, g, at, n, dt * rest, ps, z, T, q, sat, conv);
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
        const double lies = g->frozen[NGM_SNOW][at[i]] + g->frozen[NGM_SLEET][at[i]];
        ngm_add_rain_and_snow(M, g, at[i], rain[i], snow[i], conv[i], Tc, qc);
        ngm_ground_snowfall(g, at[i], g->frozen[NGM_SNOW][at[i]] + g->frozen[NGM_SLEET][at[i]] - lies, Tc[kb]);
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
