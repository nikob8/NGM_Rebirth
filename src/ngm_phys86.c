/*
 * ngm_phys86.c - the operational NGM's column physics
 *
 * The package that Hoke et al. (1989, Weather and Forecasting 4, 323-334, section 4d)
 * describe in words.  The equations come from the reports they name:
 *
 *   surface exchange, mixing of momentum, dry adjustment
 *                      Phillips (1979), NOAA Technical Report NWS 22, chapter III
 *   mixed layer        Phillips (1986), NMC Office Note 318
 *   convection         Phillips (1979), chapter IV, with the changes in Hoke et al.
 *   grid-scale rain    Phillips (1981), NMC Office Note 242, in the form the NGM got in
 *                      Hoke (1982), NMC Office Note 251
 *   radiation          Goddard's codes, in ngm_rad.c
 *
 * "own:" marks a number or a choice that none of them gives and that had to be made here.
 *
 * The reports count layers from the ground; here k = 0 is the top layer and nz - 1 the one
 * on the ground.  Winds are not changed here with the original numerics: the exchange
 * coefficients go to ngm_lw.c, which mixes the winds where they live on the staggered grid.
 */
#include "ngm.h"

#define NZ NGM_NZMAX
#define LCP (NGM_LV / NGM_CP)

/* ------------------------------------------------------------------ */
/* the ground                                                          */
/* ------------------------------------------------------------------ */

/* The part of the drag coefficient that belongs to the surface, C_Dr.  Phillips took it from
 * a map by Cressman (1960) and gives its two ends: 1.296e-3 over the oceans and 8.5e-3 over
 * the central Rockies and Tibet.  own: the map itself is not in the documents, so land gets
 * 2.0e-3 at sea level, rising with the model's terrain to the largest value at 2500 m. */
static double surface_roughness(double land, double zs)
{
    if (land <= 0.5) return 1.296e-3;
    const double f = zs / 2500.0;
    return 2.0e-3 + (8.5e-3 - 2.0e-3) * (f < 0 ? 0 : (f > 1 ? 1 : f));
}

/* Drag coefficient for a wind speed at anemometer level (3.3).  Over land it grows as the air
 * becomes less stable and "becomes small when the surface temperature becomes colder than the
 * air" (Hoke et al.).  own: that dependence is not given; this is the form of Louis (1979),
 * with ri the bulk Richardson number between the ground and the lowest layer. */
static double drag_coefficient(double cdr, double van, int solid, double ri)
{
    const double cn = cdr * (0.7 + 0.07 * van) / 1.296;
    if (!solid) return cn;
    if (ri >= 0) return cn / ((1.0 + 4.7 * ri) * (1.0 + 4.7 * ri));
    const double zz0 = exp(0.4 / sqrt(cn));                    /* height over roughness length that gives cn */
    return cn * (1.0 - 9.4 * ri / (1.0 + 7.4 * 9.4 * cn * sqrt(-ri * zz0)));
}

/* ------------------------------------------------------------------ */
/* the mixed layer (Office Note 318)                                   */
/* ------------------------------------------------------------------ */

/* Mix potential temperature and humidity upwards from the ground, with the energy that
 * heating, moistening and the stirring of the wind supply during one step:
 *   h  sensible heat    H dt g / (cp ps pi_s)            K
 *   e  evaporation      E dt g / ps                      kg/kg
 *   w  wind stirring    Cw rho u*^3 dt g / (cp ps pi_s)  K
 * The layer mixed so far takes in a share x of the next layer up, K; the first K that stays
 * lighter than the air below it after that is where the mixing ends.  A loss of heat or
 * water at the ground comes out of the lowest layer first.  Returns the number of layers
 * that end up uniform. */
int ngm_mixed_layer(const NgmModel *M, double *th, double *q, double h, double e, double w)
{
    const int kb = M->nz - 1;
    const double *ds = M->dsig;
    if (h < 0) { th[kb] += h / ds[kb]; h = 0; }
    if (e < 0) {
        q[kb] += e / ds[kb];
        if (q[kb] < 0) q[kb] = 0;
        e = 0;
    }
    /* beta, the virtual potential temperature made linear about the lowest layer */
    const double a = 1.0 + 0.609 * q[kb], b = 0.609 * th[kb], x0 = a * h + b * e;
    double s = 0, st = 0, sq = 0, sr = 0, x = 0;
    int k = kb;
    while (k > 0) {
        s += ds[k]; st += ds[k] * th[k]; sq += ds[k] * q[k]; sr += ds[k] * (1.0 - M->ck[k]);
        k--;
        if (k == 0) break;
        const double r = 1.0 - M->ck[k], rm = sr / s, bk = a * th[k] + b * q[k], bm = (a * st + b * sq) / s;
        const double y = 0.4 * (1.0 - M->ckh[k + 1]) * x0 - w;
        const double dk = (y - rm * x0) / ((r - rm) * ds[k]), dm = (r * x0 - y) / ((r - rm) * s);
        /* own: how much lighter it has to stay could not be read in the note; with 0.1 K the
         * table in its appendix comes out right, mostly to the time step */
        if (bk + dk - bm - dm >= 0.1) { x = dk / (bm - bk); break; }
    }
    const double tk = (1.0 - x) * th[k] + x * st / s, qk = (1.0 - x) * q[k] + x * sq / s;
    const double tm = (st + h + ds[k] * (th[k] - tk)) / s, qm = (sq + e + ds[k] * (q[k] - qk)) / s;
    th[k] = tk; q[k] = qk;
    for (int l = k + 1; l <= kb; l++) { th[l] = tm; q[l] = qm; }
    return kb - k;
}

/* ------------------------------------------------------------------ */
/* dry convective adjustment (3.10)                                    */
/* ------------------------------------------------------------------ */

/* Neighbouring layers whose potential temperature falls with height get their mean, which
 * keeps the enthalpy of the column, until no layer is warmer than the one above it */
void ngm_dry_adjust(const NgmModel *M, double *th)
{
    double t[NZ], w[NZ];
    int from[NZ], n = 0;
    for (int k = M->nz - 1; k >= 0; k--) {
        t[n] = th[k]; w[n] = M->ck[k] * M->dsig[k]; from[n] = k; n++;
        while (n > 1 && t[n - 1] < t[n - 2]) {
            t[n - 2] = (t[n - 2] * w[n - 2] + t[n - 1] * w[n - 1]) / (w[n - 2] + w[n - 1]);
            w[n - 2] += w[n - 1];
            n--;
        }
    }
    for (int m = 0; m < n; m++)
        for (int k = from[m]; k > (m < n - 1 ? from[m + 1] : -1); k--) th[k] = t[m];
}

/* ------------------------------------------------------------------ */
/* rain                                                                */
/* ------------------------------------------------------------------ */

/* how much the saturation humidity changes when condensation warms the air: L/cp dqs/dT */
static double wet_bulb(double qs, double T) { return NGM_LV * NGM_LV * qs / (NGM_CP * NGM_RV * T * T); }

/* let rain (kg/m2) falling into a layer evaporate until the relative humidity is rh */
static double evaporate(double rain, double rh, double p, double dp, double *T, double *q)
{
    const double qs = ngm_qsat(*T, p);
    double e = (rh * qs - *q) / (1.0 + rh * wet_bulb(qs, *T));
    const double all = rain * NGM_G / dp;
    if (e <= 0) return rain;
    if (e >= all) { *q += all; *T -= LCP * all; return 0.0; }
    *q += e; *T -= LCP * e;
    return rain - e * dp / NGM_G;
}

/* temperature of a saturated parcel lifted from p1 to p2 */
static double moist_lift(double t1, double p1, double p2)
{
    const double q1 = ngm_qsat(t1, p1), l = 0.5 * NGM_RD * log(p2 / p1);
    double t = t1 + 0.4 * NGM_KAPPA * t1 * log(p2 / p1);
    for (int it = 0; it < 3; it++) {
        const double q = ngm_qsat(t, p2);
        t -= (NGM_CP * (t - t1) + NGM_LV * (q - q1) - l * (t + t1)) / (NGM_CP * (1.0 + wet_bulb(q, t)) - l);
    }
    return t;
}

/* Convection after Kuo (1965).  dhq is the change of ps q (Pa) in each layer during this step
 * by everything but rain, evaporation from the surface included.  It rains where
 *   1. enough water gathers in the lowest six layers.  own: Hoke et al. do not say how much
 *      that is.  The 1979 report has 5e-6 cb/s in the lowest four layers (4.1), as much as
 *      44 mm of rain a day.  With that the tropics stay quiet until single grid points break
 *      out in storms of more than 200 mm a day.  This is a tenth of it, 5e-7 cb/s.  Divided by
 *      g it is the "5.097 x 10^-8 m rainfall" given for NMC's global model of 1992 (PCMDI's
 *      documentation), which had taken over the NGM's convection in August 1987 (NWS Western
 *      Region Technical Attachment 88-15);
 *   2. air from one of the lowest four layers would become buoyant if lifted.  Of the four
 *      the one on the warmest moist adiabat is used.  Its cloud ends, once it has become
 *      buoyant, below the first two layers in a row that are warmer than it (Phillips 1979).
 *      own: it is lifted dry to its condensation level first; in 1979 it was taken to be
 *      saturated from the start;
 *   3. water gathers in the column below cloud top as a whole.
 * That water is taken back out of the air.  80 per cent of it falls as rain, warming the
 * cloud's layers in proportion to how much warmer the cloud is, and 20 per cent moistens
 * them in proportion to how much moister it is.  The rain then evaporates into the layers it
 * falls through until they reach 48 per cent.  Returns the rain at the ground, kg/m2. */
double ngm_kuo(const NgmModel *M, double ps, double dt, const double *dhq, double *T, double *q)
{
    const int nz = M->nz, kb = nz - 1;
    const double *ds = M->dsig;
    double water = 0;
    for (int k = kb; k > kb - 6; k--) water += dhq[k] * ds[k];
    if (water <= 5e-4 * dt) return 0.0;      /* Pa */

    int ks = kb, base = -1, top = -1, warmer = 0;
    double best = 0, t = 0;
    for (int k = kb; k > kb - 4; k--) {
        const double p = M->sigf[k] * ps;
        double rh = q[k] / ngm_qsat(T[k], p);
        rh = rh < 0.01 ? 0.01 : (rh > 1.0 ? 1.0 : rh);
        const double tl = 1.0 / (1.0 / (T[k] - 55.0) - log(rh) / 2840.0) + 55.0;      /* Bolton (1980) */
        const double the = T[k] / M->ck[k] * exp(LCP * q[k] / tl);
        if (the > best) { best = the; ks = k; t = tl; }
    }
    double p = M->sigf[ks] * ps * pow(t / T[ks], 1.0 / NGM_KAPPA), tc[NZ], qc[NZ];
    for (int k = ks - 1; k > 0; k--) {
        const double pk = M->sigf[k] * ps;
        if (pk > p) continue;
        t = moist_lift(t, p, pk);
        p = pk;
        if (base < 0) base = k;
        tc[k] = t; qc[k] = ngm_qsat(t, pk);
        if (t > T[k]) { top = k; warmer = 0; }
        else if (top >= 0 && ++warmer == 2) break;
    }
    if (top < 0) return 0.0;

    double heat = 0, moist = 0;
    water = 0;
    for (int k = top; k <= kb; k++) water += dhq[k] * ds[k];
    if (water <= 0) return 0.0;
    for (int k = top; k <= kb; k++) {
        q[k] -= dhq[k] / ps;
        if (k > base) continue;
        if (tc[k] > T[k]) heat += (tc[k] - T[k]) * ds[k];
        if (qc[k] > q[k]) moist += (qc[k] - q[k]) * ds[k];
    }
    const double wet = moist > 0 ? 0.2 * water : 0.0, rained = water - wet;
    double rain = 0;
    for (int k = top; k <= kb; k++) {
        const double dp = ds[k] * ps;
        double c = 0;
        if (k <= base) {
            if (tc[k] > T[k]) c = rained * (tc[k] - T[k]) / (heat * ps);
            if (qc[k] > q[k]) q[k] += wet * (qc[k] - q[k]) / (moist * ps);
        }
        T[k] += LCP * c;
        if (rain > 0) rain = evaporate(rain, 0.48, M->sigf[k] * ps, dp, &T[k], &q[k]);
        rain += c * dp / NGM_G;
    }
    return rain;
}

/* Grid-scale rain.  The relative humidity inside a grid volume is taken to be spread evenly
 * 5 per cent either side of its mean R, so the wettest part condenses once R passes
 * 1/1.05 = 95 per cent, and all of it is saturated from 1/0.95 on.  The rain evaporates in
 * drier layers below until they reach the same 95 per cent.  The two top layers are left
 * alone (Phillips 1979).  Returns the rain at the ground, kg/m2. */
double ngm_gridscale_rain(const NgmModel *M, double ps, double *T, double *q)
{
    const double eps = 0.05;
    double rain = 0;
    for (int k = 2; k < M->nz; k++) {
        const double p = M->sigf[k] * ps, dp = M->dsig[k] * ps, qs = ngm_qsat(T[k], p), r = q[k] / qs;
        if (r * (1.0 + eps) > 1.0) {
            const double f = (r * (1.0 + eps) - 1.0) / (2.0 * eps * r);       /* the part that is saturated */
            const double c = (f >= 1.0 ? q[k] - qs : q[k] * eps * f * f) / (1.0 + wet_bulb(qs, T[k]));
            q[k] -= c; T[k] += LCP * c;
            rain += c * dp / NGM_G;
        } else if (rain > 0) rain = evaporate(rain, 1.0 / (1.0 + eps), p, dp, &T[k], &q[k]);
    }
    return rain;
}

/* ------------------------------------------------------------------ */
/* clouds and radiation                                                */
/* ------------------------------------------------------------------ */

/* Heating of each layer by radiation (K/s), sunlight absorbed by the ground and longwave
 * radiation reaching it (W/m2).  Returns the cloud cover. */
static double radiation(const NgmModel *M, double ps, const double *T, const double *q, double tg, double alb,
                        double lat, double day, double flux, double mu, double *rate, double *sw, double *lw)
{
    /* Optical thickness of an overcast layer, for each of the nine equal layers of the Goddard
     * model the solar code was written for (Davies 1982, TCOND) */
    static const double thick[9] = { 0, 1, 2, 4, 6, 6, 8, 8, 8 };
    const int nz = M->nz;
    double pi[NZ + 1], p[NZ], o3[NZ], oz[NZ + 1], c[NZ], tau[NZ], up[NZ + 1], dn[NZ + 1], sun[NZ];
    double cover = 0, clear = 1.0;
    for (int k = 0; k <= nz; k++) pi[k] = 0.01 * M->sigh[k] * ps;
    ngm_rad_ozone(lat, day, nz + 1, pi, oz);
    for (int k = 0; k < nz; k++) {
        p[k] = 0.01 * M->sigf[k] * ps;
        o3[k] = (oz[k + 1] - oz[k]) * 2.1415e-3 / (1.02 * (pi[k + 1] - pi[k]));      /* cm of gas to a mixing ratio */
        /* No cloud below 80 per cent relative humidity, all cloud at 100.  own: Hoke et al. say
         * "monotonically" between; this is the square that Slingo uses.  None in the top ninth
         * of the atmosphere, where the solar code has none either. */
        const double x = M->sigf[k] < 1.0 / 9.0 ? 0.0 : (q[k] / ngm_qsat(T[k], 100.0 * p[k]) - 0.8) / 0.2;
        c[k] = x <= 0 ? 0.0 : (x >= 1 ? 1.0 : x * x);
        clear *= 1.0 - c[k];
        if (c[k] > cover) cover = c[k];
    }
    ngm_rad_longwave(nz, pi, p, T, 0, q, o3, c, tg, 330.0, up, dn);
    for (int k = 0; k < nz; k++) sun[k] = 0;
    *sw = 0;
    if (mu > 0) {
        /* For sunlight the cloudy part of the grid square is as large as the largest layer of
         * cloud, and thinner layers are spread over it (Davies 1982, FCLOUD) */
        for (int k = 0; k < nz; k++)
            tau[k] = cover > 0 ? thick[(int)(9.0 * M->sigf[k])] * 9.0 * M->dsig[k] * c[k] / cover : 0.0;
        const double glint = exp(-18.0 / NGM_PI * asin(mu));                    /* a low sun reflects more (RSURF) */
        *sw = ngm_rad_solar(nz, pi, T, q, oz, tau, cover, 1.0, flux, mu, alb + (1.0 - alb) * glint, alb, sun);
    }
    for (int k = 0; k < nz; k++)
        rate[k] = (dn[k] - up[k] - dn[k + 1] + up[k + 1] + sun[k]) * NGM_G / (NGM_CP * M->dsig[k] * ps);
    *lw = dn[nz];
    return 1.0 - clear;
}

/* The physics of July 1986 let the NGM cool by about 1.5 degrees in 48 hours at almost all
 * levels.  NMC never found the reason, and from 21 October 1987 it corrected the result:
 * "Once each hour, the average potential temperature is computed over the entire hemisphere
 * at each level" and every grid point is moved by the difference from the average at the
 * start (NWS Western Region Technical Attachments 87-44 and 88-14).  Called once before the
 * first step and then after every step of the outermost grid. */
void ngm_hold_mean(NgmModel *M)
{
    const NgmGrid *a = &M->g[0];
    const long hour = (long)(M->time / 3600.0 + 1e-6), before = (long)((M->time - a->dt) / 3600.0 + 1e-6);
    if (M->nstep > 0 && hour == before) return;
    for (int k = 0; k < M->nz; k++) {
        const real *th = a->th + (size_t)k * a->nx * a->ny;
        double sum = 0, area = 0;
        for (int ij = 0; ij < a->nx * a->ny; ij++) {
            if (a->isghost[ij]) continue;
            const double w = 1.0 / a->map2[ij];
            sum += w * th[ij];
            area += w;
        }
        if (M->nstep == 0) { M->thmean[k] = sum / area; continue; }
        const double d = M->thmean[k] - sum / area;
        for (int gi = 0; gi < M->ngrids; gi++) {
            const NgmGrid *g = &M->g[gi];
            const size_t n2 = (size_t)g->nx * g->ny;
            for (size_t ij = 0; ij < n2; ij++) g->th[k * n2 + ij] += d;
        }
    }
}

/* ------------------------------------------------------------------ */
/* one step                                                            */
/* ------------------------------------------------------------------ */

/* one wind component mixed implicitly with conductances c (Pa/s) below each layer, the lowest
 * being the drag of the ground */
static void mix_wind(int nz, const double *dp, const double *c, double dt, double *u)
{
    double a[NZ] = { 0 }, d[NZ] = { 0 };
    for (int k = 0; k < nz; k++) {
        const double up = k > 0 ? c[k - 1] : 0.0, m = dp[k] / dt, b = m + up + c[k] - (k > 0 ? up * a[k - 1] : 0.0);
        a[k] = c[k] / b;
        d[k] = (m * u[k] + (k > 0 ? up * d[k - 1] : 0.0)) / b;
    }
    u[nz - 1] = d[nz - 1];
    for (int k = nz - 2; k >= 0; k--) u[k] = d[k] + a[k] * u[k + 1];
}

static double day_of_year(int y, int m, int d)
{
    static const int cum[12] = { 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 };
    const int leap = (y % 4 == 0 && y % 100 != 0) || y % 400 == 0;
    m = m < 1 ? 1 : (m > 12 ? 12 : m);
    return cum[m - 1] + d + (m > 2 && leap ? 1 : 0);
}

void ngm_physics86(NgmModel *M, NgmGrid *g)
{
    const int nz = M->nz, kb = nz - 1, nx = g->nx, ny = g->ny, phys = M->cfg.physics;
    const size_t n2 = (size_t)nx * ny;
    const double dt = g->dt;

    /* Radiation is worked out for the sun of the middle of an interval and the heating is held
     * through it.  The NGM did so on every step at first and from December 1987 every 15
     * minutes on grid C (NWS Western Region Technical Attachment 88-14).  own: here it is
     * every hour unless the configuration says otherwise, to save time. */
    const double hold = M->cfg.rad_every;
    const int fresh = g->radtime <= g->time + 1.0;
    if (fresh) g->radtime = g->time + hold;
    const double hours = M->cfg.hour + (g->time + 0.5 * hold) / 3600.0;
    const double day = day_of_year(M->cfg.year, M->cfg.month, M->cfg.day) + floor(hours / 24.0);
    NgmSun sun;
    ngm_rad_sun(day, &sun);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            const size_t ij = (size_t)j * nx + i;
            if (g->covered[ij] || (g->isghost && g->isghost[ij])) continue;
            const double ps = g->ps[ij], sk = pow(ps / NGM_P0, NGM_KAPPA), land = g->land[ij], ice = g->ice[ij];
            const int solid = land > 0.5 || ice > 0.5;
            double T[NZ], q[NZ], th[NZ], ex[NZ], dhq[NZ], tg = g->tg[ij];
            for (int k = 0; k < nz; k++) {
                const size_t o = (size_t)k * n2 + ij;
                ex[k] = M->ck[k] * sk;
                th[k] = g->th[o];
                q[k] = g->q[o] > 0 ? g->q[o] : 0;
                T[k] = th[k] * ex[k];
            }

            /* ---- radiation ---- */
            if (phys & NGM_PHYS_RADIATION) {
                if (fresh) {
                    const double phi = g->lat[ij] * NGM_D2R, hang = ((hours + sun.eqt - 12.0) * 15.0 + g->lon[ij]) * NGM_D2R;
                    const double mu = sin(phi) * sin(sun.decl) + cos(phi) * cos(sun.decl) * cos(hang);
                    double rate[NZ], sw, lw;
                    g->cldfrac[ij] = radiation(M, ps, T, q, tg, g->alb[ij], g->lat[ij], day, sun.flux, mu, rate, &sw, &lw);
                    for (int k = 0; k < nz; k++) g->radh[(size_t)k * n2 + ij] = rate[k];
                    g->swnet[ij] = sw;
                    g->lwdn[ij] = lw;
                }
                for (int k = 0; k < nz; k++) th[k] += dt * g->radh[(size_t)k * n2 + ij] / ex[k];
            }

            /* ---- exchange with the ground, and the ground's own temperature ---- */
            const double u1 = g->u[(size_t)kb * n2 + ij], v1 = g->v[(size_t)kb * n2 + ij];
            double cs = 0, h = 0, e = 0, w = 0, van = 0;
            if (phys & NGM_PHYS_SURFACE) {
                const double rho = ps / (NGM_RD * 273.0), speed = sqrt(u1 * u1 + v1 * v1), ta = th[kb] * sk;
                van = 0.8 * (speed > 1.0 ? speed : 1.0);      /* wind at anemometer level; own: no less than 0.8 m/s */
                const double z1 = -NGM_RD * T[kb] / NGM_G * log(M->sigf[kb]);
                const double ri = NGM_G * z1 * 2.0 * (ta - tg) / ((ta + tg) * van * van);
                const double cd = drag_coefficient(surface_roughness(land, g->phis[ij] / NGM_G), van, solid, ri);
                const double ex1 = rho * cd * van, damp = 1.0 / (1.0 + dt * NGM_G * ex1 / (M->dsig[kb] * ps));
                /* own: damp makes the exchange implicit in the lowest layer, so that it cannot overshoot */
                const double ch = NGM_CP * ex1 * damp, ce = (ice > 0.5 && land <= 0.5 ? 0.0 : g->wet[ij]) * ex1 * damp;
                const double qs = ngm_qsat(tg, ps);
                cs = 0.8 * NGM_G * ex1;                        /* the drag acts on the wind at anemometer level */
                h = ch * (tg - ta);
                e = ce * (qs - q[kb]);
                if (solid && (phys & NGM_PHYS_RADIATION)) {
                    /* own: heat capacity of the ground, and its exchange with the soil below */
                    const double cg = 2.0e5, soil = cg * 2.0 * NGM_PI / 86400.0, t3 = NGM_SIGSB * tg * tg * tg;
                    const double dedt = ce * NGM_CP / NGM_LV * wet_bulb(qs, tg);
                    const double net = g->swnet[ij] + g->lwdn[ij] - t3 * tg - h - NGM_LV * e - soil * (tg - g->tdeep[ij]);
                    double d = dt * net / (cg + dt * (4.0 * t3 + ch + NGM_LV * dedt + soil));
                    if (g->alb[ij] > 0.5 && tg + d > 273.15) d = 273.15 - tg;      /* snow and ice melt instead */
                    h += ch * d;
                    e += dedt * d;
                    g->tg[ij] = tg + d;
                }
                const double toth = dt * NGM_G / (NGM_CP * ps * sk);
                g->shf[ij] = h;
                g->lhf[ij] = NGM_LV * e;
                w = 2.5 * rho * cd * sqrt(cd) * van * van * van * toth;      /* 2.5 rho u*^3 (Office Note 318) */
                h *= toth;
                e *= dt * NGM_G / ps;
            }
            if (phys & NGM_PHYS_VDIFF) ngm_mixed_layer(M, th, q, h, e, w);
            else {
                th[kb] += h / M->dsig[kb];
                q[kb] += e / M->dsig[kb];
                if (q[kb] < 0) q[kb] = 0;
            }
            if (phys & NGM_PHYS_DRYADJ) ngm_dry_adjust(M, th);

            /* ---- rain ---- */
            double rain = 0, conv = 0;
            for (int k = 0; k < nz; k++) {
                T[k] = th[k] * ex[k];
                dhq[k] = ps * q[k] - g->ps0[ij] * g->q0[(size_t)k * n2 + ij];
            }
            if (phys & NGM_PHYS_KUO) conv = ngm_kuo(M, ps, dt, dhq, T, q);
            if (phys & NGM_PHYS_LSCOND) rain = ngm_gridscale_rain(M, ps, T, q);
            g->prec[ij] += rain + conv;
            g->precc[ij] += conv;
            for (int k = 0; k < nz; k++) {
                const size_t o = (size_t)k * n2 + ij;
                g->th[o] = th[k] = T[k] / ex[k];
                g->q[o] = q[k];
            }

            /* ---- mixing of momentum (3.5), (3.6), (G.2) ---- */
            /* own: 50 m2/s is the limit for the thicker layers of 1979; the documents do not say
             * what the 16 layers had */
            double c[NZ];
            for (int k = 0; k < kb; k++) {
                const size_t o = (size_t)k * n2 + ij;
                const double du = g->u[o] - g->u[o + n2], dv = g->v[o] - g->v[o + n2], z = M->sigh[k + 1] / 7440.0;
                const double ri = NGM_CP * (th[k] - th[k + 1]) * (ex[k + 1] - ex[k]) / (1.0 + du * du + dv * dv);
                c[k] = phys & NGM_PHYS_VDIFF ? ps * z * z * 2.0 / (M->dsig[k] + M->dsig[k + 1]) * 50.0 / (0.25 + fabs(ri)) : 0.0;
            }
            c[kb] = cs;
            if (g->cmix) for (int k = 0; k < nz; k++) g->cmix[(size_t)k * n2 + ij] = c[k];
            else {
                double u[NZ], v[NZ], dp[NZ];
                for (int k = 0; k < nz; k++) { u[k] = g->u[(size_t)k * n2 + ij]; v[k] = g->v[(size_t)k * n2 + ij]; dp[k] = M->dsig[k] * ps; }
                mix_wind(nz, dp, c, dt, u);
                mix_wind(nz, dp, c, dt, v);
                for (int k = 0; k < nz; k++) { g->u[(size_t)k * n2 + ij] = u[k]; g->v[(size_t)k * n2 + ij] = v[k]; }
            }
        }
}
