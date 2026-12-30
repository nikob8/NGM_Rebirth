/*
 * check_physics.c - the original package against published numbers, and what it must conserve;
 *                   what the modern package must conserve as it makes rain and snow, and how
 *                   mountains hold up its wind; the types of precipitation in textbook columns of
 *                   air; the mountains; the start from an analysis; the assimilation of station pressures
 *
 *   make check
 *
 * Prints each result with the published one in brackets and fails if any is out of range.
 */
#include <stddef.h>
#include <stdio.h>
#include "ngm_rows.h"
#include "radiation_tables.h"

static int failures;

static void verdict(int ok) { puts(ok ? "   ok" : "   FAILED"); failures += !ok; }

/* ------------------------------------------------------------------ */
/* radiation                                                           */
/* ------------------------------------------------------------------ */

typedef struct { double pi[33], ti[33], p[32], t[32], q[32], o3[32]; } Column;

/* the table's 31 layers and the air above them */
static Column column(const RadTable *r)
{
    Column c;
    c.pi[0] = 0; c.ti[0] = r->tl[0];
    for (int k = 0; k < 32; k++) {
        const int l = k > 0 ? k - 1 : 0;
        c.pi[k + 1] = r->p[k]; c.ti[k + 1] = r->t[k];
        c.p[k] = k ? r->pl[l] : 0.5 * r->p[0];
        c.t[k] = r->tl[l]; c.q[k] = r->q[l]; c.o3[k] = r->o3[l];
    }
    return c;
}

static void check_longwave(void)
{
    puts("\nLongwave radiation, clear sky (NASA TM 89270)");
    for (int m = 0; m < 3; m++) {
        const RadTable *r = &rad_table[m];
        const Column c = column(r);
        double up[33], dn[33], sum = 0, most = 0;
        ngm_rad_longwave(32, c.pi, c.p, c.t, c.ti, c.q, c.o3, 0, r->t[31], 300.0, up, dn);
        for (int k = 1; k < 32; k++) {
            const double cool = (up[k] - dn[k] - up[k + 1] + dn[k + 1]) * NGM_G * 864.0 / (NGM_CP * (c.pi[k + 1] - c.pi[k])), d = cool - r->cool[k - 1];
            sum += d * d;
            if (fabs(d) > most) most = fabs(d);
        }
        sum = sqrt(sum / 31);
        printf("  %-19s cooling differs by %.2f C/day rms, %.2f at most;  up at the top %.1f (%.1f), down at the ground %.1f (%.1f) W/m2",
               r->name, sum, most, up[0], r->olr, dn[32], r->dn[31]);
        verdict(sum < 0.15 && most < 0.4 && fabs(up[0] - r->olr) < 1.5 && fabs(dn[32] - r->dn[31]) < 3.0);
    }
}

static void check_sunlight(void)
{
    puts("\nSunlight absorbed, W/m2 (NASA TM 89270)");
    const Column c = column(&rad_table[0]);
    for (int m = 0; m < 3; m++) {
        double oz[33] = { 0 }, tau[32] = { 0 }, a[32], air = 0;
        for (int k = 0; k < 32; k++) oz[k + 1] = oz[k] + c.o3[k] * 1.02 * (c.pi[k + 1] - c.pi[k]) / 2.1415e-3;
        tau[29] = sun_table[m].tau;
        const double ground = ngm_rad_solar(32, c.pi, c.t, c.q, oz, tau, tau[29] > 0, 0.99, 1360.3, cos(sun_table[m].zenith * NGM_D2R), 0.2, 0.2, a);
        for (int k = 0; k < 32; k++) air += a[k];
        printf("  %s:  by the air %.1f (%.1f), by the ground %.1f (%.1f)", sun_table[m].name, air, sun_table[m].air, ground, sun_table[m].ground);
        verdict(fabs(air / sun_table[m].air - 1) < 0.01 && fabs(ground / sun_table[m].ground - 1) < 0.04);
    }
}

/* ------------------------------------------------------------------ */
/* the mixed layer                                                     */
/* ------------------------------------------------------------------ */

/* The appendix of Office Note 318: layers 300 m thick (between the pressures of air at 288 K),
 * 288 K at sea level, steps of 10 minutes, warmed by 22.61 W/m2 or stirred by rho u*^3 =
 * 0.1 kg/s3.  How long until the lowest 2, 3 and 4 layers are mixed.  The note's table was made with 1.25 for the constant of the stirring;
 * the model uses 2.5, which the note says the NGM did. */
static void check_mixed_layer(void)
{
    static const struct { const char *name; double lapse, heat, stir, hours[3]; } t[4] = {
        { "warmed,  -6.5 C/km", -6.5e-3, 22.61, 0, { 3.0, 8.0 + 1.0 / 6, 17.0 + 1.0 / 3 } },
        { "warmed,  +20 C/km", 20e-3, 22.61, 0, { 33.0 + 1.0 / 6, 94.0 + 5.0 / 6, 186.0 + 1.0 / 6 } },
        { "stirred, -6.5 C/km", -6.5e-3, 0, 0.1, { 3.0 + 1.0 / 3, 12.0 + 5.0 / 6, 32.0 + 1.0 / 6 } },
        { "stirred, +20 C/km", 20e-3, 0, 0.1, { 35.5, 139.0 + 5.0 / 6, 346.0 + 1.0 / 6 } } };
    puts("\nMixed layer: hours until the lowest 2, 3 and 4 layers are mixed (Office Note 318, appendix)");
    for (int m = 0; m < 4; m++) {
        const int nz = 10;
        const double ps = 101325.0, t0 = 288.0, dt = 600.0;
        NgmConfig c;
        ngm_default_config(&c, 0);
        c.nz = nz;
        c.sigh[0] = 0;
        for (int k = 1; k <= nz; k++) c.sigh[k] = exp(-NGM_G * 300.0 * (nz - k) / (NGM_RD * t0));
        NgmModel *M = ngm_create(&c);
        double th[NGM_NZMAX], q[NGM_NZMAX], got[3] = { 0 };
        for (int k = 0; k < nz; k++) {
            const double z = 300.0 * (nz - k - 0.5), p = ps * exp(-NGM_G * z / (NGM_RD * t0));
            th[k] = (t0 + t[m].lapse * z) * pow(NGM_P0 / p, NGM_KAPPA);
            q[k] = 9.82e-3 * pow(9.48 / 9.82, nz - 1 - k);
        }
        const double f = dt * NGM_G / (NGM_CP * ps * pow(ps / NGM_P0, NGM_KAPPA));
        for (int n = 1; n < 6 * 500 && !got[2]; n++) {
            const int mixed = ngm_mixed_layer(M, th, q, t[m].heat * f, 0.0, 1.25 * t[m].stir * f);
            for (int l = 0; l < 3; l++) if (!got[l] && mixed >= l + 2) got[l] = n * dt / 3600.0;
        }
        printf("  %s: ", t[m].name);
        int ok = 1;
        for (int l = 0; l < 3; l++) {
            printf("  %.1f (%.1f)", got[l], t[m].hours[l]);
            ok &= fabs(got[l] / t[m].hours[l] - 1) < 0.10;
        }
        verdict(ok);
        ngm_destroy(M);
    }
}

/* ------------------------------------------------------------------ */
/* conservation                                                        */
/* ------------------------------------------------------------------ */

static void check_conservation(void)
{
    puts("\nWhat has to stay the same (relative change)");
    NgmConfig c;
    ngm_default_config(&c, 0);
    ngm_set_numerics(&c, NGM_NUM_ORIGINAL);
    NgmModel *M = ngm_create(&c);
    const int nz = M->nz;
    const double ps = 1.0e5, dt = 300.0, *ds = M->dsig;
    double T[NGM_NZMAX], q[NGM_NZMAX], th[NGM_NZMAX], dhq[NGM_NZMAX];

    /* moist, unstable air of the tropics with water gathering in its lowest layers */
#define SOUNDING(rh1, rh2) \
    for (int k = 0; k < nz; k++) { \
        T[k] = 300.5 * pow(M->sigf[k], 0.19); \
        if (T[k] < 205.0) T[k] = 205.0; \
        q[k] = (M->sigf[k] > 0.7 ? (rh1) : (rh2)) * ngm_qsat(T[k], M->sigf[k] * ps); \
        dhq[k] = k >= nz - 6 ? 0.03 * dt : 0.0; \
    }
#define SUM(x) ({ double s_ = 0; for (int k = 0; k < nz; k++) s_ += (x) * ds[k]; s_; })
#define WATER SUM(q[k]) * ps / NGM_G
#define ENTHALPY SUM(NGM_CP * T[k] + NGM_LV * q[k])

    double w, h;
    for (int m = 0; m < 2; m++) {      /* with moist air above, and with air dry enough for rain to evaporate */
        SOUNDING(0.85, m ? 0.40 : 0.60);
        w = WATER; h = ENTHALPY;
        const double conv = ngm_kuo(M, ps, dt, dhq, T, q), share = conv * NGM_G / (0.03 * dt * (1.0 - M->sigh[nz - 6]));
        printf("  convection, %s air above: water %.0e, enthalpy %.0e;  %.0f%% of the water that gathers falls as rain",
               m ? "dry" : "moist", fabs((WATER + conv) / w - 1), fabs(ENTHALPY / h - 1), 100 * share);
        verdict((m ? share > 0 && share < 0.8 : fabs(share - 0.8) < 1e-9) && fabs((WATER + conv) / w - 1) < 1e-12 && fabs(ENTHALPY / h - 1) < 1e-12);
    }

    SOUNDING(0.94, 1.10);
    w = WATER; h = ENTHALPY;
    const double rain = ngm_gridscale_rain(M, ps, T, q);
    printf("  grid-scale rain: water %.0e, enthalpy %.0e;  %.1f mm", fabs((WATER + rain) / w - 1), fabs(ENTHALPY / h - 1), rain);
    verdict(rain > 0 && fabs((WATER + rain) / w - 1) < 1e-12 && fabs(ENTHALPY / h - 1) < 1e-12);

    for (int k = 0; k < nz; k++) th[k] = 300.0 + 40.0 * (1.0 - M->sigf[k]) + (k % 3 == 0 ? 12.0 : 0.0);
    h = SUM(M->ck[k] * th[k]);
    ngm_dry_adjust(M, th);
    int stable = 1;
    for (int k = 0; k < nz - 1; k++) stable &= th[k] >= th[k + 1];
    printf("  dry adjustment: enthalpy %.0e", fabs(SUM(M->ck[k] * th[k]) / h - 1));
    verdict(stable && fabs(SUM(M->ck[k] * th[k]) / h - 1) < 1e-12);

    SOUNDING(0.60, 0.40);
    for (int k = 0; k < nz; k++) th[k] = T[k] / M->ck[k];
    h = SUM(th[k]); w = SUM(q[k]);
    const int n = ngm_mixed_layer(M, th, q, 0.05, 1e-5, 0.02);
    printf("  mixed layer: heat %.0e, water %.0e;  %d layers", fabs(SUM(th[k]) / (h + 0.05) - 1), fabs(SUM(q[k]) / (w + 1e-5) - 1), n);
    verdict(fabs(SUM(th[k]) / (h + 0.05) - 1) < 1e-12 && fabs(SUM(q[k]) / (w + 1e-5) - 1) < 1e-12);
    ngm_destroy(M);
}

/* ------------------------------------------------------------------ */
/* rain and snow of the modern package                                 */
/* ------------------------------------------------------------------ */

/* one column on the first point of the first grid */
typedef struct { Row z[NZ], T[NZ], q[NZ], sat[NZ], ps, rain, snow; } Air;

static void moist_column(const NgmModel *M, Air *a, double ground, double exponent, double low, double high)
{
    const int nz = M->nz;
    a->ps[0] = 1.0e5f;
    for (int k = nz - 1; k >= 0; k--) {
        double T = ground * pow(M->sigf[k], exponent);
        if (T < 205.0) T = 205.0;
        a->T[k][0] = T;
        a->sat[k][0] = ngm_qsat(T, M->sigf[k] * 1.0e5);
        a->q[k][0] = (M->sigf[k] > 0.8 ? low : high) * a->sat[k][0];
        a->z[k][0] = k == nz - 1 ? -NGM_RD * T / NGM_G * log(M->sigf[k])
                                 : a->z[k + 1][0] + NGM_RD / NGM_G * 0.5 * (T + a->T[k + 1][0]) * log(M->sigf[k + 1] / M->sigf[k]);
    }
}

/* one that the sun has stirred: potential temperature and vapour are the same up to where it is saturated */
static void stirred_column(const NgmModel *M, Air *a, double ps, double ground, double humidity, double above)
{
    const int nz = M->nz;
    const double q = humidity * ngm_qsat(ground, ps);
    double T = ground;
    int cloud = 0;
    a->ps[0] = ps;
    for (int k = nz - 1; k >= 0; k--) {
        if (k < nz - 1) T *= pow(M->sigf[k] / M->sigf[k + 1], cloud ? 0.21 : NGM_KAPPA);
        if (T < 205.0) T = 205.0;
        a->T[k][0] = T;
        a->sat[k][0] = ngm_qsat(T, M->sigf[k] * ps);
        cloud |= a->sat[k][0] < q;
        a->q[k][0] = cloud ? above * a->sat[k][0] : q;
        a->z[k][0] = k == nz - 1 ? -NGM_RD * T / NGM_G * log(M->sigf[k])
                                 : a->z[k + 1][0] + NGM_RD / NGM_G * 0.5 * (T + a->T[k + 1][0]) * log(M->sigf[k + 1] / M->sigf[k]);
    }
}

/* water, and energy with vapour as its zero, of the air in kg/m2 and J/m2 */
static void contents(const NgmModel *M, const NgmGrid *g, const Air *a, double *water, double *energy)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    *water = *energy = 0;
    for (int k = 0; k < M->nz; k++) {
        const double m = M->dsig[k] * a->ps[0] / NGM_G, ice = g->qi[k * n2];
        *water += m * (a->q[k][0] + ice);
        *energy += m * (NGM_CP * a->T[k][0] + NGM_LV * a->q[k][0] - 3.34e5 * ice);
    }
}

static void check_moist(void)
{
    puts("\nRain and snow of the modern package: what goes missing of the water (mm) and of the energy (as mm of rain)");
    static Air a;
    NgmConfig cfg;
    ngm_default_config(&cfg, 0);
    NgmModel *M = ngm_create(&cfg);
    NgmGrid *g = &M->g[0];
    const int at = 0;
    double w0, h0, w, h;

    static const struct { const char *air; double ground, low, high; int rains; } c[] = {
        { "showers, moist tropical air", 301, 0.85, 0.75, 1 }, { "dry air above the cloud base", 301, 0.85, 0.15, 0 }, { "cool, stable air", 280, 0.80, 0.60, 0 } };
    for (int i = 0; i < 3; i++) {
        moist_column(M, &a, c[i].ground, i < 2 ? 0.20 : 0.15, c[i].low, c[i].high);
        contents(M, g, &a, &w0, &h0);
        a.rain[0] = 0;
        ngm_convection(M, g, &at, 1, 400, a.ps, a.z, a.T, a.q, a.sat, a.rain);
        contents(M, g, &a, &w, &h);
        const double lost = w0 - w - a.rain[0], heat = (h - h0) / NGM_LV;
        printf("  %-30s %.2f mm;  water %+.4f, energy %+.4f", c[i].air, a.rain[0], lost, heat);
        verdict((a.rain[0] > 0) == c[i].rains && fabs(lost) < 0.002 && fabs(heat) < 0.002);
    }
    /* dry air under the cloud takes up some of the rain, but does not get moister than 70 % on land */
    static Air was;
    moist_column(M, &a, 308, 0.25, 0.40, 0.70);
    contents(M, g, &a, &w0, &h0);
    was = a;
    g->land[0] = 1;
    ngm_convection(M, g, &at, 1, 400, a.ps, a.z, a.T, a.q, a.sat, a.rain);
    g->land[0] = 0;
    contents(M, g, &a, &w, &h);
    double dried = 0, moist = 0;
    for (int k = 0; k < M->nz; k++) {
        const double dq = a.q[k][0] - was.q[k][0], dh = NGM_CP * (a.T[k][0] - was.T[k][0]) + NGM_LV * dq;
        if (dq <= 0 || fabs(dh) > 0.01 * NGM_LV * dq) continue;             /* a layer of the cloud */
        dried += dq * M->dsig[k] * a.ps[0] / NGM_G;
        moist = fmax(moist, a.q[k][0] / ngm_qsat(a.T[k][0], M->sigf[k] * a.ps[0]));
    }
    printf("  %-30s %.2f of %.2f mm get to the ground;  water %+.4f, energy %+.4f", "showers over dry land", a.rain[0], a.rain[0] + dried,
           w0 - w - a.rain[0], (h - h0) / NGM_LV);
    verdict(a.rain[0] > 0 && dried > 0.2 * a.rain[0] && moist < 0.701 && fabs(w0 - w - a.rain[0]) < 0.002 && fabs(h - h0) < 0.002 * NGM_LV);

    /* over low land showers start, and rain more, where they do not over the sea or on mountains */
    static const struct { const char *air; double ground, high, ps, more[2]; } l[] = {
        { "dry air above",       298, 0.40, 1.0e5, { 0.01, 0.20 } },
        { "moist air above",     301, 0.80, 1.0e5, { 0.10, 0.50 } },
        { "the same, at 800 mb", 301, 0.80, 8.0e4, { 0.00, 0.00 } } };
    for (int i = 0; i < 3; i++) {
        double fell[2], gone = 0;
        for (int land = 0; land < 2; land++) {
            moist_column(M, &a, l[i].ground, 0.20, 0.92, l[i].high);
            a.ps[0] = l[i].ps;
            for (int k = 0; k < M->nz; k++) { a.q[k][0] *= 1.0e5 / l[i].ps; a.sat[k][0] *= 1.0e5 / l[i].ps; }
            contents(M, g, &a, &w0, &h0);
            a.rain[0] = 0;
            g->land[0] = land;
            ngm_convection(M, g, &at, 1, 400, a.ps, a.z, a.T, a.q, a.sat, a.rain);
            contents(M, g, &a, &w, &h);
            fell[land] = a.rain[0];
            gone = fmax(gone, fmax(fabs(w0 - w - a.rain[0]), fabs(h - h0) / NGM_LV));
        }
        g->land[0] = 0;
        printf("  over land and sea, %-19s %.2f and %.2f mm;  lost %.4f", l[i].air, fell[1], fell[0], gone);
        verdict(fell[1] - fell[0] >= l[i].more[0] && fell[1] - fell[0] <= l[i].more[1] && gone < 0.002);
    }
    /* where the pressure at the ground is 860 hPa or more, a cloud over land takes in the layer below the condensation level */
    int from[3], wet[3];                                    /* the lowest layer that the cloud changes, and the lowest saturated one */
    for (int i = 0; i < 3; i++) {
        stirred_column(M, &a, i == 0 ? 85900 : 86100, 305, 0.60, 0.80);
        was = a;
        wet[i] = from[i] = M->nz - 1;
        while (was.q[wet[i]][0] == was.q[M->nz - 1][0]) wet[i]--;
        a.rain[0] = 0;
        g->land[0] = i < 2;
        ngm_convection(M, g, &at, 1, 400, a.ps, a.z, a.T, a.q, a.sat, a.rain);
        while (from[i] > 0 && fabs(NGM_CP * (a.T[from[i]][0] - was.T[from[i]][0]) + NGM_LV * (a.q[from[i]][0] - was.q[from[i]][0])) < 2) from[i]--;
    }
    g->land[0] = 0;
    printf("  the cloud begins %d layers below the condensation level over land at 859 mb, %d at 861 mb, and %d over the sea there",
           from[0] - wet[0], from[1] - wet[1], from[2] - wet[2]);
    verdict(from[0] == wet[0] && from[1] == wet[1] + 1 && from[2] == wet[2]);

    const size_t n2 = (size_t)g->nx * g->ny;
    static const struct { const char *air; double ground, low, high, snow[2], soon[2]; } s[] = {
        { "snowstorm",              268, 1.05, 1.10, { 0.99, 1.01 }, { 0.1, 0.4 } },
        { "snow that melts",        283, 1.05, 1.10, { 0.00, 0.01 }, { 0.2, 0.6 } },
        { "snow into dry cold air", 268, 0.50, 1.10, { 0.99, 1.01 }, { 0.0, 0.1 } } };
    g->dtp = 400;
    for (int i = 0; i < 3; i++) {
        moist_column(M, &a, s[i].ground, 0.19, s[i].low, s[i].high);
        for (int k = 0; k < M->nz; k++) g->qi[k * n2] = 0;
        contents(M, g, &a, &w0, &h0);
        double rain = 0, snow = 0, first = 0;
        for (int n = 0; n < 6 * 9; n++) {               /* six hours */
            ngm_rain_and_snow(M, g, &at, 1, a.ps, a.T, a.q, a.rain, a.snow);
            rain += a.rain[0]; snow += a.snow[0];
            if (n == 2) first = rain + snow;            /* after 20 minutes */
        }
        contents(M, g, &a, &w, &h);
        const double lost = w0 - w - rain - snow, heat = (h - 3.34e5 * snow - h0) / NGM_LV, share = snow / (rain + snow);
        first /= rain + snow;
        printf("  %-30s %.1f mm, %.0f%% of it snow, %.0f%% within 20 minutes;  water %+.4f, energy %+.4f",
               s[i].air, rain + snow, 100 * share, 100 * first, lost, heat);
        verdict(rain + snow > 0 && share >= s[i].snow[0] && share <= s[i].snow[1] &&
                first >= s[i].soon[0] && first <= s[i].soon[1] && fabs(lost) < 0.005 && fabs(heat) < 0.01);
    }

    /* Light snow, made at the same rate in one of the upper layers.  How much of it a layer just above freezing melts must
     * not depend on the time step, air that rises must hold it up, and air that sinks take it down. */
    double part[4], aloft[4];
    for (int n = 0; n < 4; n++) {
        g->dtp = n == 1 ? 400 : 50;
        for (int k = 0; k < M->nz; k++) { g->qi[k * n2] = 0; g->sdot[k * n2] = n < 2 ? 0 : n == 2 ? -2 : 2; }       /* Pa/s */
        for (double t = 0; t < 6 * 3600; t += g->dtp) {
            moist_column(M, &a, 275.5, 0.19, 0.94, 0.94);                       /* the same air at every step, */
            for (int k = 0; k < M->nz; k++) if (a.T[k][0] < 273.15f) a.q[k][0] *= exp1(0.0098f * (a.T[k][0] - 273.15f));    /* no cloud */
            g->qi[5 * n2] += 2e-7 * g->dtp;
            ngm_rain_and_snow(M, g, &at, 1, a.ps, a.T, a.q, a.rain, a.snow);
        }
        part[n] = a.snow[0] / (a.rain[0] + a.snow[0]);
        aloft[n] = 0;
        for (int k = 0; k < M->nz; k++) aloft[n] += g->qi[k * n2] * M->dsig[k] * a.ps[0] / NGM_G;
    }
    printf("  light snow, +1 C at the ground: %.0f%% of it gets there with steps of 50 s, %.0f%% with steps of 400 s", 100 * part[0], 100 * part[1]);
    verdict(part[0] > 0.2 && part[0] < 0.8 && fabs(part[0] - part[1]) < 0.03);
    printf("  how much of it is on its way: %.2f mm in still air, %.2f where the air rises, %.2f where it sinks", aloft[0], aloft[2], aloft[3]);
    verdict(aloft[2] > 1.1 * aloft[0] && aloft[2] < 1.6 * aloft[0] && aloft[3] < 0.9 * aloft[0] && aloft[3] > 0.6 * aloft[0]);

    /* a patch of snow in the air, 1500 km across, in a wind of 20 m/s from the south-west */
    double sum[2] = { 0 }, x[2] = { 0 }, y[2] = { 0 }, scale = 0, least = 1;
    const int k = 6, nx = g->nx, ny = g->ny, steps = 27;
    memset(g->qi, 0, M->nz * n2 * sizeof *g->qi);
    for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
        const size_t ij = k * n2 + (size_t)j * nx + i;
        const double d = hypot(i - nx / 3, j - ny / 3) / 2;
        g->u[ij] = g->v[ij] = 20 / sqrt(2);
        g->qi[ij] = d < 1 ? 1e-4 * (1 + cos(NGM_PI * d)) : 0;
    }
    g->dtp = 800;
    for (int n = 0; n < 2; n++) {
        for (int j = 0; j < ny; j++) for (int i = 0; i < nx; i++) {
            const double c = g->qi[k * n2 + (size_t)j * nx + i];
            sum[n] += c; x[n] += c * i; y[n] += c * j; least = c < least ? c : least;
            scale += c * g->fm[(size_t)j * nx + i];
        }
        x[n] /= sum[n]; y[n] /= sum[n];
        if (!n) for (int t = 0; t < steps; t++) ngm_drift(M, g);
    }
    const double way = 20 / sqrt(2) * steps * g->dtp / g->dx * scale / (sum[0] + sum[1]);
    printf("  snow in a wind of 20 m/s: %.2f points east and %.2f north in 6 h (%.2f);  %.1f%% of it is left", x[1] - x[0], y[1] - y[0], way, 100 * sum[1] / sum[0]);
    verdict(fabs(x[1] - x[0] - way) < 0.1 && fabs(y[1] - y[0] - way) < 0.1 && least >= 0 && fabs(sum[1] / sum[0] - 1) < 0.05);
    ngm_destroy(M);
}

/* ------------------------------------------------------------------ */
/* precipitation type                                                  */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/* mountains within a grid square                                      */
/* ------------------------------------------------------------------ */

/* A steady wind over mountains, in stable air of the same temperature all the way up.  Waves take from the whole column
 * what they press on the ground with; air that is too slow to climb the mountains is held back below their tops. */
static void check_drag(void)
{
    puts("\nWind of 10 m/s over mountains within a grid square of the modern physics; formula in brackets");
    NgmConfig cfg;
    ngm_default_config(&cfg, 0);
    NgmModel *M = ngm_create(&cfg);
    NgmGrid *g = &M->g[0];
    const int at[1] = { 0 }, nz = M->nz;
    const double dt = 60, T = 270, N = NGM_G / sqrt(NGM_CP * T), rho = 1.0e5 / (NGM_RD * T);
    static const double tops[3] = { 0, 200, 1000 };
    for (int m = 0; m < 3; m++) {
        Row z[NZ], t[NZ], q[NZ], ex[NZ], u[NZ], v[NZ], ps = { 1.0e5f };
        for (int k = 0; k < nz; k++) {
            t[k][0] = T;
            q[k][0] = 0;
            ex[k][0] = M->ck[k];
            z[k][0] = -NGM_RD * T / NGM_G * log(M->sigf[k]);
            u[k][0] = 8;
            v[k][0] = 6;
        }
        g->hills[0] = tops[m];
        ngm_mountain_drag(M, g, at, 1, dt, ps, z, t, q, ex, u, v);
        const double climbs = 0.5 * 10 / N, over = tops[m] < climbs ? tops[m] : climbs;
        double lost = 0, above = 0, turned = 0;
        for (int k = 0; k < nz; k++) {
            const double less = (10 - (0.8 * u[k][0] + 0.6 * v[k][0])) * M->dsig[k] * 1.0e5 / NGM_G / dt;
            lost += less;
            if (z[k][0] > tops[m]) above += less;
            turned = most(turned, fabs(0.6 * u[k][0] - 0.8 * v[k][0]));
        }
        const double waves = 6e-5 * rho * N * 10 * over * over;
        if (m < 2) {
            printf("  %4.0f m high: drag of %.3f Pa [%.3f]", tops[m], lost, waves);
            verdict(fabs(lost - waves) < 0.02 * waves + 1e-6 && turned < 1e-5);
        } else {
            printf("  %4.0f m high, where it can climb %.0f m: %.2f Pa, %.2f of them by waves; %.1f m/s are left near the ground", tops[m], climbs, lost,
                   waves, hypot(u[nz - 1][0], v[nz - 1][0]));
            verdict(lost > 1.5 * waves && above < waves && u[nz - 1][0] > 0 && turned < 1e-5);
        }
    }
    ngm_destroy(M);
}

static void check_types(void)
{
    puts("\nPrecipitation type, both sets of layers (C at 1000, 925, 850, 700, 500 and 300 mb)");
    static const char *const name[] = { "snow", "sleet", "freezing rain", "rain" };
    static const double p[] = { 1000, 925, 850, 700, 500, 300 };
    /* the air is saturated between the two pressures (mb) and has 30% humidity elsewhere */
    static const struct { const char *air; double t[6], base, top; int type, own; } c[] = {          /* own: of the model's own snow */
        { "cold all the way down",             { -4, -6, -8, -14, -30, -50 }, 1000, 0, NGM_SNOW, NGM_SNOW },
        { "warm near the ground",              { 8, 5, 2, -6, -22, -45 }, 1000, 0, NGM_RAIN, NGM_SNOW },
        { "warm air over shallow cold air",    { -3, 1, 5, -1, -18, -45 }, 1000, 0, NGM_FREEZING_RAIN, NGM_SNOW },
        { "warm air over deep cold air",       { -10, -7, 2, -3, -20, -45 }, 1000, 0, NGM_SLEET, NGM_SLEET },
        { "low cloud too warm for ice, frost", { -2, -3, -3, -1, -20, -50 }, 1000, 800, NGM_FREEZING_RAIN, NGM_SNOW },
        { "just above freezing, moist",        { 3, 0, -4, -12, -28, -50 }, 1000, 0, NGM_RAIN, NGM_SNOW },
        { "just above freezing, dry",          { 3, 0, -4, -12, -28, -50 }, 880, 0, NGM_SNOW, NGM_SNOW },
    };
    NgmModel *M[2];
    for (int n = 0; n < 2; n++) {
        NgmConfig cfg;
        ngm_default_config(&cfg, 0);
        ngm_set_numerics(&cfg, n ? NGM_NUM_ORIGINAL : NGM_NUM_MODERN);
        M[n] = ngm_create(&cfg);
    }
    int amounts = 1;
    for (size_t i = 0; i < sizeof c / sizeof *c; i++) {
        int type[2];
        for (int n = 0; n < 2; n++) {
            double T[NGM_NZMAX], q[NGM_NZMAX];
            for (int k = 0; k < M[n]->nz; k++) {
                const double at = 1000.0 * M[n]->sigf[k];
                int l = 0;
                while (l < 4 && at < p[l + 1]) l++;
                T[k] = 273.15 + c[i].t[l] + (c[i].t[l + 1] - c[i].t[l]) * (p[l] - at) / (p[l] - p[l + 1]);
                q[k] = (at < c[i].base && at > c[i].top ? 1.0 : 0.3) * ngm_qsat(T[k], 100.0 * at);
            }
            type[n] = ngm_precip_type(M[n], 1.0e5, T, q);
            if (n) continue;
            /* 3 mm of rain, 1 mm of showers and 2 mm of snow in the modern physics */
            NgmGrid *g = &M[0]->g[0];
            double want[4] = { 0 };
            want[c[i].type] += 4; want[c[i].own] += 2;
            g->ps[0] = 1.0e5; g->prec[0] = g->precc[0] = 0;
            for (int l = 0; l < 3; l++) g->frozen[l][0] = 0;
            ngm_add_rain_and_snow(M[0], g, 0, 3, 2, 1, T, q);
            for (int l = 0; l < 3; l++) amounts &= fabs(g->frozen[l][0] - want[l]) < 1e-9;
            amounts &= fabs(g->prec[0] - 6) < 1e-9 && fabs(g->precc[0] - 1) < 1e-9;
        }
        printf("  %-34s", c[i].air);
        for (int l = 0; l < 6; l++) printf("%4.0f", c[i].t[l]);
        printf("   %s", name[type[0]]);
        if (type[1] != type[0]) printf(" / %s", name[type[1]]);
        verdict(type[0] == c[i].type && type[1] == c[i].type);
    }
    printf("  the model's own snow stays snow, or becomes sleet, in all of these, and the amounts add up");
    verdict(amounts);
    for (int n = 0; n < 2; n++) ngm_destroy(M[n]);
}

/* ------------------------------------------------------------------ */
/* terrain                                                             */
/* ------------------------------------------------------------------ */

/* An atmosphere at rest, as a starting analysis that knows no mountains, and of the coasts only that there is land
 * between 165 W and 55 W in squares of 5 degrees.  The modern mode's nests must have their mountains and coasts all the
 * same, in the right places, and the original mode none.  Heights are of the country around each place.  Then the modern
 * mode runs for six hours without physics: the moisture above the mountains must stay what the air has at that
 * pressure, and not be mixed up from the valleys. */
static void check_terrain(void)
{
    puts("\nTerrain of the 45 km grid, m: mean height of the land (roughly what a map shows)");
    static const struct { const char *place; double lat, lon, low, high; } c[] = {
        { "Leadville, Colorado",         39.2, -106.3, 2700, 3300 },
        { "Snowshoe, West Virginia",     38.4,  -80.0,  600,  900 },
        { "Asheville, North Carolina",   35.6,  -82.6,  600,  900 },
        { "Wichita, Kansas",             37.7,  -97.3,  350,  450 },
        { "Chicago, Illinois",           41.9,  -87.8,  150,  230 },
        { "New Orleans, Louisiana",      30.0,  -90.1,    0,   20 },
        { "the Atlantic off Bermuda",    34.0,  -66.0,   -5,    5 },
    };
    enum { NLAT = 37, NLON = 72, NLEV = 8, N = NLAT * NLON };
    static const float plev[NLEV] = { 100, 200, 300, 400, 500, 700, 850, 1000 }, tlev[NLEV] = { 215, 219, 230, 243, 254, 271, 280, 287 };
    static float z[NLEV * N], t[NLEV * N], q[NLEV * N], still[NLEV * N], flat[N], land[N], ground[N];
    double height = 100;
    for (int k = NLEV - 1; k >= 0; k--) {
        if (k < NLEV - 1) height += NGM_RD / NGM_G * 0.5 * (tlev[k] + tlev[k + 1]) * log(plev[k + 1] / plev[k]);
        for (int n = k * N; n < (k + 1) * N; n++) { z[n] = height; t[n] = tlev[k]; q[n] = 0.006 * pow(plev[k] / 1000, 3); }
    }
    for (int n = 0; n < N; n++) { land[n] = n % NLON >= 39 && n % NLON <= 61; ground[n] = land[n] ? 262 : 282; }
    const NgmAnalysis A = { NLAT, NLON, NLEV, -90, 5, 0, 5, plev, z, t, still, still, q, flat, land, ground, flat };
    NgmModel *M[2];
    for (int n = 0; n < 2; n++) {
        NgmConfig cfg;
        ngm_default_config(&cfg, n ? NGM_LAYOUT_1985 : NGM_LAYOUT_WIDE);
        ngm_set_numerics(&cfg, n ? NGM_NUM_ORIGINAL : NGM_NUM_MODERN);
        cfg.physics = 0;
        M[n] = ngm_create(&cfg);
        ngm_init_analysis(M[n], &A);
    }
    for (size_t i = 0; i < sizeof c / sizeof *c; i++) {
        double h[2];
        for (int n = 0; n < 2; n++) {
            const NgmGrid *g = &M[n]->g[2];
            double x, y;
            ngm_latlon_to_xy(M[n], c[i].lat, c[i].lon, &x, &y);
            const double fi = (x - g->x0) / g->dx, fj = (y - g->y0) / g->dx, a = fi - floor(fi), b = fj - floor(fj);
            const real *f = g->phis + (size_t)floor(fj) * g->nx + (size_t)floor(fi);
            h[n] = ((1 - b) * ((1 - a) * f[0] + a * f[1]) + b * ((1 - a) * f[g->nx] + a * f[g->nx + 1])) / NGM_G;
        }
        printf("  %-28s %5.0f  (%.0f to %.0f)", c[i].place, h[0], c[i].low, c[i].high);
        verdict(h[0] >= c[i].low && h[0] <= c[i].high && h[1] == 0);
    }
    const NgmGrid *g = &M[0]->g[2];
    const int nx = g->nx, low = M[0]->nz - 1;
    static const struct { const char *place; double lat, lon; int land; } w[] = {
        { "Lake Superior", 47.7, -87.5, 0 }, { "Lake Michigan", 43.5, -87.0, 0 }, { "Lake Erie", 42.3, -81.0, 0 },
        { "Milwaukee", 43.0, -88.4, 1 }, { "Detroit", 42.5, -83.7, 1 }, { "Pittsburgh", 40.4, -80.0, 1 }, { "Florida", 28.3, -81.5, 1 },
        { "the Gulf of Mexico", 26.0, -90.0, 0 } };
    int right = 1, apart = 1;
    printf("  coasts: ");
    for (size_t i = 0; i < sizeof w / sizeof *w; i++) {
        double x, y;
        ngm_latlon_to_xy(M[0], w[i].lat, w[i].lon, &x, &y);
        const int is = g->land[(size_t)floor((y - g->y0) / g->dx + 0.5) * nx + (size_t)floor((x - g->x0) / g->dx + 0.5)] > 0.5;
        printf("%s%s %s", i ? ", " : "", w[i].place, is ? "land" : "water");
        right &= is == w[i].land;
    }
    verdict(right);
    /* of water that the analysis knows nothing of within 15 degrees the model takes it that it is frozen in this cold.
     * This analysis has land from 165W to 55W, and the grid goes on to Siberia and Greenland. */
    int frozen = 0;
    for (int ij = 0; ij < nx * g->ny; ij++) {
        if (g->lat[ij] <= 25 || fabs(g->lon[ij] + 110) > 65) continue;
        const int water = g->land[ij] <= 0.5, ice = g->ice[ij] > 0.5;
        /* the land of the analysis lies at sea level, and the mountains of the model are colder by their height */
        const double own = water ? (ice ? 262 : 282) : 262 - 0.0065 * g->phis[ij] / NGM_G;
        apart &= fabs(g->tg[ij] - own) < 0.01 && !(ice && !water);
        frozen += ice;
    }
    printf("  land and water have temperatures of their own, right up to the coast");
    verdict(apart && frozen > 0);
    double was = 0, is = 0;
    for (int pass = 0; pass < 2; pass++) {
        double sum = 0;
        int count = 0;
        for (int j = 9; j < g->ny - 9; j++)
            for (int i = 9; i < nx - 9; i++) {
                const int ij = j * nx + i;
                const double h = g->phis[ij], around = 0.25 * (g->phis[ij - 2] + g->phis[ij + 2] + g->phis[ij - 2 * nx] + g->phis[ij + 2 * nx]);
                if (h - around < 300 * NGM_G) continue;           /* summits: 300 m above the country around them */
                sum += g->q[(size_t)low * nx * g->ny + ij] / pow(M[0]->sigf[low] * g->ps[ij] / 1e5, 3) / 0.006;
                count++;
            }
        *(pass ? &is : &was) = sum / count;
        if (!pass) while (M[0]->time < 6 * 3600) ngm_step(M[0]);
    }
    printf("  moisture at the summits after 6 h at rest: %+.1f%%", 100 * (is / was - 1));
    verdict(fabs(is / was - 1) < 0.03);
    for (int n = 0; n < 2; n++) ngm_destroy(M[n]);
}

/* ------------------------------------------------------------------ */
/* the ground of the modern package                                    */
/* ------------------------------------------------------------------ */

/* One point of open land.  Where heat comes and goes once a day its soil warms and cools about as an even, deep ground does.
 * Snow in the sun stays at 0 C until it has melted.  And if the ground is as warm as the air, the wind grows with the
 * logarithm of the height, while on a clear night the air at 2 m is between the two. */
static void check_ground(void)
{
    puts("\nThe ground of the modern physics; formulas in brackets");
    NgmConfig cfg;
    ngm_default_config(&cfg, 0);
    NgmModel *M = ngm_create(&cfg);
    NgmGrid *g = &M->g[0];
    const int at = 0, day = 86400, dt = 300;
    const double turn = 2 * M_PI / day, holds = 2.2e6, wet = 0.5, passes = 0.5 + wet;
    float cover = 0, gains, loses = 0;
    g->land[0] = 1; g->open[0] = 1; g->soilw[0] = wet;
    g->tg[0] = g->ts1[0] = g->ts2[0] = g->tdeep[0] = 290;
    double low = 1e3, high = 0;
    for (int n = 0; n < 10 * day / dt; n++) {
        gains = 100 * sin(turn * (n + 0.5) * dt);
        ngm_ground_step(g, &at, 1, dt, &cover, &gains, &loses);
        if (n >= 9 * day / dt) { low = fmin(low, g->ts1[0]); high = fmax(high, g->ts1[0]); }
    }
    /* the mean of a wave that dies away with depth d, over the upper 7 cm */
    const double d = sqrt(2 * passes / (holds * turn)), h = 0.07 / d;
    const double wave = 100 / sqrt(turn * holds * passes) * hypot(1 - exp(-h) * cos(h), exp(-h) * sin(h)) / (M_SQRT2 * h);
    printf("  soil 0-7 cm deep, with 100 W/m2 up and down once a day: %.1f C up and down [%.1f]", 0.5 * (high - low), wave);
    verdict(fabs(0.5 * (high - low) / wave - 1) < 0.25);

    cover = 1; gains = 100;
    g->swe[0] = 40;
    g->tg[0] = g->tsnow[0] = g->ts1[0] = g->ts2[0] = g->tdeep[0] = 273.15;
    high = 0;
    for (int n = 0; n < 6 * 3600 / dt; n++) {
        ngm_ground_step(g, &at, 1, dt, &cover, &gains, &loses);
        high = fmax(high, g->tg[0]);
    }
    const double melts = 100 * 6 * 3600 / 3.34e5;
    printf("  snow with 100 W/m2 for 6 h: %.2f mm of water melt [%.2f], at %.2f C", 40 - g->swe[0], melts, high - 273.15);
    verdict(fabs(40 - g->swe[0] - melts) < 0.02 * melts && fabs(high - 273.15) < 0.01);

    /* air of 280 K above ground as warm for its pressure, and above ground 8 degrees colder */
    const size_t n2 = (size_t)g->nx * g->ny, ij = n2 / 2, low_layer = (M->nz - 1) * n2 + ij;
    float *out = malloc(n2 * sizeof(float));
    ngm_init_rest_at(M, 0, 40.0, -100.0, 5e5, 0);
    ngm_diag(M, 0, NGM_F_T2M, out);
    const double sk = g->sk[ij], th = 280 / (M->ck[M->nz - 1] * sk), z0 = 0.1, zl = NGM_RD * 280 / NGM_G * -log(M->sigf[M->nz - 1]);
    double wind[2], temperature[2];
    for (int i = 0; i < 2; i++) {
        g->land[ij] = 1; g->open[ij] = 1; g->hills[ij] = 0; g->z0[ij] = z0;
        g->th[low_layer] = th; g->q[low_layer] = 0; g->u[low_layer] = 3; g->v[low_layer] = 4;
        g->tg[ij] = th * sk - 8 * i;
        g->time = 3600;
        double at10[2];
        for (int f = 0; f < 2; f++) { ngm_diag(M, 0, NGM_F_U10 + f, out); at10[f] = out[ij]; }
        wind[i] = hypot(at10[0], at10[1]);
        ngm_diag(M, 0, NGM_F_T2M, out);
        temperature[i] = out[ij] + 273.15 - g->tg[ij];
    }
    const double neutral = 5 * log(10 / z0) / log(zl / z0);
    printf("  a wind of 5 m/s at %.0f m is %.2f m/s at 10 m [%.2f]; over ground 8 C colder than the air it is %.2f there, and at 2 m the air is %.1f C warmer than the ground",
           zl, wind[0], neutral, wind[1], temperature[1]);
    verdict(fabs(wind[0] - neutral) < 0.02 && wind[1] < 0.8 * wind[0] && fabs(temperature[0]) < 0.01 && temperature[1] > 1 && temperature[1] < 6);

    /* the same air as the soundings have it, with as much water as it can hold at 0 C, where the formula has 6.112 hPa */
    const double p = M->sigf[M->nz - 1] * g->ps[ij];
    double has[4];
    g->q[low_layer] = NGM_EPS * 611.2 / (p - (1 - NGM_EPS) * 611.2);
    for (int f = 0; f < 4; f++) { ngm_diag_layer(M, 0, "tduv"[f], M->nz - 1, out); has[f] = out[ij]; }
    printf("  a sounding there has %.2f C [6.85], a dew point of %.2f C [0] and a wind of %.2f m/s [5]", has[0], has[0] - has[1], hypot(has[2], has[3]));
    verdict(fabs(has[0] - 6.85) < 0.01 && fabs(has[1] - 6.85) < 0.01 && fabs(hypot(has[2], has[3]) - 5) < 0.01);
    free(out);
    ngm_destroy(M);
}

/* ------------------------------------------------------------------ */
/* the start                                                           */
/* ------------------------------------------------------------------ */

/* The same with 100 kg/m2 of snow, soil that is 12, 10 and 8 degrees warmer than the air and rather dry, read from a file
 * in memory: on the 91 km grid's land they must be the same but for the temperatures, which go to the height of the mountains.
 * Without them, as in older files, the ground has no snow where the air is too warm for it. */
static void check_ground_start(const NgmAnalysis *A, double T0, double lapse)
{
    const size_t n2 = (size_t)A->nlat * A->nlon, level = n2 * A->nlev, shorter = 66 + (A->nlev + 5 * level + 4 * n2) * sizeof(float);
    unsigned char *file = malloc(shorter + 5 * n2 * sizeof(float));
    const int dims[3] = { A->nlat, A->nlon, A->nlev }, date[4] = { 1993, 3, 12, 12 };
    const double geo[4] = { A->lat0, A->dlat, A->lon0, A->dlon };
    memcpy(file, "NGMA1\n", 6);
    memcpy(file + 6, dims, 12);
    memcpy(file + 18, geo, 32);
    memcpy(file + 50, date, 16);
    float *to = malloc(shorter + 5 * n2 * sizeof(float)), *p = to;
    const float *fields[10] = { A->plev, A->z, A->t, A->u, A->v, A->q, A->zs, A->lsm, A->tsfc, A->ice };
    for (int f = 0; f < 10; f++) { const size_t len = f == 0 ? (size_t)A->nlev : f < 6 ? level : n2; memcpy(p, fields[f], len * sizeof(float)); p += len; }
    for (size_t n = 0; n < n2; n++) p[(ptrdiff_t)n - 3 * (ptrdiff_t)n2] = 1;         /* land everywhere */
    const float more[5] = { 100, T0 + 12, T0 + 10, T0 + 8, 0.3f };
    for (int f = 0; f < 5; f++) for (size_t n = 0; n < n2; n++) *p++ = more[f];
    memcpy(file + 66, to, (p - to) * sizeof(float));
    double worst[2] = { 0, 0 };
    int land[2] = { 0, 0 };
    for (int with = 0; with < 2; with++) {
        NgmAnalysis B;
        NgmConfig cfg;
        int read[4];
        float *owned = 0;
        ngm_default_config(&cfg, NGM_LAYOUT_1991);
        NgmModel *M = ngm_create(&cfg);
        if (!M || ngm_parse_analysis(file, shorter + with * 5 * n2 * sizeof(float), &B, read, &owned) || ngm_init_analysis(M, &B)) { puts("  no model"); failures++; return; }
        const NgmGrid *g = &M->g[1];
        for (size_t ij = 0; ij < (size_t)g->nx * g->ny; ij++) {
            /* its outer rows come from the coarser grid, and towards the equator the start becomes the mean of north and south */
            const int i = ij % g->nx, j = ij / g->nx, edge = NGM_NBAND;
            if (g->land[ij] <= 0.5 || g->lat[ij] < 20 || i < edge || j < edge || i >= g->nx - edge || j >= g->ny - edge) continue;
            const double here = T0 - lapse * g->phis[ij] / NGM_G;
            land[with]++;
            worst[with] = fmax(worst[with], fabs(g->tg[ij] - here));
            if (with) {
                worst[1] = fmax(worst[1], fmax(fabs(g->swe[ij] - 100), fabs(g->soilw[ij] - 0.3)));
                worst[1] = fmax(worst[1], fmax(fabs(g->ts1[ij] - here - 12), fmax(fabs(g->ts2[ij] - here - 10), fabs(g->tdeep[ij] - here - 8))));
            } else if (here > 271 && g->swe[ij] > 0) worst[0] = 99;
        }
        free(owned);
        ngm_destroy(M);
    }
    printf("  snow and soil from the analysis: %.3f off at most;  the ground without them %.3f", worst[1], worst[0]);
    verdict(land[0] > 1000 && land[1] == land[0] && worst[0] < 0.02 && worst[1] < 0.02);
    free(to);
    free(file);
}

/* How closely the modern mode reads an analysis.  This one is of an atmosphere at rest that gets 6.5 degrees colder with
 * every kilometre.  It has thirteen levels, and the model must find the pressure at the height of its mountains, the
 * temperature of its layers, and with these the height of the 500 mb level. */
static void check_start(void)
{
    puts("\nReading an analysis of 13 levels, in air that gets 6.5 C colder per km: the largest errors on the 45 km grid");
    enum { NLAT = 19, NLON = 36, NLEV = 13, N = NLAT * NLON };
    static const float plev[NLEV] = { 50, 100, 150, 200, 250, 300, 400, 500, 600, 700, 850, 925, 1000 };
    static float z[NLEV * N], t[NLEV * N], none[NLEV * N], ground[N];
    const double lapse = 0.0065, T0 = 288, p0 = 1013.25, x = NGM_RD * lapse / NGM_G;
    for (int n = 0; n < NLEV * N; n++) {
        t[n] = T0 * pow(plev[n / N] / p0, x);
        z[n] = (T0 - t[n]) / lapse;
    }
    for (int n = 0; n < N; n++) ground[n] = T0;
    const NgmAnalysis A = { NLAT, NLON, NLEV, -90, 10, 0, 10, plev, z, t, none, none, none, none, none, ground, none };
    NgmConfig cfg;
    ngm_default_config(&cfg, NGM_LAYOUT_WIDE);
    NgmModel *M = ngm_create(&cfg);
    if (!M || ngm_init_analysis(M, &A)) { puts("  no model"); failures++; return; }
    const int filter = M->unsettled;
    const NgmGrid *g = &M->g[2];
    const size_t n2 = (size_t)g->nx * g->ny;
    float *z500 = malloc(n2 * sizeof(float));
    double pressure = 0, temperature = 0, height = 0;
    ngm_diag(M, 2, NGM_F_Z500, z500);
    for (size_t ij = 0; ij < n2; ij++) {
        const int i = ij % g->nx, j = ij / g->nx, edge = NGM_NBAND;      /* its outer rows come from the coarser grid */
        if (i < edge || j < edge || i >= g->nx - edge || j >= g->ny - edge) continue;
        const double ps = g->ps[ij], sk = pow(ps / NGM_P0, NGM_KAPPA);
        pressure = fmax(pressure, fabs(0.01 * ps - p0 * pow(1 - lapse * g->phis[ij] / NGM_G / T0, 1 / x)));
        height = fmax(height, fabs(z500[ij] - (T0 - T0 * pow(500 / p0, x)) / lapse));
        for (int k = 0; k < M->nz; k++) {
            const double p = 0.01 * M->sigf[k] * ps;
            if (p > 100) temperature = fmax(temperature, fabs(g->th[k * n2 + ij] * M->ck[k] * sk - T0 * pow(p / p0, x)));
        }
    }
    printf("  pressure at the ground %.2f hPa, temperature of the layers below 100 mb %.2f C, 500 mb height %.1f m", pressure, temperature, height);
    verdict(pressure < 0.02 && temperature < 0.05 && height < 1);
    free(z500);
    ngm_destroy(M);
    check_ground_start(&A, T0, lapse);

    puts("The original mode, from that analysis and from one with ten more levels");
    enum { MORE = 23 };
    static const float plev2[MORE] = { 50, 70, 100, 150, 200, 250, 300, 350, 400, 450, 500, 550, 600, 650, 700, 750, 800, 850, 900, 925, 950, 975, 1000 };
    static float z2[MORE * N], t2[MORE * N], u2[MORE * N], none2[MORE * N], u[NLEV * N];
    for (int n = 0; n < MORE * N; n++) {
        t2[n] = T0 * pow(plev2[n / N] / p0, x);
        z2[n] = (T0 - t2[n]) / lapse;
        u2[n] = 0.001 * plev2[n / N] * (1000 - plev2[n / N]) / 10;
    }
    for (int n = 0; n < NLEV * N; n++) u[n] = 0.001 * plev[n / N] * (1000 - plev[n / N]) / 10;
    const NgmAnalysis two[2] = { { NLAT, NLON, NLEV, -90, 10, 0, 10, plev, z, t, u, none, none, none, none, ground, none },
                                 { NLAT, NLON, MORE, -90, 10, 0, 10, plev2, z2, t2, u2, none2, none2, none, none, ground, none } };
    ngm_default_config(&cfg, NGM_LAYOUT_1985);
    ngm_set_numerics(&cfg, NGM_NUM_ORIGINAL);
    NgmModel *O[2];
    int same = 1;
    for (int i = 0; i < 2; i++) if (!(O[i] = ngm_create(&cfg)) || ngm_init_analysis(O[i], &two[i])) { puts("  no model"); failures++; return; }
    for (int gi = 0; gi < O[0]->ngrids; gi++) {
        const NgmGrid *a = &O[0]->g[gi], *b = &O[1]->g[gi];
        const size_t n2 = (size_t)a->nx * a->ny * sizeof(real);
        same &= !memcmp(a->ps, b->ps, n2) && !memcmp(a->th, b->th, n2 * O[0]->nz) && !memcmp(a->u, b->u, n2 * O[0]->nz) && !memcmp(a->ud, b->ud, n2 * O[0]->nz);
    }
    printf("  %s", same ? "the same to the last digit" : "not the same");
    verdict(same);
    printf("  the digital filter follows the start of the modern mode and not that of the original");
    verdict(filter && !O[0]->unsettled && !O[1]->unsettled);
    ngm_destroy(O[0]);
    ngm_destroy(O[1]);
}

/* ------------------------------------------------------------------ */
/* station pressures                                                   */
/* ------------------------------------------------------------------ */

static NgmModel *still_air(double mountain)
{
    NgmConfig cfg;
    ngm_default_config(&cfg, NGM_LAYOUT_1991);
    cfg.physics = 0;
    NgmModel *M = ngm_create(&cfg);
    if (M) ngm_init_rest_at(M, mountain, 40.0, -100.0, 5e5, 0);
    return M;
}

/* n stations at a place, off thousandths away from what the model has there */
static void station(NgmModel *M, NgmObs *o, double lat, double lon, double off)
{
    memset(o, 0, sizeof *o);
    o->lat = lat; o->lon = lon; o->height = 0; o->p = 1e5;
    ngm_compare(M, o, 1);
    o->p = o->guess * exp(0.001 * off);
    o->use = NGM_OBS_USE;
}

/* the model's pressure at a station, in thousandths off what it was when station() looked */
static double moved(NgmModel *M, const NgmObs *o, double off)
{
    NgmObs now = *o;
    ngm_compare(M, &now, 1);
    return 1000 * log(now.guess / o->p) + off;
}

static void check_assimilation(void)
{
    puts("\nStation pressures (optimum interpolation), in air at rest; what the formulas give in brackets");
    NgmAssim a;
    ngm_assim_defaults(&a);
    a.err_guess = 1.0; a.err_obs = 0.5; a.err_height = 0; a.hours = 0;
    NgmObs o[8];
    NgmModel *M = still_air(0);
    if (!M) { puts("  no model"); failures++; return; }

    /* one station; a second one, only compared with, where half of the correction is to be left */
    const double north = 1.0 / (NGM_AE * NGM_D2R);
    station(M, &o[0], 40, -95, -2);
    station(M, &o[1], 40 + a.spread * north, -95, 0);
    o[1].use = NGM_OBS_COMPARE;
    ngm_assimilate(M, &a, o, 2);
    printf("  one station, 2 hPa lower: %.3f [-1.600] there, %.3f [-0.800] %.0f km away", 1000 * log(o[0].analysis / o[0].guess),
           1000 * log(o[1].analysis / o[1].guess), 1e-3 * a.spread);
    verdict(fabs(1000 * log(o[0].analysis / o[0].guess) + 1.6) < 1e-6 && fabs(1000 * log(o[1].analysis / o[1].guess) + 0.8) < 2e-3);
    printf("  put into the model: %.3f and %.3f", moved(M, &o[0], -2), moved(M, &o[1], 0));
    verdict(fabs(moved(M, &o[0], -2) + 1.6) < 0.05 && fabs(moved(M, &o[1], 0) + 0.8) < 0.01);

    /* does it last?  the same correction without the wind for comparison */
    double left[2];
    for (int wind = 1; wind >= 0; wind--) {
        if (!wind) {
            ngm_destroy(M);
            if (!(M = still_air(0))) { puts("  no model"); failures++; return; }
            station(M, &o[0], 40, -95, -2);
            a.wind = 0;
            ngm_assimilate(M, &a, o, 1);
        }
        while (M->time < 3 * 3600.0 - 1) ngm_step(M);
        left[wind] = moved(M, &o[0], -2) / -1.6;
    }
    printf("  left after 3 hours: %.0f%% with the wind that balances it, %.0f%% without", 100 * left[1], 100 * left[0]);
    verdict(left[1] > 0.85 && left[1] < 1.15 && left[0] < 0.6);
    ngm_destroy(M);
    a.wind = 1;

    /* the same on the side of a mountain of 2000 m, where the pressure surfaces cut through the ground; the air there does
     * not stay quite at rest by itself, so this is the difference from a model without the station */
    NgmModel *N = still_air(2000);
    if (!(M = still_air(2000)) || !N) { puts("  no model"); failures++; return; }
    station(M, &o[0], 40, -95.5, -2);
    o[1] = o[0];
    ngm_assimilate(M, &a, o, 1);
    const double start = moved(M, &o[0], 0) - moved(N, &o[1], 0);
    while (M->time < 3 * 3600.0 - 1) { ngm_step(M); ngm_step(N); }
    const double slope = (moved(M, &o[0], 0) - moved(N, &o[1], 0)) / start;
    printf("  the same on a mountainside, %.0f m up: %.0f%%", o[0].zs, 100 * slope);
    verdict(slope > 0.95 && slope < 1.05);
    ngm_destroy(M);
    ngm_destroy(N);

    /* two stations side by side count as one that is right more often; fed in little by little it is the same correction */
    if (!(M = still_air(0))) { puts("  no model"); failures++; return; }
    for (int i = 0; i < 2; i++) station(M, &o[i], 40, -95, -2);
    a.hours = 1.0;
    ngm_assimilate(M, &a, o, 2);
    printf("  two stations at one place: %.3f [-1.778]", 1000 * log(o[0].analysis / o[0].guess));
    verdict(fabs(1000 * log(o[0].analysis / o[0].guess) + 2.0 / 1.125) < 1e-6);
    const double before = moved(M, &o[0], -2);
    for (int gi = 0; gi < M->ngrids; gi++)
        for (NgmGrid *g = &M->g[gi]; g->time < 7200; g->time += g->dt) ngm_feed_in(M, g, g->dt);
    printf("  fed in over an hour: %.3f at the start, %.3f after two hours", before, moved(M, &o[0], -2));
    verdict(fabs(before) < 1e-6 && fabs(moved(M, &o[0], -2) + 2.0 / 1.125) < 0.05);
    ngm_destroy(M);

    /* 500 s are not a whole number of steps; and halfway through, reports from elsewhere must not stop the first correction */
    if (!(M = still_air(0))) { puts("  no model"); failures++; return; }
    station(M, &o[0], 40, -95, -2);
    station(M, &o[1], 40, -130, 0);
    a.hours = 500.0 / 3600.0;
    ngm_assimilate(M, &a, o, 1);
    for (int gi = 0; gi < M->ngrids; gi++)
        for (NgmGrid *g = &M->g[gi]; g->time < 3600; g->time += g->dt) ngm_feed_in(M, g, g->dt);
    const double brief = moved(M, &o[0], -2);
    ngm_destroy(M);
    if (!(M = still_air(0))) { puts("  no model"); failures++; return; }
    a.hours = 2.0;
    ngm_assimilate(M, &a, o, 1);
    for (int half = 0; half < 2; half++) {
        for (int gi = 0; gi < M->ngrids; gi++)
            for (NgmGrid *g = &M->g[gi]; g->time < 3600 + 7200 * half; g->time += g->dt) ngm_feed_in(M, g, g->dt);
        M->time = 3600;
        if (!half) ngm_assimilate(M, &a, o + 1, 1);
    }
    printf("  fed in over 500 s: %.3f; with other reports halfway: %.3f [-1.600]", brief, moved(M, &o[0], -2));
    verdict(fabs(brief + 1.6) < 0.05 && fabs(moved(M, &o[0], -2) + 1.6) < 0.05);
    ngm_destroy(M);
    a.hours = 1.0;

    /* a barometer that is wrong among some that are right */
    if (!(M = still_air(0))) { puts("  no model"); failures++; return; }
    for (int i = 0; i < 8; i++) station(M, &o[i], 38 + i % 4, -97 + 3 * (i / 4), i == 5 ? 8 : 0.5);
    const int used = ngm_assimilate(M, &a, o, 8);
    printf("  one of eight 7.5 hPa off the others: %d [7] used, the wrong one %s", used, o[5].use == NGM_OBS_REJECTED ? "left out" : "not left out");
    verdict(used == 7 && o[5].use == NGM_OBS_REJECTED);
    ngm_destroy(M);
}

/* the mean change of the surface pressure from step to step over the next hour, on the inner grid, in hPa an hour */
static double swings(NgmModel *M)
{
    const NgmGrid *g = &M->g[M->ngrids - 1];
    const size_t n2 = (size_t)g->nx * g->ny;
    real *before = malloc(n2 * sizeof(real));
    double sum = 0;
    int n = 0;
    for (const double end = M->time + 3600 - 1; M->time < end; n++) {
        memcpy(before, g->ps, n2 * sizeof(real));
        ngm_step(M);
        double s = 0;
        for (size_t ij = 0; ij < n2; ij++) s += (g->ps[ij] - before[ij]) * (g->ps[ij] - before[ij]);
        sum += sqrt(s / n2) * 0.01 * 3600 / M->g[0].dt;
    }
    free(before);
    return sum / n;
}

/* A step of a model that only swings: all that is averaged goes up and down with a period of `swing` seconds and is at its
 * highest three hours after the start.  Of what is not averaged, the rain and the ground are given the time. */
static double swing;
static void set_swing(NgmModel *M)
{
    const double c = cos(2 * NGM_PI * (M->time - 10800) / swing);
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) { g->ps[ij] = 1e5 + 1e3 * c; g->prec[ij] = g->tg[ij] = M->time; }
        for (size_t o = 0; o < n2 * M->nz; o++) {
            g->u[o] = 10 + c; g->v[o] = 20 + c; g->th[o] = 300 + c; g->q[o] = 0.01 + 0.001 * c;
            if (g->qi) g->qi[o] = 0.002 + 0.001 * c;
        }
    }
}

static void swinging_step(NgmModel *M)
{
    M->time += M->g[0].dt;
    M->nstep++;
    for (int gi = 0; gi < M->ngrids; gi++) M->g[gi].time = M->time;
    set_swing(M);
}

/* what the filter lets through, against the sum that ngm_quiet.c gives for it */
static void check_filter(void)
{
    puts("\nThe digital filter over 6 hours: what is left of a swing");
    static const double hours[] = { 2, 4, 6, 12, 24 };
    for (int n = 0; n < 5; n++) {
        NgmModel *M = still_air(0);
        if (!M) { puts("  no model"); failures++; return; }
        const NgmGrid *g = &M->g[M->ngrids - 1];
        const int half = (int)(10800 / M->g[0].dt + 0.5);
        const size_t ij = (size_t)(g->ny / 2) * g->nx + g->nx / 2, o = 5 * (size_t)g->nx * g->ny + ij;
        double sum = 0, total = 0;
        for (int k = -half; k <= half; k++) {
            const double a = NGM_PI * k / half, b = NGM_PI * k / (half + 1), w = k ? sin(a) / a * sin(b) / b : 1;
            sum += w * cos(2 * NGM_PI * k * M->g[0].dt / (3600 * hours[n]));
            total += w;
        }
        swing = 3600 * hours[n];
        set_swing(M);
        ngm_quiet_begin(M);
        for (int k = 0; k < half; k++) if (M->quiet) ngm_quiet_step(M, swinging_step);
        const double is = sum / total, left[] = { (g->ps[ij] - 1e5) / 1e3, g->u[o] - 10, g->v[o] - 20, g->th[o] - 300, (g->q[o] - 0.01) / 0.001,
                                                  g->qi ? (g->qi[o] - 0.002) / 0.001 : is };
        double off = 0;
        for (int k = 0; k < 6; k++) off = fmax(off, fabs(left[k] - is));
        const int back = M->time == 10800 && g->time == 10800 && M->nstep == half && g->tg[ij] == 10800 && g->prec[ij] == 10800 && !M->quiet;
        printf("  of %2.0f hours: %5.3f [%5.3f] in pressure, wind, temperature and moisture; the clock, the ground and the rain are at 3 h", hours[n], left[0], is);
        verdict(off < 1e-3 && back);
        ngm_destroy(M);
    }
}

static void check_quiet_start(void)
{
    puts("\nThe digital filter over the first six hours, in air at rest with a bump of 2 hPa in the pressure");
    NgmAssim a;
    ngm_assim_defaults(&a);
    a.err_guess = 1.0; a.err_obs = 1e-3; a.err_height = 0; a.hours = 0;
    double rough[2], left[2], when = 0;
    for (int wind = 0; wind < 2; wind++) {
        double swing[2] = { 0 };
        for (int filter = 0; filter < 2; filter++) {
            NgmModel *M = still_air(0);
            if (!M) { puts("  no model"); failures++; return; }
            NgmObs o;
            station(M, &o, 40, -95, -2);
            a.wind = wind;
            ngm_assimilate(M, &a, &o, 1);
            M->unsettled = filter;
            while (M->time < 3 * 3600.0 - 1) ngm_step(M);
            when = M->time;
            if (filter) left[wind] = moved(M, &o, -2) / -2;
            swing[filter] = swings(M);
            ngm_destroy(M);
        }
        if (!wind) { rough[0] = swing[0]; rough[1] = swing[1]; }
    }
    printf("  without wind the bump runs off as waves: after 3 hours %.3f hPa/h, with the filter %.3f", rough[0], rough[1]);
    verdict(rough[1] < 0.35 * rough[0]);
    printf("  with the wind that balances it, it stays: %.0f%% are left, at %.0f s [10800]", 100 * left[1], when);
    verdict(left[1] > 0.9 && left[1] < 1.1 && fabs(when - 10800) < 1);

    /* a correction of the very start goes in at once, and later ones are fed in without holding the filter up */
    NgmModel *M = still_air(0);
    if (!M) { puts("  no model"); failures++; return; }
    NgmObs o;
    station(M, &o, 40, -95, -2);
    a.wind = 1; a.hours = 3;
    M->unsettled = 1;
    ngm_assimilate(M, &a, &o, 1);
    const double at_once = moved(M, &o, -2);
    for (int hour = 1; hour < 3; hour++) {
        while (M->time < hour * 3600.0 - 1) ngm_step(M);
        NgmObs again = o;
        again.use = NGM_OBS_USE;
        ngm_assimilate(M, &a, &again, 1);
    }
    while (M->time < 3 * 3600.0 - 1) ngm_step(M);
    printf("  the first of three hourly reports goes in at once: %.2f [-2.00], and after 3 hours the filter has done its work", at_once);
    verdict(fabs(at_once + 2) < 0.1 && !M->quiet && !M->unsettled);
    ngm_destroy(M);

    /* rain that has fallen stays fallen, and the clock goes on step by step */
    NgmConfig cfg;
    ngm_default_config(&cfg, NGM_LAYOUT_1991);
    M = ngm_create(&cfg);
    if (!M) { puts("  no model"); failures++; return; }
    ngm_init_baroclinic(M, 1, 20.0, 40.0, 3.0);
    M->unsettled = 1;
    const NgmGrid *g = &M->g[0];
    const size_t n2 = (size_t)g->nx * g->ny;
    double fallen = 0, least = 0, dry = 1, air[2] = { 0, 0 };
    int even = 1;
    for (size_t ij = 0; ij < n2; ij++) if (!g->isghost[ij]) air[0] += g->ps[ij] / g->map2[ij];
    for (int n = 1; n <= 36; n++) {
        ngm_step(M);
        double sum = 0;
        for (size_t ij = 0; ij < n2; ij++) sum += g->prec[ij];
        if (sum - fallen < least) least = sum - fallen;
        fallen = sum;
        even &= fabs(M->time - n * g->dt) < 1e-6 && fabs(g->time - M->time) < 1e-6;
        for (size_t o = 0; o < n2 * M->nz; o++) if (g->q[o] < dry) dry = g->q[o];
    }
    printf("  a moist wave with the filter: the rain never gets less, the clock runs evenly, no negative moisture");
    verdict(fallen > 0 && least >= 0 && even && dry >= 0 && !M->blown && !M->quiet);
    for (size_t ij = 0; ij < n2; ij++) if (!g->isghost[ij]) air[1] += g->ps[ij] / g->map2[ij];
    printf("  and the air of the hemisphere is all still there: %+.0e of it", air[1] / air[0] - 1);
    verdict(fabs(air[1] / air[0] - 1) < 1e-6);
    ngm_destroy(M);
}

static void check_tropics(void)
{
    puts("Holding the tropics steady (once an hour a sixth of the way back, by the same amount everywhere)");
    NgmModel *M[2] = { 0 };
    for (int hold = 0; hold < 2; hold++) {
        NgmConfig c;
        ngm_default_config(&c, NGM_LAYOUT_1991);
        c.hold_mean = hold;
        M[hold] = ngm_create(&c);
        if (!M[hold]) { puts("  no model"); failures++; return; }
        ngm_init_baroclinic(M[hold], 1, 20.0, 40.0, 3.0);
        ngm_step(M[hold]);
        for (int gi = 0; gi < M[hold]->ngrids; gi++) {  /* the tropics get 6 C warmer, up to 40N */
            NgmGrid *g = &M[hold]->g[gi];
            const size_t n2 = (size_t)g->nx * g->ny;
            for (size_t ij = 0; ij < n2; ij++)
                if (g->lat[ij] < 40) for (int k = 0; k < M[hold]->nz; k++) g->th[k * n2 + ij] += 6;
        }
        while (M[hold]->time < 3600 - 1) ngm_step(M[hold]);
    }
    const NgmGrid *a = &M[0]->g[0], *b = &M[1]->g[0];
    const size_t n2 = (size_t)a->nx * a->ny;
    double least = 1e9, most = -1e9, north = 0, air = 0, all = 0;
    for (int j = 3; j < a->ny - 3; j++)
        for (int i = 3; i < a->nx - 3; i++) {
            const size_t ij = (size_t)j * a->nx + i, o = 10 * n2 + ij;
            if (a->isghost[ij]) continue;
            const double d = b->th[o] * pow(b->ps[ij] / NGM_P0, NGM_KAPPA) - a->th[o] * pow(a->ps[ij] / NGM_P0, NGM_KAPPA);
            if (a->lat[ij] < 15) { least = fmin(least, d); most = fmax(most, d); }
            if (a->lat[ij] > 30) north = fmax(north, fabs(b->th[o] - a->th[o]));
            air += (b->ps[ij] - a->ps[ij]) / a->map2[ij];
            all += a->ps[ij] / a->map2[ij];
        }
    printf("  a tropical belt 6 C too warm, layer 11: %.2f to %.2f C after an hour [-1.0], north of 30N %.3f [0]", least, most, north);
    verdict(least > -1.1 && most < -0.9 && most - least < 0.02 && north < 0.002);
    printf("  and the air of the hemisphere is all still there: %+.0e of it", air / all);
    verdict(fabs(air / all) < 1e-6);
    ngm_destroy(M[0]);
    ngm_destroy(M[1]);
}

/* ------------------------------------------------------------------ */
/* beyond the equator, and what the model has learned                  */
/* ------------------------------------------------------------------ */

/* the same air at rest everywhere, 6.5 C colder with every kilometre, but dt warmer */
static int calm(NgmModel *M, double dt)
{
    enum { NLAT = 19, NLON = 36, NLEV = 13, N = NLAT * NLON };
    static const float plev[NLEV] = { 50, 100, 150, 200, 250, 300, 400, 500, 600, 700, 850, 925, 1000 };
    static float z[NLEV * N], t[NLEV * N], none[NLEV * N], ground[N];
    const double lapse = 0.0065, T0 = 288 + dt, p0 = 1013.25;
    for (int n = 0; n < NLEV * N; n++) {
        t[n] = T0 * pow(plev[n / N] / p0, NGM_RD * lapse / NGM_G);
        z[n] = (T0 - t[n]) / lapse;
    }
    for (int n = 0; n < N; n++) ground[n] = T0;
    const NgmAnalysis A = { NLAT, NLON, NLEV, -90, 10, 0, 10, plev, z, t, none, none, none, none, none, ground, none };
    return ngm_init_analysis(M, &A);
}

static NgmModel *wide(int physics)
{
    NgmConfig c;
    ngm_default_config(&c, NGM_LAYOUT_WIDE + 1);
    c.physics = physics; c.quiet = 0;
    c.year = 2001; c.month = 7; c.day = 20; c.hour = 0;
    return ngm_create(&c);
}

/* With no wall at the equator the outermost grid ends at 18S, and there the tide of the air comes in: its pressure is highest at
 * 10 in the morning and in the evening, and goes round the globe with the sun.  Air at rest has no other reason to move. */
static void check_edge(void)
{
    puts("The outermost grid beyond the equator, over air at rest; what the tide does right at its edge in brackets");
    NgmModel *M = wide(0);
    if (!M || calm(M, 0)) { puts("  no model"); failures++; return; }
    const NgmGrid *g = &M->g[0];
    const size_t n2 = (size_t)g->nx * g->ny;
    real *was = (real *)malloc(n2 * sizeof(real));
    memcpy(was, g->ps, n2 * sizeof(real));
    while (M->time < 6 * 3600 - 1) ngm_step(M);         /* half a swing later */
    double most = 0, least = 0, wind = 0;
    for (size_t ij = 0; ij < n2; ij++) {
        if (g->isghost[ij] || g->lat[ij] > -16.5) continue;
        most = fmax(most, g->ps[ij] - was[ij]);
        least = fmin(least, g->ps[ij] - was[ij]);
        for (int k = 4; k < M->nz; k++) wind = fmax(wind, hypot(g->u[k * n2 + ij], g->v[k * n2 + ij]));
    }
    const double c = cos(17.3 * NGM_D2R), swing = 0.01 * 1013 * 100 * 2 * NGM_G * 10.5 * c * c * c / (NGM_RD * 299);
    printf("  after 6 hours the pressure there is up to %.2f hPa higher and %.2f lower [%.2f], and the wind at most %.1f m/s", 0.01 * most, -0.01 * least, swing, wind);
    verdict(0.01 * fmin(most, -least) > 0.75 * swing && 0.01 * fmax(most, -least) < 1.05 * swing && wind < 2);
    free(was);
    ngm_destroy(M);
}

/* The table of what the model gets wrong every time: is it read as it is written, is it put in, and only where it belongs?
 * And does a run that follows the analyses note what it is given? */
/* what the table has for a row at one of its points, per day */
static double learned_there(int row, int ni, int nj, const double *wave)
{
    const int n = ngm_learned_side;
    double sum = 0;
    for (int p = 0; p < ngm_learned_patterns; p++)
        for (int w = 0; w < 5; w++) sum += wave[w] * ngm_learned_weight[(p * (1 + 4 * ngm_learned_layers) + row) * 5 + w] * ngm_learned_pattern[(p * n + nj) * n + ni];
    return sum * ngm_learned_unit[row];
}

static void check_learned(void)
{
    puts("What the model has learned to take out");
    NgmModel *M[2];
    for (int i = 0; i < 2; i++) {
        if (!(M[i] = wide(1))) { puts("  no model"); failures++; return; }
        M[i]->cfg.learned = i;
        calm(M[i], 0);
    }
    /* at a point of the table: the one nearest to 45N 105W, and row 1 + 4 x 12, the wind along the grid in layer 13 */
    const NgmGrid *a = &M[1]->g[0], *b = &M[1]->g[1];
    const int n = ngm_learned_side, row = 1 + 4 * 12, ni = n / 2, nj = n / 2 - 7;
    const double year = 2 * NGM_PI * 201 / 365.25, wave[5] = { 1, cos(year), sin(year), cos(2 * year), sin(2 * year) };
    const double there = learned_there(row, ni, nj, wave), x = (ni - n / 2) * 4 * a->dx, y = (nj - n / 2) * 4 * a->dx;
    if (!a->lacks || !b->lacks) { puts("  nothing learned"); failures++; return; }
    double found[2];
    size_t here = 0;
    for (int i = 1; i >= 0; i--) {
        const NgmGrid *g = i ? b : a;
        here = (size_t)((y - g->y0) / g->dx + 0.5) * g->nx + (size_t)((x - g->x0) / g->dx + 0.5);
        found[i] = 86400 * g->lacks[(size_t)row * g->nx * g->ny + here];
    }
    printf("  the wind halfway up near 45N 105W on 20 July: %+.3f and %+.3f m/s a day on the two grids [%+.3f]", found[0], found[1], there);
    verdict(ngm_learned_patterns > 0 && fabs(found[0] - there) < 1e-4 && fabs(found[1] - there) < 1e-4 && !M[0]->g[0].lacks);
    while (M[1]->time < 2 * M[1]->g[0].dt - 1) for (int i = 0; i < 2; i++) ngm_step(M[i]);
    const size_t n2 = (size_t)a->nx * a->ny;
    /* the vapour (mm) and the warmth (W/m2) of the whole column there */
    const double mass = 100000 / NGM_G;
    double water[2] = { 0, 0 }, warmth[2] = { 0, 0 }, least = 0;
    for (int k = 0; k < M[1]->nz; k++) {
        const double d = mass * M[1]->dsig[k], w = d * NGM_CP * M[1]->ck[k] / 86400;
        water[0] += d * learned_there(4 + 4 * k, ni, nj, wave);
        water[1] += d * 86400 * a->lacks[(4 + 4 * k) * n2 + here];
        warmth[0] += w * learned_there(3 + 4 * k, ni, nj, wave);
        warmth[1] += w * 86400 * a->lacks[(3 + 4 * k) * n2 + here];
    }
    for (size_t ij = 0; ij < n2; ij++) {
        double sum = 0;
        for (int k = 0; k < M[1]->nz; k++) sum += mass * M[1]->dsig[k] * 86400 * a->lacks[(4 + 4 * k) * n2 + ij];
        least = fmin(least, sum);
    }
    printf("  its vapour there: %+.2f mm a day in the table, and %+.2f put in; warmth %+.1f and %+.1f W/m2", water[0], water[1], warmth[0], warmth[1]);
    verdict(water[0] < 0 && fabs(water[1]) < 1e-4 && fabs(warmth[1] - warmth[0] - 0.3 * water[0] * NGM_LV / 86400) < 0.02);
    printf("  no column loses vapour to it: at worst %.5f mm a day", least);
    verdict(least > -1e-4);
    double off = 0, given = 0;
    for (size_t ij = 0; ij < n2; ij++) {
        if (a->isghost[ij] || a->lat[ij] < 0) continue;
        const size_t o = 12 * n2 + ij;
        const double should = 2 * a->dt * a->lacks[(row + 2) * n2 + ij], is = a->th[o] - M[0]->g[0].th[o];
        off += (is - should) * (is - should); given += should * should;
    }
    printf("  put in with the physics: off by %.0f%% of it after a step of that [less than 10]", 100 * sqrt(off / given));
    verdict(off < 0.01 * given);
    ngm_destroy(M[0]);
    ngm_destroy(M[1]);

    NgmConfig c;
    ngm_default_config(&c, NGM_LAYOUT_FINE);
    NgmModel *F = wide(0), *A = wide(0), *O = ngm_create(&c);
    if (!F || !A || !O) { puts("  no model"); failures++; return; }
    calm(O, 0);
    printf("  not on the grids that end at the equator");
    verdict(!O->g[0].lacks);
    ngm_destroy(O);
    calm(F, 0); calm(A, 1);
    if (ngm_follow_begin(F, F, 6 * 3600.0)) { puts("  no memory"); failures++; return; }
    ngm_follow_on(F, A, 6 * 3600.0);
    const NgmGrid *f = &F->g[0];
    const size_t at = 12 * n2 + (size_t)(f->ny / 2) * f->nx + f->nx / 2;
    const double was = f->th[at], goal = A->g[0].th[at];
    while (F->time < 6 * 3600 - 1) ngm_step(F);
    printf("  following an analysis that gets 1 C warmer in 6 hours, within 6 hours: %.3f of it at the pole [%.3f]", (f->th[at] - was) / (goal - was), exp(-1));
    verdict(fabs((f->th[at] - was) / (goal - was) - exp(-1)) < 0.02);
    ngm_destroy(F);
    ngm_destroy(A);
}

int main(void)
{
    puts("The operational NGM's physics; published values in brackets");
    check_longwave();
    check_sunlight();
    check_mixed_layer();
    check_conservation();
    check_moist();
    check_drag();
    check_ground();
    check_types();
    check_terrain();
    check_start();
    check_assimilation();
    check_filter();
    check_quiet_start();
    check_tropics();
    check_edge();
    check_learned();
    printf("\n%s\n", failures ? "SOME CHECKS FAILED" : "all checks passed");
    return failures != 0;
}
