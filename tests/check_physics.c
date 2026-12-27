/*
 * check_physics.c - the original package against published numbers, and what it must conserve;
 *                   the types of precipitation in textbook columns of air
 *
 *   make check
 *
 * Prints each result with the published one in brackets and fails if any is out of range.
 */
#include <stdio.h>
#include "ngm.h"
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
/* precipitation type                                                  */
/* ------------------------------------------------------------------ */

static void check_types(void)
{
    puts("\nPrecipitation type, both sets of layers (C at 1000, 925, 850, 700, 500 and 300 mb)");
    static const char *const name[] = { "snow", "sleet", "freezing rain", "rain" };
    static const double p[] = { 1000, 925, 850, 700, 500, 300 };
    /* the air is saturated between the two pressures (mb) and has 30% humidity elsewhere */
    static const struct { const char *air; double t[6], base, top; int type; } c[] = {
        { "cold all the way down",             { -4, -6, -8, -14, -30, -50 }, 1000, 0, NGM_SNOW },
        { "warm near the ground",              { 8, 5, 2, -6, -22, -45 }, 1000, 0, NGM_RAIN },
        { "warm air over shallow cold air",    { -3, 1, 5, -1, -18, -45 }, 1000, 0, NGM_FREEZING_RAIN },
        { "warm air over deep cold air",       { -10, -7, 2, -3, -20, -45 }, 1000, 0, NGM_SLEET },
        { "low cloud too warm for ice, frost", { -2, -3, -3, -1, -20, -50 }, 1000, 800, NGM_FREEZING_RAIN },
        { "just above freezing, moist",        { 3, 0, -4, -12, -28, -50 }, 1000, 0, NGM_RAIN },
        { "just above freezing, dry",          { 3, 0, -4, -12, -28, -50 }, 880, 0, NGM_SNOW },
    };
    NgmModel *M[2];
    for (int n = 0; n < 2; n++) {
        NgmConfig cfg;
        ngm_default_config(&cfg, 0);
        ngm_set_numerics(&cfg, n ? NGM_NUM_ORIGINAL : NGM_NUM_MODERN);
        M[n] = ngm_create(&cfg);
    }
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
        }
        printf("  %-34s", c[i].air);
        for (int l = 0; l < 6; l++) printf("%4.0f", c[i].t[l]);
        printf("   %s", name[type[0]]);
        if (type[1] != type[0]) printf(" / %s", name[type[1]]);
        verdict(type[0] == c[i].type && type[1] == c[i].type);
    }
    for (int n = 0; n < 2; n++) ngm_destroy(M[n]);
}

/* ------------------------------------------------------------------ */
/* terrain                                                             */
/* ------------------------------------------------------------------ */

/* An atmosphere at rest, as a starting analysis that knows no mountains.  The modern mode's nests must
 * have theirs all the same, in the right places, and the original mode none.  Heights are of the country
 * around each place.  Then the modern mode runs for six hours without physics: the moisture above the
 * mountains must stay what the air has at that pressure, and not be mixed up from the valleys. */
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
    static float z[NLEV * N], t[NLEV * N], q[NLEV * N], still[NLEV * N], sea[N], ground[N];
    double height = 100;
    for (int k = NLEV - 1; k >= 0; k--) {
        if (k < NLEV - 1) height += NGM_RD / NGM_G * 0.5 * (tlev[k] + tlev[k + 1]) * log(plev[k + 1] / plev[k]);
        for (int n = k * N; n < (k + 1) * N; n++) { z[n] = height; t[n] = tlev[k]; q[n] = 0.006 * pow(plev[k] / 1000, 3); }
    }
    for (int n = 0; n < N; n++) ground[n] = 287;
    const NgmAnalysis A = { NLAT, NLON, NLEV, -90, 5, 0, 5, plev, z, t, still, still, q, sea, sea, ground, sea };
    NgmModel *M[2];
    for (int n = 0; n < 2; n++) {
        NgmConfig cfg;
        ngm_default_config(&cfg, n ? NGM_LAYOUT_1985 : NGM_LAYOUT_FINE);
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

int main(void)
{
    puts("The operational NGM's physics; published values in brackets");
    check_longwave();
    check_sunlight();
    check_mixed_layer();
    check_conservation();
    check_types();
    check_terrain();
    printf("\n%s\n", failures ? "SOME CHECKS FAILED" : "all checks passed");
    return failures != 0;
}
