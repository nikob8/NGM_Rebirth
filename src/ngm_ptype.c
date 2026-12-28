/*
 * ngm_ptype.c - rain, snow, sleet or freezing rain
 *
 * In the original physics what falls is an amount of water.  The modern physics makes snow and
 * melts it, but knows neither sleet nor freezing rain, and its showers are an amount of water
 * too.  This file works out what falls as what, from the air above the ground, by the rule that
 * NMC wrote for its mesoscale Eta model in 1993 and revised in 1994 (Baldwin and Contorno 1993;
 * Baldwin, Treadon and Contorno 1994), with the steps and numbers of subroutine CALWXT in NCEP's
 * post-processor.  It only watches: the forecast does not depend on it.
 *
 * The rule follows the precipitation down through the air it falls through:
 *   1. No ice forms where the cloud is nowhere colder than -4 C.  What falls is liquid.
 *   2. Elsewhere it starts as snow, and stays snow unless enough of the air below is warm
 *      enough to melt it.
 *   3. Once melted it freezes again, to sleet, in a deep enough layer of cold air near the
 *      ground.
 *   4. Otherwise it arrives as water: freezing rain where the lowest layer is below 0 C, and
 *      rain where it is not.
 */
#include "ngm.h"

#define FREEZING 273.15

/* what the thermometer reads once falling water has evaporated into the air */
static double wet_bulb_temperature(double T, double q, double p)
{
    double t = T;
    for (int it = 0; it < 4; it++) {
        const double qs = ngm_qsat(t, p);
        t -= (NGM_CP * (t - T) + NGM_LV * (qs - q)) / (NGM_CP + NGM_LV * NGM_LV * qs / (NGM_RV * t * t));
    }
    return t < T ? t : T;
}

static double dew_point_depression(double T, double q, double p)
{
    const double a = log((q > 1e-12 ? q : 1e-12) * p / (610.78 * (0.622 + 0.378 * q)));
    return T - FREEZING - 237.3 * a / (17.269 - a);
}

/* depth in metres of the air between two pressures */
static double depth(double T, double q, double below, double above)
{
    return NGM_RD * T * (1.0 + 0.608 * q) / NGM_G * log(below / above);
}

/* The type of what falls through a column with these temperatures and humidities (layers from
 * the top).  With snows, it is known to start as snow, and step 1 is left out.  The areas are in
 * degrees times metres. */
static int type_of(const NgmModel *M, double ps, const double *T, const double *q, int snows)
{
    const int kb = M->nz - 1;
    const double ground = T[kb], *sf = M->sigf, *sh = M->sigh;

    /* no thaw anywhere: the most common case is told quickly */
    int cold_all = 1;
    for (int k = kb; k >= 0 && sf[k] * ps >= 5.0e4 && cold_all; k--) cold_all = T[k] <= FREEZING - 4.0;
    if (cold_all) return NGM_SNOW;

    /* The coldest, the warmest and the highest moist layer between 70 mb above the ground and
     * 500 mb.  Moist is a dew point within 2 degrees of the temperature, or within 4 or 6
     * where no layer passes that is colder than the lowest one. */
    double coldest = ground, warmest = ground;
    int cloud = kb;
    for (double within = 2.0; within <= 6.0 && coldest == ground; within += 2.0) {
        for (int k = kb; k >= 0 && sf[k] * ps >= 5.0e4; k--) {
            if (sf[k] * ps > ps - 7000.0 || dew_point_depression(T[k], q[k], sf[k] * ps) >= within) continue;
            if (T[k] < coldest) coldest = T[k];
            if (T[k] > warmest) warmest = T[k];
            cloud = k;
        }
    }
    if (!snows && coldest > FREEZING - 4.0) return ground <= FREEZING ? NGM_FREEZING_RAIN : NGM_RAIN;

    /* how much warmer than -4 C the wet bulb is, added up from the ground to the cloud's top */
    double melting = 0;
    for (int k = kb; k >= cloud && melting < 3000.0; k--) {
        if (T[k] <= FREEZING - 4.0) continue;
        const double over = wet_bulb_temperature(T[k], q[k], sf[k] * ps) - (FREEZING - 4.0);
        if (over > 0) melting += over * depth(T[k], q[k], sh[k + 1], sh[k]);
    }
    if (melting < 3000.0) return NGM_SNOW;

    /* the same against 0 C: in the lowest 150 mb; in the warm air on the ground; and in the cold
     * air below the warmest moist layer */
    const double top = (ps - 1.5e4) / ps;
    double lowest = 0, warm = 0, cold = 0;
    int on_ground = 1, below_warmest = 1;
    for (int k = kb; k >= 0 && (below_warmest || (warm < 50.0 && (on_ground || sh[k + 1] >= top))); k--) {
        const double over = wet_bulb_temperature(T[k], q[k], sf[k] * ps) - FREEZING;
        const double area = over * depth(T[k], q[k], sh[k + 1], sh[k] > 0.001 ? sh[k] : 0.001);
        if (sh[k] >= top) lowest += area;
        else if (sh[k + 1] >= top) lowest += over * depth(T[k], q[k], sh[k + 1], top);
        if (T[k] < FREEZING) on_ground = 0;
        if (T[k] >= warmest) below_warmest = 0;
        if (on_ground && over >= 0) warm += area;
        if (below_warmest && over <= 0) cold += area;
    }
    if (cold < -3000.0 || (lowest < -3000.0 && warm < 50.0)) return NGM_SLEET;
    return ground < FREEZING ? NGM_FREEZING_RAIN : NGM_RAIN;
}

int ngm_precip_type(const NgmModel *M, double ps, const double *T, const double *q) { return type_of(M, ps, T, q, 0); }

/* add what fell on one point during one step (kg/m2) to its totals */
void ngm_add_precip(const NgmModel *M, NgmGrid *g, size_t ij, double rain, double conv, const double *T, const double *q)
{
    const double all = rain + conv;
    if (all <= 0) return;
    g->prec[ij] += all;
    g->precc[ij] += conv;
    const int type = ngm_precip_type(M, g->ps[ij], T, q);
    if (type != NGM_RAIN) g->frozen[type][ij] += all;
}

/* The same for physics that brings snow to the ground.  The rule decides on that too, but for two things that the
 * physics knows better: what arrives as snow has started as snow, and it has not melted on its way. */
void ngm_add_rain_and_snow(const NgmModel *M, NgmGrid *g, size_t ij, double rain, double snow, double conv, const double *T, const double *q)
{
    const double all = rain + snow + conv;
    if (all <= 0) return;
    g->prec[ij] += all;
    g->precc[ij] += conv;
    if (all < 1e-6) { g->frozen[NGM_SNOW][ij] += snow; return; }        /* not worth the trouble */
    const int water = type_of(M, g->ps[ij], T, q, 0), flakes = snow > 0 && water >= NGM_FREEZING_RAIN ? type_of(M, g->ps[ij], T, q, 1) : water;
    if (water != NGM_RAIN) g->frozen[water][ij] += rain + conv;
    g->frozen[flakes == NGM_SLEET ? NGM_SLEET : NGM_SNOW][ij] += snow;
}
