/*
 * ngm_ground.c - what lies under the air of the modern physics: plants, snow, soil and the ice of the sea
 *
 * The temperature of the surface goes by what it takes up of the light of the sun and of the radiation of the sky, what it
 * radiates itself, what it gives to the air as heat and as water vapour, and what goes on into the ground:
 *
 *   surface   what sun and air touch.  It holds little heat, in a forest a few times as much
 *   snow      covers all of the ground from 10 kg of water per square metre on, and keeps the heat of the ground in.  What
 *             falls in the forecast adds to it.  Sun and mild air melt it, and as long as they do its surface stays at 0 C.
 *             Its temperature here is that of its upper 9 cm
 *   soil      two layers, 0-7 and 7-28 cm deep as in ERA5, above a third of 28-100 cm whose temperature stays the same.
 *             Wet soil conducts better than dry.  Its water freezes between +1 and -3 C, which gives off a lot of heat
 *   sea ice   a metre of it, under 10 cm of snow, on water just at its freezing point
 *
 * How much snow there is, how warm the soil is and how wet comes from the analysis that the forecast starts from (see
 * ngm_init.c for what is done without them).  The wetness is that of the uppermost metre, where the roots are, and stays the
 * same.  Plants open their leaves in the light and take water from there; a little evaporates from the soil itself.
 */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("no-trapping-math")      /* as in ngm_phys.c */
#endif
#include "ngm_rows.h"

#define FREEZING  273.15f
#define MELTING   3.34e5f           /* heat that it takes to melt ice (J/kg) */
#define COVERED   10.0f             /* water in the snow that covers all of the ground (kg/m2) */
#define DENSITY   200.0f            /* of snow (kg/m3) */
#define SNOW      0.125f            /* how well snow conducts heat (W/m/K) */
#define UPPER     0.09f             /* the part of the snow whose temperature follows the weather (m) */
#define ICE       2.2f              /* how well ice conducts it */
#define SEA       271.35f           /* temperature of the water under it (K) */
#define CONTACT   12.5f             /* how well the surface passes heat on to bare or grown soil (W/m2/K) */
#define GRASS     1.0e4f            /* heat that the surface holds in the open (J/m2/K) */
#define TREES     4.0e4f            /* and what a forest adds to it */

/* how much of the ground snow covers, and how much of the sunlight the ground sends back.  Snow is bright on open land, but
 * not under trees */
void ngm_ground_cover(const NgmGrid *g, const int *at, int n, float *cover, float *bright)
{
    for (int i = 0; i < n; i++) {
        const int ij = at[i];
        const float bare = (float)g->alb[ij], white = g->land[ij] > 0.5 ? 0.30f + 0.40f * g->open[ij] : bare;
        cover[i] = least((float)g->swe[ij] * (1 / COVERED), 1);
        bright[i] = bare + cover[i] * (white - bare);
    }
}

/* How much of what open water would the ground evaporates, 0 to 1: light is the sunlight that falls on it (W/m2), air the
 * speed at which the air carries vapour away (m/s) */
void ngm_ground_wetness(const NgmGrid *g, const int *at, int n, const float *cover, const float *tg, const float *light, const float *air, float *wet)
{
    for (int i = 0; i < n; i++) {
        const int ij = at[i];
        /* leaves open in the light (as in ERA5's land scheme), where their roots find water that is not frozen; and there are
         * the more of them the warmer it is further down in the soil, which goes with the season (Noilhan and Planton 1989) */
        const float sun = 0.004f * light[i], leaves = least((sun + 0.05f) / (0.81f * (sun + 1)), 1);
        const float cool = most(298 - (float)g->tdeep[ij], 0), season = most(1 - 0.0016f * cool * cool, 0.05f);
        const float water = (float)g->soilw[ij] * share((tg[i] - (FREEZING - 2)) * 0.5f);
        const float gives = water * (leaves * season * (1 / 70.0f) + 1 / 500.0f);           /* m/s */
        wet[i] = cover[i] * (0.3f + 0.7f * g->open[ij]) + (1 - cover[i]) * gives / (gives + air[i]);
    }
}

/* Take the ground on by dt seconds: gains is what the surface takes up and gives off all in all (W/m2), but for what goes
 * into the ground, and loses how much less that is for every degree that it is warmer (W/m2/K).  The temperatures of the
 * surface, the snow and the two layers of soil are found together, so that the step is stable however long it is. */
void ngm_ground_step(NgmGrid *g, const int *at, int n, float dt, const float *cover, const float *gains, const float *loses)
{
    const float rdt = 1 / dt;
    for (int i = 0; i < n; i++) {
        const int ij = at[i], land = g->land[ij] > 0.5;
        if (!land && g->ice[ij] <= 0.5) continue;
        const float t = (float)g->tg[ij], tn = (float)g->tsnow[ij], t1 = (float)g->ts1[ij], t2 = (float)g->ts2[ij], t3 = (float)g->tdeep[ij];
        const float fs = cover[i], w = (float)g->soilw[ij], open = land ? g->open[ij] : 1;
        /* how well heat passes (W/m2/K): from the surface into the snow and into the soil, from the snow on into the soil, and
         * from one layer of soil to the next */
        const float soil = land ? 0.5f + w : ICE, deep = fs > 0 ? (float)g->swe[ij] / (DENSITY * fs) : 0, top = least(deep, UPPER);
        const float a = fs / (0.5f * top / SNOW + 0.05f), b = (1 - fs) * CONTACT, k = fs / ((deep - 0.5f * top) / SNOW + 0.035f / soil);
        const float k12 = soil / 0.14f, k23 = soil / 0.465f;
        /* how much heat they hold over the step (W/m2/K) */
        const float freezes = land ? 1000 * MELTING * (0.08f + 0.22f * w) / 4 : 0;
        const float c0 = (GRASS + (land ? TREES * (1 - open) : 0)) * rdt, cn = (2100 * DENSITY * top * fs + 100) * rdt;
        const float c1 = 0.07f * (2.2e6f + (t1 > FREEZING - 3 && t1 < FREEZING + 1 ? freezes : 0)) * rdt;
        const float c2 = 0.21f * (2.2e6f + (t2 > FREEZING - 3 && t2 < FREEZING + 1 ? freezes : 0)) * rdt;
        /* what each gets now, and the four equations for how much warmer they get.  Those of the snow and of the lower layer
         * of soil are put into the other two, which leaves x for the surface and y for the upper layer of soil */
        const float r0 = gains[i] - a * (t - tn) - b * (t - t1), rn = a * (t - tn) - k * (tn - t1);
        const float r1 = b * (t - t1) + k * (tn - t1) - k12 * (t1 - t2), r2 = k12 * (t1 - t2) - k23 * (t2 - t3);
        const float dn = 1 / (cn + a + k), d2 = 1 / (c2 + k12 + k23);
        const float m00 = c0 + loses[i] + a + b - a * a * dn, m01 = b + a * k * dn, m11 = c1 + b + k + k12 - k * k * dn - k12 * k12 * d2;
        const float s0 = r0 + a * rn * dn, s1 = r1 + k * rn * dn + k12 * r2 * d2, det = 1 / (m00 * m11 - m01 * m01);
        float x = (s0 * m11 + s1 * m01) * det, y = (s1 * m00 + s0 * m01) * det, melts = 0;
        if (t + x > FREEZING && (land ? fs * (0.30f + 0.40f * open) > 0.5f : fs > 0)) {
            /* the surface of snow in the open stays at the melting point; trees above snow can get warmer */
            x = FREEZING - t;
            y = (s1 + m01 * x) / m11;
            melts = most(s0 + m01 * y - m00 * x, 0);
        }
        float z = (rn + a * x + k * y) * dn;
        if (fs > 0 && tn + z > FREEZING) { melts += (tn + z - FREEZING) / dn; z = FREEZING - tn; }
        g->tg[ij] += x;
        g->ts1[ij] += y;
        g->ts2[ij] += (r2 + k12 * y) * d2;
        g->tsnow[ij] = fs > 0 ? tn + z : least(t + x, FREEZING);
        if (land && fs > 0) g->swe[ij] = most((float)g->swe[ij] - dt * (melts / MELTING + fs * (float)g->lhf[ij] / 2.83e6f), 0);
    }
}

/* snow and sleet (kg/m2) that has fallen from air of temperature T (K) onto the land at grid point ij */
void ngm_ground_snowfall(NgmGrid *g, int ij, double fallen, double T)
{
    if (g->land[ij] <= 0.5 || fallen <= 0) return;
    if (g->swe[ij] < 0.01) g->tsnow[ij] = T < FREEZING ? T : FREEZING;
    g->swe[ij] += fallen;
}

/* At the start: the temperature of the snow, between those of the surface and of the soil under it; and what lies under the
 * surface of the sea ice, by a steady flow of heat from the water */
void ngm_ground_start(NgmGrid *g, size_t ij)
{
    const double up = fmin(g->tg[ij], FREEZING);
    if (g->land[ij] <= 0.5 && g->ice[ij] > 0.5) {
        const double snow = 0.1 / SNOW, all = snow + 1 / ICE;
        g->swe[ij] = 0.1 * DENSITY;
        g->ts1[ij] = up + (SEA - up) * (snow + 0.035 / ICE) / all;
        g->ts2[ij] = up + (SEA - up) * (snow + 0.175 / ICE) / all;
        g->tdeep[ij] = up + (SEA - up) * (snow + 0.64 / ICE) / all;
    }
    g->tsnow[ij] = up;
    if (g->swe[ij] > 0) {
        const double deep = g->swe[ij] / DENSITY, half = 0.5 * fmin(deep, UPPER), a = half / SNOW + 0.05, b = (deep - half) / SNOW + 0.035;
        g->tsnow[ij] = up + (fmin(g->ts1[ij], FREEZING) - up) * a / (a + b);
    }
}
