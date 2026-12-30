/*
 * ngm_moist.c - how the modern physics makes rain and snow
 *
 *   convection       Betts-Miller-Janjic: where air from near the ground would rise through a deep cloud, the
 *                    column is drawn towards the temperatures and humidities that are observed around such clouds,
 *                    and what water that sets free rains out; shallow clouds only mix.  Where the air below the
 *                    cloud is dry, some or all of the rain evaporates there
 *   cloud            water beyond 95 % humidity condenses.  Below -5 C, and where snow falls through the cloud, it
 *                    becomes snow, and the colder it is, down to -20 C, the drier the air in which it does
 *   on the way down  rain evaporates, snow sublimates, and it melts where the wet bulb is above freezing; each
 *                    cools or warms the air as it should
 *   drift            snow falls at 1 m/s, so that it takes the better part of an hour from cloud to ground, and all
 *                    the while the wind carries it along
 *
 * References: Betts (1986), Betts and Miller (1986), Janjic (1994), and NCEP's own version of the scheme
 * (module_CU_BMJ of the WRF model); Kessler (1969) for showers that evaporate, with the numbers that Roeckner and
 * others (1992) give; van Leer (1974) for the drift.
 */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("no-trapping-math")      /* as in ngm_phys.c */
#endif
#include "ngm_rows.h"

#define G  ((float)NGM_G)
#define CP ((float)NGM_CP)
#define LV ((float)NGM_LV)
#define LF 3.34e5f                  /* latent heat of freezing */
#define T0 273.15f

/* ------------------------------------------------------------------ */
/* convection                                                          */
/* ------------------------------------------------------------------ */

#define SOURCE 0.80f                /* the rising air comes from below this sigma */
#define DEEP   20000.0f             /* clouds deeper than this (Pa, at a surface pressure of 1013 hPa) rain */
#define RELAX  2400.0f              /* the time (s) in which a column is adjusted */
/* The adjusted air would be saturated if lifted this far (Pa): at the base of the cloud, where it freezes, at its top */
#define DRY_BASE   -3875.0f
#define DRY_FREEZE -5875.0f
#define DRY_TOP    -1875.0f
#define SLOW 0.85f                  /* and only this much of it for the least efficient clouds, as at NCEP; not over low land */
#define SHOWERS 0.05f               /* the part of a grid square that it rains on */

/* temperature (K) at which air of temperature t and relative humidity rh is saturated once lifted (Bolton 1980) */
static inline float lifted(float t, float rh) { return 1 / (1 / (t - 55) - log1(rh) * (1.0f / 2840)) + 55; }
static inline float to_kappa(float x) { return exp1((float)NGM_KAPPA * log1(x)); }
static inline float to_cp_r(float x) { return exp1((float)(1.0 / NGM_KAPPA) * log1(x)); }

/* Which of n columns have air near the ground that would rise by itself, from which layer (base) to which (top; 0 or
 * less for none), and how warm it is on the way (tm).  It rises to where it has gained the most energy. */
static void ascent(const NgmModel *M, int n, const float *restrict ps, Row *restrict z, Row *restrict T, Row *restrict q,
                   Row *restrict tm, float *restrict base, float *restrict top)
{
    const int kb = M->nz - 1;
    Row hmax, src, Ts, qs, ps1, pl, gain, best, warmer, open;

    /* the layer of the largest moist static energy near the ground, and the pressure where its air is saturated */
    EACH { hmax[i] = -1e30f; src[i] = 0; }
    for (int k = kb; k > 1 && M->sigf[k] > SOURCE; k--) {
        const float level = (float)k, sf = (float)M->sigf[k];
        EACH {
            const float t = T[k][i], w = q[k][i], h = CP * t + G * z[k][i] + LV * w, p = sf * ps[i];
            const int b = h > hmax[i];
            hmax[i] = b ? h : hmax[i];
            src[i] = b ? level : src[i];
            Ts[i] = b ? t : Ts[i];
            qs[i] = b ? w : qs[i];
            ps1[i] = b ? p : ps1[i];
        }
    }
    EACH {
        pl[i] = ps1[i] * to_cp_r(lifted(Ts[i], least(most(qs[i] / qsat1(Ts[i], ps1[i]), 0.05f), 1)) / Ts[i]);
        base[i] = top[i] = -1;
        open[i] = 1;
        gain[i] = best[i] = warmer[i] = 0;
    }
    /* up along the moist adiabat */
    for (int k = kb - 1; k >= 1; k--) {
        const float level = (float)k, sf = (float)M->sigf[k], thick = (float)NGM_RD * (float)M->dsig[k] / sf;
        EACH {
            const float p = sf * ps[i], h = hmax[i] - G * z[k][i];
            const float t = saturated(h, saturated(h, T[k][i] + warmer[i], p), p);       /* as much warmer as a layer below */
            const int in = (open[i] > 0) & (level < src[i]) & (p <= pl[i]);
            const float e = gain[i] + (in ? (t * (1 + 0.608f * qsat1(t, p)) - T[k][i] * (1 + 0.608f * q[k][i])) * thick : 0);
            tm[k][i] = t;
            warmer[i] = t - T[k][i];
            base[i] = (in & (base[i] < 0)) ? level : base[i];
            gain[i] = e;
            top[i] = e > best[i] ? level : top[i];
            best[i] = e > best[i] ? e : best[i];
            /* no further, once it has lost 600 J/kg from its best, or has 300 J/kg to overcome */
            open[i] = in & ((e < best[i] - 600) | ((best[i] <= 0) & (e < -300))) ? 0 : open[i];
        }
        int c = 0;
        while (c < n && open[c] <= 0) c++;
        if (c == n) break;
    }
    EACH top[i] = base[i] < 3 ? -1 : top[i];
}

/* a shallow cloud in layers lt to lb: the air is drawn to the line on which the air at its base mixes with the air
 * above it, and no rain falls.  x: Exner function */
static int shallow(int lb, int lt, const float *p, const float *dp, const float *x, float *T, float *q, float share)
{
    if (lb - lt < 1 || lt < 3) return 0;
    const int la = lt - 1;
    const float tb = lifted(T[lb], least(most(q[lb] / qsat1(T[lb], p[lb]), 0.05f), 1));
    const float ta = lifted(T[la], least(most(q[la] / qsat1(T[la], p[la]), 0.02f), 1));
    const float apart = p[la] * to_cp_r(ta / T[la]) - p[lb] * to_cp_r(tb / T[lb]);
    const float slope = (T[la] / x[la] - T[lb] / x[lb]) / (apart > -3000 && apart < 3000 ? -3000 : apart);
    float tr[NZ], qr[NZ], mass = 0, dt = 0, qm = 0;
    tr[lb] = T[lb];
    for (int k = lb - 1; k >= lt; k--) tr[k] = (tr[k + 1] / x[k + 1] + slope * (p[k] - p[k + 1])) * x[k];
    for (int k = lt; k <= lb; k++) { mass += dp[k]; dt += (T[k] - tr[k]) * dp[k]; qm += q[k] * dp[k]; }
    qm /= mass;
    /* the humidity falls off with height by as much as lets the mixing gain a little entropy (Janjic 1994) */
    float ds = 0, pm = 0, wt = 0, pt = 0, qt = 0;
    for (int k = lt; k <= lb; k++) {
        tr[k] += dt / mass;
        const float w = 2 / (tr[k] + T[k]) * dp[k];
        ds += (tr[k] - T[k]) * w * (CP / LV);
        pm += p[k] * dp[k]; wt += w; pt += p[k] * w; qt += q[k] * w;
    }
    pm /= mass;
    const float off = pt / wt - pm;
    if (ds > 0 || -off < 5e-5f * pm) return 0;
    const float dq = (qt / wt - ds / wt * 1.05f - qm) / off;
    if (dq < 0) return 0;
    for (int k = lt; k <= lb; k++) {
        const float s = qsat1(tr[k], p[k]);
        qr[k] = qm + (p[k] - pm) * dq;
        if (qr[k] < 0.05f * s || qr[k] > s) return 0;
    }
    for (int k = lt; k <= lb; k++) { T[k] += share * (tr[k] - T[k]); q[k] += share * (qr[k] - q[k]); }
    return 1;
}

/* a cloud in layers lt to lb of one column, as deep as it may be; tm: temperature of the rising air; ps: pressure at
 * the ground; dt: the time step; land: 1 over land, and less where that is high (see ngm_convection).
 * Changes T and q, returns the rain (kg/m2), and in did whether it changed anything. */
static float convect(int lb, int lt, const float *p, const float *dp, const float *tm, float ps, float dt, float land,
                     float *T, float *q, int *did)
{
    float x[NZ], first[NZ], tr[NZ], qr[NZ], dsp[NZ], mass = 0;
    const float share = least(dt / RELAX, 1);
    for (int k = lt > 0 ? lt - 1 : 0; k <= lb; k++) x[k] = to_kappa(p[k] * 1e-5f);
    if (p[lb] - p[lt] < DEEP * ps * (1 / 101300.0f)) { *did = shallow(lb, lt, p, dp, x, T, q, share); return 0; }

    /* temperature: up to the freezing level a little less stable than the moist adiabat, and from there back to it
     * at the top of the cloud */
    int l0 = lb;
    first[lb] = T[lb];
    for (int k = lb - 1; k >= lt && first[k + 1] >= 274.16f; k--) {
        first[k] = ((tm[k] / x[k] - tm[k + 1] / x[k + 1]) * 0.9f + first[k + 1] / x[k + 1]) * x[k];
        l0 = k;
    }
    const float ptop = p[lt], p0 = p[l0], pb = p[lb];
    if (l0 > lt) {
        const float d = (tm[l0] - first[l0]) / x[l0] / (p0 - ptop);
        for (int k = l0 - 1; k >= lt; k--) first[k] = (tm[k] / x[k] - (p[k] - ptop) * d) * x[k];
    }
    for (int k = lt; k <= lb; k++) {
        if (k < l0) dsp[k] = ((p0 - p[k]) * DRY_TOP + (p[k] - ptop) * DRY_FREEZE) / (p0 - ptop);
        else if (pb - p0 < 15000 * ps * (1 / 101300.0f)) dsp[k] = DRY_FREEZE;
        else dsp[k] = ((pb - p[k]) * DRY_FREEZE + (p[k] - p0) * DRY_BASE) / (pb - p0);
        mass += dp[k];
    }
    /* How much entropy the cloud gains for the heat it moves is its efficiency, e (Janjic 1994).  The less, the slower
     * it works and the moister it leaves the air.  A middling one to begin with gives a better one.  Over land it does
     * neither, because heavy showers were too few there in summer.  Vaidya and Singh (2000) left the air as dry over land. */
    float e = 0.6f, heat = 0, ds = 0, wet = 0;
    for (int round = 0; round < 2; round++) {
        const float dry = 1 - (1 - land) * (1 - SLOW) * (1 - e) * (1 / 0.8f);
        for (int k = lt; k <= lb; k++) tr[k] = first[k];
        /* humidity, and then the same shift of temperature everywhere, so that no energy is lost or gained */
        for (int it = 0; it < 3; it++) {
            float h = 0;
            for (int k = lt; k <= lb; k++) {
                const float p1 = p[k] + dry * dsp[k];
                qr[k] = p[k] < 20000 ? q[k] : qsat1(tr[k] * to_kappa(p1 / p[k]), p1);
                h += (CP * (T[k] - tr[k]) + LV * (q[k] - qr[k])) * dp[k];
            }
            h /= mass;
            /* what little is left over after the last round goes into the temperature */
            for (int k = lt; k <= lb; k++)
                tr[k] += h / (CP + (it == 2 || p[k] < 20000 ? 0 : LV * LV * qr[k] / ((float)NGM_RV * tr[k] * tr[k])));
        }
        float t1 = 0;
        heat = ds = wet = 0;
        for (int k = lt; k <= lb; k++) {
            const float dT = CP * (tr[k] - T[k]), dq = LV * (qr[k] - q[k]), t = 0.5f * (T[k] + tr[k]);
            heat += dT * dp[k];
            wet -= dq * dp[k];
            ds += (dT + dq) / t * dp[k];
            t1 += t * dp[k];
        }
        if (wet <= 0 || heat <= 0 || ds < 0) break;
        e = least(most(5 * t1 / mass * ds / wet, 0.2f), 1);
    }
    if (wet <= 0 || heat <= 0 || ds < 0) {        /* too dry for rain: a shallow cloud, of up to 200 hPa */
        int t = lb;
        while (t > lt && p[lb] - p[t - 1] < 20000 && p[t - 1] > 45000) t--;
        *did = shallow(lb, t, p, dp, x, T, q, share);
        return 0;
    }
    const float r = least((1 - (1 - land) * (0.3f - (e - 0.2f) * 0.375f)) * dt / RELAX, 1);
    for (int k = lt; k <= lb; k++) { T[k] += r * (tr[k] - T[k]); q[k] += r * (qr[k] - q[k]); }
    *did = 1;
    return r * wet / (LV * G);
}

/* What reaches the ground of the rain (kg/m2 in dt seconds) from a cloud whose base is in layer lb.  In the layers below it
 * evaporates, the faster the drier they are, until their humidity is `moist`. */
static float below(int lb, int kb, const float *p, const float *dp, float ps, float dt, float moist, float *T, float *q, float rain)
{
    for (int k = lb + 1; k <= kb && rain > 0; k++) {
        const float s = moist * qsat1(T[k], p[k]), m = dp[k] / G, flux = rain / (SHOWERS * dt);
        const float rate = SHOWERS * 5.44e-4f * exp1(0.5777f * log1(most(flux * __builtin_sqrtf(p[k] / ps) / 5.09e-3f, 1e-6f)));      /* 1/s */
        /* evaporation cools the air, which is then saturated with less */
        const float w = 1 / (1 + LV * (float)(NGM_LV / NGM_CP / NGM_RV) * s / (T[k] * T[k]));
        const float e = least(most(s - q[k], 0) * w * (1 - exp1(-least(rate * dt / w, 20))), rain / m);
        q[k] += e;
        T[k] -= LV / CP * e;
        rain -= e * m;
    }
    return most(rain, 0);
}

/* Convection over dt seconds in the n columns at the grid points at[].  The rain (kg/m2) goes to rain.  sat: about the
 * saturation humidity, good enough to choose the columns by. */
void ngm_convection(const NgmModel *M, const NgmGrid *g, const int *at, int n, float dt, const float *ps, Row *z, Row *T, Row *q, Row *sat, float *rain)
{
    const int nz = M->nz, kb = nz - 1;
    Row high, low;
    /* most columns are out of the question: no air near the ground has as much energy as saturated air anywhere above */
    EACH { high[i] = -1e30f; low[i] = 1e30f; }
    for (int k = kb; k > 1 && M->sigf[k] > SOURCE; k--) EACH high[i] = most(high[i], CP * T[k][i] + G * z[k][i] + LV * q[k][i]);
    for (int k = kb - 1; k > 2 && M->sigf[k] > 0.15; k--) EACH low[i] = least(low[i], CP * T[k][i] + G * z[k][i] + LV * sat[k][i]);
    int which[BUNCH], m = 0;
    for (int i = 0; i < n; i++) if (high[i] + 300 > low[i]) which[m++] = i;
    if (!m) return;

    Row Tc[NZ], qc[NZ], zc[NZ], tm[NZ], pc, base, top;
    for (int c = 0; c < m; c++) pc[c] = ps[which[c]];
    for (int k = 0; k < nz; k++) for (int c = 0; c < m; c++) {
        const int i = which[c];
        Tc[k][c] = T[k][i]; qc[k][c] = q[k][i]; zc[k][c] = z[k][i];
    }
    ascent(M, m, pc, zc, Tc, qc, tm, base, top);
    for (int c = 0; c < m; c++) {
        if (top[c] <= 0) continue;
        const int i = which[c];
        float p1[NZ], dp1[NZ], tm1[NZ], T1[NZ], q1[NZ];
        for (int k = 0; k < nz; k++) {
            p1[k] = (float)M->sigf[k] * pc[c]; dp1[k] = (float)M->dsig[k] * pc[c];
            tm1[k] = tm[k][c]; T1[k] = Tc[k][c]; q1[k] = qc[k][c];
        }
        int did = 0, lb = (int)base[c];
        /* What convect() does otherwise over land it does on low land alone.  From 900 to 820 hPa at the ground it fades out,
         * because too much would fall on the mountains.  Where that pressure is 860 hPa or more, the cloud also takes in the
         * layer below the condensation level, as at NCEP, if that is 25 hPa or more above the lowest one. */
        const int land = g->land[at[i]] > 0.5;
        const float low = land ? least(most((pc[c] - 82000) * (1 / 8000.0f), 0), 1) : 0;
        if (low >= 0.5f && p1[kb] - p1[lb + 1] >= 2500) lb++;
        rain[i] = convect(lb, (int)top[c], p1, dp1, tm1, pc[c], dt, low, T1, q1, &did);
        if (rain[i] > 0) rain[i] = below(lb, kb, p1, dp1, pc[c], dt, land ? 0.7f : 0.9f, T1, q1, rain[i]);
        if (did) for (int k = 0; k < nz; k++) { T[k][i] = T1[k]; q[k][i] = q1[k]; }
    }
}

/* ------------------------------------------------------------------ */
/* cloud, rain and snow                                                */
/* ------------------------------------------------------------------ */

#define FALL 1.0f                   /* how fast snow falls through the air (m/s) */
#define DRIES 7200.0f               /* the time (s) in which rain would saturate the air it falls through */

/* What n columns condense in one step, and what becomes of it on its way to the ground: rain and snow (kg/m2) arrive.
 * Rain falls out at once.  Snow does too where the model does not let it drift; otherwise g->qi holds what is in the
 * air, and what has not reached the ground stays there. */
void ngm_rain_and_snow(const NgmModel *M, NgmGrid *g, const int *at, int n, const float *ps, Row *T, Row *q, float *rain, float *snow)
{
    const int nz = M->nz, drift = g->qi != 0;
    const size_t n2 = (size_t)g->nx * g->ny;
    const float dt = (float)g->dtp, soon = 1 - exp1(-dt / DRIES), rhc = (float)M->cfg.rhcrit;
    Row air[NZ];                                                    /* snow in the air (kg/kg) */

    /* where the air rises it holds the snow up, and where it sinks it takes it down sooner */
    if (drift) for (int k = 0; k < nz; k++) {
        const real *here = g->qi + (size_t)k * n2, *over = k > 0 ? here - n2 : here, *under = k < nz - 1 ? here + n2 : here;
        const float *up = g->sdot + (size_t)(k + 1) * n2, *down = g->sdot + (size_t)k * n2, w = dt / (float)M->dsig[k];
        EACH {
            const int ij = at[i];
            const float a = (float)here[ij];
            air[k][i] = most(a - w / ps[i] * (least(up[ij], 0) * ((float)under[ij] - a) + most(down[ij], 0) * (a - (float)over[ij])), 0);
        }
    }
    EACH rain[i] = snow[i] = 0;
    for (int k = 1; k < nz; k++) {
        const float sf = (float)M->sigf[k], ds = (float)M->dsig[k] / G;
        EACH {
            const float p = sf * ps[i], t = T[k][i], c = t - T0, m = ds * ps[i], rm = 1 / m, Q = q[k][i];
            const float dz = m * (float)NGM_RD * t / p;             /* depth of the layer (m) */
            /* saturation over water, and over ice, which the cloud goes by more and more from -5 to -20 C */
            const float qw = qsat1(t, p), ice = exp1(0.0098f * least(c, 0)), some = least(most((-5 - c) * (1.0f / 15), 0), 1);
            const float falls = snow[i] + (drift ? air[k][i] * m : 0);
            const int cold = (c < -5) | ((c < 0) & (falls > 1e-3f));    /* cloud water stays liquid a little below freezing */
            const float limit = rhc * qw * (1 - some + some * ice), L = cold ? LV + LF : LV;
            const float w = 1 / (1 + L * (float)(NGM_LV / NGM_CP / NGM_RV) * limit / (t * t));
            const float cloud = most(Q - limit, 0) * w;
            float s = falls + (cold ? cloud * m : 0), r = rain[i] + (cold ? 0 : cloud * m);
            /* outside clouds rain evaporates and snow sublimates */
            const float clear = Q > limit ? 0 : soon * w;
            const float er = least(clear * most(rhc * qw - Q, 0), r * rm), es = least(clear * most(rhc * qw * ice - Q, 0), s * rm);
            r -= er * m;
            s -= es * m;
            const float q1 = Q - cloud + er + es, t1 = t + (L * cloud - LV * er - (LV + LF) * es) / CP;
            /* snow melts within some 300 m where the wet bulb is 1 C above freezing, and cools the air.  Out of the layer
             * goes x times as much snow as is left in it, and f times as much melts there */
            const float wb = most(t1 - T0 - w * LV / CP * most(qw - q1, 0), 0), x = FALL * dt / dz;
            const float f = wb * (drift ? FALL * dt : dz) * (1.0f / 300);
            const float melt = least(s * f / (1 + (drift ? x : 0) + f), wb * CP / LF * m);
            s = most(s - melt, 0);
            r = most(r + melt, 0);
            const float stay = drift && s > 1e-7f ? 1 / (1 + x) : 0;                     /* a trace falls out at once */
            air[k][i] = s * stay * rm;
            snow[i] = s * (1 - stay);
            rain[i] = r;
            T[k][i] = t1 - LF * melt * rm / CP;
            q[k][i] = q1;
        }
    }
    if (drift) for (int k = 1; k < nz; k++) {
        real *here = g->qi + (size_t)k * n2;
        for (int i = 0; i < n; i++) here[at[i]] = air[k][i];
    }
}

/* ------------------------------------------------------------------ */
/* drift                                                               */
/* ------------------------------------------------------------------ */

/* q less what the wind carries past n points in a row, for Courant numbers c, by a second-order upstream scheme that
 * makes no new extremes (van Leer 1974).  s: from one point to the next along the wind */
static void sweep(int n, int s, const float *restrict q, const float *restrict c, float *restrict out)
{
    EACH {
        const float d0 = q[i - s] - q[i - 2 * s], d1 = q[i] - q[i - s], d2 = q[i + s] - q[i], d3 = q[i + 2 * s] - q[i + s];
        const float up = c[i] > 0 ? d1 : d2, back = c[i] > 0 ? d0 : d3, ahead = c[i] > 0 ? d2 : d1, a = c[i] > 0 ? c[i] : -c[i];
        const float p1 = up * ahead, p2 = up * back;
        const float here = p1 > 0 ? 2 * p1 / (up + ahead) : 0, there = p2 > 0 ? 2 * p2 / (up + back) : 0;
        out[i] = q[i] - c[i] * (up + 0.5f * (1 - a) * (here - there));
    }
}

/* The wind carries the snow in the air along, first from west to east and then from south to north. */
void ngm_drift(const NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, n = nx - 4;
    const size_t n2 = (size_t)nx * ny;
    const float r = (float)(g->dtp / g->dx);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (int k = 1; k < M->nz; k++) {
        real *qi = g->qi + (size_t)k * n2;
        const real *u = g->u + (size_t)k * n2, *v = g->v + (size_t)k * n2;
        /* the rows that the first sweep has been through: j-2 to j+2, one after the other, row j in place j % 5 of a
         * ring that is copied together for the second sweep */
        float ring[5][nx], five[5][nx], c[nx], q[nx];
        int some[5] = { 0 };
        for (int j = 0; j < ny; j++) {
            const real *in = qi + (size_t)j * nx;
            float *out = ring[j % 5];
            int any = 0;
            for (int i = 0; i < nx; i++) { out[i] = q[i] = (float)in[i]; any |= q[i] > 0; }
            some[j % 5] = any;
            if (any) {
                const real *wind = u + (size_t)j * nx;
                const float *fm = g->fm + (size_t)j * nx;
                for (int i = 0; i < nx; i++) c[i] = r * fm[i] * (float)wind[i];
                sweep(n, 1, q + 2, c + 2, out + 2);
            }
            if (j < 4 || !(some[0] | some[1] | some[2] | some[3] | some[4])) continue;
            const int mid = j - 2;
            for (int m = 0; m < 5; m++) memcpy(five[m], ring[(j - 4 + m) % 5], sizeof c);
            const real *wind = v + (size_t)mid * nx;
            const float *fm = g->fm + (size_t)mid * nx;
            real *here = qi + (size_t)mid * nx;
            for (int i = 0; i < nx; i++) c[i] = r * fm[i] * (float)wind[i];
            sweep(n, nx, five[2] + 2, c + 2, q + 2);
            for (int i = 2; i < nx - 2; i++) here[i] = most(q[i], 0);
        }
    }
}
