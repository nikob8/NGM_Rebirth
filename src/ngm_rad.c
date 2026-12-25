/*
 * ngm_rad.c - the radiation codes the operational NGM used
 *
 * Hoke et al. (1989) say the NGM's radiation was developed at the NASA Goddard Space Flight
 * Center and name the reports.  Both print their Fortran, and this file is that code in C:
 *
 *   longwave   Harshvardhan and Corsetti (1984), NASA Technical Memorandum 86072:
 *              water vapour, carbon dioxide, ozone and the water vapour continuum in four
 *              broad bands; black clouds
 *   solar      Davies (1982), NASA Technical Memorandum 83961: ozone and water vapour
 *              absorption, Rayleigh scattering, clouds as scattering layers
 *
 * Capitals in the comments are the names used in the listings.  Layers and interfaces count
 * from the top.  Pressures are in hPa and the constants are the listings' own, so they can
 * be compared line by line.  "make check" compares the results with NASA's published tables
 * (Harshvardhan 1986, NASA Technical Memorandum 89270).
 */
#include "ngm.h"

#define NL NGM_NZMAX

/* An exponential and a logarithm good to nine digits.  The longwave code needs some
 * thousands of them per column, and in a browser each library call goes out to JavaScript. */
static inline double qexp(double x)
{
    if (x < -700.0) return 0.0;
    const double n = floor(x * 1.4426950408889634 + 0.5), r = x - n * 0.6931471805599453;
    const double p = 1.0 + r * (1.0 + r * (1.0 / 2 + r * (1.0 / 6 + r * (1.0 / 24 + r * (1.0 / 120 + r * (1.0 / 720 + r * (1.0 / 5040)))))));
    union { double d; long long i; } u;
    u.i = ((long long)n + 1023) << 52;
    return p * u.d;
}

static inline double qlog(double x)
{
    union { double d; long long i; } u;
    u.d = x;
    long long e = (u.i >> 52) - 1023;
    u.i = (u.i & 0xfffffffffffffLL) | 0x3ff0000000000000LL;
    if (u.d > 1.4142135623730951) { u.d *= 0.5; e++; }
    const double t = (u.d - 1.0) / (u.d + 1.0), s = t * t;
    return (double)e * 0.6931471805599453 + 2.0 * t * (1.0 + s * (1.0 / 3 + s * (1.0 / 5 + s * (1.0 / 7 + s * (1.0 / 9 + s * (1.0 / 11))))));
}

static inline double qpow(double x, double a) { return x > 0 ? qexp(a * qlog(x)) : 0.0; }

static inline double min2(double a, double b) { return a < b ? a : b; }
static inline double max2(double a, double b) { return a > b ? a : b; }

/* ------------------------------------------------------------------ */
/* longwave                                                            */
/* ------------------------------------------------------------------ */

/* Black-body flux in the four bands, mW/m2, every 5 K from 190 to 310 K */
static const double planck_v[25] = {      /* centres of the water vapour bands (BH2OV) */
    22661, 24086, 25575, 27135, 28775, 30506, 32339, 34286, 36361, 38578, 40954, 43505, 46248,
    49203, 52388, 55824, 59532, 63533, 67849, 72502, 77516, 82913, 88717, 94952, 101640 };
static const double planck_w[25] = {      /* their wings (BH2OW) */
    30708, 34405, 38417, 42763, 47461, 52529, 57985, 63850, 70141, 76880, 84088, 91784, 99990,
    108726, 118016, 127881, 138344, 149429, 161160, 173561, 186659, 200478, 215046, 230390, 246539 };
static const double planck_o[25] = {      /* the 9.6 micron ozone band (BLKWIN) */
    1944, 2377, 2877, 3450, 4102, 4838, 5664, 6585, 7606, 8733, 9969, 11320, 12788,
    14380, 16097, 17944, 19923, 22038, 24292, 26685, 29221, 31902, 34729, 37703, 40825 };
static const double planck_c[25] = {      /* the 15 micron carbon dioxide band (BLKCO2) */
    18606, 21145, 23884, 26826, 29973, 33325, 36883, 40647, 44617, 48792, 53170, 57750, 62530,
    67509, 72683, 78050, 83609, 89354, 95285, 101397, 107688, 114155, 120794, 127601, 134574 };

typedef struct { double v, w, c, o, t; } Planck;      /* W/m2; t is the temperature less 250 K */

static Planck planck(double T)
{
    int i = (int)((T - 190.0) / 5.0 + 0.5);           /* the nearest entry, as in the listing */
    i = i < 0 ? 0 : (i > 23 ? 23 : i);
    const double f = (T - (190.0 + 5.0 * i)) / 5.0;
    Planck b;
    b.v = 1e-3 * (planck_v[i] + f * (planck_v[i + 1] - planck_v[i]));
    b.w = 1e-3 * (planck_w[i] + f * (planck_w[i + 1] - planck_w[i]));
    b.c = 1e-3 * (planck_c[i] + f * (planck_c[i + 1] - planck_c[i]));
    b.o = 1e-3 * (planck_o[i] + f * (planck_o[i + 1] - planck_o[i]));
    b.t = T - 250.0;
    return b;
}

/* Amounts of absorber above a level or, as differences, along a path: water vapour scaled
 * for the continuum (UBAR), the band centres (VBAR) and the wings (WBAR), carbon dioxide
 * for the centre and wings of its band (PSCALV, PSCALW), ozone (V) and ozone times
 * pressure (U) */
typedef struct { double u, v, w, cv, cw, o, op; } Path;

/* Transmission along a path (GFUNC, TRCO3).  The water vapour parts depend on the
 * temperature of the emitting level, by the factors 1 + y t + z t2. */
typedef struct { double wv, yv, zv, ww, yw, zw, co2, o3; } Trans;

static inline Trans transmission(const Path *a, const Path *b)
{
    const double u = fabs(a->u - b->u), v = fabs(a->v - b->v), w = fabs(a->w - b->w);
    const double cv = fabs(a->cv - b->cv), cw = fabs(a->cw - b->cw), o = fabs(a->o - b->o), op = fabs(a->op - b->op);
    Trans t;
    /* water vapour */
    double sc = sqrt(w), sb = sqrt(v);
    const double a1 = (1.0 + 32.2095 * u) / (1.0 + 52.85 * u);
    const double a2 = (0.534874 + 199.0 * u - 1990.63 * u * u) / (1.0 + 333.244 * u);
    const double a3 = (1.0 + 74.144 * u) / (0.43368 + 24.7442 * u);
    t.ww = max2((a1 + a2 * sc) / (1.0 + a3 * sc), 0.0);
    t.wv = 1.0 / (1.0 + 9.22411 * sb + 33.1236 * v + 176.396 * v * v);
    const double x = min2(u, 0.06), y = min2(v, 2.0), z = min2(w, 8.0);
    sb = sqrt(y); sc = sqrt(z);
    t.yv = 0.1 * (0.0851069 * sb + 0.323105 * y - 0.187096 * y * sb);
    t.zv = 0.001 * (0.239186 * y - 0.0922289 * y * sb - 0.0167413 * y * y);
    const double b1 = (5.6383e-4 + 1.05173 * x - 39.0722 * x * x) / (1.0 + 202.357 * x);
    const double b2 = (0.0779555 + 4.40720 * x + 3.15851 * x * x) / (1.0 + 40.2298 * x);
    const double b3 = (-0.0381305 - 3.63684 * x + 7.98951 * x * x) / (1.0 + 62.5692 * x);
    const double b4 = (0.00621039 + 0.710061 * x - 2.85241 * x * x) / (1.0 + 70.2912 * x);
    t.yw = 0.1 * (b1 + b2 * sc + b3 * z + b4 * z * sc);
    const double c1 = (-2.99542e-4 + 0.238219 * x + 0.519264 * x * x) / (1.0 + 10.7775 * x);
    const double c2 = (-0.0291325 - 2.30007 * x + 10.9460 * x * x) / (1.0 + 63.519 * x);
    const double c3 = (0.0143812 + 1.80265 * x - 10.1311 * x * x) / (1.0 + 98.4758 * x);
    const double c4 = (-0.00239016 - 0.371427 * x + 2.35443 * x * x) / (1.0 + 120.228 * x);
    t.zw = 0.001 * (c1 + c2 * sc + c3 * z + c4 * z * sc);
    /* carbon dioxide, overlapped by water vapour lines and continuum */
    const double h2o = 6.7 * w / (1.0 + 16.0 * qpow(w, 0.6)) + 27.0 * qpow(u, 0.83);
    const double xv = 3.1 * cv / (1.0 + 15.1 * qpow(cv, 0.56)) + h2o;
    const double xw = 0.04 * cw / (1.0 + 0.9 * qpow(cw, 0.57)) + h2o;
    t.co2 = 0.384615384 * qexp(-min2(xv, 30.0)) + 0.615384615 * qexp(-min2(xw, 30.0));
    /* ozone, overlapped by the continuum; f is the mean pressure of the path in atmospheres */
    double tz = 1.0;
    if (o > 0 && op > 0) {
        const double f = op / (o * 1013.25);
        tz = qexp(-4.398 * f * (sqrt(1.0 + 4.0 * 345.28 * o / (0.8796 * f)) - 1.0));
    }
    t.o3 = (1.0 - 81.21 / 120.0 * (1.0 - tz)) * qexp(-min2(9.79 * u, 30.0));
    return t;
}

/* black-body flux of a level seen through a path */
static inline double through(const Trans *t, const Planck *b)
{
    return t->wv * b->v * (1.0 + (t->yv + t->zv * b->t) * b->t) + t->ww * b->w * (1.0 + (t->yw + t->zw * b->t) * b->t)
         + t->co2 * b->c + t->o3 * b->o;
}

static inline double all_bands(const Planck *b) { return b->v + b->w + b->c + b->o; }

/* Upward and downward longwave flux (W/m2) at the n + 1 interfaces of n layers.
 *   pi, p     interface and layer pressures, hPa (pi[0] may be 0)
 *   T, q, o3  layer temperature (K), specific humidity and ozone mixing ratio (kg/kg)
 *   Ti        temperatures of the interfaces, or null to interpolate them as the listing does
 *   cld       cloud fraction of each layer, or null; clouds in different layers overlap at
 *             random, as in the listing's CLOUDS for its large-scale clouds (CSS)
 *   Ts        temperature of the surface, taken as black
 *   co2       carbon dioxide, parts per million by volume (330 in the listing) */
void ngm_rad_longwave(int n, const double *pi, const double *p, const double *T, const double *Ti, const double *q,
                      const double *o3, const double *cld, double Ts, double co2, double *up, double *dn)
{
    Path at[NL + 1], mid[NL];      /* absorber above each interface, and above the middle of each layer */
    Planck b[NL + 1];
    double ti[NL + 1];
    if (!Ti) {
        ti[0] = T[0];
        for (int k = 1; k < n; k++)
            ti[k] = T[k - 1] + log(pi[k] / p[k - 1]) / log(p[k] / p[k - 1]) * (T[k] - T[k - 1]);
        ti[n] = ti[n - 1] + log(pi[n] / pi[n - 1]) / log(p[n - 1] / pi[n - 1]) * (T[n - 1] - ti[n - 1]);
        Ti = ti;
    }
    memset(&at[0], 0, sizeof(at[0]));
    for (int k = 0; k < n; k++) {
        const double dp = pi[k + 1] - pi[k], m = 1.02 * dp;                  /* g/cm2 of air (DPI) */
        const double w = max2(q[k], 1e-13) * m, oz = max2(o3[k], 1e-13) * m; /* RAWI, OZAI */
        const double pm = max2(p[k], 1.0), c = 0.26 * co2 / 330.0 * dp;
        Path *a = &at[k + 1];
        *a = at[k];
        a->v += w * qexp(0.005 * (T[k] - 225.0)) * p[k] / 275.0;
        a->w += w * qexp(0.016 * (T[k] - 256.0)) * p[k] / 550.0;
        a->u += p[k] / 630.0 * w * w / m * qexp(1800.0 / T[k] - 6.0811);
        a->cv += c * qpow(pm / 30.0, 0.85) * qexp(0.0089 * (T[k] - 240.0));
        a->cw += c * sqrt(pm / 300.0) * qexp(0.025 * (T[k] - 240.0));
        a->o += oz;
        a->op += oz * p[k];
        mid[k].u = 0.5 * (at[k].u + a->u); mid[k].v = 0.5 * (at[k].v + a->v); mid[k].w = 0.5 * (at[k].w + a->w);
        mid[k].cv = 0.5 * (at[k].cv + a->cv); mid[k].cw = 0.5 * (at[k].cw + a->cw);
        mid[k].o = 0.5 * (at[k].o + a->o); mid[k].op = 0.5 * (at[k].op + a->op);
    }
    for (int k = 0; k <= n; k++) b[k] = planck(Ti[k]);
    const Planck bs = planck(Ts);

    for (int l = 0; l <= n; l++) {
        const double here = all_bands(&b[l]);
        /* Downward: the black-body flux of this level, less what is missing because the air
         * above is colder and does not go on for ever.  Each layer counts as far as the sky
         * is clear between here and its far side. */
        double f = here, clear = 1.0;
        for (int k = l - 1; k >= 0; k--) {
            if (cld) clear *= 1.0 - cld[k];
            if (clear <= 0) break;
            const Trans t = transmission(&at[l], &mid[k]);
            f += clear * (through(&t, &b[k]) - through(&t, &b[k + 1]));
        }
        if (clear > 0 && l > 0) {
            const Trans t = transmission(&at[l], &at[0]);
            f -= clear * through(&t, &b[0]);
        }
        dn[l] = l > 0 ? f : 0.0;
        /* upward, in the same way, ending at the surface */
        f = here; clear = 1.0;
        for (int k = l; k < n; k++) {
            if (cld) clear *= 1.0 - cld[k];
            if (clear <= 0) break;
            const Trans t = transmission(&at[l], &mid[k]);
            f += clear * (through(&t, &b[k + 1]) - through(&t, &b[k]));
        }
        if (clear > 0 && l < n) {
            const Trans t = transmission(&at[l], &at[n]);
            f += clear * (through(&t, &bs) - through(&t, &b[n]));
        }
        up[l] = l < n ? f : all_bands(&bs);
    }
}

/* ------------------------------------------------------------------ */
/* the sun and the ozone layer                                         */
/* ------------------------------------------------------------------ */

/* where the sun is on a day of the year (1 = 1 January; SUNDAY) */
void ngm_rad_sun(double day, NgmSun *s)
{
    const double a = 2.0 * NGM_PI * (day - 1.0) / 365.0;
    const double c1 = cos(a), s1 = sin(a), c2 = cos(2 * a), s2 = sin(2 * a), c3 = cos(3 * a), s3 = sin(3 * a);
    s->flux = 1368.0 * (1.000110 + 0.034221 * c1 + 0.001280 * s1 + 0.000719 * c2 + 0.000077 * s2);
    s->decl = 0.006918 - 0.399912 * c1 + 0.070257 * s1 - 0.006758 * c2 + 0.000907 * s2 - 0.002697 * c3 + 0.001480 * s3;
    s->eqt = (0.000075 + 0.001868 * c1 - 0.032077 * s1 - 0.014615 * c2 - 0.040849 * s2) * 12.0 / NGM_PI;
}

/* Total ozone (cm at standard temperature and pressure) every 5 degrees from the equator to
 * the pole, for the middle of January, April, July and October */
static const double oz_total[4][19] = {
    { .2292, .2308, .2354, .2417, .2521, .2646, .2783, .2942, .3042, .3121, .3204, .3292, .3404, .3496, .3542, .3575, .3579, .3567, .3558 },
    { .2375, .2408, .2475, .2583, .2725, .2879, .3062, .3250, .3429, .3608, .3762, .3925, .4075, .4200, .4287, .4333, .4342, .4329, .4312 },
    { .2387, .2454, .2508, .2583, .2658, .2746, .2837, .2950, .3067, .3187, .3275, .3329, .3354, .3358, .3337, .3321, .3283, .3229, .3175 },
    { .2346, .2358, .2383, .2425, .2479, .2525, .2567, .2608, .2646, .2679, .2717, .2754, .2792, .2829, .2867, .2883, .2896, .2896, .2883 } };
static const double oz_date[4] = { 15, 105, 196, 288 };
/* how much of it lies above each pressure, for totals of 0.22, 0.30, 0.38 and 0.46 cm */
static const double oz_p[23] = { 1, 3, 5, 7, 10, 15, 20, 30, 45, 60, 80, 100, 120, 150, 190, 230, 340, 450, 560, 670, 780, 890, 1013.25 };
static const double oz_above[4][23] = {
    { .00008, .00657, .01830, .03353, .05614, .08685, .10930, .14029, .16624, .17797, .18492, .18867,
      .19120, .19384, .19645, .19844, .20262, .20601, .20907, .21198, .21473, .21728, .21992 },
    { .00008, .00657, .01837, .03496, .06280, .10410, .13398, .17521, .21079, .22947, .24222, .24927,
      .25410, .25911, .26396, .26763, .27503, .28061, .28528, .28937, .29307, .29646, .29996 },
    { .00008, .00657, .01869, .03923, .07442, .12224, .15686, .20473, .24695, .27145, .29138, .30410,
      .31297, .32208, .33065, .33675, .34802, .35563, .36162, .36673, .37134, .37559, .37998 },
    { .00008, .00657, .01889, .04170, .07986, .12844, .16345, .21238, .25742, .28619, .31284, .33246,
      .34793, .36555, .38344, .39675, .41902, .43025, .43784, .44401, .44958, .45471, .46000 } };

/* climatological ozone above each of n pressures (hPa), in cm (OZONE2) */
void ngm_rad_ozone(double lat, double day, int n, const double *p, double *cm)
{
    if (lat < 0) { lat = -lat; day += 183.0; }
    while (day > 380.0) day -= 365.0;      /* 15 January of the next year */
    while (day < 15.0) day += 365.0;
    int s = 3;
    while (s > 0 && day < oz_date[s]) s--;
    const int s1 = (s + 1) % 4;
    const double ft = (day - oz_date[s]) / ((s1 ? oz_date[s1] : 380.0) - oz_date[s]);
    int i = (int)(lat / 5.0);
    if (i > 17) i = 17;
    const double fl = lat / 5.0 - i;
    const double a = oz_total[s][i] + fl * (oz_total[s][i + 1] - oz_total[s][i]);
    const double b = oz_total[s1][i] + fl * (oz_total[s1][i + 1] - oz_total[s1][i]);
    const double tot = a + ft * (b - a);
    int m = (int)((tot - 0.22) / 0.08);
    m = m < 0 ? 0 : (m > 2 ? 2 : m);
    const double fm = (tot - (0.22 + 0.08 * m)) / 0.08;
    for (int k = 0, l = 0; k < n; k++) {
        while (l < 21 && p[k] > oz_p[l + 1]) l++;
        while (l > 0 && p[k] < oz_p[l]) l--;
        const double lo = oz_above[m][l] + fm * (oz_above[m + 1][l] - oz_above[m][l]);
        const double hi = oz_above[m][l + 1] + fm * (oz_above[m + 1][l + 1] - oz_above[m][l + 1]);
        /* the table starts at 1 hPa; above that the little there is falls to nothing at the top */
        cm[k] = p[k] < 1.0 ? lo * p[k] : lo + (p[k] - oz_p[l]) / (oz_p[l + 1] - oz_p[l]) * (hi - lo);
    }
}

/* ------------------------------------------------------------------ */
/* sunlight                                                            */
/* ------------------------------------------------------------------ */

/* share of the solar flux absorbed by ozone (cm) and by water vapour (g/cm2), after Lacis and
 * Hansen (1974) (AOZONE, AWATER) */
static double a_ozone(double x)
{
    if (x <= 0) return 0;
    const double y = 103.63 * x;
    return 0.02118 * x / (1.0 + 0.042 * x + 0.000323 * x * x) + 1.08173 * x / qpow(1.0 + 138.57 * x, 0.805) + 0.0658 * x / (1.0 + y * y * y);
}

static double a_water(double x) { return x > 0 ? 2.9 * x / (qpow(1.0 + 141.51 * x, 0.635) + 5.925 * x) : 0.0; }

/* One scattering layer by itself (LAYER): s is the direct flux arriving at its top, mu the
 * cosine of the zenith angle, tau the optical thickness and w0 the single-scattering albedo.
 * Gives the direct flux leaving below (s1), the scattered fluxes leaving above and below
 * (up, dn), and the reflection and transmission of diffuse light (rl, tl).  The asymmetry
 * factor is 0.85.  Diffuse light follows Sagan and Pollack; the direct beam the two-stream
 * method of Coakley and Chylek up to a thickness of 8 and the delta-Eddington method beyond. */
typedef struct { double s1, up, dn, rl, tl; } Layer;

static Layer scatter(double s, double mu, double tau, double w0)
{
    static const double ba[12] = { .5, .32, .2, .14, .11, .09, .07, .06, .05, .045, .04, .04 };
    static const double bb[12] = { .5, .47, .43, .38, .36, .32, .29, .265, .24, .215, .19, .19 };
    const double sec = 1.0 / mu;
    double g = 0.85, z = tau, a = w0;
    Layer r;
    {
        const double u2 = (1.0 - a * g) / (1.0 - a), u = sqrt(u2);
        const double d = qexp(-min2(sqrt(3.0 * (1.0 - a) * (1.0 - a * g)) * z, 75.0)), d2 = d * d;
        const double den = (u + 1.0) * (u + 1.0) - (u - 1.0) * (u - 1.0) * d2;
        r.rl = (u2 - 1.0) * (1.0 - d2) / den;
        r.tl = 4.0 * u * d / den;
    }
    if (tau > 1.0) {       /* put the forward peak back into the direct beam (delta scaling, f = g2) */
        z = tau * (1.0 - w0 * 0.7225);
        g = 0.45945946;
        a = w0 * 0.2775 / (1.0 - w0 * 0.7225);
    }
    const double e = qexp(-min2(z * sec, 75.0));
    r.s1 = s * e;
    if (tau <= 8.0) {
        const int i = (int)(10.0 * mu);
        const double *tab = tau > 1.0 ? bb : ba;
        const double b2 = tab[i] - (10.0 * mu - i) * (tab[i] - tab[i + 1]), b1 = tau > 1.0 ? 0.5 - 0.4375 * g : b2;
        const double p = tau > 1.0 ? 2.0 : sec;
        const double l2 = p * p * (1.0 - a) * (1.0 - a + 2.0 * a * b1), l = sqrt(l2);
        double t = sec * sec - l2;
        if (fabs(t) < 1e-9) t = 1e-9;
        const double gp = -a * (p * a * b1 + (1.0 - b2) * (p * (1.0 - a) + sec)) / t;
        const double gm = -a * (p * a * b1 + b2 * (p * (1.0 - a) - sec)) / t;
        const double d = qexp(-min2(l * z, 75.0)), a1 = 1.0 - a + a * b1, c1 = l / p;
        const double den = a1 + c1 - (a1 - c1) * d * d;
        const double ap = (gp * (a1 - c1) * d - gm * a * b1 * e) / den, bp = -gp - ap * d;
        const double am = ap * (a1 + c1) / (a * b1), bm = bp * (a1 - c1) / (a * b1);
        r.up = (am * d + bm + gm) * s * sec;
        r.dn = (ap + bp * d + gp * e) * s * sec;
    } else {
        /* the listing's factors of 4 pi cancel and are left out */
        const double t = 1.0 - a, l2 = 3.0 * (1.0 - a * g) * t, l = sqrt(l2), d = qexp(-min2(l * z, 75.0));
        double tt = sec * sec - l2;
        if (fabs(tt) < 1e-9) tt = 1e-9;
        const double sun = 3.0 * mu * a * g, a3 = -3.0 * a * (1.0 + g * t) / tt, h = 1.5 * (1.0 - a * g);
        const double u1 = h - l, v1 = h + l, w1 = -(h + sec) * a3 - sun, w2 = -e * ((h - sec) * a3 - sun);
        const double det = v1 * v1 - u1 * u1 * d * d, x1 = (v1 * w2 - u1 * w1 * d) / det, x2 = (v1 * w1 - u1 * w2 * d) / det;
        r.up = 0.5 * (x1 * d + x2 + a3) * s * sec;
        r.dn = 0.5 * (x1 + x2 * d + a3 * e) * s * sec;
    }
    r.up = max2(r.up, 0.0); r.dn = max2(r.dn, 0.0); r.rl = max2(r.rl, 0.0); r.tl = max2(r.tl, 0.0);
    return r;
}

/* Put isolated layers together (ADDER).  l[0..n-1] are the layers from the top and l[n] the
 * surface, which has only rl and up; s0 is the direct flux at the top.  Gives what each layer
 * and the surface absorb, and the upward flux at the top. */
static double add_layers(int n, const Layer *l, double s0, double *absd)
{
    double cr[NL + 1], m[NL + 1], vp[NL + 1], vm[NL + 1], u[NL + 1], d[NL + 1];
    cr[0] = 0; m[0] = 1; vp[0] = 0; vm[0] = l[0].up;
    for (int k = 0; k < n; k++) {
        cr[k + 1] = l[k].rl + l[k].tl * l[k].tl * cr[k] * m[k];         /* reflection from above */
        m[k + 1] = 1.0 / (1.0 - cr[k + 1] * l[k + 1].rl);
        vp[k + 1] = l[k].tl * m[k] * (vp[k] + cr[k] * l[k].up) + l[k].dn;
        vm[k + 1] = m[k + 1] * (vp[k + 1] * l[k + 1].rl + l[k + 1].up);
    }
    u[n] = vm[n];
    d[n] = vp[n] + u[n] * cr[n] + l[n - 1].s1;
    absd[n] = d[n] - u[n];
    for (int k = n - 1; k >= 0; k--) {
        u[k] = vm[k] + u[k + 1] * l[k].tl * m[k];
        d[k] = vp[k] + u[k] * cr[k] + (k ? l[k - 1].s1 : s0);
        absd[k] = d[k] - u[k] - (d[k + 1] - u[k + 1]);
    }
    return u[0];
}

/* Sunlight absorbed in each of n layers (absd) and at the surface (returned), W/m2 (SOLAR1, CLOUDY).
 *   pi, T, q    interface pressures (hPa), layer temperatures and specific humidities
 *   ozone       ozone above each interface, cm (ngm_rad_ozone)
 *   tau, cover  optical thickness of cloud in each layer within the cloudy part of the grid
 *               square, and the size of that part (0 for a clear sky)
 *   w0          single-scattering albedo of cloud in the near infrared (1 in the listing)
 *   s0, mu      solar flux at the top of the atmosphere and cosine of the zenith angle
 *   adir, adif  surface albedo for the direct beam and for diffuse light */
double ngm_rad_solar(int n, const double *pi, const double *T, const double *q, const double *ozone, const double *tau,
                     double cover, double w0, double s0, double mu, double adir, double adif, double *absd)
{
    /* the k-distribution of water vapour absorption: weights and coefficients (FK, XK) */
    static const double fk[5] = { 0.107, 0.104, 0.073, 0.044, 0.025 }, xk[5] = { 0.005, 0.041, 0.416, 4.752, 72.459 };
    const double visible = 0.647;           /* the part of the spectrum water vapour leaves alone */
    for (int k = 0; k < n; k++) absd[k] = 0;
    if (mu < 0.01) return 0;
    const double s = s0 * mu, mag = 35.0 / sqrt(1224.0 * mu * mu + 1.0), clear = 1.0 - cover;   /* mag: COSMAG */
    /* What ozone takes from the beam comes out of the visible part before it reaches the
     * lower atmosphere.  (The listing leaves it in, so that part of the sunlight warms both
     * the ozone layer and the ground; Goddard's own tables of 1986 have it taken out.) */
    const double vis = visible - a_ozone(ozone[n] * mag);
    double w[NL], wa[NL + 1], sfc = 0, reflected = 0;
    wa[0] = 0;
    for (int k = 0; k < n; k++) {           /* water vapour scaled to 1013.25 hPa and 273.16 K (SWIL, SWALE) */
        w[k] = (pi[k + 1] * pi[k + 1] - pi[k] * pi[k]) * max2(q[k], 1e-8) / sqrt(T[k]) / 120.1612;
        wa[k + 1] = wa[k] + w[k];
    }

    if (clear > 0) {
        const double r1 = 0.433 / (1.0 + 6.43 * mu), r2 = 0.093;      /* Rayleigh scattering */
        const double rc = r1 + (1.0 - r1) * (1.0 - r2) * adir / (1.0 - r2 * adif);
        double a[NL], old = 0;
        for (int k = 0; k < n; k++) {
            const double now = a_water(wa[k + 1] * mag);
            a[k] = now - old;
            old = now;
        }
        const double left = 1.0 - old, full = wa[n] * mag + 1.66 * wa[n];
        sfc += clear * s * (vis * (1.0 - rc) + (left - visible) * (1.0 - adir));
        for (int k = n - 1; k >= 0; k--) {  /* on the way back up from the ground */
            const double now = a_water(full - 1.66 * wa[k]);
            a[k] += (now - old) * left * adir;
            old = now;
        }
        for (int k = 0; k < n; k++) absd[k] += clear * s * a[k];
        /* what goes back up through the ozone layer uses the Rayleigh albedo of that band */
        const double o1 = 0.2186 / (1.0 + 0.816 * mu), o2 = 0.144;
        reflected += clear * (cover > 0.01 ? rc : o1 + (1.0 - o1) * (1.0 - o2) * adir / (1.0 - o2 * adif));
    }

    if (cover > 0) {
        int top = 0;
        while (top < n - 1 && tau[top] <= 0) top++;
        Layer l[NL + 1];
        double a[NL + 1], total = 0;
        /* the visible: all the cloud as one layer over the ground, absorbing nothing */
        for (int k = top; k < n; k++) total += tau[k];
        l[0] = scatter(vis * s, mu, max2(total, 1e-6), 0.99999);
        l[1].up = adir * l[0].s1; l[1].rl = adif;
        const double back = add_layers(1, l, vis * s, a) / (vis * s);
        sfc += cover * vis * s * (1.0 - back);
        reflected += cover * back;
        /* the near infrared: water vapour above the cloud first */
        double old = 0;
        for (int k = 0; k < top; k++) {
            const double now = a_water(wa[k + 1] * mag);
            absd[k] += cover * s * (now - old);
            old = now;
        }
        for (int m = 0; m < 5; m++) {
            const double f0 = qexp(-min2(wa[top] * mag * xk[m], 75.0)) * fk[m] * s;
            if (f0 < 0.01) continue;
            double f = f0;
            for (int k = top; k < n; k++) {
                Layer *y = &l[k - top];
                const double tv = xk[m] * w[k], t = tau[k] + tv, a0 = w0 * tau[k] / t;
                if (a0 > 0.1) *y = scatter(f, mu, t, min2(a0, 0.99999));
                else {
                    y->s1 = f * qexp(-min2(tv * mag, 75.0));
                    y->up = y->dn = y->rl = 0;
                    y->tl = qexp(-min2(1.66 * tv, 75.0));
                }
                f = y->s1;
            }
            l[n - top].up = adir * f; l[n - top].rl = adif;
            double u = add_layers(n - top, l, f0, a);
            for (int k = top; k < n; k++) absd[k] += cover * a[k - top];
            sfc += cover * a[n - top];
            /* and what the cloud reflects is absorbed on its way out.  (The listing forgets to
             * take away what each layer has absorbed before going on to the next.) */
            for (int k = top - 1; k >= 0; k--) {
                const double x = u * (1.0 - qexp(-min2(1.66 * w[k] * xk[m], 75.0)));
                absd[k] += cover * x;
                u -= x;
            }
        }
    }

    /* ozone, on the way down and on the way up again */
    double old = 0;
    for (int k = 0; k < n; k++) {
        const double now = a_ozone(ozone[k + 1] * mag);
        absd[k] += s * (now - old);
        old = now;
    }
    for (int k = n - 1; k >= 0; k--) {
        const double now = a_ozone(ozone[n] * mag + 1.9 * (ozone[n] - ozone[k]));
        absd[k] += s * reflected * (now - old);
        old = now;
    }
    return sfc;
}
