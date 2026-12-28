/*
 * ngm_assim.c - optimum interpolation of the pressure that stations measured
 *
 * The first guess x_b is the model's own state, the observations y are the pressures at airports, and
 *
 *     x_a = x_b + K (y - H x_b),     K = B H' (H B H' + R)^-1 .
 *
 * H reads the model's pressure at the height of a station.  B says how large the errors of the first guess are
 * and how alike they are at two places a distance r apart; R does the same for the stations, whose errors have
 * nothing to do with each other.  Written out:
 *
 *   1. d = y - H x_b, one number for each station: how far the model is off there;
 *   2. solve (H B H' + R) w = d for the weights w;
 *   3. the correction at any point is the sum over the stations of  w * err_guess^2 * rho(distance).
 *
 * With a single station that is d * err_guess^2 / (err_guess^2 + err_obs^2) * rho(r): the station's difference,
 * less of it the less the station is trusted, fading away with distance.
 *
 * Everything is done in ln p.  A correction of the surface pressure alone would not last.  The air would flow off
 * within hours as gravity waves, because over a few hundred kilometres the pressure adjusts to the wind and not
 * the wind to the pressure.  So the wind that balances the correction is added with it, at all heights, and all of
 * it can be fed in little by little.  A correction of the very start goes in at once where the digital filter of
 * ngm_quiet.c is about to follow, which does that job better.
 */
#include "ngm.h"

struct NgmIncrement {
    double until, rate;                   /* model time (s) at which all of it is in, and the share of it in one second */
    double height[NGM_NZMAX];             /* change of the geopotential of a pressure surface in layer k for a change of ln ps (J/kg) */
    double warm[NGM_NZMAX];               /* relative change of the potential temperature there */
    real *lnp[NGM_MAXGRIDS];              /* the correction of ln ps, [ny*nx]                   */
    real *gu[NGM_MAXGRIDS], *gv[NGM_MAXGRIDS];   /* its geostrophic wind for a height of 1 J/kg */
};

void ngm_assim_defaults(NgmAssim *a)
{
    a->spread = 400e3;
    a->err_guess = 0.4;
    a->err_obs = 0.25;
    a->err_height = 0.0015;
    a->reject = 4.0;
    a->hours = 3.0;
    a->wind = 1.0;
    a->fade = 2.0;
}

void ngm_assim_free(NgmModel *M)
{
    if (!M->inc) return;
    for (int gi = 0; gi < NGM_MAXGRIDS; gi++) { free(M->inc->lnp[gi]); free(M->inc->gu[gi]); free(M->inc->gv[gi]); }
    free(M->inc);
    M->inc = 0;
}

/* How alike the errors of the first guess are at two places, from 1 at no distance to 1/2 at x = 1, the distance called
 * `spread`.  The stations of November 2026 say that these errors have a narrow part, from weather that is a little out of
 * place, and a broad one, from whole highs and lows that are too strong or too weak.  Each part falls off as
 * (1 + r/L) exp(-r/L), which has no kink at the station, so that the wind around it is smooth. */
#define NARROW 0.65
#define BROADER 6.0
#define HALFWAY 2.5933        /* where the sum of the two is 1/2, in L of the narrow part */
static inline double alike(double x)
{
    const double a = HALFWAY * x, b = a / BROADER;
    return NARROW * (1.0 + a) * exp(-a) + (1.0 - NARROW) * (1.0 + b) * exp(-b);
}

/* ------------------------------------------------------------------ */
/* the model's pressure at the stations                                */
/* ------------------------------------------------------------------ */

/* the four points around a station and their weights, on the finest grid that has it well inside; returns that grid,
 * or 0 (the outermost one, which is too coarse for this) if no nested grid has it */
static int around(const NgmModel *M, const NgmObs *o, size_t *ij, double *w)
{
    double x, y;
    ngm_latlon_to_xy(M, o->lat, o->lon, &x, &y);
    for (int gi = M->ngrids - 1; gi > 0; gi--) {
        const NgmGrid *g = &M->g[gi];
        double fi = (x - g->x0) / g->dx, fj = (y - g->y0) / g->dx;
        const int i = (int)floor(fi), j = (int)floor(fj);
        if (i < NGM_NBAND || j < NGM_NBAND || i >= g->nx - 1 - NGM_NBAND || j >= g->ny - 1 - NGM_NBAND) continue;
        fi -= i; fj -= j;
        for (int c = 0; c < 4; c++) {
            ij[c] = (size_t)(j + c / 2) * g->nx + i + c % 2;
            w[c] = (c % 2 ? fi : 1 - fi) * (c / 2 ? fj : 1 - fj);
        }
        return gi;
    }
    return 0;
}

void ngm_compare(NgmModel *M, NgmObs *o, int n)
{
    for (int gi = 0; gi < M->ngrids; gi++) ngm_hydrostatic(M, &M->g[gi]);
    for (int s = 0; s < n; s++) {
        size_t ij[4];
        double w[4], lp = 0, zs = 0;
        const int gi = around(M, &o[s], ij, w);
        if (!gi) { o[s].use = NGM_OBS_OUTSIDE; o[s].zs = 0; o[s].guess = o[s].analysis = o[s].p; continue; }
        const NgmGrid *g = &M->g[gi];
        for (int c = 0; c < 4; c++) {
            lp += w[c] * log(ngm_pressure_at(M, g, ij[c], o[s].height));
            zs += w[c] * g->phis[ij[c]] / NGM_G;
        }
        o[s].zs = zs;
        o[s].guess = o[s].analysis = exp(lp);
    }
}

/* ------------------------------------------------------------------ */
/* the weights                                                         */
/* ------------------------------------------------------------------ */

static inline double dot(const double *a, const double *b, int n)
{
    double s[8] = { 0 };
    int i = 0;
    for (; i + 8 <= n; i += 8) for (int m = 0; m < 8; m++) s[m] += a[i + m] * b[i + m];
    double sum = 0;
    for (; i < n; i++) sum += a[i] * b[i];
    for (int m = 0; m < 8; m++) sum += s[m];
    return sum;
}

/* S = C C' for a symmetric matrix, row by row; C takes the place of the lower half of S */
static int cholesky(double *S, int n)
{
    for (int i = 0; i < n; i++) {
        double *a = S + (size_t)i * n;
        for (int j = 0; j < i; j++) {
            const double *b = S + (size_t)j * n;
            a[j] = (a[j] - dot(a, b, j)) / b[j];
        }
        const double d = a[i] - dot(a, a, i);
        if (!(d > 0)) return 0;
        a[i] = sqrt(d);
    }
    return 1;
}

/* the unit vector to a place; distances are taken straight through the earth, which is the same to 1% over 3000 km */
static void place(double lat, double lon, double *v)
{
    lat *= NGM_D2R; lon *= NGM_D2R;
    v[0] = cos(lat) * cos(lon); v[1] = cos(lat) * sin(lon); v[2] = sin(lat);
}
static inline double distance(const double *a, const double *b)
{
    const double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
    return NGM_AE * sqrt(x * x + y * y + z * z);
}

/* Weights of the stations in use, whose places and differences are v and d and whose error variances are r.  With
 * `check`, also how far each is off what all the others say about its place, in standard errors: the inverse of S
 * has that without leaving out one station after the other. */
static int weigh(const NgmAssim *a, int n, const double *v, const double *d, const double *r, double *w, double *off)
{
    double *S = (double *)malloc(sizeof(double) * (size_t)n * n + 8);
    if (!S) return 0;
    const double b2 = a->err_guess * a->err_guess;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
    for (int i = 0; i < n; i++)
        for (int j = 0; j <= i; j++) {
            const double x = distance(v + 3 * i, v + 3 * j) / a->spread;
            S[(size_t)i * n + j] = b2 * alike(x) + (i == j ? r[i] : 0.0);
        }
    int ok = cholesky(S, n);
    if (ok) {
        for (int i = 0; i < n; i++) w[i] = (d[i] - dot(S + (size_t)i * n, w, i)) / S[(size_t)i * n + i];
        for (int i = n - 1; i >= 0; i--) {
            const double *c = S + (size_t)i * n;
            w[i] /= c[i];
            for (int j = 0; j < i; j++) w[j] -= c[j] * w[i];
        }
    }
    if (ok && off) {
        /* column i of the inverse of C gives the i-th diagonal element of the inverse of S */
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            double *e = (double *)malloc(sizeof(double) * n + 8);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
            for (int i = 0; i < n; i++) {
                double sum = 0;
                for (int k = i; k < n; k++) {
                    const double *c = S + (size_t)k * n;
                    e[k] = ((k == i) - dot(c + i, e + i, k - i)) / c[k];
                    sum += e[k] * e[k];
                }
                off[i] = w[i] / sqrt(sum);
            }
            free(e);
        }
    }
    free(S);
    return ok;
}

/* ------------------------------------------------------------------ */
/* the correction                                                      */
/* ------------------------------------------------------------------ */

/* What goes with a change of ln ps, layer by layer.  The heights of the pressure surfaces change by R T sigma^fade: by
 * R T at the ground, and less higher up, because what is wrong with the pressure at the ground is mostly wrong with the
 * temperature of the lowest few kilometres.  That temperature follows from the hydrostatic relation: air that is too
 * light is made colder.  With fade = 0 the change is the same at all heights, and the temperature stays as it is. */
static void profile(struct NgmIncrement *inc, const NgmModel *M, double fade)
{
    const double Ts = 288.0, x = NGM_RD * 0.0065 / NGM_G;
    for (int k = 0; k < M->nz; k++) {
        const double s = M->sigf[k], T = Ts * pow(s, x), part = pow(s, fade);
        const int above = T < 216.65;                       /* in the stratosphere, where it no longer gets colder upwards */
        inc->height[k] = NGM_RD * Ts * part;
        /* the change on a pressure surface; then the layer moves with the surface pressure to where it is warmer; then the
         * same in terms of potential temperature */
        inc->warm[k] = -fade * part * Ts / (above ? 216.65 : T) + (above ? 0.0 : x) - NGM_KAPPA;
    }
}

/* add this share of the correction to one grid */
static void add(const NgmModel *M, NgmGrid *g, double share)
{
    const struct NgmIncrement *inc = M->inc;
    const real *lnp = inc->lnp[g->id], *gu = inc->gu[g->id], *gv = inc->gv[g->id];
    const size_t n2 = (size_t)g->nx * g->ny;
    for (size_t ij = 0; ij < n2; ij++) g->ps[ij] *= exp(share * lnp[ij]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < M->nz; k++) {
        real *u = g->u + k * n2, *v = g->v + k * n2, *th = g->th + k * n2;
        const double h = share * inc->height[k], t = share * inc->warm[k];
        for (size_t ij = 0; ij < n2; ij++) {
            u[ij] += h * gu[ij];
            v[ij] += h * gv[ij];
            th[ij] *= 1.0 + t * lnp[ij];
        }
    }
}

void ngm_feed_in(NgmModel *M, NgmGrid *g, double dt)
{
    const double left = M->inc->until - g->time;      /* the last step may need only a part of its length */
    if (left > 0) add(M, g, M->inc->rate * (left < dt ? left : dt));
}

int ngm_assimilate(NgmModel *M, const NgmAssim *a, NgmObs *o, int n)
{
    if (!M->inc) {
        M->inc = (struct NgmIncrement *)calloc(1, sizeof(struct NgmIncrement));
        if (!M->inc) return -1;
        for (int gi = 0; gi < M->ngrids; gi++) {
            const size_t n2 = (size_t)M->g[gi].nx * M->g[gi].ny;
            real **f[] = { &M->inc->lnp[gi], &M->inc->gu[gi], &M->inc->gv[gi] };
            for (int m = 0; m < 3; m++) if (!(*f[m] = (real *)calloc(n2, sizeof(real)))) return -1;
        }
    }
    struct NgmIncrement *inc = M->inc;
    profile(inc, M, a->fade);
    ngm_compare(M, o, n);
    /* what is still to come of an earlier correction belongs to the first guess, and is fed in along with the new one */
    const double rest = inc->until > M->time ? inc->rate * (inc->until - M->time) : 0.0;
    for (int s = 0; rest > 0 && s < n; s++) {
        size_t ij[4];
        double c[4], sum = 0;
        const int gi = around(M, &o[s], ij, c);
        if (!gi) continue;
        for (int m = 0; m < 4; m++) sum += c[m] * inc->lnp[gi][ij[m]];
        o[s].guess = o[s].analysis = o[s].guess * exp(rest * sum);
    }

    /* the stations in use: number, place, difference, error variance */
    int *at = (int *)malloc(sizeof(int) * n + 8), m = 0;
    double *v = (double *)malloc(sizeof(double) * 3 * n + 8), *d = (double *)malloc(sizeof(double) * n + 8);
    double *r = (double *)malloc(sizeof(double) * n + 8), *w = (double *)malloc(sizeof(double) * n + 8);
    double *off = (double *)malloc(sizeof(double) * n + 8);
    int ok = at && v && d && r && w && off;
    for (int s = 0; ok && s < n; s++) if (o[s].use == NGM_OBS_USE) at[m++] = s;

    while (ok && m) {
        for (int i = 0; i < m; i++) {
            const NgmObs *b = o + at[i];
            const double e = a->err_obs, h = a->err_height * (b->height - b->zs);
            place(b->lat, b->lon, v + 3 * i);
            d[i] = 1000.0 * log(b->p / b->guess);
            r[i] = e * e + h * h;
        }
        ok = weigh(a, m, v, d, r, w, off);
        if (!ok || a->reject <= 0) break;
        /* a station that is wrong makes its neighbours look wrong too, so of those near each other only the worst goes */
        int kept = 0, gone = 0;
        for (int i = 0; i < m; i++) {
            int bad = fabs(off[i]) > a->reject;
            for (int j = 0; bad && j < m; j++)
                if (j != i && fabs(off[j]) > fabs(off[i]) && distance(v + 3 * i, v + 3 * j) < a->spread) bad = 0;
            if (bad) { o[at[i]].use = NGM_OBS_REJECTED; gone++; }
        }
        for (int i = 0; i < m; i++) if (o[at[i]].use == NGM_OBS_USE) at[kept++] = at[i];
        m = kept;
        if (!gone) break;
    }

    if (ok) {
        const double b2 = 1e-3 * a->err_guess * a->err_guess, L = a->spread;
        for (int s = 0; s < n; s++) {
            if (o[s].use == NGM_OBS_OUTSIDE) continue;
            double e[3], sum = 0;
            place(o[s].lat, o[s].lon, e);
            for (int i = 0; i < m; i++) sum += w[i] * alike(distance(e, v + 3 * i) / L);
            o[s].analysis = o[s].guess * exp(b2 * sum);
        }
        for (int gi = 0; gi < M->ngrids; gi++) {
            NgmGrid *g = &M->g[gi];
            const int nx = g->nx, ny = g->ny;
            real *lnp = inc->lnp[gi], *gu = inc->gu[gi], *gv = inc->gv[gi];
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
            for (int j = 0; j < ny; j++)
                for (int i = 0; i < nx; i++) {
                    const size_t ij = (size_t)j * nx + i;
                    double e[3], sum = 0;
                    place(g->lat[ij], g->lon[ij], e);
                    for (int s = 0; s < m; s++) sum += w[s] * alike(distance(e, v + 3 * s) / L);
                    lnp[ij] = rest * lnp[ij] + b2 * sum;
                }
            memset(gu, 0, sizeof(real) * (size_t)nx * ny);
            memset(gv, 0, sizeof(real) * (size_t)nx * ny);
            /* The slope of the pressure surfaces is that of H(sigma) lnp, with H = R T sigma^fade.  Along such a surface sigma
             * changes too where the ground rises, which adds the second term: grad lnp - fade lnp grad(ln ps). */
            const double c1 = (2.0 / 3.0) / g->dx, c2 = (1.0 / 12.0) / g->dx;
            for (int j = 2; a->wind > 0 && j < ny - 2; j++)
                for (int i = 2; i < nx - 2; i++) {
                    const size_t ij = (size_t)j * nx + i;
                    const real *ps = g->ps + ij;
                    /* there is no such balance near the equator: fade it out between 25N and 10N */
                    double t = (g->lat[ij] - 10.0) / 15.0;
                    t = t < 0 ? 0 : t > 1 ? 1 : t;
                    if (t <= 0) continue;
                    const double c = a->wind * t * t * (3 - 2 * t) * g->mapf[ij] / g->cor[ij], up = a->fade * lnp[ij];
                    gu[ij] = -c * (c1 * (lnp[ij + nx] - lnp[ij - nx] - up * log(ps[nx] / ps[-nx]))
                                   - c2 * (lnp[ij + 2 * nx] - lnp[ij - 2 * nx] - up * log(ps[2 * nx] / ps[-2 * nx])));
                    gv[ij] = c * (c1 * (lnp[ij + 1] - lnp[ij - 1] - up * log(ps[1] / ps[-1]))
                                  - c2 * (lnp[ij + 2] - lnp[ij - 2] - up * log(ps[2] / ps[-2])));
                }
        }
        if (a->hours > 0 && !M->unsettled) {
            inc->rate = 1.0 / (3600.0 * a->hours);
            inc->until = M->time + 3600.0 * a->hours;
        } else {
            inc->until = 0;
            for (int gi = 0; gi < M->ngrids; gi++) add(M, &M->g[gi], 1.0);
            ngm_sync_grids(M);
            if (M->quiet && m > 0) { ngm_quiet_free(M); M->unsettled = 1; }     /* the filter starts over with the corrected state */
        }
    }
    free(at); free(v); free(d); free(r); free(w); free(off);
    return ok ? m : -1;
}
