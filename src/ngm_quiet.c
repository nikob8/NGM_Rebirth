/*
 * ngm_quiet.c - a quieter start: a digital filter over the first hours
 *
 * An analysis made by another model, at other points, does not quite balance on this one's grids and layers.  The winds
 * gather a little too much air here and too little there, and the difference runs off as gravity waves: at first the
 * pressure at the ground changes by several hPa an hour, ten times as fast as the weather makes it.
 *
 * The digital filter (Lynch and Huang 1992; the form used here, of Lynch and Huang 1994, is what the WRF model calls a
 * launch) lets the model run over a span of a few hours and takes a weighted mean of its states.  What swings up and
 * down quickly leaves no trace in the mean, and what changes slowly, the weather, comes out as it is in the middle of the
 * span.  From there the model goes on.  With a span of 6 hours a swing of 2 hours is gone and one of 3 hours is down to
 * 4%, while 55% is left of one of 6 hours, 86% of one of 12 hours and 96% of one of a day.
 *
 *     x(middle) = sum of w_n x_n / sum of w_n,    w_n = sin(a)/a sin(b)/b,   a = 2 pi t_n / span,   b = pi n / (N + 1)
 *
 * t_n is the time from the middle and N the number of steps from there to either end.  The first factor lets through
 * what is slower than the span, the second (Lanczos) smooths the ends.  No weight is negative, so there is no negative
 * moisture.  Over one step to either side of the middle there would be nothing to average, so the span has to be at least
 * three steps long.
 *
 * From outside a step is a step as ever.  Only the one that reaches the middle takes longer: it goes on to the end of the
 * span, forms the mean and comes back.
 */
#include "ngm.h"

#define FILTERED 6
#define HELD 18
struct NgmQuiet {
    int half, n;                          /* steps from the start to the middle, and those done so far */
    double total;                         /* sum of the weights */
    real *sum[NGM_MAXGRIDS][FILTERED];    /* weighted sums of the fields of filtered() */
    real *held[NGM_MAXGRIDS];             /* the fields of held() in the middle of the span */
};

/* the fields that are averaged, and how long they are */
static int filtered(const NgmModel *M, NgmGrid *g, real **x, size_t *len)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    real *all[FILTERED] = { g->ps, g->u, g->v, g->th, g->q, g->qi };
    int m = 0;
    for (int i = 0; i < FILTERED; i++) if (all[i]) { len[m] = i ? n2 * M->nz : n2; x[m++] = all[i]; }
    return m;
}

/* and those that go on as they were in the middle: the ground, and what has been added up since the start */
static void held(NgmGrid *g, real **x)
{
    real *all[HELD] = { g->tg, g->tdeep, g->alb, g->wet, g->ice, g->z0, g->prec, g->precc, g->frozen[0], g->frozen[1], g->frozen[2],
                        g->cldfrac, g->shf, g->lhf, g->swe, g->tsnow, g->ts1, g->ts2 };
    memcpy(x, all, sizeof all);
}

void ngm_quiet_free(NgmModel *M)
{
    if (!M->quiet) return;
    for (int gi = 0; gi < NGM_MAXGRIDS; gi++) {
        for (int i = 0; i < FILTERED; i++) free(M->quiet->sum[gi][i]);
        free(M->quiet->held[gi]);
    }
    free(M->quiet);
    M->quiet = 0;
}

/* steps from the start of the span to its middle, 0 where there is to be no filter */
int ngm_quiet_half(const NgmModel *M)
{
    int half = M->cfg.numerics == NGM_NUM_MODERN ? (int)(0.5 * M->cfg.quiet / M->g[0].dt + 0.5) : 0;
    if (M->cfg.south > 0) half &= ~1;           /* its outermost grid takes the physics of two steps at once */
    return half < 2 ? 0 : half;
}

/* get ready before the first step; without the memory for it the model starts as it is */
void ngm_quiet_begin(NgmModel *M)
{
    ngm_quiet_free(M);
    const int half = ngm_quiet_half(M);
    if (!half) return;
    struct NgmQuiet *Q = M->quiet = (struct NgmQuiet *)calloc(1, sizeof(struct NgmQuiet));
    int ok = !!Q;
    for (int gi = 0; ok && gi < M->ngrids; gi++) {
        real *x[FILTERED];
        size_t len[FILTERED];
        const int m = filtered(M, &M->g[gi], x, len);
        for (int i = 0; i < m; i++) ok &= !!(Q->sum[gi][i] = (real *)calloc(len[i], sizeof(real)));
        ok &= !!(Q->held[gi] = (real *)calloc((size_t)M->g[gi].nx * M->g[gi].ny * HELD, sizeof(real)));
    }
    if (!ok) { ngm_quiet_free(M); return; }
    Q->half = half;
}

static double sinc(double a) { return fabs(a) < 1e-9 ? 1.0 : sin(a) / a; }

/* add the state as it is now to the mean */
static void note(NgmModel *M)
{
    struct NgmQuiet *Q = M->quiet;
    const int t = Q->n - Q->half;
    const double w = t > -Q->half && t < Q->half ? sinc(NGM_PI * t / Q->half) * sinc(NGM_PI * t / (Q->half + 1.0)) : 0.0;
    Q->total += w;
    for (int gi = 0; gi < M->ngrids; gi++) {
        real *x[FILTERED];
        size_t len[FILTERED];
        const int m = filtered(M, &M->g[gi], x, len);
        for (int i = 0; i < m; i++) {
            const real *from = x[i];
            real *to = Q->sum[gi][i];
            for (size_t k = 0; k < len[i]; k++) to[k] += w * from[k];
        }
    }
}

/* one step of the model by way of step(), with the filter around it */
void ngm_quiet_step(NgmModel *M, void (*step)(NgmModel *))
{
    struct NgmQuiet *Q = M->quiet;
    note(M);
    step(M);
    if (++Q->n < Q->half || M->blown) return;

    /* the middle of the span: remember it, go on to the end, and come back with the mean */
    const double time = M->time;
    const long nstep = M->nstep;
    double gtime[NGM_MAXGRIDS];
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        real *x[HELD];
        held(g, x);
        for (int i = 0; i < HELD; i++) if (x[i]) memcpy(Q->held[gi] + i * n2, x[i], n2 * sizeof(real));
        gtime[gi] = g->time;
    }
    for (; Q->n < 2 * Q->half && !M->blown; Q->n++) { note(M); step(M); }
    if (!M->blown) {
        note(M);
        for (int gi = 0; gi < M->ngrids; gi++) {
            NgmGrid *g = &M->g[gi];
            const size_t n2 = (size_t)g->nx * g->ny;
            real *x[HELD];
            size_t len[FILTERED];
            const int m = filtered(M, g, x, len);
            for (int i = 0; i < m; i++) for (size_t k = 0; k < len[i]; k++) x[i][k] = Q->sum[gi][i][k] / Q->total;
            held(g, x);
            for (int i = 0; i < HELD; i++) if (x[i]) memcpy(x[i], Q->held[gi] + i * n2, n2 * sizeof(real));
            g->time = gtime[gi];
            g->radtime = g->time;       /* the NGM's radiation is worked out anew, for the sun of the middle */
        }
        M->time = time;
        M->nstep = nstep;
        ngm_edge_tide(M);
        ngm_sync_grids(M);
    }
    ngm_quiet_free(M);
}
