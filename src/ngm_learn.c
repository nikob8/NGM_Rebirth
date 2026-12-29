/*
 * ngm_learn.c - what the model gets wrong every time, and how it learns that
 *
 * Some of a model's errors are not chance.  Its air may lose a little too much heat high up over Siberia, or its deserts may get
 * too warm, in every forecast alike, and errors like these grow with every hour.  They can be measured, and then taken out while
 * the forecast runs (Leith 1978; Danforth, Kalnay and Miyoshi 2007), before they have become an error of the winds somewhere else.
 *
 * Learning: a run that follows the weather.  After each step every value is drawn towards the analyses, six hours apart, within
 * some hours, and the model notes what that took.  Chance errors cancel out over many such runs, and what is left is what the
 * model lacks, in degrees or metres per second for each day.  tools/learn.py makes the runs and turns their notes into
 * src/ngm_learned.c.
 */
#include "ngm.h"

/*
 * Using it.  src/ngm_learned.c has the changes that the model lacks, for the surface pressure and for the winds along the grid,
 * the potential temperature and the moisture of each layer, on points four grid lengths of the outermost grid apart, with the
 * pole in the middle.  They follow the seasons as a mean, a wave of one year and one of half a year.  To keep the table small it
 * is written as a sum of patterns on the map, each with a weight for every field, layer and wave.
 *
 * Over most of the middle latitudes the runs took vapour away, half a millimetre to one and a half in a day: most of it probably rain
 * that should have fallen.  Taken away like that it would be gone, and it would rain too little.  So the vapour is only moved up and down
 * there, and what is too much is left for the model to rain out.
 */
#define WAVES 5

/* the first of the four points around a place x, of n points in a row, and what each counts for (Catmull and Rom's cubic) */
static int between(double x, int n, double *a)
{
    const int i = (int)fmin(fmax(floor(x) - 1, 0), n - 4);
    const double t = fmin(fmax(x - i - 1, -1), 2);
    if (t < 0 || t > 1) {                       /* at the edge of the table: straight lines */
        const int k = t < 0 ? 0 : 2;
        for (int m = 0; m < 4; m++) a[m] = 0;
        a[k + 1] = t - (k - 1); a[k] = 1 - a[k + 1];
        return i;
    }
    a[0] = 0.5 * t * (t * (2 - t) - 1);
    a[1] = 0.5 * (t * t * (3 * t - 5) + 2);
    a[2] = 0.5 * t * (t * (4 - 3 * t) + 1);
    a[3] = 0.5 * t * t * (t - 1);
    return i;
}

/* Where the changes would take vapour out of a column, they take no more than they add in other layers.  What is left in the air
 * warms it when it rains out, so some of that warmth comes off the changes of the temperature: with all of it off the 500 mb heights
 * came out too low, with none too high. */
#define WARMTH 0.3

static void leave_rain(const NgmModel *M, NgmGrid *g)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    double shape[NGM_NZMAX], sum = 0;           /* where the warmth of rain goes: mostly halfway up */
    for (int k = 0; k < M->nz; k++) {
        const double x = (M->sigf[k] - 0.25) / 0.65;
        shape[k] = x > 0 && x < 1 ? sin(NGM_PI * x) : 0;
        sum += shape[k] * M->dsig[k];
    }
    for (size_t ij = 0; ij < n2; ij++) {
        double less = 0, more = 0;
        for (int k = 0; k < M->nz; k++) {
            const double v = g->lacks[(4 + 4 * k) * n2 + ij] * M->dsig[k];
            if (v < 0) less -= v; else more += v;
        }
        if (less <= more) continue;
        for (int k = 0; k < M->nz; k++) {
            float *th = &g->lacks[(3 + 4 * k) * n2 + ij], *q = &g->lacks[(4 + 4 * k) * n2 + ij];
            if (*q < 0) *q *= (float)(more / less);
            *th -= (float)(WARMTH * (less - more) * NGM_LV / NGM_CP * shape[k] / sum / M->ck[k]);
        }
    }
}

/* work out for each grid what the model lacks at this time of the year; -1 if out of memory */
int ngm_learned_start(NgmModel *M)
{
    const NgmConfig *c = &M->cfg;
    for (int gi = 0; gi < M->ngrids; gi++) { free(M->g[gi].lacks); M->g[gi].lacks = 0; }
    if (!c->learned || !c->south || !c->physics || c->package != NGM_PKG_MODERN || c->nz != ngm_learned_layers) return 0;

    /* a day into the forecast */
    static const int before[12] = { 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 };
    const double year = 2 * NGM_PI * (before[(c->month + 11) % 12] + c->day + c->hour / 24) / 365.25;
    const double wave[WAVES] = { 1, cos(year), sin(year), cos(2 * year), sin(2 * year) };
    const int n = ngm_learned_side, rows = 1 + 4 * c->nz;
    const double apart = 4 * M->g[0].dx, first = -0.5 * (n - 1) * apart;

    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        float *to = g->lacks = (float *)malloc(n2 * rows * sizeof(float));
        if (!to) return -1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int r = 0; r < rows; r++) {
            float at[NGM_LEARNED_POINTS], along[NGM_LEARNED_POINTS];
            for (int m = 0; m < n * n; m++) at[m] = 0;
            for (int p = 0; p < ngm_learned_patterns; p++) {
                double w = 0;
                for (int i = 0; i < WAVES; i++) w += wave[i] * ngm_learned_weight[(p * rows + r) * WAVES + i];
                w *= ngm_learned_unit[r] / 86400;
                for (int m = 0; m < n * n; m++) at[m] += (float)(w * ngm_learned_pattern[p * n * n + m]);
            }
            for (int j = 0; j < g->ny; j++) {
                double a[4];
                const int j0 = between((g->y0 + j * g->dx - first) / apart, n, a);
                for (int m = 0; m < n; m++) along[m] = (float)(a[0] * at[j0 * n + m] + a[1] * at[(j0 + 1) * n + m] + a[2] * at[(j0 + 2) * n + m] + a[3] * at[(j0 + 3) * n + m]);
                for (int i = 0; i < g->nx; i++) {
                    const int i0 = between((g->x0 + i * g->dx - first) / apart, n, a);
                    to[(r * (size_t)g->ny + j) * g->nx + i] = (float)(a[0] * along[i0] + a[1] * along[i0 + 1] + a[2] * along[i0 + 2] + a[3] * along[i0 + 3]);
                }
            }
        }
        leave_rain(M, g);
    }
    return 1;
}

/* with the physics of a grid, for the time that it stands for */
void ngm_learned_add(NgmModel *M, NgmGrid *g)
{
    if (!g->lacks) return;
    const size_t n2 = (size_t)g->nx * g->ny;
    real *x[4] = { g->u, g->v, g->th, g->q };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int r = 0; r < 1 + 4 * M->nz; r++) {
        const float *from = g->lacks + r * n2;
        real *to = r ? x[(r - 1) % 4] + (r - 1) / 4 * n2 : g->ps;
        const int moist = r && (r - 1) % 4 == 3;
        for (size_t ij = 0; ij < n2; ij++) {
            const real y = to[ij] + g->dtp * from[ij];
            to[ij] = moist && y < 0 ? 0 : y;
        }
    }
}

#ifndef NGM_WASM
#include <stdio.h>

struct NgmFollow {
    double tau;                     /* the time in which the state is drawn to the analyses (s) */
    double from, to;                /* the times of the two analyses */
    float *before[NGM_MAXGRIDS], *after[NGM_MAXGRIDS];      /* their state on each grid: the pressure, and then layer by layer
                                     * the winds, potential temperature and moisture */
    double *taken[4], spent[4];     /* what it took on the outermost grid, in each quarter of the day (UTC), and for how long */
};

void ngm_follow_free(NgmModel *M)
{
    struct NgmFollow *F = M->follow;
    if (!F) return;
    for (int gi = 0; gi < NGM_MAXGRIDS; gi++) { free(F->before[gi]); free(F->after[gi]); }
    for (int i = 0; i < 4; i++) free(F->taken[i]);
    free(F);
    M->follow = 0;
}

/* start to follow, from the state `first`, which has to have the same grids; -1 if out of memory */
int ngm_follow_begin(NgmModel *M, const NgmModel *first, double tau)
{
    struct NgmFollow *F = M->follow = (struct NgmFollow *)calloc(1, sizeof(struct NgmFollow));
    if (!F) return -1;
    F->tau = tau;
    for (int gi = 0; gi < M->ngrids; gi++) {
        const size_t n = (size_t)M->g[gi].nx * M->g[gi].ny * (1 + 4 * M->nz);
        F->before[gi] = (float *)malloc(n * sizeof(float));
        F->after[gi] = (float *)malloc(n * sizeof(float));
        if (!F->before[gi] || !F->after[gi]) return -1;
    }
    for (int i = 0; i < 4; i++) if (!(F->taken[i] = (double *)calloc((size_t)M->g[0].nx * M->g[0].ny * (1 + 4 * M->nz), sizeof(double)))) return -1;
    ngm_follow_on(M, first, 0);
    return 0;
}

/* the analysis of the time `to` (s after the start) is the next to be followed */
void ngm_follow_on(NgmModel *M, const NgmModel *A, double to)
{
    struct NgmFollow *F = M->follow;
    F->from = F->to;
    F->to = to;
    for (int gi = 0; gi < M->ngrids; gi++) {
        const NgmGrid *g = &A->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        const real *x[4] = { g->u, g->v, g->th, g->q };
        float *swap = F->before[gi]; F->before[gi] = F->after[gi]; F->after[gi] = swap;
        for (int c = 0; c < 1 + 4 * M->nz; c++) {
            const real *from = c ? x[(c - 1) % 4] + (c - 1) / 4 * n2 : g->ps;
            for (size_t ij = 0; ij < n2; ij++) swap[c * n2 + ij] = (float)from[ij];
        }
    }
}

/* the time (s) up to which the model knows what to follow */
double ngm_follow_until(const NgmModel *M) { return M->follow->to; }

/* after a step of the outermost grid, which began at the model's time */
void ngm_follow_step(NgmModel *M)
{
    struct NgmFollow *F = M->follow;
    if (!F || !(F->to > F->from)) return;
    const double dt = M->g[0].dt, part = 1 - exp(-dt / F->tau), f = fmin((M->time + dt - F->from) / (F->to - F->from), 1);
    const int quarter = (int)(fmod(M->cfg.hour + (M->time + 0.5 * dt) / 3600, 24) / 6) & 3;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        real *x[4] = { g->u, g->v, g->th, g->q };
        for (int c = 0; c < 1 + 4 * M->nz; c++) {
            const float *a = F->before[gi] + c * n2, *b = F->after[gi] + c * n2;
            real *y = c ? x[(c - 1) % 4] + (c - 1) / 4 * n2 : g->ps;
            double *sum = gi ? 0 : F->taken[quarter] + c * n2;
            for (size_t ij = 0; ij < n2; ij++) {
                const double d = part * (a[ij] + f * (b[ij] - a[ij]) - y[ij]);
                y[ij] += d;
                if (sum) sum[ij] += d;
            }
        }
    }
    F->spent[quarter] += dt;
}

/* the notes, as changes per day: for each quarter of the day the pressure, and then layer by layer the winds along the grid, the
 * potential temperature and the moisture, on all points of the outermost grid */
int ngm_follow_write(const NgmModel *M, const char *path)
{
    const struct NgmFollow *F = M->follow;
    const size_t n = (size_t)M->g[0].nx * M->g[0].ny * (1 + 4 * M->nz);
    float *out = (float *)malloc(n * sizeof(float));
    FILE *fp = fopen(path, "wb");
    int ok = out && fp;
    for (int i = 0; ok && i < 4; i++) {
        for (size_t m = 0; m < n; m++) out[m] = F->spent[i] > 0 ? (float)(F->taken[i][m] * 86400 / F->spent[i]) : 0;
        ok = fwrite(out, sizeof(float), n, fp) == n;
    }
    if (fp && fclose(fp)) ok = 0;
    free(out);
    return ok ? 0 : -1;
}

#endif
