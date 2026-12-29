/*
 * ngm_edge.c - the southern edge of an outer grid that goes on beyond the equator
 *
 * The NGM's outer grid ends at the equator, with a wall there that no air crosses.  Over a day or two that is felt far from it:
 * what goes wrong along the wall, and in the thunderstorms next to it, reaches North America as long waves.  So the modern mode
 * has a larger grid, and the wall is gone.
 *
 * It has to end somewhere, though, and nothing is known there but how the forecast began.  Beyond the edge the winds, the
 * temperature, the moisture and the pressure stay as they were at the start.  Over the next REACH degrees the forecast is drawn
 * towards that, within half an hour right at the edge and ever more slowly away from it.  The weather of the deep tropics changes
 * little in two days, and so that is not far off.
 *
 * One thing does change there: the tide of the air.  The sun warms the ozone and the vapour of the whole globe once a day, and
 * the pressure of the tropics goes up and down twice a day with it, everywhere at the same local time, like clockwork (Chapman
 * and Lindzen 1970).  It moves the 500 mb surface by 10 m each way, as much as weather does.  The model makes its own tide farther
 * north, but only if it is let in here as well.
 */
#include "ngm.h"

#define REACH 12.0              /* the belt in which the forecast is drawn to the start (degrees) */
#define SOON  1800.0            /* the time that takes at the edge (s) */
#define TIDE  10.5              /* how far the tide lifts a pressure surface at the equator (m) */
#define HIGH  10.0              /* the local time when it is highest, and 12 hours later again */
#define SCALE 299.0             /* the temperature that turns that into a change of pressure (K) */

struct NgmEdge {
    int n, nout, *at;           /* the points of the belt, those beyond the edge first */
    float *draw;                /* how soon the forecast is drawn to the start there (1/s); not used beyond the edge */
    float *start, *now;         /* the pressure, and layer by layer the winds, potential temperature and moisture: as they
                                 * were at the start, and beyond the edge as they are now, with the tide */
    int tide;
};

void ngm_edge_free(NgmModel *M)
{
    struct NgmEdge *E = M->edge;
    if (!E) return;
    free(E->at); free(E->draw); free(E->start); free(E->now); free(E);
    M->edge = 0;
}

/* What the tide has changed at a point t seconds after the start: d[0] of the logarithm of the pressure, d[1] and d[2] of the
 * winds along the grid.  It goes round with the sun, and its winds are those that such a wave has without friction. */
static void tide(const NgmModel *M, const NgmGrid *g, int ij, double t, double *d)
{
    const double lat = g->lat[ij] * NGM_D2R, lon = g->lon[ij] * NGM_D2R, c = cos(lat), s = 2 * NGM_PI / 43200;
    const double f = 2 * NGM_OMEGA * sin(lat), high = NGM_G * TIDE * c * c * c, slope = -3 * NGM_G * TIDE * c * c * sin(lat);
    const double east = (2 * s * high / c - f * slope) / (NGM_AE * (f * f - s * s));       /* the wind towards the east when it is highest */
    const double north = (2 * f * high / c - s * slope) / (NGM_AE * (f * f - s * s));      /* and the north 3 hours earlier */
    const double now = 2 * (lon + (M->cfg.hour + t / 3600 - HIGH) * NGM_PI / 12), then = 2 * (lon + (M->cfg.hour - HIGH) * NGM_PI / 12);
    const double u = east * (cos(now) - cos(then)), v = -north * (sin(now) - sin(then));
    const double x = g->x0 + (ij % g->nx) * g->dx, y = g->y0 + (ij / g->nx) * g->dx, r = sqrt(x * x + y * y);
    d[0] = high * (cos(now) - cos(then)) / (NGM_RD * SCALE);
    d[1] = -(u * y + v * x) / r;
    d[2] = (u * x - v * y) / r;
}

/* note the start; with_tide is for the real atmosphere */
void ngm_edge_start(NgmModel *M, int with_tide)
{
    ngm_edge_free(M);
    if (!(M->cfg.south > 0)) return;
    NgmGrid *g = &M->g[0];
    const size_t n2 = (size_t)g->nx * g->ny;
    const int nz = M->nz;
    const real *x[4] = { g->u, g->v, g->th, g->q };
    struct NgmEdge *E = M->edge = (struct NgmEdge *)calloc(1, sizeof(struct NgmEdge));
    for (size_t ij = 0; ij < n2; ij++) E->n += g->isghost[ij] || g->lat[ij] < REACH - M->cfg.south;
    const size_t n = E->n;
    E->at = (int *)malloc(n * sizeof(int));
    E->draw = (float *)calloc(n, sizeof(float));
    E->start = (float *)malloc(n * (1 + 4 * nz) * sizeof(float));
    E->tide = with_tide;
    int m = 0;
    for (size_t ij = 0; ij < n2; ij++) if (g->isghost[ij]) E->at[m++] = (int)ij;
    E->nout = m;
    for (size_t ij = 0; ij < n2; ij++) {
        if (g->isghost[ij] || g->lat[ij] >= REACH - M->cfg.south) continue;
        const double w = 1 - (g->lat[ij] + M->cfg.south) / REACH;
        E->draw[m] = (float)(w * w / SOON);
        E->at[m++] = (int)ij;
    }
    for (int c = 0; c < 1 + 4 * nz; c++) {
        const real *from = c ? x[(c - 1) % 4] + (c - 1) / 4 * n2 : g->ps;
        for (size_t i = 0; i < n; i++) E->start[c * n + i] = (float)from[E->at[i]];
    }
    E->now = (float *)malloc((size_t)E->nout * (1 + 4 * nz) * sizeof(float));
    for (int c = 0; c < 1 + 4 * nz; c++) memcpy(E->now + (size_t)c * E->nout, E->start + c * n, E->nout * sizeof(float));
}

/* what the point m has of row c now: for c 0 the pressure, and then the winds, potential temperature and moisture layer by layer */
static inline double with_tide(const struct NgmEdge *E, int c, int m, const double *d)
{
    const double was = E->start[(size_t)c * E->n + m];
    const int f = (c - 1) % 4;
    return c == 0 ? was * (1 + d[0]) : f < 2 ? was + d[1 + f] : f == 2 ? was * (1 - 0.1 * d[0]) : was;
}

/* before a step: what lies beyond the edge while it is taken */
void ngm_edge_tide(NgmModel *M)
{
    struct NgmEdge *E = M->edge;
    if (!E || !E->tide) return;
    for (int m = 0; m < E->nout; m++) {
        double d[3];
        tide(M, &M->g[0], E->at[m], M->time + 0.5 * M->g[0].dt, d);
        for (int c = 0; c < 1 + 4 * M->nz; c++) E->now[(size_t)c * E->nout + m] = (float)with_tide(E, c, m, d);
    }
}

/* row c of the state beyond the edge, for the places at[] in the outer grid; returns how many there are */
int ngm_edge_row(const NgmModel *M, int c, const int **at, const float **values)
{
    *at = M->edge->at;
    *values = M->edge->now + (size_t)c * M->edge->nout;
    return M->edge->nout;
}

/* after a step: draw the belt to the start */
void ngm_edge_draw(NgmModel *M)
{
    const struct NgmEdge *E = M->edge;
    if (!E) return;
    NgmGrid *g = &M->g[0];
    const size_t n2 = (size_t)g->nx * g->ny;
    real *x[4] = { g->u, g->v, g->th, g->q };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int m = E->nout; m < E->n; m++) {
        const double w = g->dt * E->draw[m], part = w / (1 + w);
        double d[3] = { 0, 0, 0 };
        if (E->tide) tide(M, g, E->at[m], M->time + g->dt, d);
        g->ps[E->at[m]] += part * (with_tide(E, 0, m, d) - g->ps[E->at[m]]);
        for (int c = 1; c < 1 + 4 * M->nz; c++) {
            real *y = x[(c - 1) % 4] + (c - 1) / 4 * n2 + E->at[m];
            *y += part * (with_tide(E, c, m, d) - *y);
        }
    }
}
