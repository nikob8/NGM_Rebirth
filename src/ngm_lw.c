/*
 * ngm_lw.c - the NGM's own numerics
 *
 * The two-step Lax-Wendroff scheme on Eliassen's staggered grid, written from the
 * finite-difference equations of Phillips (1979, NOAA Technical Report NWS 22) and run
 * the way Hoke et al. (1989, Weather and Forecasting 4, 323-334) describe the
 * operational model.  Equation and appendix numbers below are the report's.
 *
 * Where things are (figure 2.1; Arakawa's D grid at the full step):
 *
 *        v'------- u,v' ------v'          H, th, q    "H points" (i, j)
 *        |                    |           u           (i, j+1/2)
 *      v,u'     H',th',q'    v,u'         v           (i+1/2, j)
 *        |                    |           H',th',q'   box centres (i+1/2, j+1/2)
 *    H,th,q ------ u,v' --- H,th,q        u'          at the v points
 *                                         v'          at the u points
 *
 * H is the surface pressure.  The report forecasts H and the products H th, H q, H u and
 * H v; this code stores th, q, u and v and forms the products where the report uses them,
 * with the surface pressure at a wind point being the mean of the two H points beside it
 * (chapter VI).  Array index (i, j) of a staggered array means the point half a gridlength
 * beyond H point (i, j), as in the report's own storage.  The report counts layers from
 * the ground with sigma = 1 - p/H; this code counts from the top with sigma = p/H.
 *
 * One step (the report's "double step"):
 *
 *   half step   primed values at t + dt/2 from the advective form (2.12)-(2.16): the
 *               plain average of the four surrounding points plus dt/2 times the tendency
 *               (appendices B to E).
 *   full step   t to t + dt in flux form (2.17)-(2.21), with fluxes, pressure force and
 *               Coriolis velocity taken from the primed values (appendices B, C, D, F).
 *
 * Around that: smoothing of u, v, th and q on the nested grids (chapter V), the two-way
 * exchange between grids by bilinear interpolation (appendix H), the symmetry condition
 * at the equator (appendix I), and the order of the steps (figure 1.3):
 * C, C, B, exchange, C, C, B, exchange, A, exchange, equator.
 *
 * What is still this code's own and not the NGM's is listed in the README.
 */
#include "ngm.h"

static real *ralloc(size_t n) { return (real *)calloc(n ? n : 1, sizeof(real)); }

/* the three sets of points of the full step */
enum { LU = 0, LV = 1, LC = 2, LH = 3 };

/* which: 0 a u point, 1 a v point, 2 a box centre, 3 an H point */
void ngm_staggered_xy(const NgmGrid *g, int which, int i, int j, double *x, double *y)
{
    *x = g->x0 + (i + (which == LV || which == LC ? 0.5 : 0.0)) * g->dx;
    *y = g->y0 + (j + (which == LU || which == LC ? 0.5 : 0.0)) * g->dx;
}

#define A4(f, o) (0.25 * ((f)[o] + (f)[(o) + 1] + (f)[(o) + nx] + (f)[(o) + nx + 1]))

/* surface pressure at the u points, the v points and the box centres */
static void lw_hbar(NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny;
    const real *ps = g->ps;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            const int ij = j * nx + i, up = j < ny - 1 ? nx : 0, rt = i < nx - 1 ? 1 : 0;
            g->hu[ij] = 0.5 * (ps[ij] + ps[ij + up]);
            g->hv[ij] = 0.5 * (ps[ij] + ps[ij + rt]);
            g->hc[ij] = 0.25 * (ps[ij] + ps[ij + rt] + ps[ij + up] + ps[ij + up + rt]);
        }
}

/* ------------------------------------------------------------------ */
/* which points are forecast                                           */
/* ------------------------------------------------------------------ */

/* A nest forecasts everything inside the rings it takes from its parent: the three
 * outermost rows of H points and the four outermost rows of the wind points that are
 * staggered across that edge (appendix H; this code also has the report's unused first
 * row and column, so the count from the lower left is four for all of them). */
static int nest_interior(int which, int i, int j, int nx, int ny)
{
    const int ihi = which == LV ? nx - 5 : nx - 4, jhi = which == LU ? ny - 5 : ny - 4;
    return i >= 4 && i <= ihi && j >= 4 && j <= jhi;
}

/* where a nest's parent takes its values from the nest: columns IA..IB and rows JA..JB of
 * the parent's H points, of which the outermost are the report's ring (H.9)-(H.12) */
static void nest_ring(const NgmGrid *g, int *ia, int *ib, int *ja, int *jb)
{
    *ia = g->pi0 + 3; *ib = *ia + (g->nx - 13) / 2;
    *ja = g->pj0 + 3; *jb = *ja + (g->ny - 13) / 2;
}

/* On the hemispheric grid the forecast points of each kind are the corners of the grid
 * squares that together just cover the northern hemisphere (appendix I). */
static void cover_mask(const NgmModel *M, const NgmGrid *g, int which, unsigned char *fc)
{
    const int nx = g->nx, ny = g->ny;
    const double re2 = M->re * M->re;
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            double x0, y0, x1, y1;
            ngm_staggered_xy(g, which, i, j, &x0, &y0);
            ngm_staggered_xy(g, which, i + 1, j + 1, &x1, &y1);
            /* the point of the square nearest the pole */
            const double xn = x0 > 0 ? x0 : (x1 < 0 ? x1 : 0.0), yn = y0 > 0 ? y0 : (y1 < 0 ? y1 : 0.0);
            if (xn * xn + yn * yn < re2) fc[j * nx + i] = fc[j * nx + i + 1] = fc[(j + 1) * nx + i] = fc[(j + 1) * nx + i + 1] = 1;
        }
}

/* ------------------------------------------------------------------ */
/* equator (appendix I)                                                */
/* ------------------------------------------------------------------ */

/* Every point of the hemispheric grid that is not a forecast point lies south of the
 * equator and takes its value from its image point at the same longitude and the opposite
 * latitude, by bilinear interpolation among the forecast points there (I.4)-(I.7).  The
 * square around an image point always belongs to the cover, so no special cases arise. */
static void image_table(const NgmModel *M, const NgmGrid *g, int which, const unsigned char *fc,
                        int *pn, int **pdst, int **psa, int **psb, real **pw)
{
    const int nx = g->nx, ny = g->ny;
    const double re2 = M->re * M->re, dx = g->dx;
    int n = 0;
    for (int ij = 0; ij < nx * ny; ij++) n += !fc[ij];
    *pdst = (int *)malloc(sizeof(int) * (n + 1));
    *psa = (int *)malloc(sizeof(int) * (n + 1));
    *psb = (int *)malloc(sizeof(int) * (n + 1));
    *pw = ralloc(6 * (size_t)n);
    n = 0;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            if (fc[j * nx + i]) continue;
            double x, y;
            ngm_staggered_xy(g, which, i, j, &x, &y);
            const double r2 = x * x + y * y, xm = x * re2 / r2, ym = y * re2 / r2;
            real *w = *pw + 6 * (size_t)n;
            /* a: the H points for an H point, the u points for a wind point; b: the v points */
            for (int t = 0; t < 2; t++) {
                const int lat = which == LH ? LH : (t ? LV : LU);
                double fi = (xm - g->x0) / dx - (lat == LV ? 0.5 : 0.0), fj = (ym - g->y0) / dx - (lat == LU ? 0.5 : 0.0);
                int i0 = (int)floor(fi), j0 = (int)floor(fj);
                if (i0 < 0) i0 = 0;
                if (j0 < 0) j0 = 0;
                if (i0 > nx - 2) i0 = nx - 2;
                if (j0 > ny - 2) j0 = ny - 2;
                (t ? *psb : *psa)[n] = j0 * nx + i0;
                w[2 * t] = fi - i0; w[2 * t + 1] = fj - j0;
            }
            w[4] = (x * x - y * y) / r2;      /* cos and sin of twice the longitude on the map */
            w[5] = 2.0 * x * y / r2;
            (*pdst)[n++] = j * nx + i;
        }
    *pn = n;
}

#define BILIN(f, s, wx, wy) ((1 - (wx)) * (1 - (wy)) * (f)[s] + (wx) * (1 - (wy)) * (f)[(s) + 1] \
                             + (1 - (wx)) * (wy) * (f)[(s) + nx] + (wx) * (wy) * (f)[(s) + nx + 1])
#define BILIN2(f, h, s, wx, wy) ((1 - (wx)) * (1 - (wy)) * (f)[s] * (h)[s] + (wx) * (1 - (wy)) * (f)[(s) + 1] * (h)[(s) + 1] \
                                 + (1 - (wx)) * (wy) * (f)[(s) + nx] * (h)[(s) + nx] + (wx) * (wy) * (f)[(s) + nx + 1] * (h)[(s) + nx + 1])

/* H, H th and H q are even about the equator (I.3); the winds follow (I.1) and (I.2),
 * applied like the report to the products H u and H v */
void ngm_lw_equator(NgmModel *M, NgmGrid *g)
{
    if (!g->ud || g->parent >= 0) return;
    const int nx = g->nx, nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    real *ps = g->ps, *old = g->w1;
    memcpy(old, ps, sizeof(real) * n2);
    for (int m = 0; m < g->ngh; m++) {
        const real *w = g->ghw + 6 * (size_t)m;
        ps[g->ghdst[m]] = BILIN(old, g->ghsrc[m], w[0], w[1]);
    }
    for (int k = 0; k < nz; k++) {
        real *th = g->th + k * n2, *q = g->q + k * n2;
        for (int m = 0; m < g->ngh; m++) {
            const real *w = g->ghw + 6 * (size_t)m;
            const int d = g->ghdst[m], s = g->ghsrc[m];
            th[d] = BILIN2(th, old, s, w[0], w[1]) / ps[d];
            const double qq = BILIN2(q, old, s, w[0], w[1]) / ps[d];
            q[d] = qq > 0 ? qq : 0;
        }
    }
    /* the sources are forecast points, whose surface pressure did not change above */
    lw_hbar(g);
    for (int k = 0; k < nz; k++) {
        real *u = g->ud + k * n2, *v = g->vd + k * n2;
        for (int m = 0; m < g->ngu; m++) {
            const real *w = g->guw + 6 * (size_t)m;
            const double hun = BILIN2(u, g->hu, g->gusu[m], w[0], w[1]), hvn = BILIN2(v, g->hv, g->gusv[m], w[2], w[3]);
            u[g->gudst[m]] = (-hun * w[4] - hvn * w[5]) / g->hu[g->gudst[m]];
        }
        for (int m = 0; m < g->ngv; m++) {
            const real *w = g->gvw + 6 * (size_t)m;
            const double hun = BILIN2(u, g->hu, g->gvsu[m], w[0], w[1]), hvn = BILIN2(v, g->hv, g->gvsv[m], w[2], w[3]);
            v[g->gvdst[m]] = (hvn * w[4] - hun * w[5]) / g->hv[g->gvdst[m]];
        }
    }
}

/* the same symmetry for a field given at the H points, such as the terrain */
void ngm_lw_equator_fill(NgmGrid *g, real *f)
{
    const int nx = g->nx;
    for (int m = 0; m < g->ngh; m++) {
        const real *w = g->ghw + 6 * (size_t)m;
        f[g->ghdst[m]] = BILIN(f, g->ghsrc[m], w[0], w[1]);
    }
}

/* ------------------------------------------------------------------ */
/* between the grids (appendix H)                                      */
/* ------------------------------------------------------------------ */

/* The grids are placed so that every H, u and v point of the coarse grid lies at the
 * centre of a square of the fine grid's H points.  Coarse H point (ia, ja) is at fine
 * index (6.5, 6.5), which puts fine H point (0, 0) a quarter of a coarse gridlength to
 * the lower left of coarse point (pi0, pj0).  All interpolation is bilinear (H.2) and is
 * done, like the forecast, on H and the products H th, H q, H u and H v. */

/* Coarse values from the fine grid: the ring of the report, which is all the forecast
 * needs, and the points inside it, which the NGM left unused and which are filled here
 * the same way so that the charts of the coarse grid are complete.  An H point takes the
 * mean of the four fine H points around it and a wind point the mean of the two fine
 * wind points beside it; none of those fine points is itself interpolated. */
static void coarse_from_fine(NgmModel *M, NgmGrid *g)
{
    NgmGrid *p = &M->g[g->parent];
    const int nx = g->nx, pnx = p->nx, nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny, pn2 = (size_t)p->nx * p->ny;
    int ia, ib, ja, jb;
    nest_ring(g, &ia, &ib, &ja, &jb);
    lw_hbar(g);
    for (int J = ja; J <= jb; J++)
        for (int I = ia; I <= ib; I++) {
            const size_t P = (size_t)J * pnx + I, s = (size_t)(6 + 2 * (J - ja)) * nx + 6 + 2 * (I - ia);
            const double h = A4(g->ps, s);
            p->ps[P] = h;
            for (int k = 0; k < nz; k++) {
                const real *th = g->th + k * n2, *q = g->q + k * n2;
                p->th[k * pn2 + P] = 0.25 * (g->ps[s] * th[s] + g->ps[s + 1] * th[s + 1] + g->ps[s + nx] * th[s + nx] + g->ps[s + nx + 1] * th[s + nx + 1]) / h;
                p->q[k * pn2 + P] = 0.25 * (g->ps[s] * q[s] + g->ps[s + 1] * q[s + 1] + g->ps[s + nx] * q[s + nx] + g->ps[s + nx + 1] * q[s + nx + 1]) / h;
            }
        }
    lw_hbar(p);
    for (int k = 0; k < nz; k++) {
        const real *u = g->ud + k * n2, *v = g->vd + k * n2;
        real *pu = p->ud + k * pn2, *pv = p->vd + k * pn2;
        for (int J = ja - 1; J <= jb; J++)
            for (int I = ia; I <= ib; I++) {
                const size_t P = (size_t)J * pnx + I, s = (size_t)(7 + 2 * (J - ja)) * nx + 6 + 2 * (I - ia);
                pu[P] = 0.5 * (g->hu[s] * u[s] + g->hu[s + 1] * u[s + 1]) / p->hu[P];
            }
        for (int J = ja; J <= jb; J++)
            for (int I = ia - 1; I <= ib; I++) {
                const size_t P = (size_t)J * pnx + I, s = (size_t)(6 + 2 * (J - ja)) * nx + 7 + 2 * (I - ia);
                pv[P] = 0.5 * (g->hv[s] * v[s] + g->hv[s + nx] * v[s + nx]) / p->hv[P];
            }
    }
}

/* Fine values from the coarse grid: every point of the nest outside its forecast region.
 * The coarse points used are forecast points of the coarse grid (H.16). */
static void fine_from_coarse(NgmModel *M, NgmGrid *g)
{
    NgmGrid *p = &M->g[g->parent];
    const int fnx = g->nx, fny = g->ny, nx = p->nx, ny = p->ny, nz = M->nz;      /* nx: the parent's, for the macros */
    const size_t n2 = (size_t)g->nx * g->ny, pn2 = (size_t)p->nx * p->ny;
    lw_hbar(p);
    for (int pass = 0; pass < 3; pass++) {
        const int which = pass == 0 ? LH : (pass == 1 ? LU : LV);
        if (pass == 1) lw_hbar(g);      /* the nest's surface pressure is complete after the first pass */
        for (int j = 0; j < fny; j++)
            for (int i = 0; i < fnx; i++) {
                if (nest_interior(which, i, j, fnx, fny)) continue;
                const size_t ij = (size_t)j * fnx + i;
                const double fx = g->pi0 + 0.5 * i - (which == LV ? 0.5 : 0.25), fy = g->pj0 + 0.5 * j - (which == LU ? 0.5 : 0.25);
                int i0 = (int)floor(fx), j0 = (int)floor(fy);
                if (i0 < 0) i0 = 0;
                if (j0 < 0) j0 = 0;
                if (i0 > nx - 2) i0 = nx - 2;
                if (j0 > ny - 2) j0 = ny - 2;
                const double wx = fx - i0, wy = fy - j0;
                const size_t s = (size_t)j0 * nx + i0;
                if (which == LH) {
                    const double h = BILIN(p->ps, s, wx, wy);
                    g->ps[ij] = h;
                    for (int k = 0; k < nz; k++) {
                        const real *th = p->th + k * pn2, *q = p->q + k * pn2;
                        g->th[k * n2 + ij] = BILIN2(th, p->ps, s, wx, wy) / h;
                        const double qq = BILIN2(q, p->ps, s, wx, wy) / h;
                        g->q[k * n2 + ij] = qq > 0 ? qq : 0;
                    }
                } else if (which == LU) {
                    for (int k = 0; k < nz; k++) g->ud[k * n2 + ij] = BILIN2(p->ud + k * pn2, p->hu, s, wx, wy) / g->hu[ij];
                } else {
                    for (int k = 0; k < nz; k++) g->vd[k * n2 + ij] = BILIN2(p->vd + k * pn2, p->hv, s, wx, wy) / g->hv[ij];
                }
            }
    }
}

/* Terrain that agrees between the grids: a nest takes the parent's terrain in its outer
 * zone, where its values come from the parent, and the parent takes the mean of the nest's
 * terrain where its values come from the nest. */
void ngm_lw_merge_terrain(NgmModel *M)
{
    ngm_lw_equator_fill(&M->g[0], M->g[0].phis);
    for (int it = 0; it < 6; it++)
        for (int gi = M->ngrids - 1; gi >= 1; gi--) {
            NgmGrid *g = &M->g[gi], *p = &M->g[g->parent];
            const int fnx = g->nx, fny = g->ny, nx = p->nx, ny = p->ny;
            const int nflat = 8, nramp = 4;
            for (int j = 0; j < fny; j++)
                for (int i = 0; i < fnx; i++) {
                    int d = i;
                    if (j < d) d = j;
                    if (fnx - 1 - i < d) d = fnx - 1 - i;
                    if (fny - 1 - j < d) d = fny - 1 - j;
                    if (d >= nflat + nramp) continue;
                    const double w = d < nflat ? 1.0 : 1.0 - (double)(d - nflat + 1) / (nramp + 1);
                    const double fx = g->pi0 + 0.5 * i - 0.25, fy = g->pj0 + 0.5 * j - 0.25;
                    int i0 = (int)floor(fx), j0 = (int)floor(fy);
                    if (i0 < 0) i0 = 0;
                    if (j0 < 0) j0 = 0;
                    if (i0 > nx - 2) i0 = nx - 2;
                    if (j0 > ny - 2) j0 = ny - 2;
                    const size_t s = (size_t)j0 * nx + i0, ij = (size_t)j * fnx + i;
                    g->phis[ij] += w * (BILIN(p->phis, s, fx - i0, fy - j0) - g->phis[ij]);
                    if (d < 4) {
                        const double pv = BILIN(p->land, s, fx - i0, fy - j0);
                        g->land[ij] = pv < 0 ? 0 : (pv > 1 ? 1 : pv);
                    }
                }
            int ia, ib, ja, jb;
            nest_ring(g, &ia, &ib, &ja, &jb);
            for (int J = ja; J <= jb; J++)
                for (int I = ia; I <= ib; I++) {
                    const size_t s = (size_t)(6 + 2 * (J - ja)) * fnx + 6 + 2 * (I - ia);
                    p->phis[(size_t)J * nx + I] = 0.25 * (g->phis[s] + g->phis[s + 1] + g->phis[s + fnx] + g->phis[s + fnx + 1]);
                }
        }
    ngm_lw_equator_fill(&M->g[0], M->g[0].phis);
}

/* ------------------------------------------------------------------ */
/* set-up                                                              */
/* ------------------------------------------------------------------ */

void ngm_lw_setup(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny, n3 = n2 * nz;
    real **a2[] = { &g->psh, &g->phisc, &g->skc, &g->mapu, &g->mapv, &g->mapc, &g->hu, &g->hv, &g->hc };
    for (size_t i = 0; i < sizeof(a2) / sizeof(a2[0]); i++) *a2[i] = ralloc(n2);
    real **a3[] = { &g->ud, &g->vd, &g->thh, &g->qh, &g->uh, &g->vh, &g->rtc, &g->phipc, &g->fx, &g->fy, &g->cmix,
                    &g->u0, &g->v0, &g->du, &g->dth, &g->div };
    for (size_t i = 0; i < sizeof(a3) / sizeof(a3[0]); i++) *a3[i] = ralloc(n3);
    g->fch = (unsigned char *)calloc(n2, 1);
    g->fcu = (unsigned char *)calloc(n2, 1);
    g->fcv = (unsigned char *)calloc(n2, 1);
    /* the map factor is worked out at the H points only and averaged elsewhere (appendix B) */
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            const int ij = j * nx + i, up = j < ny - 1 ? nx : 0, rt = i < nx - 1 ? 1 : 0;
            const real *m = g->mapf;
            g->mapu[ij] = 0.5 * (m[ij] + m[ij + up]);
            g->mapv[ij] = 0.5 * (m[ij] + m[ij + rt]);
            g->mapc[ij] = 0.25 * (m[ij] + m[ij + rt] + m[ij + up] + m[ij + up + rt]);
            g->psh[ij] = NGM_P0;
        }
    for (size_t o = 0; o < n3; o++) g->thh[o] = 300.0;
}

/* the forecast points of every grid, once all the grids exist */
void ngm_lw_finish_setup(NgmModel *M)
{
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const int nx = g->nx, ny = g->ny;
        unsigned char *fc[4] = { g->fcu, g->fcv, 0, g->fch };
        if (g->parent < 0) {
            for (int w = 0; w < 4; w++) if (fc[w]) cover_mask(M, g, w, fc[w]);
            image_table(M, g, LH, g->fch, &g->ngh, &g->ghdst, &g->ghsrc, &g->gusv, &g->ghw);
            free(g->gusv);
            image_table(M, g, LU, g->fcu, &g->ngu, &g->gudst, &g->gusu, &g->gusv, &g->guw);
            image_table(M, g, LV, g->fcv, &g->ngv, &g->gvdst, &g->gvsu, &g->gvsv, &g->gvw);
            /* for the physics and the charts, "beyond the equator" means not forecast */
            for (int ij = 0; ij < nx * ny; ij++) g->isghost[ij] = !g->fch[ij];
        } else {
            for (int w = 0; w < 4; w++)
                if (fc[w])
                    for (int j = 0; j < ny; j++)
                        for (int i = 0; i < nx; i++) fc[w][j * nx + i] = (unsigned char)nest_interior(w, i, j, nx, ny);
        }
    }
    /* a parent does not forecast where it takes its values from a nest */
    for (int gi = 1; gi < M->ngrids; gi++) {
        const NgmGrid *g = &M->g[gi];
        NgmGrid *p = &M->g[g->parent];
        int ia, ib, ja, jb;
        nest_ring(g, &ia, &ib, &ja, &jb);
        for (int J = ja - 1; J <= jb; J++)
            for (int I = ia - 1; I <= ib; I++) {
                const size_t P = (size_t)J * p->nx + I;
                if (I >= ia && J >= ja) p->fch[P] = 0;
                if (I >= ia) p->fcu[P] = 0;
                if (J >= ja) p->fcv[P] = 0;
            }
    }
    /* the physics works at the forecast H points */
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        for (int ij = 0; ij < g->nx * g->ny; ij++) g->covered[ij] = !g->fch[ij];
    }
}

void ngm_lw_free(NgmGrid *g)
{
#ifndef NGM_WASM
    real *a[] = { g->ud, g->vd, g->psh, g->thh, g->qh, g->uh, g->vh, g->phisc, g->skc, g->rtc, g->phipc,
                  g->fx, g->fy, g->cmix, g->mapu, g->mapv, g->mapc, g->hu, g->hv, g->hc, g->ghw, g->guw, g->gvw,
                  g->u0, g->v0, g->du, g->dth, g->div };
    for (size_t i = 0; i < sizeof(a) / sizeof(a[0]); i++) free(a[i]);
    int *b[] = { g->ghdst, g->ghsrc, g->gudst, g->gusu, g->gusv, g->gvdst, g->gvsu, g->gvsv };
    for (size_t i = 0; i < sizeof(b) / sizeof(b[0]); i++) free(b[i]);
    free(g->fch); free(g->fcu); free(g->fcv);
#else
    (void)g;
#endif
}

/* ------------------------------------------------------------------ */
/* winds at the H points, for the physics and the charts               */
/* ------------------------------------------------------------------ */

/* With forecast_only, a wind point that is not a forecast point is left out of the mean
 * where its partner is one: between two exchanges with the parent the outer rows of a
 * nest are out of date. */
static void to_mass_points(NgmModel *M, NgmGrid *g, int forecast_only)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    for (int k = 0; k < nz; k++) {
        const real *ud = g->ud + k * n2, *vd = g->vd + k * n2;
        real *u = g->u + k * n2, *v = g->v + k * n2;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                const int ij = j * nx + i;
                double wa = j > 0, wb = 1.0;
                if (forecast_only && j > 0 && g->fcu[ij - nx] != g->fcu[ij]) { wa = g->fcu[ij - nx]; wb = g->fcu[ij]; }
                u[ij] = (wa * ud[j > 0 ? ij - nx : ij] + wb * ud[ij]) / (wa + wb);
                wa = i > 0; wb = 1.0;
                if (forecast_only && i > 0 && g->fcv[ij - 1] != g->fcv[ij]) { wa = g->fcv[ij - 1]; wb = g->fcv[ij]; }
                v[ij] = (wa * vd[i > 0 ? ij - 1 : ij] + wb * vd[ij]) / (wa + wb);
            }
    }
}

void ngm_lw_to_mass_points(NgmModel *M, NgmGrid *g) { to_mass_points(M, g, 0); }

/* ------------------------------------------------------------------ */
/* hydrostatic relation (appendix A)                                   */
/* ------------------------------------------------------------------ */

/* Geopotential of the layers for n2 columns.  The layer pressure function is the layer
 * mean (A.10), M->ck times (H/p0)^kappa.  Between layers (A.12) is used, and the lowest
 * layer follows from Arakawa's condition (A.13) that the pressure force, summed over the
 * column, exert no net force on a mountain.  Virtual potential temperature is used, as
 * Hoke et al. say the operational model did.  Fills sk = (H/p0)^kappa, thv and phi. */
static void lw_hydrostatic(const NgmModel *M, int n2, const real *ps, const real *th3, const real *q3, const real *phis,
                           real *restrict sk, real *thv3, real *phi3)
{
    const int nz = M->nz;
    double tw[NGM_NZMAX];
    for (int k = 0; k < nz; k++) {
        tw[k] = NGM_KAPPA * M->ck[k] * M->dsig[k];
        if (k < nz - 1) tw[k] -= 0.5 * M->sigh[k + 1] * (M->ck[k + 1] - M->ck[k]);
        if (k > 0) tw[k] -= 0.5 * M->sigh[k] * (M->ck[k] - M->ck[k - 1]);
    }
    real *restrict pb = phi3 + (size_t)(nz - 1) * n2;
    for (int ij = 0; ij < n2; ij++) {
        sk[ij] = exp(NGM_KAPPA * log(ps[ij] * (1.0 / NGM_P0)));
        pb[ij] = 0;
    }
    for (int k = 0; k < nz; k++) {
        const real *th = th3 + (size_t)k * n2, *q = q3 + (size_t)k * n2;
        real *restrict tv = thv3 + (size_t)k * n2;
        const double t = tw[k];
        for (int ij = 0; ij < n2; ij++) {
            tv[ij] = th[ij] * (1.0 + 0.608 * q[ij]);
            pb[ij] += t * tv[ij];
        }
    }
    for (int ij = 0; ij < n2; ij++) pb[ij] = phis[ij] + NGM_CP * sk[ij] * pb[ij];
    for (int k = nz - 2; k >= 0; k--) {
        const real *tv = thv3 + (size_t)k * n2, *tvb = tv + n2, *phb = phi3 + (size_t)(k + 1) * n2;
        real *restrict ph = phi3 + (size_t)k * n2;
        const double d = NGM_CP * 0.5 * (M->ck[k + 1] - M->ck[k]);
        for (int ij = 0; ij < n2; ij++) ph[ij] = phb[ij] + d * (tv[ij] + tvb[ij]) * sk[ij];
    }
}

/* ------------------------------------------------------------------ */
/* continuity at the box centres (appendix C, half step)               */
/* ------------------------------------------------------------------ */

/* Convergence of mass in each layer at the box centres (C.7), into g->div; its sum over
 * the column, the tendency of H there, into g->w2; and H times sigma-dot at the
 * interfaces (C.11), into g->wf.  Needs g->hu and g->hv. */
static void centre_continuity(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx;
    const real *restrict hu = g->hu, *restrict hv = g->hv, *restrict mu = g->mapu, *restrict mv = g->mapv, *restrict mc = g->mapc;
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const real *u = g->ud + (size_t)k * n2, *v = g->vd + (size_t)k * n2;
        real *restrict cv = g->div + (size_t)k * n2;
        const double ds = M->dsig[k] * rdx;
        for (int j = 0; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                cv[ij] = mc[ij] * mc[ij] * ds * (hu[ij] * u[ij] / mu[ij] - hu[ij + 1] * u[ij + 1] / mu[ij + 1]
                                                + hv[ij] * v[ij] / mv[ij] - hv[ij + nx] * v[ij + nx] / mv[ij + nx]);
            }
    }
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            double dh = 0, w = 0;
            for (int k = 0; k < nz; k++) dh += g->div[(size_t)k * n2 + ij];
            g->w2[ij] = dh;
            g->wf[ij] = 0;
            for (int k = 0; k < nz - 1; k++) {
                w += g->div[(size_t)k * n2 + ij] - M->dsig[k] * dh;
                g->wf[(size_t)(k + 1) * n2 + ij] = w;
            }
            g->wf[(size_t)nz * n2 + ij] = 0;
        }
}

/* For the vertical-velocity chart: the surface pressure tendency (g->dps) and H times
 * sigma-dot at the interfaces (g->wf) at the H points, each the mean of the values at the
 * four box centres around the point. */
void ngm_lw_vertical_motion(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    ngm_hydrostatic(M, g);
    lw_hbar(g);
    centre_continuity(M, g);
    real *wc = g->dth;      /* the values at the centres, while g->wf is rebuilt at the H points */
    memcpy(wc, g->wf, sizeof(real) * (size_t)n2 * nz);
    for (int ij = 0; ij < n2; ij++) g->dps[ij] = 0;
    for (int ij = 0; ij < n2 * (nz + 1); ij++) g->wf[ij] = 0;
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            const int c[4] = { ij, ij + 1, ij + nx, ij + nx + 1 };      /* the H points around this centre */
            for (int m = 0; m < 4; m++) g->dps[c[m]] += 0.25 * g->w2[ij];
            for (int k = 1; k < nz; k++)
                for (int m = 0; m < 4; m++) g->wf[(size_t)k * n2 + c[m]] += 0.25 * wc[(size_t)k * n2 + ij];
        }
}

/* ------------------------------------------------------------------ */
/* friction (appendix G, as far as this code's physics allows)         */
/* ------------------------------------------------------------------ */

/* The tendencies of u and v from surface drag and vertical mixing, worked out once from
 * the values at time t, at the wind points, with exchange coefficients that are the mean
 * of those at the two H points beside each (G.14)-(G.21).  The step adds half of them,
 * averaged over four points, in the half step and all of them in the full step
 * (G.22)-(G.25).  The coefficients are the ones this code's physics found at the H points
 * at the end of the previous step, and the mixing is solved implicitly, where the NGM's
 * was explicit.  Into g->u0 and g->v0. */
static void friction_tendency(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    const double rdt = 1.0 / g->dt;
    memset(g->u0, 0, sizeof(real) * n2 * nz);
    memset(g->v0, 0, sizeof(real) * n2 * nz);
    if (!(M->cfg.physics & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF))) return;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 1; j < ny - 1; j++)
        for (int i = 1; i < nx - 1; i++) {
            const size_t ij = (size_t)j * nx + i;
            if (!g->fch[ij]) continue;
            for (int which = 0; which < 2; which++) {
                const size_t jj = ij + (which ? 1 : nx);      /* the H point on the far side of the wind point */
                if (!g->fch[jj]) continue;
                const real *f = which ? g->vd : g->ud;
                real *t = which ? g->v0 : g->u0;
                const double ps = 0.5 * (g->ps[ij] + g->ps[jj]);
                double cp[NGM_NZMAX], dp[NGM_NZMAX], x[NGM_NZMAX];
                double up = 0.0;
                for (int k = 0; k < nz; k++) {
                    const double dn = 0.5 * (g->cmix[k * n2 + ij] + g->cmix[k * n2 + jj]);   /* k = nz-1: the surface */
                    const double m = M->dsig[k] * ps * rdt;
                    const double b = m + up + dn, c = k < nz - 1 ? -dn : 0.0, d = m * f[k * n2 + ij];
                    const double r = 1.0 / (k ? b + up * cp[k - 1] : b);
                    cp[k] = c * r;
                    dp[k] = (k ? d + up * dp[k - 1] : d) * r;
                    up = dn;
                }
                x[nz - 1] = dp[nz - 1];
                for (int k = nz - 2; k >= 0; k--) x[k] = dp[k] - cp[k] * x[k + 1];
                for (int k = 0; k < nz; k++) t[k * n2 + ij] = (x[k] - f[k * n2 + ij]) * rdt;
            }
        }
}

/* ------------------------------------------------------------------ */
/* the Lax-Wendroff step                                               */
/* ------------------------------------------------------------------ */

/* Half step: values at t + dt/2 on the other set of points. */
static void half_step(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx, hdt = 0.5 * g->dt;
    const real *restrict ps = g->ps, *restrict hu = g->hu, *restrict hv = g->hv, *restrict hc = g->hc;
    const real *restrict mu = g->mapu, *restrict mv = g->mapv;

    lw_hbar(g);
    lw_hydrostatic(M, n2, g->ps, g->th, g->q, g->phis, g->sk, g->thvp, g->phip);
    centre_continuity(M, g);

    /* surface pressure at the half step: the plain four-point mean plus the tendency (C.10) */
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            g->psh[ij] = hc[ij] + hdt * g->w2[ij];
        }

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const int km = k > 0 ? -n2 : 0, kp = k < nz - 1 ? n2 : 0;
        const real *restrict u = g->ud + o, *restrict v = g->vd + o, *restrict th = g->th + o, *restrict q = g->q + o;
        const real *restrict tv = g->thvp + o, *restrict ph = g->phip + o, *restrict sk = g->sk;
        const real *restrict wt = g->wf + o, *restrict wb = g->wf + o + n2;
        const real *restrict fu = g->u0 + o, *restrict fv = g->v0 + o;
        real *restrict thh = g->thh + o, *restrict qh = g->qh + o, *restrict uh = g->uh + o, *restrict vh = g->vh + o;
        real *restrict cor = g->du + o;
        const double cpk = NGM_CP * M->ck[k];
        /* vertical differences are taken between layer centres and the layer gets the mean of
         * its two interfaces (E.11): half of sigma-dot over half the sum of two thicknesses */
        const double rt = k > 0 ? 1.0 / (M->dsig[k] + M->dsig[k - 1]) : 0.0;
        const double rb = k < nz - 1 ? 1.0 / (M->dsig[k] + M->dsig[k + 1]) : 0.0;

        /* H times the Coriolis parameter with its map term, at the H points, from the
         * values at time t; the same array serves the full step (D.1)-(D.4) */
        for (int j = 1; j < ny; j++)
            for (int i = 1; i < nx; i++) {
                const int ij = j * nx + i;
                cor[ij] = ps[ij] * g->cor[ij] + 0.5 * (hu[ij - nx] * u[ij - nx] + hu[ij] * u[ij]) * g->dmdy[ij]
                                              - 0.5 * (hv[ij - 1] * v[ij - 1] + hv[ij] * v[ij]) * g->dmdx[ij];
            }

        /* potential temperature and humidity at the box centres (table E.1, last column) */
        for (int j = 0; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                const double a = wb[ij] / hc[ij] * rb, b = wt[ij] / hc[ij] * rt;
                const double xi = 0.5 * (mu[ij] * u[ij] + mu[ij + 1] * u[ij + 1]), eta = 0.5 * (mv[ij] * v[ij] + mv[ij + nx] * v[ij + nx]);
                const double t0 = A4(th, ij), q0 = A4(q, ij);
                const double tx = 0.5 * rdx * (th[ij + 1] + th[ij + nx + 1] - th[ij] - th[ij + nx]);
                const double ty = 0.5 * rdx * (th[ij + nx] + th[ij + nx + 1] - th[ij] - th[ij + 1]);
                const double qx = 0.5 * rdx * (q[ij + 1] + q[ij + nx + 1] - q[ij] - q[ij + nx]);
                const double qy = 0.5 * rdx * (q[ij + nx] + q[ij + nx + 1] - q[ij] - q[ij + 1]);
                thh[ij] = t0 - hdt * (xi * tx + eta * ty + a * (A4(th, ij + kp) - t0) + b * (t0 - A4(th, ij + km)));
                const double qn = q0 - hdt * (xi * qx + eta * qy + a * (A4(q, ij + kp) - q0) + b * (q0 - A4(q, ij + km)));
                qh[ij] = qn > 0 ? qn : 0;
            }

        /* u at the v points (i+1/2, j): the centre of four u points */
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - nx;
                const double ua = A4(u, c);
                const double xi = 0.25 * (mu[c] * u[c] + mu[c + 1] * u[c + 1] + mu[ij] * u[ij] + mu[ij + 1] * u[ij + 1]), eta = mv[ij] * v[ij];
                const double ux = 0.5 * rdx * (u[c + 1] + u[ij + 1] - u[c] - u[ij]);
                const double uy = 0.5 * rdx * (u[ij] + u[ij + 1] - u[c] - u[c + 1]);
                const double a = 0.5 * (wb[c] / hc[c] + wb[ij] / hc[ij]) * rb, b = 0.5 * (wt[c] / hc[c] + wt[ij] / hc[ij]) * rt;
                const double pg = mv[ij] * rdx * (ph[ij + 1] - ph[ij] + cpk * 0.5 * (tv[ij] + tv[ij + 1]) * (sk[ij + 1] - sk[ij]));
                const double co = (cor[ij] + cor[ij + 1]) / (ps[ij] + ps[ij + 1]) * v[ij];
                uh[ij] = ua - hdt * (xi * ux + eta * uy + a * (A4(u, c + kp) - ua) + b * (ua - A4(u, c + km)) + pg - co - A4(fu, c));
            }

        /* v at the u points (i, j+1/2): the centre of four v points */
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - 1;
                const double va = A4(v, c);
                const double xi = mu[ij] * u[ij], eta = 0.25 * (mv[c] * v[c] + mv[ij] * v[ij] + mv[c + nx] * v[c + nx] + mv[ij + nx] * v[ij + nx]);
                const double vx = 0.5 * rdx * (v[ij] + v[ij + nx] - v[c] - v[c + nx]);
                const double vy = 0.5 * rdx * (v[c + nx] + v[ij + nx] - v[c] - v[ij]);
                const double a = 0.5 * (wb[c] / hc[c] + wb[ij] / hc[ij]) * rb, b = 0.5 * (wt[c] / hc[c] + wt[ij] / hc[ij]) * rt;
                const double pg = mu[ij] * rdx * (ph[ij + nx] - ph[ij] + cpk * 0.5 * (tv[ij] + tv[ij + nx]) * (sk[ij + nx] - sk[ij]));
                const double co = (cor[ij] + cor[ij + nx]) / (ps[ij] + ps[ij + nx]) * u[ij];
                vh[ij] = va - hdt * (xi * vx + eta * vy + a * (A4(v, c + kp) - va) + b * (va - A4(v, c + km)) + pg + co - A4(fv, c));
            }
    }
}

/* Full step: t to t + dt at the original points, in flux form. */
static void full_step(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx, dt = g->dt;
    const real *restrict psh = g->psh, *restrict ps0 = g->ps0, *restrict hu = g->hu, *restrict hv = g->hv;
    const real *restrict mu = g->mapu, *restrict mv = g->mapv;
    real *restrict ps = g->ps;

    /* geopotential at the box centres, over the mean of the four terrain heights around (A.14) */
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            g->phisc[ij] = A4(g->phis, ij);
        }
    lw_hydrostatic(M, n2, g->psh, g->thh, g->qh, g->phisc, g->skc, g->rtc, g->phipc);

    /* mass fluxes of the half-step winds (C.12), (C.13) and their convergence at the H points (C.14) */
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const real *restrict uh = g->uh + o, *restrict vh = g->vh + o;
        real *restrict fx = g->fx + o, *restrict fy = g->fy + o, *restrict cv = g->div + o, *restrict rt = g->rtc + o;
        const double ds = M->dsig[k] * rdx, rk = NGM_RD * M->ck[k];
        /* R T of the half step, for the pressure force */
        for (int ij = 0; ij < n2; ij++) rt[ij] *= rk * g->skc[ij];
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i;
                fx[ij] = 0.5 * (psh[ij - nx] + psh[ij]) * uh[ij] / mv[ij];
                fy[ij] = 0.5 * (psh[ij - 1] + psh[ij]) * vh[ij] / mu[ij];
            }
        for (int j = 2; j < ny - 1; j++)
            for (int i = 2; i < nx - 1; i++) {
                const int ij = j * nx + i;
                cv[ij] = g->map2[ij] * ds * (fx[ij - 1] - fx[ij] + fy[ij - nx] - fy[ij]);
            }
    }

    /* new surface pressure (C.17); H times sigma-dot at the H points (C.18) */
    for (int j = 2; j < ny - 1; j++)
        for (int i = 2; i < nx - 1; i++) {
            const int ij = j * nx + i;
            double dh = 0, w = 0;
            for (int k = 0; k < nz; k++) dh += g->div[(size_t)k * n2 + ij];
            ps[ij] = ps0[ij] + dt * dh;
            g->wf[ij] = 0;
            for (int k = 0; k < nz - 1; k++) {
                w += g->div[(size_t)k * n2 + ij] - M->dsig[k] * dh;
                g->wf[(size_t)(k + 1) * n2 + ij] = w;
            }
            g->wf[(size_t)nz * n2 + ij] = 0;
        }

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const int km = k > 0 ? -n2 : 0, kp = k < nz - 1 ? n2 : 0;
        const real *restrict uh = g->uh + o, *restrict vh = g->vh + o, *restrict thh = g->thh + o, *restrict qh = g->qh + o;
        const real *restrict fx = g->fx + o, *restrict fy = g->fy + o;
        const real *restrict rt = g->rtc + o, *restrict phc = g->phipc + o;
        const real *restrict wt = g->wf + o, *restrict wb = g->wf + o + n2;
        const real *restrict cor = g->du + o, *restrict fu = g->u0 + o, *restrict fv = g->v0 + o;
        real *restrict u = g->ud + o, *restrict v = g->vd + o, *restrict th = g->th + o, *restrict q = g->q + o;
        const double rds = 1.0 / M->dsig[k];

        /* H th and H q at the H points (F.9)-(F.14): each face carries the mean of the two
         * half-step values beside it, each interface the mean of the eight around it */
        for (int j = 2; j < ny - 1; j++)
            for (int i = 2; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - nx - 1;      /* c: the box centre below and to the left */
                const double m2 = g->map2[ij] * rdx, rh = 1.0 / ps[ij];
                const double fl = fx[ij - 1], fr = fx[ij], fb = fy[ij - nx], ft = fy[ij];
                double h = m2 * (fl * 0.5 * (thh[c] + thh[ij - 1]) - fr * 0.5 * (thh[c + 1] + thh[ij])
                               + fb * 0.5 * (thh[c] + thh[c + 1]) - ft * 0.5 * (thh[ij - 1] + thh[ij]));
                double t0 = A4(thh, c);
                th[ij] = (ps0[ij] * th[ij] + dt * (h + rds * (wt[ij] * 0.5 * (A4(thh, c + km) + t0) - wb[ij] * 0.5 * (t0 + A4(thh, c + kp))))) * rh;
                h = m2 * (fl * 0.5 * (qh[c] + qh[ij - 1]) - fr * 0.5 * (qh[c + 1] + qh[ij])
                        + fb * 0.5 * (qh[c] + qh[c + 1]) - ft * 0.5 * (qh[ij - 1] + qh[ij]));
                t0 = A4(qh, c);
                const double qn = (ps0[ij] * q[ij] + dt * (h + rds * (wt[ij] * 0.5 * (A4(qh, c + km) + t0) - wb[ij] * 0.5 * (t0 + A4(qh, c + kp))))) * rh;
                q[ij] = qn > 0 ? qn : 0;
            }

        /* H u at (i, j+1/2).  Its cell has box centres left and right and H points below and
         * above.  Through the centres goes the sum of the two products u' times mass flux
         * beside each (F.3); through the H points the mean u' times the summed flux (F.4);
         * through the interfaces the mean, over the two H points, of sigma-dot times u' (F.7).
         * The pressure force is in the form that conserves momentum (B.9)-(B.14). */
#define UHAT(p, kk) (0.25 * (uh[p] + uh[(p) - 1] + uh[(p) + (kk)] + uh[(p) - 1 + (kk)]))
        for (int j = 2; j < ny - 2; j++)
            for (int i = 2; i < nx - 1; i++) {
                const int ij = j * nx + i;
                const double fxl = uh[ij - 1] * fx[ij - 1] + uh[ij - 1 + nx] * fx[ij - 1 + nx];
                const double fxr = uh[ij] * fx[ij] + uh[ij + nx] * fx[ij + nx];
                const double fyb = 0.5 * (uh[ij - 1] + uh[ij]) * (fy[ij - nx] + fy[ij]);
                const double fyt = 0.5 * (uh[ij + nx - 1] + uh[ij + nx]) * (fy[ij] + fy[ij + nx]);
                const double h = 0.5 * mu[ij] * mu[ij] * rdx * (fxl - fxr + fyb - fyt);
                const double z = rds * 0.5 * (wt[ij] * UHAT(ij, km) + wt[ij + nx] * UHAT(ij + nx, km)
                                            - wb[ij] * UHAT(ij, kp) - wb[ij + nx] * UHAT(ij + nx, kp));
                const double hl = psh[ij - 1], hr = psh[ij];
                const double pg = mu[ij] * rdx * (hr * phc[ij] - hl * phc[ij - 1] - 0.5 * (phc[ij] + phc[ij - 1] - rt[ij] - rt[ij - 1]) * (hr - hl));
                const double co = 0.5 * (cor[ij] + cor[ij + nx]) * vh[ij];
                u[ij] = (hu[ij] * u[ij] + dt * (h + z - pg + co + hu[ij] * fu[ij])) / (0.5 * (ps[ij] + ps[ij + nx]));
            }
#undef UHAT

        /* H v at (i+1/2, j).  Its cell has H points left and right and box centres below and above. */
#define VHAT(p, kk) (0.25 * (vh[p] + vh[(p) - nx] + vh[(p) + (kk)] + vh[(p) - nx + (kk)]))
        for (int j = 2; j < ny - 1; j++)
            for (int i = 2; i < nx - 2; i++) {
                const int ij = j * nx + i;
                const double fxl = 0.5 * (vh[ij - nx] + vh[ij]) * (fx[ij - 1] + fx[ij]);
                const double fxr = 0.5 * (vh[ij + 1 - nx] + vh[ij + 1]) * (fx[ij] + fx[ij + 1]);
                const double fyb = vh[ij - nx] * fy[ij - nx] + vh[ij - nx + 1] * fy[ij - nx + 1];
                const double fyt = vh[ij] * fy[ij] + vh[ij + 1] * fy[ij + 1];
                const double h = 0.5 * mv[ij] * mv[ij] * rdx * (fxl - fxr + fyb - fyt);
                const double z = rds * 0.5 * (wt[ij] * VHAT(ij, km) + wt[ij + 1] * VHAT(ij + 1, km)
                                            - wb[ij] * VHAT(ij, kp) - wb[ij + 1] * VHAT(ij + 1, kp));
                const double hb = psh[ij - nx], ht = psh[ij];
                const double pg = mv[ij] * rdx * (ht * phc[ij] - hb * phc[ij - nx] - 0.5 * (phc[ij] + phc[ij - nx] - rt[ij] - rt[ij - nx]) * (ht - hb));
                const double co = 0.5 * (cor[ij] + cor[ij + 1]) * uh[ij];
                v[ij] = (hv[ij] * v[ij] + dt * (h + z - pg - co + hv[ij] * fv[ij])) / (0.5 * (ps[ij] + ps[ij + 1]));
            }
#undef VHAT
    }
}

/* one step of H, th, q and the staggered winds; ps0 and q0 keep the old values */
void ngm_lw_dynamics(NgmModel *M, NgmGrid *g)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    memcpy(g->ps0, g->ps, sizeof(real) * n2);
    memcpy(g->q0, g->q, sizeof(real) * n2 * M->nz);
    friction_tendency(M, g);
    half_step(M, g);
    full_step(M, g);
}

/* ------------------------------------------------------------------ */
/* smoothing (chapter V)                                               */
/* ------------------------------------------------------------------ */

/* Along each row and then each column, over the range of meaningful values: the two end
 * points stay as they are (5.3), their neighbours get h + L h (5.4) and the points between
 * get h - L L h (5.5), where L is the second difference divided by four.  The last
 * multiplies a wave of wavenumber a by 1 - sin^4(a/2): two-gridlength waves vanish and
 * four-gridlength waves keep 75 per cent.  The range here is the whole row: the smoothing
 * is done straight after an exchange, when the rows a nest takes from its parent and the
 * values under a finer nest are all up to date.  along: 1 for rows, nx for columns. */
static void smooth_lines(real *f, int nlines, int len, int along, int across, real *tmp)
{
    for (int l = 0; l < nlines; l++) {
        const int base = l * across;
        for (int n = 0; n < len; n++) {
            const int p = base + n * along;
            if (n == 0 || n == len - 1) tmp[n] = f[p];
            else if (n == 1 || n == len - 2) tmp[n] = f[p] + 0.25 * (f[p + along] - 2.0 * f[p] + f[p - along]);
            else tmp[n] = f[p] - (f[p - 2 * along] + f[p + 2 * along] - 4.0 * (f[p - along] + f[p + along]) + 6.0 * f[p]) * (1.0 / 16.0);
        }
        for (int n = 0; n < len; n++) f[base + n * along] = tmp[n];
    }
}

/* u, v, potential temperature and humidity on the sigma surfaces; H is not smoothed.  The
 * NGM smoothed its nested grids only.  If the hemispheric grid is smoothed as well
 * (cfg.smooth_outer), its rows run on through the mirror values beyond the equator, which
 * are then filled again. */
void ngm_lw_smooth(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    for (int k = 0; k < nz; k++) {
        real *fld[4] = { g->ud + k * n2, g->vd + k * n2, g->th + k * n2, g->q + k * n2 };
        for (int f = 0; f < 4; f++) {
            smooth_lines(fld[f], ny, nx, 1, nx, g->w1);
            smooth_lines(fld[f], nx, ny, nx, 1, g->w1);
        }
        real *q = fld[3];
        for (size_t ij = 0; ij < n2; ij++) if (q[ij] < 0) q[ij] = 0;
    }
    if (g->parent < 0) ngm_lw_equator(M, g);
}

/* ------------------------------------------------------------------ */
/* the order of the steps (figure 1.3)                                 */
/* ------------------------------------------------------------------ */

/* One step of one grid: the Lax-Wendroff step, then the rest of the physics at the H points. */
static void lw_step_grid(NgmModel *M, NgmGrid *g)
{
    ngm_lw_dynamics(M, g);
    to_mass_points(M, g, 1);
    if (M->cfg.physics) ngm_physics(M, g);      /* everything but the winds, which it only reads */
    g->time += g->dt;
}

/* Two steps of each nest, one of the grid itself, then the exchange between them.  The
 * values a nest takes from its parent are not interpolated in time: the nest steps twice
 * from one set, and the rows it borrows are wide enough for that. */
static void lw_advance(NgmModel *M, int gi)
{
    NgmGrid *g = &M->g[gi];
    for (int c = 0; c < g->nchild; c++)
        for (int sub = 0; sub < 2; sub++) lw_advance(M, g->child[c]);
    lw_step_grid(M, g);
    for (int c = 0; c < g->nchild; c++) {
        coarse_from_fine(M, &M->g[g->child[c]]);
        fine_from_coarse(M, &M->g[g->child[c]]);
    }
}

/* One cycle of figure 1.3, and the smoothing when it is due: every three hours in Phillips
 * (1979), every half hour in Hoke et al. (1989), on the nested grids only in both. */
void ngm_lw_step(NgmModel *M)
{
    NgmGrid *a = &M->g[0];
    lw_advance(M, 0);
    ngm_lw_equator(M, a);
    if (M->cfg.smooth_hours > 0) {
        const long every = (long)(M->cfg.smooth_hours * 3600.0 / a->dt + 0.5), n = (long)(a->time / a->dt + 0.5);
        if (every > 0 && n % every == 0)
            for (int gi = M->cfg.smooth_outer ? 0 : 1; gi < M->ngrids; gi++) ngm_lw_smooth(M, &M->g[gi]);
    }
    for (int gi = 0; gi < M->ngrids; gi++) to_mass_points(M, &M->g[gi], 0);
}

/* after initialisation: fill every point that is not forecast, like the report's dummy
 * cycle with a time step of zero */
void ngm_lw_sync(NgmModel *M)
{
    for (int gi = M->ngrids - 1; gi >= 1; gi--) coarse_from_fine(M, &M->g[gi]);
    ngm_lw_equator(M, &M->g[0]);
    for (int gi = 1; gi < M->ngrids; gi++) fine_from_coarse(M, &M->g[gi]);
    for (int gi = 0; gi < M->ngrids; gi++) to_mass_points(M, &M->g[gi], 0);
}
