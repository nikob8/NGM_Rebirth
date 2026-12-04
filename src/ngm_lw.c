/*
 * ngm_lw.c - the NGM's own numerics
 *
 * A two-step Lax-Wendroff scheme of second-order accuracy on the staggered grid of
 * Eliassen, as described by Phillips (1979, NOAA Technical Report NWS 22, chapters I,
 * II, V and VIII), with the smoothing of chapter V every three hours.  (The report
 * smooths grids B and C and says the programming to smooth grid A "has not been done";
 * here grid A is smoothed too unless cfg.smooth_outer is 0, because grid-scale noise
 * otherwise builds up on it over several days.)
 *
 * Where things are (Arakawa's D grid at the full step):
 *
 *        v'------- u,v' ------v'          ps, th, q   mass points (i, j)
 *        |                    |           u           (i, j+1/2)
 *      v,u'     ps',th',q'   v,u'         v           (i+1/2, j)
 *        |                    |           ps',th',q'  box centres (i+1/2, j+1/2)
 *   ps,th,q ------ u,v' ---ps,th,q        u'          at the v points
 *                                         v'          at the u points
 *
 * One step (Phillips's "double step"):
 *
 *   half step   primed values at t + dt/2 from the advective form of the equations:
 *               the average of the four surrounding unprimed points plus dt/2 times
 *               the tendency.  Advection uses differences across the box; the
 *               pressure force, the divergence and the Coriolis force need no
 *               averaging at all on this grid.
 *   full step   the unprimed values go from t to t + dt in flux form, with fluxes,
 *               pressure force and Coriolis force taken from the primed values.
 *
 * The linear form of this (averaging factor cos(a/2)cos(b/2), advection sin(a/2)cos(b/2),
 * gravity-wave terms sin(a/2)) gives the amplification matrix of Phillips's chapter VIII:
 * it is stable up to c dt/dx = 1/sqrt(2) and reproduces his table 8.2 of wave speeds
 * (tools/lw_table82.py).  The appendices of the report, which hold the exact operators,
 * could not be obtained, so the following are filled in here and are not from the source:
 * the vertical differencing (centred, flux form in the full step), the form of the
 * pressure force (this code's own, about a reference atmosphere), the handling of the
 * map factor in the fluxes, and the interpolations between grids.  See the README.
 */
#include "ngm.h"

static real *ralloc(size_t n) { return (real *)calloc(n ? n : 1, sizeof(real)); }

/* which: 0 a u point, 1 a v point, 2 a box centre */
void ngm_staggered_xy(const NgmGrid *g, int which, int i, int j, double *x, double *y)
{
    *x = g->x0 + (i + (which >= 1 ? 0.5 : 0.0)) * g->dx;
    *y = g->y0 + (j + (which != 1 ? 0.5 : 0.0)) * g->dx;
}

static void geometry(const NgmModel *M, double x, double y, double *m, double *f, double *mx, double *my)
{
    const double s0 = 1.0 + sin(60.0 * NGM_D2R), re2 = M->re * M->re, r2 = x * x + y * y;
    *m = s0 * (re2 + r2) / (2.0 * re2);
    *f = 2.0 * NGM_OMEGA * (re2 - r2) / (re2 + r2);
    *mx = s0 * x / re2;
    *my = s0 * y / re2;
}

/* ------------------------------------------------------------------ */
/* equator: mirror values for the staggered winds                      */
/* ------------------------------------------------------------------ */

/* Same rule as for the mass points (setup_equator in ngm_core.c): a point a distance d
 * beyond the equator is filled from the point max(d, 1.5 gridlengths) inside it, and the
 * wind component across the equator changes sign. */
static void ghost_table(const NgmModel *M, const NgmGrid *g, int which, int *pn, int **pdst, int **psu, int **psv, real **pw)
{
    const int nx = g->nx, ny = g->ny;
    const int lx = nx - (which == 1), ly = ny - (which == 0);
    const double re = M->re, dx = g->dx, lim = re + 1e-9 * dx;
    int n = 0;
    for (int pass = 0; pass < 2; pass++) {
        n = 0;
        for (int j = 0; j < ly; j++)
            for (int i = 0; i < lx; i++) {
                double x, y;
                ngm_staggered_xy(g, which, i, j, &x, &y);
                double r = sqrt(x * x + y * y);
                if (r <= lim) continue;
                if (pass) {
                    double delta = r - re;
                    double rm = delta > 1.5 * dx ? re * re / r : re - 1.5 * dx;
                    int iu = 0, ju = 0, iv = 0, jv = 0;
                    double fiu = 0, fju = 0, fiv = 0, fjv = 0;
                    for (int it = 0; it < 8; it++) {
                        double xm = x * rm / r, ym = y * rm / r;
                        fiu = (xm - g->x0) / dx;       fju = (ym - g->y0) / dx - 0.5;
                        fiv = (xm - g->x0) / dx - 0.5; fjv = (ym - g->y0) / dx;
                        iu = (int)floor(fiu); ju = (int)floor(fju);
                        iv = (int)floor(fiv); jv = (int)floor(fjv);
                        if (iu < 0) iu = 0;
                        if (ju < 0) ju = 0;
                        if (iv < 0) iv = 0;
                        if (jv < 0) jv = 0;
                        if (iu > nx - 2) iu = nx - 2;
                        if (ju > ny - 3) ju = ny - 3;
                        if (iv > nx - 3) iv = nx - 3;
                        if (jv > ny - 2) jv = ny - 2;
                        /* the four points used on each lattice must lie inside the equator */
                        int bad = 0;
                        for (int c = 0; c < 4; c++) {
                            double xa, ya;
                            ngm_staggered_xy(g, 0, iu + (c & 1), ju + (c >> 1), &xa, &ya);
                            if (sqrt(xa * xa + ya * ya) > lim) bad = 1;
                            ngm_staggered_xy(g, 1, iv + (c & 1), jv + (c >> 1), &xa, &ya);
                            if (sqrt(xa * xa + ya * ya) > lim) bad = 1;
                        }
                        if (!bad) break;
                        rm -= 0.5 * dx;
                    }
                    (*pdst)[n] = j * nx + i;
                    (*psu)[n] = ju * nx + iu;
                    (*psv)[n] = jv * nx + iv;
                    real *w = *pw + 7 * (size_t)n;
                    w[0] = fiu - iu; w[1] = fju - ju;
                    w[2] = fiv - iv; w[3] = fjv - jv;
                    w[4] = x / r; w[5] = y / r;
                    w[6] = delta / (re - rm);
                    if (w[6] > 1.0) w[6] = 1.0;
                }
                n++;
            }
        if (!pass) {
            *pdst = (int *)malloc(sizeof(int) * (n + 1));
            *psu = (int *)malloc(sizeof(int) * (n + 1));
            *psv = (int *)malloc(sizeof(int) * (n + 1));
            *pw = ralloc(7 * (size_t)n);
        }
    }
    *pn = n;
}

static inline double bilin(const real *f, int s, int nx, double wx, double wy)
{
    return (1 - wx) * (1 - wy) * f[s] + wx * (1 - wy) * f[s + 1] + (1 - wx) * wy * f[s + nx] + wx * wy * f[s + nx + 1];
}

void ngm_lw_equator(NgmModel *M, NgmGrid *g)
{
    if (!g->ud || g->parent >= 0) return;
    const int nx = g->nx, nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    for (int k = 0; k < nz; k++) {
        real *u = g->ud + k * n2, *v = g->vd + k * n2;
        for (int m = 0; m < g->ngu; m++) {
            const real *w = g->guw + 7 * (size_t)m;
            double uu = bilin(u, g->gusu[m], nx, w[0], w[1]), vv = bilin(v, g->gusv[m], nx, w[2], w[3]);
            u[g->gudst[m]] = uu - (1.0 + w[6]) * (uu * w[4] + vv * w[5]) * w[4];
        }
        for (int m = 0; m < g->ngv; m++) {
            const real *w = g->gvw + 7 * (size_t)m;
            double uu = bilin(u, g->gvsu[m], nx, w[0], w[1]), vv = bilin(v, g->gvsv[m], nx, w[2], w[3]);
            v[g->gvdst[m]] = vv - (1.0 + w[6]) * (uu * w[4] + vv * w[5]) * w[5];
        }
    }
}

/* ------------------------------------------------------------------ */
/* nests: boundary values from the parent, and values back to it       */
/* ------------------------------------------------------------------ */

static void band_table(const NgmGrid *g, int which, int *pn, int **pidx, int **pdist)
{
    const int nx = g->nx, ny = g->ny;
    const int lx = nx - (which == 1), ly = ny - (which == 0);
    int n = 0;
    for (int pass = 0; pass < 2; pass++) {
        n = 0;
        for (int j = 0; j < ly; j++)
            for (int i = 0; i < lx; i++) {
                int d = i;
                if (j < d) d = j;
                if (lx - 1 - i < d) d = lx - 1 - i;
                if (ly - 1 - j < d) d = ly - 1 - j;
                if (d >= NGM_NBAND) continue;
                if (pass) { (*pidx)[n] = j * nx + i; (*pdist)[n] = d; }
                n++;
            }
        if (!pass) {
            *pidx = (int *)malloc(sizeof(int) * (n + 1));
            *pdist = (int *)malloc(sizeof(int) * (n + 1));
        }
    }
    *pn = n;
}

/* cubic (four-point Lagrange) weights for a point a fraction t of the way from node 0 to node 1 */
static void cubic_weights(double t, double w[4])
{
    w[0] = -t * (t - 1.0) * (t - 2.0) / 6.0;
    w[1] = (t + 1.0) * (t - 1.0) * (t - 2.0) / 2.0;
    w[2] = -(t + 1.0) * t * (t - 2.0) / 2.0;
    w[3] = (t + 1.0) * t * (t - 1.0) / 6.0;
}

/* sample the parent's staggered winds at the nest's boundary band; a nest's wind
 * points lie a quarter of a parent gridlength off the parent's own in one direction */
void ngm_lw_band_fetch(NgmModel *M, NgmGrid *g, int into_new)
{
    if (!g->ud || g->parent < 0) return;
    const NgmGrid *p = &M->g[g->parent];
    const int nz = M->nz, nx = g->nx, pnx = p->nx;
    const size_t pn2 = (size_t)p->nx * p->ny;
    for (int which = 0; which < 2; which++) {
        const real *P = which ? p->vd : p->ud;
        real *dst = which ? (into_new ? g->bvnew : g->bvold) : (into_new ? g->bunew : g->buold);
        const int *idx = which ? g->bvidx : g->buidx;
        const int nb = which ? g->nbv : g->nbu;
        for (int m = 0; m < nb; m++) {
            int i = idx[m] % nx, j = idx[m] / nx;
            double fx = g->pi0 + 0.5 * i - (which == 1 ? 0.25 : 0.0);
            double fy = g->pj0 + 0.5 * j - (which == 0 ? 0.25 : 0.0);
            int i0 = (int)floor(fx), j0 = (int)floor(fy);
            double wx[4], wy[4];
            cubic_weights(fx - i0, wx);
            cubic_weights(fy - j0, wy);
            real *o = dst + (size_t)m * nz;
            for (int k = 0; k < nz; k++) {
                const real *q = P + k * pn2 + (size_t)(j0 - 1) * pnx + (i0 - 1);
                double s = 0;
                for (int b = 0; b < 4; b++)
                    s += wy[b] * (wx[0] * q[b * pnx] + wx[1] * q[b * pnx + 1] + wx[2] * q[b * pnx + 2] + wx[3] * q[b * pnx + 3]);
                o[k] = s;
            }
        }
    }
}

void ngm_lw_nest_bc(NgmModel *M, NgmGrid *g, double tau, int relax)
{
    if (!g->ud || g->parent < 0) return;
    const int nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    for (int which = 0; which < 2; which++) {
        real *f = which ? g->vd : g->ud;
        const real *old = which ? g->bvold : g->buold, *new = which ? g->bvnew : g->bunew;
        const int *idx = which ? g->bvidx : g->buidx, *dist = which ? g->bvdist : g->budist;
        const int nb = which ? g->nbv : g->nbu;
        for (int m = 0; m < nb; m++) {
            int d = dist[m];
            if (d >= NGM_NSPEC && !relax) continue;
            double w = ngm_wrel[d];
            const real *a = old + (size_t)m * nz, *b = new + (size_t)m * nz;
            for (int k = 0; k < nz; k++) {
                size_t o = k * n2 + idx[m];
                f[o] += w * (a[k] + tau * (b[k] - a[k]) - f[o]);
            }
        }
    }
}

/* nest -> parent.  A parent wind point lies midway between two rows (u) or columns (v)
 * of the nest's, so the average is 1-3-3-1 that way and 1-2-1 the other way. */
void ngm_lw_feedback(NgmModel *M, NgmGrid *g)
{
    if (!g->ud || g->parent < 0) return;
    NgmGrid *p = &M->g[g->parent];
    const int nz = M->nz, nx = g->nx, ny = g->ny;
    const size_t n2 = (size_t)g->nx * g->ny, pn2 = (size_t)p->nx * p->ny;
    static const double w3[3] = { 0.25, 0.5, 0.25 }, w4[4] = { 0.125, 0.375, 0.375, 0.125 };
    /* the last even mass row and column that take part in the feedback */
    const int jl = ((ny - 1 - NGM_NFB) / 2) * 2, il = ((nx - 1 - NGM_NFB) / 2) * 2;
    for (int k = 0; k < nz; k++) {
        const real *u = g->ud + k * n2, *v = g->vd + k * n2;
        real *pu = p->ud + k * pn2, *pv = p->vd + k * pn2;
        for (int j = NGM_NFB; j <= jl - 2; j += 2)
            for (int i = NGM_NFB; i <= il; i += 2) {
                double s = 0;
                for (int b = 0; b < 4; b++) {
                    const real *r = u + (size_t)(j - 1 + b) * nx + i;
                    s += w4[b] * (w3[0] * r[-1] + w3[1] * r[0] + w3[2] * r[1]);
                }
                pu[(size_t)(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2] = s;
            }
        for (int j = NGM_NFB; j <= jl; j += 2)
            for (int i = NGM_NFB; i <= il - 2; i += 2) {
                double s = 0;
                for (int b = 0; b < 3; b++) {
                    const real *r = v + (size_t)(j - 1 + b) * nx + i;
                    s += w3[b] * (w4[0] * r[-1] + w4[1] * r[0] + w4[2] * r[1] + w4[3] * r[2]);
                }
                pv[(size_t)(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2] = s;
            }
    }
}

/* ------------------------------------------------------------------ */
/* set-up                                                              */
/* ------------------------------------------------------------------ */

void ngm_lw_setup(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny, n3 = n2 * nz;
    real **a2[] = { &g->psh, &g->phisc, &g->skc, &g->s1c, &g->phpsc, &g->mapu, &g->mapv, &g->rm2, &g->rm2u, &g->rm2v,
                    &g->map2c, &g->mapc, &g->coru, &g->corv, &g->dmdxu, &g->dmdyu, &g->dmdxv, &g->dmdyv };
    for (size_t i = 0; i < sizeof(a2) / sizeof(a2[0]); i++) *a2[i] = ralloc(n2);
    real **a3[] = { &g->ud, &g->vd, &g->thh, &g->qh, &g->uh, &g->vh, &g->thvpc, &g->phipc, &g->fx, &g->fy, &g->cmix };
    for (size_t i = 0; i < sizeof(a3) / sizeof(a3[0]); i++) *a3[i] = ralloc(n3);
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            const int ij = j * nx + i;
            double x, y, m, f, mx, my;
            ngm_staggered_xy(g, 0, i, j, &x, &y);
            geometry(M, x, y, &m, &f, &mx, &my);
            g->mapu[ij] = m; g->rm2u[ij] = 1.0 / (m * m); g->coru[ij] = f; g->dmdxu[ij] = mx; g->dmdyu[ij] = my;
            ngm_staggered_xy(g, 1, i, j, &x, &y);
            geometry(M, x, y, &m, &f, &mx, &my);
            g->mapv[ij] = m; g->rm2v[ij] = 1.0 / (m * m); g->corv[ij] = f; g->dmdxv[ij] = mx; g->dmdyv[ij] = my;
            ngm_staggered_xy(g, 2, i, j, &x, &y);
            geometry(M, x, y, &m, &f, &mx, &my);
            g->mapc[ij] = m; g->map2c[ij] = m * m;
            g->rm2[ij] = 1.0 / g->map2[ij];
            /* harmless values where the half-step arrays are never filled */
            g->psh[ij] = NGM_P0;
        }
    for (size_t o = 0; o < n3; o++) g->thh[o] = 300.0;
    if (g->parent < 0) {
        ghost_table(M, g, 0, &g->ngu, &g->gudst, &g->gusu, &g->gusv, &g->guw);
        ghost_table(M, g, 1, &g->ngv, &g->gvdst, &g->gvsu, &g->gvsv, &g->gvw);
    } else {
        band_table(g, 0, &g->nbu, &g->buidx, &g->budist);
        band_table(g, 1, &g->nbv, &g->bvidx, &g->bvdist);
        g->buold = ralloc((size_t)g->nbu * nz); g->bunew = ralloc((size_t)g->nbu * nz);
        g->bvold = ralloc((size_t)g->nbv * nz); g->bvnew = ralloc((size_t)g->nbv * nz);
    }
}

void ngm_lw_free(NgmGrid *g)
{
#ifndef NGM_WASM
    real *a[] = { g->ud, g->vd, g->psh, g->thh, g->qh, g->uh, g->vh, g->phisc, g->skc, g->s1c, g->phpsc, g->thvpc, g->phipc,
                  g->fx, g->fy, g->cmix, g->mapu, g->mapv, g->rm2, g->rm2u, g->rm2v, g->map2c, g->mapc, g->coru, g->corv,
                  g->dmdxu, g->dmdyu, g->dmdxv, g->dmdyv, g->guw, g->gvw, g->buold, g->bunew, g->bvold, g->bvnew };
    for (size_t i = 0; i < sizeof(a) / sizeof(a[0]); i++) free(a[i]);
    int *b[] = { g->gudst, g->gusu, g->gusv, g->gvdst, g->gvsu, g->gvsv, g->buidx, g->budist, g->bvidx, g->bvdist };
    for (size_t i = 0; i < sizeof(b) / sizeof(b[0]); i++) free(b[i]);
#else
    (void)g;
#endif
}

/* ------------------------------------------------------------------ */
/* between the staggered winds and the mass points                     */
/* ------------------------------------------------------------------ */

void ngm_lw_to_mass_points(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    for (int k = 0; k < nz; k++) {
        const real *ud = g->ud + k * n2, *vd = g->vd + k * n2;
        real *u = g->u + k * n2, *v = g->v + k * n2;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                const int ij = j * nx + i;
                u[ij] = j == 0 ? ud[ij] : (j == ny - 1 ? ud[ij - nx] : 0.5 * (ud[ij - nx] + ud[ij]));
                v[ij] = i == 0 ? vd[ij] : (i == nx - 1 ? vd[ij - 1] : 0.5 * (vd[ij - 1] + vd[ij]));
            }
    }
}

void ngm_lw_stagger(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    for (int k = 0; k < nz; k++) {
        const real *u = g->u + k * n2, *v = g->v + k * n2;
        real *ud = g->ud + k * n2, *vd = g->vd + k * n2;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                const int ij = j * nx + i;
                ud[ij] = j < ny - 1 ? 0.5 * (u[ij] + u[ij + nx]) : u[ij];
                vd[ij] = i < nx - 1 ? 0.5 * (v[ij] + v[ij + 1]) : v[ij];
            }
    }
}

/* Surface drag and vertical mixing of momentum, at the wind points themselves as in the
 * NGM.  The physics (ngm_phys.c) works out the exchange coefficients at the mass points
 * and leaves them in g->cmix; a wind point uses the mean of the two beside it.  The
 * mixing is implicit, the same solve as the physics does for its own columns. */
void ngm_lw_mix_momentum(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    const double rdt = 1.0 / g->dt;
    if (!(M->cfg.physics & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF))) return;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            const size_t ij = (size_t)j * nx + i;
            if ((g->isghost && g->isghost[ij]) || g->covered[ij]) continue;
            for (int which = 0; which < 2; which++) {
                /* the wind point beyond this mass point, and the mass point on its far side */
                const size_t jj = ij + (which ? 1 : nx);
                if ((which ? i : j) > (which ? nx : ny) - 4) continue;
                if ((g->isghost && g->isghost[jj]) || g->covered[jj]) continue;
                real *f = which ? g->vd : g->ud;
                const double ps = 0.5 * (g->ps[ij] + g->ps[jj]);
                double cp[NGM_NZMAX], dp[NGM_NZMAX];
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
                f[(size_t)(nz - 1) * n2 + ij] = dp[nz - 1];
                for (int k = nz - 2; k >= 0; k--) f[k * n2 + ij] = dp[k] - cp[k] * f[(k + 1) * n2 + ij];
            }
        }
}

/* ------------------------------------------------------------------ */
/* the Lax-Wendroff step                                               */
/* ------------------------------------------------------------------ */

#define A4(f, o) (0.25 * ((f)[o] + (f)[(o) + 1] + (f)[(o) + nx] + (f)[(o) + nx + 1]))

/* geopotential of the reference atmosphere at pressure p0 exp(l), and the pressure where it has a given value */
static inline double phi_ref(double l)
{
    return -NGM_RD * NGM_TREF_B * l + (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - exp(NGM_GAM1 * l));
}

static inline double phi_ref_inverse(double phi, double l)
{
    for (int it = 0; it < 3; it++)
        l += (phi_ref(l) - phi) / (NGM_RD * (NGM_TREF_B + NGM_TREF_A * exp(NGM_GAM1 * l)));
    return l;
}

/* The four-point averages of the half step, for surface pressure and potential
 * temperature.  Over level ground these are the plain averages of the report.  Over
 * mountains a plain average of surface pressure does not belong to the average of the
 * terrain heights (pressure is not linear in height), and the mismatch pushes the wind
 * about at the scale of the grid.  So the averages are taken about the reference
 * atmosphere: of the height at which the reference atmosphere has the surface pressure,
 * and of the departure of potential temperature from the reference.  An atmosphere at
 * rest over mountains then stays at rest.  Fills g->w1 (surface pressure), g->skc and
 * g->s1c (its powers) and g->dth (potential temperature) at the box centres. */
static void balanced_averages(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const real *restrict ps = g->ps, *restrict sk = g->sk, *restrict s1 = g->s1;
    real *restrict psa = g->w1, *restrict ska = g->skc, *restrict s1a = g->s1c, *restrict hr = g->w2;
    /* g->phps is the terrain's geopotential less the reference geopotential at the surface pressure */
    for (int ij = 0; ij < n2; ij++) hr[ij] = g->phis[ij] - g->phps[ij];
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            const double l = phi_ref_inverse(A4(hr, ij), log(A4(ps, ij) * (1.0 / NGM_P0)));
            psa[ij] = NGM_P0 * exp(l);
            ska[ij] = exp(NGM_KAPPA * l);
            s1a[ij] = exp(NGM_GAM1 * l);
        }
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const real *restrict th = g->th + (size_t)k * n2;
        real *restrict tha = g->dth + (size_t)k * n2;
        const double a = NGM_TREF_A * M->sg1[k], rck = 1.0 / M->ck[k];
#define TREF(S1, SK) ((NGM_TREF_B + a * (S1)) * rck / (SK))
        for (int j = 0; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                tha[ij] = A4(th, ij) + TREF(s1a[ij], ska[ij])
                          - 0.25 * (TREF(s1[ij], sk[ij]) + TREF(s1[ij + 1], sk[ij + 1])
                                  + TREF(s1[ij + nx], sk[ij + nx]) + TREF(s1[ij + nx + 1], sk[ij + nx + 1]));
            }
#undef TREF
    }
}

/* mass divergence in each layer at the box centres, from u on the left and right and
 * v below and above; into g->div */
static void centre_divergence(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx;
    const real *restrict ps = g->ps;
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const real *u = g->ud + (size_t)k * n2, *v = g->vd + (size_t)k * n2;
        real *restrict dv = g->div + (size_t)k * n2;
        const real *mu = g->mapu, *r2u = g->rm2u, *mv = g->mapv, *r2v = g->rm2v, *m2c = g->map2c;
        for (int j = 0; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                const double fl = 0.5 * (ps[ij] + ps[ij + nx]) * u[ij] * mu[ij] * r2u[ij];
                const double fr = 0.5 * (ps[ij + 1] + ps[ij + nx + 1]) * u[ij + 1] * mu[ij + 1] * r2u[ij + 1];
                const double fb = 0.5 * (ps[ij] + ps[ij + 1]) * v[ij] * mv[ij] * r2v[ij];
                const double ft = 0.5 * (ps[ij + nx] + ps[ij + nx + 1]) * v[ij + nx] * mv[ij + nx] * r2v[ij + nx];
                dv[ij] = m2c[ij] * (fr - fl + ft - fb) * rdx;
            }
    }
}

/* For the vertical-velocity chart: the surface pressure tendency (g->dps) and sigma-dot
 * times ps at the interfaces (g->wf) at the mass points, from the staggered winds as they
 * stand.  Each is the mean of the values at the four box centres around the point. */
void ngm_lw_vertical_motion(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    ngm_hydrostatic(M, g);
    centre_divergence(M, g);
    for (int ij = 0; ij < n2; ij++) g->dps[ij] = 0;
    for (int ij = 0; ij < n2 * (nz + 1); ij++) g->wf[ij] = 0;
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            const int c[4] = { ij, ij + 1, ij + nx, ij + nx + 1 };      /* the mass points around this centre */
            double s = 0, acc = 0;
            for (int k = 0; k < nz; k++) s += g->div[(size_t)k * n2 + ij] * M->dsig[k];
            for (int m = 0; m < 4; m++) g->dps[c[m]] -= 0.25 * s;
            for (int k = 0; k < nz - 1; k++) {
                acc += g->div[(size_t)k * n2 + ij] * M->dsig[k];
                for (int m = 0; m < 4; m++) g->wf[(size_t)(k + 1) * n2 + c[m]] += 0.25 * (M->sigh[k + 1] * s - acc);
            }
        }
}

/* Half step: values at t + dt/2 on the other set of points, advective form. */
static void half_step(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx, hdt = 0.5 * g->dt;
    const real *restrict ps = g->ps;
    real *restrict psa = g->w1;

    ngm_hydrostatic(M, g);
    balanced_averages(M, g);
    centre_divergence(M, g);

    /* surface pressure at the half step and sigma-dot (times ps) at the box centres */
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            double s = 0;
            for (int k = 0; k < nz; k++) s += g->div[(size_t)k * n2 + ij] * M->dsig[k];
            g->psh[ij] = psa[ij] - hdt * s;
            double acc = 0;
            g->wf[ij] = 0;
            for (int k = 0; k < nz - 1; k++) {
                acc += g->div[(size_t)k * n2 + ij] * M->dsig[k];
                g->wf[(size_t)(k + 1) * n2 + ij] = M->sigh[k + 1] * s - acc;
            }
            g->wf[(size_t)nz * n2 + ij] = 0;
        }

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const int km = k > 0 ? -n2 : 0, kp = k < nz - 1 ? n2 : 0;
        const real *restrict u = g->ud + o, *restrict v = g->vd + o, *restrict th = g->th + o, *restrict q = g->q + o;
        const real *restrict tv = g->thvp + o, *restrict ph = g->phip + o, *restrict sk = g->sk;
        const real *restrict wt = g->wf + o, *restrict wb = g->wf + o + n2, *restrict tha = g->dth + o;
        real *restrict thh = g->thh + o, *restrict qh = g->qh + o, *restrict uh = g->uh + o, *restrict vh = g->vh + o;
        const double pgc = NGM_CP * M->ck[k], rds = 0.5 / M->dsig[k];
        const double bt = M->upw[k], bb = M->upw[k + 1];

        /* potential temperature and humidity at the box centres */
        for (int j = 0; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                const double r = rds / psa[ij], m = g->mapc[ij];
                const double a = (wb[ij] - bb * fabs(wb[ij])) * r, b = (wt[ij] + bt * fabs(wt[ij])) * r;
                const double uc = 0.5 * (u[ij] + u[ij + 1]), vc = 0.5 * (v[ij] + v[ij + nx]);
                const double t0 = tha[ij], q0 = A4(q, ij);
                const double tx = 0.5 * rdx * (th[ij + 1] + th[ij + nx + 1] - th[ij] - th[ij + nx]);
                const double ty = 0.5 * rdx * (th[ij + nx] + th[ij + nx + 1] - th[ij] - th[ij + 1]);
                const double qx = 0.5 * rdx * (q[ij + 1] + q[ij + nx + 1] - q[ij] - q[ij + nx]);
                const double qy = 0.5 * rdx * (q[ij + nx] + q[ij + nx + 1] - q[ij] - q[ij + 1]);
                thh[ij] = t0 - hdt * (m * (uc * tx + vc * ty) + a * (tha[ij + kp] - t0) + b * (t0 - tha[ij + km]));
                const double qn = q0 - hdt * (m * (uc * qx + vc * qy) + a * (A4(q, ij + kp) - q0) + b * (q0 - A4(q, ij + km)));
                qh[ij] = qn > 0 ? qn : 0;
            }

        /* u at the v points (i+1/2, j): the centre of four u points */
        for (int j = 1; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - nx;
                const double m = g->mapv[ij];
                const double r = rds / (0.5 * (ps[ij] + ps[ij + 1]));
                const double w1 = 0.5 * (wb[c] + wb[ij]), w0 = 0.5 * (wt[c] + wt[ij]);
                const double a = (w1 - bb * fabs(w1)) * r, b = (w0 + bt * fabs(w0)) * r;
                const double ua = A4(u, c), vv = v[ij];
                const double ux = 0.5 * rdx * (u[c + 1] + u[ij + 1] - u[c] - u[ij]);
                const double uy = 0.5 * rdx * (u[ij] + u[ij + 1] - u[c] - u[c + 1]);
                const double fs = g->corv[ij] + ua * g->dmdyv[ij] - vv * g->dmdxv[ij];
                const double pg = m * rdx * (ph[ij + 1] - ph[ij] + pgc * 0.5 * (tv[ij] + tv[ij + 1]) * (sk[ij + 1] - sk[ij]));
                uh[ij] = ua - hdt * (m * (ua * ux + vv * uy) + a * (A4(u, c + kp) - ua) + b * (ua - A4(u, c + km)) - fs * vv + pg);
            }

        /* v at the u points (i, j+1/2): the centre of four v points */
        for (int j = 0; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - 1;
                const double m = g->mapu[ij];
                const double r = rds / (0.5 * (ps[ij] + ps[ij + nx]));
                const double w1 = 0.5 * (wb[c] + wb[ij]), w0 = 0.5 * (wt[c] + wt[ij]);
                const double a = (w1 - bb * fabs(w1)) * r, b = (w0 + bt * fabs(w0)) * r;
                const double va = A4(v, c), uu = u[ij];
                const double vx = 0.5 * rdx * (v[ij] + v[ij + nx] - v[c] - v[c + nx]);
                const double vy = 0.5 * rdx * (v[c + nx] + v[ij + nx] - v[c] - v[ij]);
                const double fs = g->coru[ij] + uu * g->dmdyu[ij] - va * g->dmdxu[ij];
                const double pg = m * rdx * (ph[ij + nx] - ph[ij] + pgc * 0.5 * (tv[ij] + tv[ij + nx]) * (sk[ij + nx] - sk[ij]));
                vh[ij] = va - hdt * (m * (uu * vx + va * vy) + a * (A4(v, c + kp) - va) + b * (va - A4(v, c + km)) + fs * uu + pg);
            }
    }
}

/* Full step: t to t + dt at the original points, flux form, everything on the
 * right-hand side taken from the half-step values. */
static void full_step(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double rdx = 1.0 / g->dx, dt = g->dt;
    const real *restrict psh = g->psh, *restrict ps0 = g->ps0, *restrict rm2 = g->rm2;
    real *restrict ps = g->ps;

    /* geopotential at the box centres, over the average of the surrounding terrain */
    for (int j = 0; j < ny - 1; j++)
        for (int i = 0; i < nx - 1; i++) {
            const int ij = j * nx + i;
            g->phisc[ij] = A4(g->phis, ij);
        }
    ngm_hydrostatic_at(M, n2, g->psh, g->thh, g->qh, g->phisc, g->skc, g->s1c, g->phpsc, g->thvpc, g->phipc);

    /* mass fluxes through the cell faces, and their divergence at the mass points */
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const size_t o = (size_t)k * n2;
        const real *restrict uh = g->uh + o, *restrict vh = g->vh + o;
        real *restrict fx = g->fx + o, *restrict fy = g->fy + o, *restrict dv = g->div + o;
        for (int j = 1; j < ny - 1; j++)
            for (int i = 0; i < nx - 1; i++) {
                const int ij = j * nx + i;
                fx[ij] = 0.5 * (psh[ij - nx] + psh[ij]) * uh[ij] * g->mapv[ij] * g->rm2v[ij];
            }
        for (int j = 0; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i;
                fy[ij] = 0.5 * (psh[ij - 1] + psh[ij]) * vh[ij] * g->mapu[ij] * g->rm2u[ij];
            }
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i;
                dv[ij] = (fx[ij] - fx[ij - 1] + fy[ij] - fy[ij - nx]) * rdx;
            }
    }

    /* new surface pressure; sigma-dot times ps / m^2 at the mass points */
    for (int j = 1; j < ny - 1; j++)
        for (int i = 1; i < nx - 1; i++) {
            const int ij = j * nx + i;
            double s = 0;
            for (int k = 0; k < nz; k++) s += g->div[(size_t)k * n2 + ij] * M->dsig[k];
            ps[ij] = ps0[ij] - dt * g->map2[ij] * s;
            double acc = 0;
            g->wf[ij] = 0;
            for (int k = 0; k < nz - 1; k++) {
                acc += g->div[(size_t)k * n2 + ij] * M->dsig[k];
                g->wf[(size_t)(k + 1) * n2 + ij] = M->sigh[k + 1] * s - acc;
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
        const real *restrict tvc = g->thvpc + o, *restrict phc = g->phipc + o, *restrict skc = g->skc;
        const real *restrict wt = g->wf + o, *restrict wb = g->wf + o + n2;
        real *restrict u = g->ud + o, *restrict v = g->vd + o, *restrict th = g->th + o, *restrict q = g->q + o;
        const double pgc = NGM_CP * M->ck[k], rds = 1.0 / M->dsig[k];
        const double bt = M->upw[k], bb = M->upw[k + 1];
        /* value carried through an interface by the flux w: the mean of the two layers,
         * shifted towards the upstream one by the weight beta (zero in the original) */
#define VFLUX(w0, w1, hm, h0, hp) (rds * (0.5 * (w1) * ((h0) + (hp)) - 0.5 * bb * fabs(w1) * ((hp) - (h0)) \
                                         - 0.5 * (w0) * ((hm) + (h0)) + 0.5 * bt * fabs(w0) * ((h0) - (hm))))

        /* potential temperature and humidity at the mass points */
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i, c = ij - nx - 1;      /* c: the box centre below and to the left */
                const double mo = ps0[ij] * rm2[ij], rmn = 1.0 / (ps[ij] * rm2[ij]);
                const double fr = fx[ij], fl = fx[ij - 1], ft = fy[ij], fb = fy[ij - nx];
                double h = (fr * 0.5 * (thh[c + 1] + thh[ij]) - fl * 0.5 * (thh[c] + thh[ij - 1])
                          + ft * 0.5 * (thh[ij - 1] + thh[ij]) - fb * 0.5 * (thh[c] + thh[c + 1])) * rdx;
                double t0 = A4(thh, c);
                th[ij] = (mo * th[ij] - dt * (h + VFLUX(wt[ij], wb[ij], A4(thh, c + km), t0, A4(thh, c + kp)))) * rmn;
                h = (fr * 0.5 * (qh[c + 1] + qh[ij]) - fl * 0.5 * (qh[c] + qh[ij - 1])
                   + ft * 0.5 * (qh[ij - 1] + qh[ij]) - fb * 0.5 * (qh[c] + qh[c + 1])) * rdx;
                t0 = A4(qh, c);
                const double qn = (mo * q[ij] - dt * (h + VFLUX(wt[ij], wb[ij], A4(qh, c + km), t0, A4(qh, c + kp)))) * rmn;
                q[ij] = qn > 0 ? qn : 0;
            }

        /* u at (i, j+1/2).  Its cell has box centres left and right and mass points below and above. */
        for (int j = 1; j < ny - 2; j++)
            for (int i = 1; i < nx - 1; i++) {
                const int ij = j * nx + i;
                const double mo = 0.5 * (ps0[ij] * rm2[ij] + ps0[ij + nx] * rm2[ij + nx]);
                const double rmn = 1.0 / (0.5 * (ps[ij] * rm2[ij] + ps[ij + nx] * rm2[ij + nx]));
                const double h = (0.25 * (fx[ij] + fx[ij + nx]) * (uh[ij] + uh[ij + nx])
                                - 0.25 * (fx[ij - 1] + fx[ij + nx - 1]) * (uh[ij - 1] + uh[ij + nx - 1])
                                + 0.25 * (fy[ij] + fy[ij + nx]) * (uh[ij + nx - 1] + uh[ij + nx])
                                - 0.25 * (fy[ij - nx] + fy[ij]) * (uh[ij - 1] + uh[ij])) * rdx;
                const double w1 = 0.5 * (wb[ij] + wb[ij + nx]), w0 = 0.5 * (wt[ij] + wt[ij + nx]);
                const double ub = A4(uh, ij - 1), vv = vh[ij];
                const double mh = 0.5 * (psh[ij - 1] + psh[ij]) * g->rm2u[ij];
                const double fs = g->coru[ij] + ub * g->dmdyu[ij] - vv * g->dmdxu[ij];
                const double pg = g->mapu[ij] * rdx * (phc[ij] - phc[ij - 1] + pgc * 0.5 * (tvc[ij] + tvc[ij - 1]) * (skc[ij] - skc[ij - 1]));
                u[ij] = (mo * u[ij] - dt * (h + VFLUX(w0, w1, A4(uh, ij - 1 + km), ub, A4(uh, ij - 1 + kp))) + dt * mh * (fs * vv - pg)) * rmn;
            }

        /* v at (i+1/2, j).  Its cell has mass points left and right and box centres below and above. */
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 2; i++) {
                const int ij = j * nx + i;
                const double mo = 0.5 * (ps0[ij] * rm2[ij] + ps0[ij + 1] * rm2[ij + 1]);
                const double rmn = 1.0 / (0.5 * (ps[ij] * rm2[ij] + ps[ij + 1] * rm2[ij + 1]));
                const double h = (0.25 * (fx[ij] + fx[ij + 1]) * (vh[ij - nx + 1] + vh[ij + 1])
                                - 0.25 * (fx[ij - 1] + fx[ij]) * (vh[ij - nx] + vh[ij])
                                + 0.25 * (fy[ij] + fy[ij + 1]) * (vh[ij] + vh[ij + 1])
                                - 0.25 * (fy[ij - nx] + fy[ij - nx + 1]) * (vh[ij - nx] + vh[ij - nx + 1])) * rdx;
                const double w1 = 0.5 * (wb[ij] + wb[ij + 1]), w0 = 0.5 * (wt[ij] + wt[ij + 1]);
                const double vb = A4(vh, ij - nx), uu = uh[ij];
                const double mh = 0.5 * (psh[ij - nx] + psh[ij]) * g->rm2v[ij];
                const double fs = g->corv[ij] + uu * g->dmdyv[ij] - vb * g->dmdxv[ij];
                const double pg = g->mapv[ij] * rdx * (phc[ij] - phc[ij - nx] + pgc * 0.5 * (tvc[ij] + tvc[ij - nx]) * (skc[ij] - skc[ij - nx]));
                v[ij] = (mo * v[ij] - dt * (h + VFLUX(w0, w1, A4(vh, ij - nx + km), vb, A4(vh, ij - nx + kp))) - dt * mh * (fs * uu + pg)) * rmn;
            }
#undef VFLUX
    }
}

/* one step of ps, th, q and the staggered winds; ps0 and q0 keep the old values */
void ngm_lw_dynamics(NgmModel *M, NgmGrid *g)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    memcpy(g->ps0, g->ps, sizeof(real) * n2);
    memcpy(g->q0, g->q, sizeof(real) * n2 * M->nz);
    half_step(M, g);
    full_step(M, g);
}

/* ------------------------------------------------------------------ */
/* the NGM's smoothing (Phillips 1979, chapter V)                      */
/* ------------------------------------------------------------------ */

/* h <- h - L^2 h along the rows and then along the columns, where L is the second
 * difference divided by four.  One pass multiplies a wave of wavenumber a by
 * 1 - sin^4(a/2): two-gridlength waves vanish, four-gridlength waves keep 75 per cent
 * and waves longer than 6.4 gridlengths more than 95 per cent.  It is applied to u, v,
 * potential temperature and humidity, and not to surface pressure.  lx, ly: extent of
 * the lattice the field lives on. */
static void smooth_field(const NgmGrid *g, real *f, int lx, int ly, const unsigned char *skip, real *tmp)
{
    const int nx = g->nx;
    for (int j = 0; j < ly; j++)
        for (int i = 2; i < lx - 2; i++) {
            const int ij = j * nx + i;
            tmp[ij] = f[ij] - (f[ij - 2] + f[ij + 2] - 4.0 * (f[ij - 1] + f[ij + 1]) + 6.0 * f[ij]) * (1.0 / 16.0);
        }
    for (int j = 0; j < ly; j++)
        for (int i = 2; i < lx - 2; i++) {
            const int ij = j * nx + i;
            if (j >= 2 && j < ly - 2 && !(skip && skip[ij])) f[ij] = tmp[ij];
        }
    for (int j = 2; j < ly - 2; j++)
        for (int i = 2; i < lx - 2; i++) {
            const int ij = j * nx + i;
            tmp[ij] = f[ij] - (f[ij - 2 * nx] + f[ij + 2 * nx] - 4.0 * (f[ij - nx] + f[ij + nx]) + 6.0 * f[ij]) * (1.0 / 16.0);
        }
    for (int j = 2; j < ly - 2; j++)
        for (int i = 2; i < lx - 2; i++) {
            const int ij = j * nx + i;
            if (!(skip && skip[ij])) f[ij] = tmp[ij];
        }
}

void ngm_lw_smooth(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    real *ref = g->w2;
    ngm_hydrostatic(M, g);      /* for the powers of surface pressure, sk and s1 */
    for (int k = 0; k < nz; k++) {
        real *th = g->th + k * n2, *q = g->q + k * n2;
        smooth_field(g, g->ud + k * n2, nx, ny - 1, 0, g->w1);
        smooth_field(g, g->vd + k * n2, nx - 1, ny, 0, g->w1);
        /* potential temperature as its departure from the reference atmosphere, so that
         * smoothing along a sigma surface does not mix air up and down the mountains */
        const double a = NGM_TREF_A * M->sg1[k], rck = 1.0 / M->ck[k];
        for (size_t ij = 0; ij < n2; ij++) {
            ref[ij] = (NGM_TREF_B + a * g->s1[ij]) * rck / g->sk[ij];
            th[ij] -= ref[ij];
        }
        smooth_field(g, th, nx, ny, g->isghost, g->w1);
        for (size_t ij = 0; ij < n2; ij++) th[ij] += ref[ij];
        smooth_field(g, q, nx, ny, g->isghost, g->w1);
        for (size_t ij = 0; ij < n2; ij++) if (q[ij] < 0) q[ij] = 0;
    }
}
