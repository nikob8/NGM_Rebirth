/*
 * ngm_core.c - grids, dynamics, nesting
 *
 * Equations: hydrostatic primitive equations in sigma = p/ps on a polar
 * stereographic map (true at 60N).  Prognostic variables are surface pressure,
 * the two map-relative wind components, potential temperature and specific
 * humidity, as in the NGM.
 *
 * Numerics, "modern": unstaggered grid, fourth-order centred differences in the
 * horizontal, second-order in the vertical, low-storage Runge-Kutta in time,
 * and a fourth-order filter once per step.  The NGM itself used a two-step
 * Lax-Wendroff scheme on a staggered grid; that is the "original" numerics, in
 * ngm_lw.c, which also has the NGM's own nesting, equator and order of steps.
 */
#include "ngm.h"

#ifdef NGM_WASM
/* ---- tiny runtime for the freestanding build ---- */
extern unsigned char __heap_base;
static size_t heap_top = 0;
void *malloc(size_t n)
{
    if (!heap_top) heap_top = (size_t)&__heap_base;
    size_t p = (heap_top + 15) & ~(size_t)15;
    size_t end = p + n;
    size_t pages = __builtin_wasm_memory_size(0);
    if (end > pages * 65536) {
        size_t need = (end - pages * 65536 + 65535) / 65536;
        if (__builtin_wasm_memory_grow(0, need) == (size_t)-1) return 0;
    }
    heap_top = end;
    return (void *)p;
}
void *calloc(size_t n, size_t m) { void *p = malloc(n * m); if (p) memset(p, 0, n * m); return p; }
void free(void *p) { (void)p; }
void *memset(void *d, int c, size_t n) { unsigned char *x = d; while (n--) *x++ = (unsigned char)c; return d; }
void *memcpy(void *d, const void *s, size_t n) { unsigned char *x = d; const unsigned char *y = s; while (n--) *x++ = *y++; return d; }
int memcmp(const void *a, const void *b, size_t n) { const unsigned char *x = a, *y = b; for (; n--; x++, y++) if (*x != *y) return *x - *y; return 0; }
void ngm_heap_reset(void) { heap_top = 0; }
#endif

static real *ralloc(size_t n) { return (real *)calloc(n ? n : 1, sizeof(real)); }

/* ------------------------------------------------------------------ */
/* configuration                                                       */
/* ------------------------------------------------------------------ */

/* 16 layers, from the top.  Modern numerics: thin at the top and bottom like the NGM's
 * (35 hPa bottom layer). */
static const double layers_modern[16] = { 0.035, 0.040, 0.046, 0.054, 0.063, 0.074, 0.087, 0.101,
                                          0.101, 0.087, 0.074, 0.063, 0.054, 0.046, 0.040, 0.035 };
/* Original numerics: the operational NGM's own layers, read from figure 2 of Hoke et al.
 * (1989): 35 hPa at the ground growing to 75 hPa near 450 hPa, 54 hPa at the top. */
static const double layers_ngm[16] = { 0.054, 0.061, 0.066, 0.070, 0.073, 0.074, 0.075, 0.074,
                                       0.072, 0.070, 0.066, 0.061, 0.056, 0.050, 0.043, 0.035 };

static void set_layers(NgmConfig *c, const double *ds)
{
    c->nz = 16;
    c->sigh[0] = 0.0;
    for (int k = 0; k < 16; k++) c->sigh[k + 1] = c->sigh[k] + ds[k];
    c->sigh[16] = 1.0;
}

void ngm_default_config(NgmConfig *c, int layout)
{
    memset(c, 0, sizeof(*c));
    set_layers(c, layers_modern);
    c->lonc = -105.0;
    c->numerics = NGM_NUM_MODERN;
    c->terrain = NGM_TERRAIN_MEAN;
    c->nstage = 4;
    c->k4 = 0.004;
    c->smooth_hours = 0.5;
    c->smooth_outer = 0;
    c->rhcrit = 0.90;
    c->rad_every = 3600.0;
    c->hold_mean = 1;
    c->physics = NGM_PHYS_ALL;
    c->year = 1993; c->month = 3; c->day = 13; c->hour = 0.0;

    if (layout == 3) {
        /* August 1991 configuration: hemispheric 181.5 km grid + 90.75 km "super C" grid */
        c->dx0 = 181509.28;
        c->ipole = 72; c->jpole = 72;
        c->dt0 = 240.0;
        c->ngrids = 2;
        c->gs[0] = (NgmGridSpec){ 145, 145, -1, 0, 0 };
        c->gs[1] = (NgmGridSpec){ 149, 115, 0, 39, 17 };
        return;
    }
    /* 1985-1991 configuration: A (363 km, hemispheric), B (181.5 km), C (90.75 km) */
    c->dx0 = 363018.56;
    c->ipole = 36; c->jpole = 36;
    c->dt0 = 480.0;
    c->gs[0] = (NgmGridSpec){ 73, 73, -1, 0, 0 };
    c->gs[1] = (NgmGridSpec){ 57, 63, 0, 24, 9 };
    c->gs[2] = (NgmGridSpec){ 85, 83, 1, 7, 5 };
    c->ngrids = layout < 0 ? 1 : (layout > 2 ? 3 : layout + 1);
}

/* Choose the numerics, with the time step, the layers and the physics that go with them.  The original
 * scheme is stable up to c dt/dx = 0.71 (0.76 would do for the modern one's gravity waves
 * alone) and the NGM ran it at 300, 150 and 75 s on grids A, B and C (Hoke et al. 1989). */
void ngm_set_numerics(NgmConfig *c, int numerics)
{
    c->numerics = numerics == NGM_NUM_ORIGINAL ? NGM_NUM_ORIGINAL : NGM_NUM_MODERN;
    if (c->nz == 16) set_layers(c, c->numerics == NGM_NUM_ORIGINAL ? layers_ngm : layers_modern);
    const double scale = c->dx0 / 363018.56;
    c->dt0 = (c->numerics == NGM_NUM_ORIGINAL ? 300.0 : 480.0) * scale;
    c->package = c->numerics == NGM_NUM_ORIGINAL ? NGM_PKG_ORIGINAL : NGM_PKG_MODERN;
    c->terrain = c->numerics == NGM_NUM_ORIGINAL ? NGM_TERRAIN_SMOOTH : NGM_TERRAIN_MEAN;
}

/* ------------------------------------------------------------------ */
/* map projection                                                      */
/* ------------------------------------------------------------------ */

void ngm_xy_to_latlon(const NgmModel *M, double x, double y, double *lat, double *lon)
{
    double r2 = x * x + y * y, re2 = M->re * M->re;
    double s = (re2 - r2) / (re2 + r2);
    *lat = asin(s) / NGM_D2R;
    double l = atan2(y, x) / NGM_D2R + M->cfg.lonc + 90.0;
    while (l > 180.0) l -= 360.0;
    while (l < -180.0) l += 360.0;
    *lon = l;
}

void ngm_latlon_to_xy(const NgmModel *M, double lat, double lon, double *x, double *y)
{
    double phi = lat * NGM_D2R;
    double r = M->re * cos(phi) / (1.0 + sin(phi));
    double lam = (lon - M->cfg.lonc - 90.0) * NGM_D2R;
    *x = r * cos(lam);
    *y = r * sin(lam);
}

/* ------------------------------------------------------------------ */
/* construction                                                        */
/* ------------------------------------------------------------------ */

static void setup_geometry(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny;
    const double s0 = 1.0 + sin(60.0 * NGM_D2R), re2 = M->re * M->re;
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            int ij = j * nx + i;
            double x = g->x0 + i * g->dx, y = g->y0 + j * g->dx;
            double lat, lon;
            ngm_xy_to_latlon(M, x, y, &lat, &lon);
            g->lat[ij] = lat;
            g->lon[ij] = lon;
            double m = s0 * (re2 + x * x + y * y) / (2.0 * re2);
            g->mapf[ij] = m;
            g->rmap[ij] = 1.0 / m;
            g->map2[ij] = m * m;
            g->dmdx[ij] = s0 * x / re2;
            g->dmdy[ij] = s0 * y / re2;
            g->cor[ij] = 2.0 * NGM_OMEGA * sin(lat * NGM_D2R);
        }
}

/* Points beyond the equator take their values from the mirror point in the northern
 * hemisphere (the NGM's equatorial symmetry condition): zonal wind and the scalars are
 * even about the equator, meridional wind is odd.  A ghost point lying a distance d
 * outside the equator is filled from the point max(d, 1.5 gridlengths) inside it, so
 * that the interpolation never reads another ghost point; the odd component is scaled
 * to keep it linear through zero at the equator. */
static void setup_equator(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, n2 = nx * ny;
    const double re = M->re, lim = re + 1e-9 * g->dx;
    g->isghost = (unsigned char *)calloc(n2, 1);
    int n = 0;
    for (int ij = 0; ij < n2; ij++) {
        double x = g->x0 + (ij % nx) * g->dx, y = g->y0 + (ij / nx) * g->dx;
        if (sqrt(x * x + y * y) > lim) { g->isghost[ij] = 1; n++; }
    }
    g->nghost = n;
    /* a belt of extra second-order smoothing next to the equatorial wall */
    g->sponge = ralloc(n2);
    for (int ij = 0; ij < n2; ij++) {
        double lat = g->lat[ij];
        if (lat < 12.0) g->sponge[ij] = lat <= 0 ? 1.0 : 0.5 * (1.0 + cos(NGM_PI * lat / 12.0));
    }
    g->gidx = (int *)malloc(sizeof(int) * (n + 1));
    g->gsrc = (int *)malloc(sizeof(int) * (n + 1));
    g->gwx = ralloc(n); g->gwy = ralloc(n); g->gex = ralloc(n); g->gey = ralloc(n); g->godd = ralloc(n);
    n = 0;
    for (int ij = 0; ij < n2; ij++) {
        if (!g->isghost[ij]) continue;
        double x = g->x0 + (ij % nx) * g->dx, y = g->y0 + (ij / nx) * g->dx;
        double r = sqrt(x * x + y * y), delta = r - re;
        double d = delta > 1.5 * g->dx ? delta : 1.5 * g->dx;
        /* exact mirror for points well outside, a fixed depth for those close to the equator */
        double rm = delta > 1.5 * g->dx ? re * re / r : re - d;
        int i0 = 0, j0 = 0;
        double fi = 0, fj = 0;
        for (int it = 0; it < 6; it++) {
            fi = (x * rm / r - g->x0) / g->dx; fj = (y * rm / r - g->y0) / g->dx;
            i0 = (int)floor(fi); j0 = (int)floor(fj);
            if (i0 > nx - 2) i0 = nx - 2;
            if (j0 > ny - 2) j0 = ny - 2;
            int bad = g->isghost[j0 * nx + i0] | g->isghost[j0 * nx + i0 + 1] |
                      g->isghost[(j0 + 1) * nx + i0] | g->isghost[(j0 + 1) * nx + i0 + 1];
            if (!bad) break;
            rm -= 0.5 * g->dx;
        }
        g->gidx[n] = ij;
        g->gsrc[n] = j0 * nx + i0;
        g->gwx[n] = fi - i0;
        g->gwy[n] = fj - j0;
        g->gex[n] = x / r;
        g->gey[n] = y / r;
        g->godd[n] = delta / (re - rm);
        if (g->godd[n] > 1.0) g->godd[n] = 1.0;
        n++;
    }
}

static void setup_band(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    int n = 0;
    for (int pass = 0; pass < 2; pass++) {
        n = 0;
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                int d = i;
                if (j < d) d = j;
                if (nx - 1 - i < d) d = nx - 1 - i;
                if (ny - 1 - j < d) d = ny - 1 - j;
                if (d >= NGM_NBAND) continue;
                if (pass) { g->bidx[n] = j * nx + i; g->bdist[n] = d; }
                n++;
            }
        if (!pass) {
            g->bidx = (int *)malloc(sizeof(int) * n);
            g->bdist = (int *)malloc(sizeof(int) * n);
        }
    }
    g->nband = n;
    g->bold = ralloc((size_t)n * (1 + 4 * nz));
    g->bnew = ralloc((size_t)n * (1 + 4 * nz));
}

NgmModel *ngm_create(const NgmConfig *c)
{
    NgmModel *M = (NgmModel *)calloc(1, sizeof(NgmModel));
    if (!M) return 0;
    M->cfg = *c;
    M->nz = c->nz;
    M->ngrids = c->ngrids;
    M->re = NGM_AE * (1.0 + sin(60.0 * NGM_D2R));
    const int nz = M->nz;
    for (int k = 0; k <= nz; k++) {
        M->sigh[k] = c->sigh[k];
        M->ckh[k] = c->sigh[k] > 0 ? pow(c->sigh[k], NGM_KAPPA) : 0.0;
    }
    for (int k = 0; k < nz; k++) {
        M->dsig[k] = M->sigh[k + 1] - M->sigh[k];
        /* layer-mean Exner function (Phillips 1974), as a factor on (ps/p0)^kappa */
        M->ck[k] = (pow(M->sigh[k + 1], 1.0 + NGM_KAPPA) - pow(M->sigh[k], 1.0 + NGM_KAPPA)) /
                   ((1.0 + NGM_KAPPA) * M->dsig[k]);
        M->sigf[k] = pow(M->ck[k], 1.0 / NGM_KAPPA);
        M->sg1[k] = pow(M->sigf[k], NGM_GAM1);
    }
    /* Upstream weighting of vertical advection at each interface (0 centred, 1 fully
     * upstream).  The layers next to the ground and the model top exchange air through
     * one face only, and centred differences there run away under steady ascent or
     * descent, so those two interfaces are fully upstream. */
    for (int k = 0; k <= nz; k++) M->upw[k] = 0.25;
    M->upw[1] = M->upw[nz - 1] = 1.0;
    if (nz > 4) M->upw[2] = M->upw[nz - 2] = 0.5;
    M->upw[0] = M->upw[nz] = 0.0;
    /* the original numerics are centred in the vertical throughout */
    if (c->numerics == NGM_NUM_ORIGINAL)
        for (int k = 0; k <= nz; k++) M->upw[k] = 0.0;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const NgmGridSpec *s = &c->gs[gi];
        g->id = gi; g->parent = s->parent;
        g->nx = s->nx; g->ny = s->ny; g->pi0 = s->pi0; g->pj0 = s->pj0;
        if (s->parent < 0) {
            g->dx = c->dx0; g->dt = c->dt0;
            g->x0 = -c->ipole * c->dx0; g->y0 = -c->jpole * c->dx0;
        } else {
            NgmGrid *p = &M->g[s->parent];
            g->dx = 0.5 * p->dx; g->dt = 0.5 * p->dt;
            /* the NGM put its coarse points at the centres of the fine grid's squares (ngm_lw.c) */
            const double off = c->numerics == NGM_NUM_ORIGINAL ? 0.25 : 0.0;
            g->x0 = p->x0 + (s->pi0 - off) * p->dx; g->y0 = p->y0 + (s->pj0 - off) * p->dx;
            p->child[p->nchild++] = gi;
        }
        size_t n2 = (size_t)g->nx * g->ny, n3 = n2 * nz;
        real **a2[] = { &g->lat, &g->lon, &g->mapf, &g->rmap, &g->map2, &g->cor, &g->dmdx, &g->dmdy,
                        &g->phis, &g->land, &g->z0, &g->tg, &g->tdeep, &g->alb, &g->wet, &g->ice,
                        &g->ps, &g->ps0, &g->dps, &g->sk, &g->s1, &g->phps, &g->skx, &g->sky,
                        &g->w1, &g->w2, &g->prec, &g->precc, &g->frozen[0], &g->frozen[1], &g->frozen[2],
                        &g->cldfrac, &g->shf, &g->lhf };
        for (size_t i = 0; i < sizeof(a2) / sizeof(a2[0]); i++) *a2[i] = ralloc(n2);
        real **a3[] = { &g->u, &g->v, &g->th, &g->q, &g->u0, &g->v0, &g->th0, &g->q0,
                        &g->du, &g->dv, &g->dth, &g->dq, &g->thvp, &g->phip, &g->div };
        for (size_t i = 0; i < sizeof(a3) / sizeof(a3[0]); i++) *a3[i] = ralloc(n3);
        if (c->package == NGM_PKG_ORIGINAL) { g->radh = ralloc(n3); g->swnet = ralloc(n2); g->lwdn = ralloc(n2); }
        g->wf = ralloc(n2 * (nz + 1));
        g->covered = (unsigned char *)calloc(n2, 1);
        setup_geometry(M, g);
        if (s->parent < 0) setup_equator(M, g);
        else setup_band(M, g);
        if (c->numerics == NGM_NUM_ORIGINAL) ngm_lw_setup(M, g);
        for (size_t ij = 0; ij < n2; ij++) { g->ps[ij] = NGM_P0; g->z0[ij] = 1e-4; g->alb[ij] = 0.08; g->wet[ij] = 1.0; g->tg[ij] = g->tdeep[ij] = 288.0; }
    }
    /* mark parent points that lie under a nest's feedback region */
    for (int gi = 1; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi], *p = &M->g[g->parent];
        for (int j = NGM_NFB; j <= g->ny - 1 - NGM_NFB; j += 2)
            for (int i = NGM_NFB; i <= g->nx - 1 - NGM_NFB; i += 2)
                p->covered[(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2] = 1;
    }
    if (c->numerics == NGM_NUM_ORIGINAL) ngm_lw_finish_setup(M);
    return M;
}

void ngm_destroy(NgmModel *M)
{
#ifndef NGM_WASM
    /* arrays are released with the process in normal use; free the big ones for long-lived hosts */
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        real *a[] = { g->lat, g->lon, g->mapf, g->rmap, g->map2, g->cor, g->dmdx, g->dmdy, g->phis, g->land,
                      g->z0, g->tg, g->tdeep, g->alb, g->wet, g->ice, g->ps, g->ps0, g->dps, g->sk, g->s1,
                      g->phps, g->skx, g->sky, g->w1, g->w2, g->prec, g->precc, g->frozen[0], g->frozen[1], g->frozen[2],
                      g->cldfrac, g->shf, g->lhf,
                      g->u, g->v, g->th, g->q, g->u0, g->v0, g->th0, g->q0, g->du, g->dv, g->dth, g->dq,
                      g->thvp, g->phip, g->div, g->wf, g->radh, g->swnet, g->lwdn, g->gwx, g->gwy, g->gex, g->gey, g->godd, g->sponge, g->bold, g->bnew };
        for (size_t i = 0; i < sizeof(a) / sizeof(a[0]); i++) free(a[i]);
        free(g->gidx); free(g->gsrc); free(g->isghost); free(g->bidx); free(g->bdist); free(g->covered);
        if (g->ud) ngm_lw_free(g);
    }
    free(M);
#else
    (void)M;
#endif
}

/* ------------------------------------------------------------------ */
/* boundary conditions                                                 */
/* ------------------------------------------------------------------ */

static void equator_bc(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, n2 = g->nx * g->ny, nz = M->nz, n = g->nghost;
    for (int m = 0; m < n; m++) {
        int d = g->gidx[m], s = g->gsrc[m];
        double wx = g->gwx[m], wy = g->gwy[m];
        double w00 = (1 - wx) * (1 - wy), w10 = wx * (1 - wy), w01 = (1 - wx) * wy, w11 = wx * wy;
        g->ps[d] = w00 * g->ps[s] + w10 * g->ps[s + 1] + w01 * g->ps[s + nx] + w11 * g->ps[s + nx + 1];
    }
    for (int k = 0; k < nz; k++) {
        real *u = g->u + (size_t)k * n2, *v = g->v + (size_t)k * n2;
        real *th = g->th + (size_t)k * n2, *q = g->q + (size_t)k * n2;
        for (int m = 0; m < n; m++) {
            int d = g->gidx[m], s = g->gsrc[m];
            double wx = g->gwx[m], wy = g->gwy[m];
            double w00 = (1 - wx) * (1 - wy), w10 = wx * (1 - wy), w01 = (1 - wx) * wy, w11 = wx * wy;
            double uu = w00 * u[s] + w10 * u[s + 1] + w01 * u[s + nx] + w11 * u[s + nx + 1];
            double vv = w00 * v[s] + w10 * v[s + 1] + w01 * v[s + nx] + w11 * v[s + nx + 1];
            /* zonal wind is even, meridional wind odd: reverse the radial component */
            double vr = (1.0 + g->godd[m]) * (uu * g->gex[m] + vv * g->gey[m]);
            u[d] = uu - vr * g->gex[m];
            v[d] = vv - vr * g->gey[m];
            th[d] = w00 * th[s] + w10 * th[s + 1] + w01 * th[s + nx] + w11 * th[s + nx + 1];
            double qq = w00 * q[s] + w10 * q[s + 1] + w01 * q[s + nx] + w11 * q[s + nx + 1];
            q[d] = qq > 0 ? qq : 0;
        }
    }
}

/* give a surface field on the outermost grid the same equatorial symmetry as the flow */
void ngm_equator_fill(NgmGrid *g, real *f)
{
    if (g->ud) { ngm_lw_equator_fill(g, f); return; }
    if (!g->nghost) return;
    const int nx = g->nx, n = g->nghost;
    for (int m = 0; m < n; m++) {
        int d = g->gidx[m], s = g->gsrc[m];
        double wx = g->gwx[m], wy = g->gwy[m];
        f[d] = (1 - wx) * (1 - wy) * f[s] + wx * (1 - wy) * f[s + 1] + (1 - wx) * wy * f[s + nx] + wx * wy * f[s + nx + 1];
    }
}

/* cubic interpolation from the parent grid to a nest point */
static inline double cub4(const real *p, int s)
{
    return (9.0 * (p[0] + p[s]) - (p[-s] + p[2 * s])) * (1.0 / 16.0);
}

static inline double from_parent(const real *P, int pnx, int pi, int pj, int hx, int hy)
{
    const real *p = P + (size_t)pj * pnx + pi;
    if (!hx && !hy) return *p;
    if (hx && !hy) return cub4(p, 1);
    if (!hx && hy) return cub4(p, pnx);
    double a = cub4(p - pnx, 1), b = cub4(p, 1), c = cub4(p + pnx, 1), d = cub4(p + 2 * pnx, 1);
    return (9.0 * (b + c) - (a + d)) * (1.0 / 16.0);
}

/* sample the parent's current state at the nest's boundary band */
static void band_fetch(NgmModel *M, NgmGrid *g, real *dst)
{
    NgmGrid *p = &M->g[g->parent];
    const int nz = M->nz, nb = g->nband, pnx = p->nx;
    const size_t pn2 = (size_t)p->nx * p->ny;
    for (int m = 0; m < nb; m++) {
        int ij = g->bidx[m], i = ij % g->nx, j = ij / g->nx;
        int pi = g->pi0 + (i >> 1), pj = g->pj0 + (j >> 1), hx = i & 1, hy = j & 1;
        real *o = dst + (size_t)m * (1 + 4 * nz);
        o[0] = from_parent(p->ps, pnx, pi, pj, hx, hy);
        for (int k = 0; k < nz; k++) {
            o[1 + 4 * k] = from_parent(p->u + k * pn2, pnx, pi, pj, hx, hy);
            o[2 + 4 * k] = from_parent(p->v + k * pn2, pnx, pi, pj, hx, hy);
            o[3 + 4 * k] = from_parent(p->th + k * pn2, pnx, pi, pj, hx, hy);
            double q = from_parent(p->q + k * pn2, pnx, pi, pj, hx, hy);
            o[4 + 4 * k] = q > 0 ? q : 0;
        }
    }
}

/* weight given to the parent's value in each row of a nest's boundary band, from the edge inwards */
static const double wrel[NGM_NBAND] = { 1.0, 1.0, 0.50, 0.30, 0.17, 0.08, 0.03 };

/* prescribe the outer rows of a nest; with relax != 0 also nudge the next rows */
static void nest_bc(NgmModel *M, NgmGrid *g, double frac, int relax)
{
    const int nz = M->nz, nb = g->nband;
    const size_t n2 = (size_t)g->nx * g->ny;
    const double tau = 0.5 * (g->bsub + frac);
    for (int m = 0; m < nb; m++) {
        int d = g->bdist[m];
        if (d >= NGM_NSPEC && !relax) continue;
        double w = wrel[d];
        int ij = g->bidx[m];
        const real *a = g->bold + (size_t)m * (1 + 4 * nz), *b = g->bnew + (size_t)m * (1 + 4 * nz);
        double t;
        t = a[0] + tau * (b[0] - a[0]);
        g->ps[ij] += w * (t - g->ps[ij]);
        for (int k = 0; k < nz; k++) {
            size_t o = k * n2 + ij;
            t = a[1 + 4 * k] + tau * (b[1 + 4 * k] - a[1 + 4 * k]); g->u[o] += w * (t - g->u[o]);
            t = a[2 + 4 * k] + tau * (b[2 + 4 * k] - a[2 + 4 * k]); g->v[o] += w * (t - g->v[o]);
            t = a[3 + 4 * k] + tau * (b[3 + 4 * k] - a[3 + 4 * k]); g->th[o] += w * (t - g->th[o]);
            t = a[4 + 4 * k] + tau * (b[4 + 4 * k] - a[4 + 4 * k]); g->q[o] += w * (t - g->q[o]);
        }
    }
}

void ngm_apply_bc(NgmModel *M, NgmGrid *g, double frac)
{
    if (g->parent < 0) equator_bc(M, g);
    else nest_bc(M, g, frac, 0);
}

/* nest -> parent: full-weighting average of the nine fine points around each coincident point */
static inline double restrict9(const real *f, int nx)
{
    return 0.25 * f[0] + 0.125 * (f[-1] + f[1] + f[-nx] + f[nx]) +
           0.0625 * (f[-nx - 1] + f[-nx + 1] + f[nx - 1] + f[nx + 1]);
}

static void feedback(NgmModel *M, NgmGrid *g)
{
    NgmGrid *p = &M->g[g->parent];
    const int nz = M->nz, nx = g->nx;
    const size_t n2 = (size_t)g->nx * g->ny, pn2 = (size_t)p->nx * p->ny;
    for (int j = NGM_NFB; j <= g->ny - 1 - NGM_NFB; j += 2)
        for (int i = NGM_NFB; i <= g->nx - 1 - NGM_NFB; i += 2) {
            size_t ij = (size_t)j * nx + i, pij = (size_t)(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2;
            p->ps[pij] = restrict9(g->ps + ij, nx);
            p->tg[pij] = restrict9(g->tg + ij, nx);
            for (int k = 0; k < nz; k++) {
                p->u[k * pn2 + pij] = restrict9(g->u + k * n2 + ij, nx);
                p->v[k * pn2 + pij] = restrict9(g->v + k * n2 + ij, nx);
                p->th[k * pn2 + pij] = restrict9(g->th + k * n2 + ij, nx);
                p->q[k * pn2 + pij] = restrict9(g->q + k * n2 + ij, nx);
            }
        }
}

/* Make terrain consistent across grids: a nest uses the parent's terrain in its
 * boundary zone, and the parent uses the averaged nest terrain underneath it. */
void ngm_merge_terrain(NgmModel *M)
{
    if (M->cfg.numerics == NGM_NUM_ORIGINAL) { ngm_lw_merge_terrain(M); return; }
    ngm_equator_fill(&M->g[0], M->g[0].phis);
    for (int it = 0; it < 6; it++)
        for (int gi = M->ngrids - 1; gi >= 1; gi--) {
            NgmGrid *g = &M->g[gi], *p = &M->g[g->parent];
            const int nx = g->nx, ny = g->ny;
            const int nflat = NGM_NBAND + 1, nramp = 4;
            for (int j = 0; j < ny; j++)
                for (int i = 0; i < nx; i++) {
                    int d = i;
                    if (j < d) d = j;
                    if (nx - 1 - i < d) d = nx - 1 - i;
                    if (ny - 1 - j < d) d = ny - 1 - j;
                    if (d >= nflat + nramp) continue;
                    double w = d < nflat ? 1.0 : 1.0 - (double)(d - nflat + 1) / (nramp + 1);
                    int ij = j * nx + i;
                    int pi = g->pi0 + (i >> 1), pj = g->pj0 + (j >> 1);
                    double pv;
                    pv = from_parent(p->phis, p->nx, pi, pj, i & 1, j & 1);
                    g->phis[ij] += w * (pv - g->phis[ij]);
                    pv = from_parent(p->land, p->nx, pi, pj, i & 1, j & 1);
                    if (d < NGM_NSPEC) g->land[ij] = pv < 0 ? 0 : (pv > 1 ? 1 : pv);
                }
            for (int j = NGM_NFB; j <= ny - 1 - NGM_NFB; j += 2)
                for (int i = NGM_NFB; i <= nx - 1 - NGM_NFB; i += 2) {
                    size_t ij = (size_t)j * nx + i, pij = (size_t)(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2;
                    p->phis[pij] = restrict9(g->phis + ij, nx);
                }
        }
    ngm_equator_fill(&M->g[0], M->g[0].phis);
}

/* after initialisation: nests get their boundary rows from the parent, parents get nest values */
void ngm_sync_grids(NgmModel *M)
{
    if (M->cfg.numerics == NGM_NUM_ORIGINAL) { ngm_lw_sync(M); return; }
    for (int gi = M->ngrids - 1; gi >= 1; gi--) feedback(M, &M->g[gi]);
    equator_bc(M, &M->g[0]);
    for (int gi = 1; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        band_fetch(M, g, g->bold);
        memcpy(g->bnew, g->bold, sizeof(real) * (size_t)g->nband * (1 + 4 * M->nz));
        g->bsub = 0;
        nest_bc(M, g, 0.0, 0);
    }
}

/* ------------------------------------------------------------------ */
/* dynamics                                                            */
/* ------------------------------------------------------------------ */

#define DX4(f) (c1 * ((f)[ij + 1] - (f)[ij - 1]) - c2 * ((f)[ij + 2] - (f)[ij - 2]))
#define DY4(f) (c1 * ((f)[ij + nx] - (f)[ij - nx]) - c2 * ((f)[ij + 2 * nx] - (f)[ij - 2 * nx]))

static void column_terms_at(int n2, const real *restrict ps, const real *restrict phis,
                            real *restrict sk, real *restrict s1, real *restrict phps)
{
    for (int ij = 0; ij < n2; ij++) {
        double l = log(ps[ij] * (1.0 / NGM_P0));
        sk[ij] = exp(NGM_KAPPA * l);
        s1[ij] = exp(NGM_GAM1 * l);
        /* surface geopotential relative to the reference atmosphere */
        phps[ij] = phis[ij] + NGM_RD * NGM_TREF_B * l - (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - s1[ij]);
    }
}

static void column_terms(NgmModel *M, NgmGrid *g)
{
    (void)M;
    column_terms_at(g->nx * g->ny, g->ps, g->phis, g->sk, g->s1, g->phps);
}

/* the hydrostatic relation for any set of n2 columns: fills sk, s1, phps, thvp and phip */
void ngm_hydrostatic_at(const NgmModel *M, int n2, const real *ps, const real *th3, const real *q3, const real *phis,
                        real *restrict sk, real *restrict s1, real *restrict phps, real *thvp, real *phip)
{
    const int nz = M->nz;

    column_terms_at(n2, ps, phis, sk, s1, phps);

    /* virtual potential temperature and geopotential, both as departures from the reference */
    for (int k = nz - 1; k >= 0; k--) {
        const real *th = th3 + (size_t)k * n2, *q = q3 + (size_t)k * n2;
        real *restrict tv = thvp + (size_t)k * n2, *restrict ph = phip + (size_t)k * n2;
        const double ckk = M->ck[k], a = NGM_TREF_A * M->sg1[k], rck = 1.0 / ckk;
        for (int ij = 0; ij < n2; ij++)
            tv[ij] = th[ij] * (1.0 + 0.608 * q[ij]) - (NGM_TREF_B + a * s1[ij]) * rck / sk[ij];
        if (k == nz - 1) {
            const double d = NGM_CP * (1.0 - ckk);
            for (int ij = 0; ij < n2; ij++) ph[ij] = phps[ij] + d * tv[ij] * sk[ij];
        } else {
            const real *tvb = tv + n2, *phb = ph + n2;
            const double d = NGM_CP * 0.5 * (M->ck[k + 1] - ckk);
            for (int ij = 0; ij < n2; ij++) ph[ij] = phb[ij] + d * (tv[ij] + tvb[ij]) * sk[ij];
        }
    }
}

void ngm_hydrostatic(NgmModel *M, NgmGrid *g)
{
    ngm_hydrostatic_at(M, g->nx * g->ny, g->ps, g->th, g->q, g->phis, g->sk, g->s1, g->phps, g->thvp, g->phip);
}

void ngm_tendencies(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double c1 = (2.0 / 3.0) / g->dx, c2 = (1.0 / 12.0) / g->dx;
    real *restrict ps = g->ps, *restrict sk = g->sk;

    ngm_hydrostatic(M, g);

    /* gradient of (ps/p0)^kappa */
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            int ij = j * nx + i;
            g->skx[ij] = DX4(sk);
            g->sky[ij] = DY4(sk);
        }

    /* mass divergence in each layer */
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int k = 0; k < nz; k++) {
        const real *u = g->u + (size_t)k * n2, *v = g->v + (size_t)k * n2;
        real *restrict dv = g->div + (size_t)k * n2;
        /* use the tendency arrays of this layer as scratch for the mass fluxes */
        real *restrict us = g->du + (size_t)k * n2, *restrict vs = g->dv + (size_t)k * n2;
        const real *rm = g->rmap, *m2 = g->map2;
        for (int ij = 0; ij < n2; ij++) {
            double f = ps[ij] * rm[ij];
            us[ij] = f * u[ij];
            vs[ij] = f * v[ij];
        }
        for (int j = 2; j < ny - 2; j++)
            for (int i = 2; i < nx - 2; i++) {
                int ij = j * nx + i;
                dv[ij] = m2[ij] * (DX4(us) + DY4(vs));
            }
    }

    /* surface pressure tendency and sigma-dot at the interfaces */
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            int ij = j * nx + i;
            double s = 0;
            for (int k = 0; k < nz; k++) s += g->div[(size_t)k * n2 + ij] * M->dsig[k];
            g->dps[ij] = -s;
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
        const real *restrict u = g->u + o, *restrict v = g->v + o, *restrict th = g->th + o, *restrict q = g->q + o;
        const int km = k > 0 ? -n2 : 0, kp = k < nz - 1 ? n2 : 0;
        const real *restrict tv = g->thvp + o, *restrict ph = g->phip + o;
        const real *restrict wt = g->wf + o, *restrict wb = g->wf + o + n2;
        real *restrict du = g->du + o, *restrict dv = g->dv + o, *restrict dth = g->dth + o, *restrict dq = g->dq + o;
        const real *restrict mp = g->mapf, *restrict cor = g->cor, *restrict dmdx = g->dmdx, *restrict dmdy = g->dmdy;
        const real *restrict skx = g->skx, *restrict sky = g->sky;
        const double pgc = NGM_CP * M->ck[k], rds = 0.5 / M->dsig[k];
        const double bt = M->upw[k], bb = M->upw[k + 1];
        for (int j = 2; j < ny - 2; j++) {
            for (int i = 2; i < nx - 2; i++) {
                const int ij = j * nx + i;
                const double uu = u[ij], vv = v[ij], m = mp[ij];
                const double r = rds / ps[ij];
                /* vertical advection, weighted towards the upstream side of each interface */
                const double a = (wb[ij] - bb * fabs(wb[ij])) * r, b = (wt[ij] + bt * fabs(wt[ij])) * r;
                const double fs = cor[ij] + uu * dmdy[ij] - vv * dmdx[ij];
                const double pg = pgc * tv[ij];
                du[ij] = -m * (uu * DX4(u) + vv * DY4(u)) - (a * (u[ij + kp] - uu) + b * (uu - u[ij + km]))
                         + fs * vv - m * (DX4(ph) + pg * skx[ij]);
                dv[ij] = -m * (uu * DX4(v) + vv * DY4(v)) - (a * (v[ij + kp] - vv) + b * (vv - v[ij + km]))
                         - fs * uu - m * (DY4(ph) + pg * sky[ij]);
                dth[ij] = -m * (uu * DX4(th) + vv * DY4(th)) - (a * (th[ij + kp] - th[ij]) + b * (th[ij] - th[ij + km]));
                dq[ij] = -m * (uu * DX4(q) + vv * DY4(q)) - (a * (q[ij + kp] - q[ij]) + b * (q[ij] - q[ij + km]));
            }
        }
    }
}

/* fourth-order filter.  It works along the sigma surfaces, which slope with the ground, and must not
 * mix the air of valleys and mountains there.  So surface pressure and temperature are filtered as
 * departures from the reference atmosphere, which leaves an atmosphere at rest alone, and moisture with
 * a correction for the change of pressure along the surface.  Without that correction the filter
 * carries moist air up the slopes and rains it out on the mountains. */
static void filter4(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const double k4 = M->cfg.k4;
    if (k4 <= 0) return;
    real *restrict t1 = g->w1, *restrict t2 = g->w2;
    real *restrict lnp = g->skx, *restrict flnp = g->sky;      /* free until the next tendencies */
#define D4(f) ((f)[ij - 2] + (f)[ij + 2] + (f)[ij - 2 * nx] + (f)[ij + 2 * nx] \
               - 4.0 * ((f)[ij - 1] + (f)[ij + 1] + (f)[ij - nx] + (f)[ij + nx]) + 12.0 * (f)[ij])
#define D2(f) ((f)[ij - 1] + (f)[ij + 1] + (f)[ij - nx] + (f)[ij + nx] - 4.0 * (f)[ij])
    const real *sp = g->sponge;
    const double k2 = 0.03;
    column_terms(M, g);
    for (int ij = 0; ij < n2; ij++) lnp[ij] = log(g->ps[ij]);
    /* surface pressure, through the surface geopotential departure */
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            int ij = j * nx + i;
            t2[ij] = D4(g->phps);
            flnp[ij] = D4(lnp);
            if (sp && sp[ij] > 0) {
                t2[ij] -= (k2 / k4) * sp[ij] * D2(g->phps);
                flnp[ij] -= (k2 / k4) * sp[ij] * D2(lnp);
            }
        }
    for (int j = 2; j < ny - 2; j++)
        for (int i = 2; i < nx - 2; i++) {
            int ij = j * nx + i;
            g->ps[ij] -= k4 * t2[ij] * g->ps[ij] / (NGM_RD * (NGM_TREF_B + NGM_TREF_A * g->s1[ij]));
        }
    for (int k = 0; k < nz; k++) {
        real *fld[4] = { g->u + (size_t)k * n2, g->v + (size_t)k * n2, g->th + (size_t)k * n2, g->q + (size_t)k * n2 };
        const double a = NGM_TREF_A * M->sg1[k], rck = 1.0 / M->ck[k];
        for (int f = 0; f < 4; f++) {
            real *restrict x = fld[f];
            if (f == 2) {
                for (int ij = 0; ij < n2; ij++) t1[ij] = x[ij] - (NGM_TREF_B + a * g->s1[ij]) * rck / g->sk[ij];
            } else {
                for (int ij = 0; ij < n2; ij++) t1[ij] = x[ij];
            }
            for (int j = 2; j < ny - 2; j++)
                for (int i = 2; i < nx - 2; i++) {
                    int ij = j * nx + i;
                    t2[ij] = D4(t1);
                    if (sp && sp[ij] > 0) t2[ij] -= (k2 / k4) * sp[ij] * D2(t1);
                }
            if (f == 3) {
                /* less what comes from the pressure alone: dq/dln(p) in the column, times the filter on ln(p) */
                const int up = k > 0, dn = k < nz - 1;
                const real *above = x - up * n2, *below = x + dn * n2;
                const double r = 1.0 / log(M->sigf[k + dn] / M->sigf[k - up]);
                for (int j = 2; j < ny - 2; j++)
                    for (int i = 2; i < nx - 2; i++) {
                        int ij = j * nx + i;
                        t2[ij] -= r * (below[ij] - above[ij]) * flnp[ij];
                    }
            }
            for (int j = 2; j < ny - 2; j++)
                for (int i = 2; i < nx - 2; i++) {
                    int ij = j * nx + i;
                    x[ij] -= k4 * t2[ij];
                }
            if (f == 3)
                for (int ij = 0; ij < n2; ij++) if (x[ij] < 0) x[ij] = 0;
        }
    }
#undef D4
#undef D2
}

static void step_grid(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, n2 = nx * ny;
    const size_t n3 = (size_t)n2 * nz;
    const int ns = M->cfg.nstage;
    memcpy(g->ps0, g->ps, sizeof(real) * n2);
    memcpy(g->u0, g->u, sizeof(real) * n3);
    memcpy(g->v0, g->v, sizeof(real) * n3);
    memcpy(g->th0, g->th, sizeof(real) * n3);
    memcpy(g->q0, g->q, sizeof(real) * n3);
    for (int s = 0; s < ns; s++) {
        const double frac = 1.0 / (ns - s), a = g->dt * frac;
        ngm_tendencies(M, g);
        for (int j = 2; j < ny - 2; j++)
            for (int i = 2; i < nx - 2; i++) {
                int ij = j * nx + i;
                g->ps[ij] = g->ps0[ij] + a * g->dps[ij];
            }
        for (int k = 0; k < nz; k++) {
            const size_t o = (size_t)k * n2;
            for (int j = 2; j < ny - 2; j++)
                for (int i = 2; i < nx - 2; i++) {
                    size_t ij = o + j * nx + i;
                    g->u[ij] = g->u0[ij] + a * g->du[ij];
                    g->v[ij] = g->v0[ij] + a * g->dv[ij];
                    g->th[ij] = g->th0[ij] + a * g->dth[ij];
                    g->q[ij] = g->q0[ij] + a * g->dq[ij];
                }
        }
        ngm_apply_bc(M, g, frac);
    }
    filter4(M, g);
    if (M->cfg.physics) ngm_physics(M, g);
    if (g->parent < 0) equator_bc(M, g);
    else nest_bc(M, g, 1.0, 1);
    g->time += g->dt;
}

static void advance(NgmModel *M, int gi)
{
    NgmGrid *g = &M->g[gi];
    for (int c = 0; c < g->nchild; c++) band_fetch(M, &M->g[g->child[c]], M->g[g->child[c]].bold);
    step_grid(M, g);
    for (int c = 0; c < g->nchild; c++) {
        NgmGrid *ch = &M->g[g->child[c]];
        band_fetch(M, ch, ch->bnew);
        for (int sub = 0; sub < 2; sub++) {
            ch->bsub = sub;
            advance(M, g->child[c]);
        }
        feedback(M, ch);
    }
    if (g->parent < 0 && g->nchild) equator_bc(M, g);
}

void ngm_step(NgmModel *M)
{
    const int hold = M->cfg.package == NGM_PKG_ORIGINAL && M->cfg.hold_mean && (M->cfg.physics & NGM_PHYS_RADIATION);
    if (hold && M->nstep == 0) ngm_hold_mean(M);      /* note the mean at the start */
    if (M->cfg.numerics == NGM_NUM_ORIGINAL) ngm_lw_step(M);
    else advance(M, 0);
    M->time += M->g[0].dt;
    M->nstep++;
    if (hold) ngm_hold_mean(M);
    /* stability watchdog */
    NgmGrid *g = &M->g[M->ngrids - 1];
    const int n2 = g->nx * g->ny;
    for (int ij = 0; ij < n2; ij += 7)
        if (!(g->ps[ij] > 2.0e4 && g->ps[ij] < 1.2e5)) { M->blown = 1; break; }
}

double ngm_qsat(double T, double p)
{
    double es = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65));
    if (es > 0.5 * p) es = 0.5 * p;
    return NGM_EPS * es / (p - (1.0 - NGM_EPS) * es);
}
