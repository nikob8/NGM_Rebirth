/*
 * ngm_core.c - grids, dynamics, nesting
 *
 * Equations: hydrostatic primitive equations in sigma = p/ps on a polar
 * stereographic map (true at 60N).  Prognostic variables are surface pressure,
 * the two map-relative wind components, potential temperature and specific
 * humidity, as in the NGM.
 *
 * Numerics, "modern": unstaggered grid, fourth-order centred differences in the
 * horizontal, third-order upstream ones in the vertical, three-stage Runge-Kutta
 * steps, and a fourth-order filter once per step (ngm_rk.c).  The outermost grid
 * ends in a wall at the equator, or goes on to 18S (ngm_edge.c).  The NGM itself used a two-step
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
/* with -mbulk-memory these become single instructions */
void *memset(void *d, int c, size_t n) { return __builtin_memset(d, c, n); }
void *memcpy(void *d, const void *s, size_t n) { return __builtin_memcpy(d, s, n); }
int memcmp(const void *a, const void *b, size_t n) { const unsigned char *x = a, *y = b; for (; n--; x++, y++) if (*x != *y) return *x - *y; return 0; }
void ngm_heap_reset(void) { heap_top = 0; }
#endif

static real *ralloc(size_t n) { return (real *)calloc(n ? n : 1, sizeof(real)); }

/* ------------------------------------------------------------------ */
/* configuration                                                       */
/* ------------------------------------------------------------------ */

/* The layers, from the top.  Modern numerics: 25, thin at the top and at the ground like the NGM's.  The lowest is 7 hPa
 * thick, some 55 m, for the air that cools by the ground on a clear night */
static const double layers_modern[25] = { 0.023, 0.025, 0.027, 0.030, 0.033, 0.037, 0.041, 0.045, 0.051, 0.056, 0.063, 0.069, 0.069,
                                          0.063, 0.056, 0.051, 0.045, 0.041, 0.037, 0.033, 0.030, 0.027, 0.025, 0.016, 0.007 };
/* the 24 that it had before, in the last days of December 2026, with one layer in place of the lowest two */
static const double layers_24[24] = { 0.023, 0.025, 0.027, 0.030, 0.033, 0.037, 0.041, 0.045, 0.051, 0.056, 0.063, 0.069,
                                      0.069, 0.063, 0.056, 0.051, 0.045, 0.041, 0.037, 0.033, 0.030, 0.027, 0.025, 0.023 };
/* and the 16, half as thick again, that it had until then */
static const double layers_2026[16] = { 0.035, 0.040, 0.046, 0.054, 0.063, 0.074, 0.087, 0.101,
                                        0.101, 0.087, 0.074, 0.063, 0.054, 0.046, 0.040, 0.035 };
/* Original numerics: the operational NGM's own layers, read from figure 2 of Hoke et al.
 * (1989): 35 hPa at the ground growing to 75 hPa near 450 hPa, 54 hPa at the top. */
static const double layers_ngm[16] = { 0.054, 0.061, 0.066, 0.070, 0.073, 0.074, 0.075, 0.074,
                                       0.072, 0.070, 0.066, 0.061, 0.056, 0.050, 0.043, 0.035 };

static void set_layers(NgmConfig *c, int nz, const double *ds)
{
    c->nz = nz;
    c->sigh[0] = 0.0;
    for (int k = 0; k < nz; k++) c->sigh[k + 1] = c->sigh[k] + ds[k];
    c->sigh[nz] = 1.0;
}

/* the number of layers with the modern numerics, 25, 24 or 16; returns 0 for any other */
int ngm_set_layers(NgmConfig *c, int nz)
{
    if (nz != 25 && nz != 24 && nz != 16) return 0;
    set_layers(c, nz, nz == 25 ? layers_modern : nz == 24 ? layers_24 : layers_2026);
    return 1;
}

void ngm_default_config(NgmConfig *c, int layout)
{
    memset(c, 0, sizeof(*c));
    c->lonc = -105.0;
    c->k4 = 0.004;
    c->smooth_hours = 0.5;
    c->smooth_outer = 0;
    c->rhcrit = 0.95;
    c->rad_every = 3600.0;
    c->hold_mean = 1;
    c->physics = NGM_PHYS_ALL;
    c->year = 1993; c->month = 3; c->day = 13; c->hour = 0.0;

    if (layout == NGM_LAYOUT_1991) {
        /* August 1991 configuration: hemispheric 181.5 km grid + 90.75 km "super C" grid */
        c->dx0 = 181509.28;
        c->ipole = 72; c->jpole = 72;
        c->ngrids = 2;
        c->gs[0] = (NgmGridSpec){ 145, 145, -1, 0, 0 };
        c->gs[1] = (NgmGridSpec){ 149, 115, 0, 39, 17 };
    } else if (layout == NGM_LAYOUT_FINE || layout == NGM_LAYOUT_2026) {
        /* this project's own, with every grid twice as fine as in 1985: A (181.5 km, hemispheric), B (90.75 km) and
         * C (45.4 km).  At first B was the inner grid of 1991, and C filled the one of 1985 but for its edges */
        c->dx0 = 181509.28;
        c->ipole = 72; c->jpole = 72;
        c->ngrids = 3;
        c->gs[0] = (NgmGridSpec){ 145, 145, -1, 0, 0 };
        c->gs[1] = (NgmGridSpec){ 149, 115, 0, 39, 17 };
        c->gs[2] = (NgmGridSpec){ 149, 145, 1, 37, 17 };
        if (layout == NGM_LAYOUT_FINE) {
            /* C ends at the pole now, and B well beyond it.  With the edges of both on the steep coast of northern
             * Greenland, and so close together that one grid's boundary rows were the next one's, the pressure there
             * fell by 5 to 10 hPa too much in two days */
            c->gs[1].ny = 131;
            c->gs[2] = (NgmGridSpec){ 273, 205, 1, 6, 8 };
        }
    } else if (layout == NGM_LAYOUT_WIDE || layout == NGM_LAYOUT_WIDE + 1) {
        /* and the same without the wall at the equator */
        c->south = 18;
        c->dx0 = 181509.28;
        c->ipole = 93; c->jpole = 93;
        c->ngrids = layout == NGM_LAYOUT_WIDE ? 3 : 2;
        c->gs[0] = (NgmGridSpec){ 187, 187, -1, 0, 0 };
        c->gs[1] = (NgmGridSpec){ 149, 131, 0, 60, 38 };
        c->gs[2] = (NgmGridSpec){ 273, 205, 1, 6, 8 };
    } else {
        /* 1985-1991 configuration: A (363 km, hemispheric), B (181.5 km), C (90.75 km) */
        c->dx0 = 363018.56;
        c->ipole = 36; c->jpole = 36;
        c->ngrids = layout < 0 ? 1 : (layout > 2 ? 3 : layout + 1);
        c->gs[0] = (NgmGridSpec){ 73, 73, -1, 0, 0 };
        c->gs[1] = (NgmGridSpec){ 57, 63, 0, 24, 9 };
        c->gs[2] = (NgmGridSpec){ 85, 83, 1, 7, 5 };
    }
    ngm_set_numerics(c, NGM_NUM_MODERN);
}

/* Choose the numerics, with the time step, the layers and the physics that go with them.  The original
 * scheme is stable up to c dt/dx = 0.71, and the NGM ran it at 300, 150 and 75 s on grids A, B and C of
 * 1985 (Hoke et al. 1989).  The modern one takes steps up to about 880 s there (see ngm_rk_step).  South of the
 * equator a grid length on the map stands for less and less, and an outermost grid that goes on there needs steps
 * half as long. */
void ngm_set_numerics(NgmConfig *c, int numerics)
{
    c->numerics = numerics == NGM_NUM_ORIGINAL ? NGM_NUM_ORIGINAL : NGM_NUM_MODERN;
    if (c->numerics == NGM_NUM_ORIGINAL) set_layers(c, 16, layers_ngm);
    else set_layers(c, 25, layers_modern);
    const double scale = c->dx0 / 363018.56;
    c->dt0 = (c->numerics == NGM_NUM_ORIGINAL ? 300.0 : 800.0) * scale;
    if (c->numerics == NGM_NUM_ORIGINAL) c->south = 0;
    if (c->south > 0) c->dt0 *= 0.5;
    c->package = c->numerics == NGM_NUM_ORIGINAL ? NGM_PKG_ORIGINAL : NGM_PKG_MODERN;
    c->terrain = c->numerics == NGM_NUM_ORIGINAL ? NGM_TERRAIN_SMOOTH : NGM_TERRAIN_MEAN;
    c->quiet = c->numerics == NGM_NUM_ORIGINAL ? 0.0 : 21600.0;
    c->learned = c->numerics != NGM_NUM_ORIGINAL;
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

/* weight given to the parent's value in each row of a nest's boundary band, from the edge inwards */
static const double wrel[NGM_NBAND] = { 1.0, 1.0, 0.50, 0.30, 0.17, 0.08, 0.03 };

/* Points beyond the equator take their values from the mirror point in the northern
 * hemisphere (the NGM's equatorial symmetry condition): zonal wind and the scalars are
 * even about the equator, meridional wind is odd.  A ghost point lying a distance d
 * outside the equator is filled from the point max(d, 1.5 gridlengths) inside it, so
 * that the interpolation never reads another ghost point; the odd component is scaled
 * to keep it linear through zero at the equator.
 *
 * An outermost grid that goes on beyond the equator has no mirror points, and what lies beyond its edge
 * comes from ngm_edge.c. */
static void setup_equator(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, n2 = nx * ny;
    const double south = M->cfg.south * NGM_D2R, re = M->re, lim = re * cos(south) / (1 - sin(south)) + 1e-9 * g->dx;
    g->isghost = (unsigned char *)calloc(n2, 1);
    int n = 0;
    for (int ij = 0; ij < n2; ij++) {
        double x = g->x0 + (ij % nx) * g->dx, y = g->y0 + (ij / nx) * g->dx;
        if (sqrt(x * x + y * y) > lim) { g->isghost[ij] = 1; n++; }
    }
    g->nghost = n;
    /* a belt of extra second-order smoothing next to the wall, or the edge */
    g->sponge = ralloc(n2);
    for (int ij = 0; ij < n2; ij++) {
        double lat = g->lat[ij] + M->cfg.south;
        if (lat < 12.0) g->sponge[ij] = lat <= 0 ? 1.0 : 0.5 * (1.0 + cos(NGM_PI * lat / 12.0));
    }
    if (M->cfg.south > 0) return;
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

/* The rows of a nest that its parent has a say in: those that it prescribes first, and in each part first the points
 * that lie on a point of the parent, then those half way between two of them along x, along y, and between four. */
static void setup_band(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz, pnx = M->g[g->parent].nx;
    int n = 0;
    for (int pass = 0; pass < 2; pass++) {
        n = 0;
        for (int part = 0; part < 8; part++) {
            for (int j = part / 2 % 2; j < ny; j += 2)
                for (int i = part % 2; i < nx; i += 2) {
                    int d = i;
                    if (j < d) d = j;
                    if (nx - 1 - i < d) d = nx - 1 - i;
                    if (ny - 1 - j < d) d = ny - 1 - j;
                    if (d >= NGM_NBAND || (d >= NGM_NSPEC) != part / 4) continue;
                    if (pass) {
                        g->bidx[n] = j * nx + i;
                        g->bpar[n] = (g->pj0 + j / 2) * pnx + g->pi0 + i / 2;
                        g->bw[n] = wrel[d];
                    }
                    n++;
                }
            g->bend[part] = n;
        }
        if (!pass) {
            g->bidx = (int *)malloc(sizeof(int) * n);
            g->bpar = (int *)malloc(sizeof(int) * n);
            g->bw = ralloc(n);
        }
    }
    g->nspec = g->bend[3];
    g->nband = n;
    g->bold = ralloc((size_t)n * (1 + M->nf * nz));
    g->bnew = ralloc((size_t)n * (1 + M->nf * nz));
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
    M->nf = c->numerics == NGM_NUM_MODERN && c->package == NGM_PKG_MODERN ? 5 : 4;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const NgmGridSpec *s = &c->gs[gi];
        g->id = gi; g->parent = s->parent;
        g->nx = s->nx; g->ny = s->ny; g->pi0 = s->pi0; g->pj0 = s->pj0;
        if (s->parent < 0) {
            g->dx = c->dx0; g->dt = c->dt0; g->steps = 1;
            g->x0 = -c->ipole * c->dx0; g->y0 = -c->jpole * c->dx0;
        } else {
            NgmGrid *p = &M->g[s->parent];
            g->steps = c->south > 0 && p->parent < 0 ? 1 : 2;
            g->dx = 0.5 * p->dx; g->dt = p->dt / g->steps;
            /* the NGM put its coarse points at the centres of the fine grid's squares (ngm_lw.c) */
            const double off = c->numerics == NGM_NUM_ORIGINAL ? 0.25 : 0.0;
            g->x0 = p->x0 + (s->pi0 - off) * p->dx; g->y0 = p->y0 + (s->pj0 - off) * p->dx;
            p->child[p->nchild++] = gi;
        }
        /* the steps of a grid within a nest are shorter than its physics needs, and so are those of an outermost grid that goes
         * on beyond the equator: call it every second one */
        g->dtp = g->dt * (c->numerics == NGM_NUM_MODERN && (s->parent < 0 ? c->south > 0 : c->gs[s->parent].parent >= 0) ? 2.0 : 1.0);
        size_t n2 = (size_t)g->nx * g->ny, n3 = n2 * nz;
        real **a2[] = { &g->lat, &g->lon, &g->mapf, &g->rmap, &g->map2, &g->cor, &g->dmdx, &g->dmdy,
                        &g->phis, &g->land, &g->z0, &g->tg, &g->tdeep, &g->alb, &g->wet, &g->ice,
                        &g->ps, &g->ps0, &g->dps, &g->sk, &g->s1, &g->phps, &g->w1, &g->w2,
                        &g->prec, &g->precc, &g->frozen[0], &g->frozen[1], &g->frozen[2],
                        &g->cldfrac, &g->shf, &g->lhf, &g->swe, &g->tsnow, &g->ts1, &g->ts2, &g->soilw };
        for (size_t i = 0; i < sizeof(a2) / sizeof(a2[0]); i++) *a2[i] = ralloc(n2);
        real **a3[] = { &g->u, &g->v, &g->th, &g->q, &g->q0, &g->thvp, &g->phip };
        for (size_t i = 0; i < sizeof(a3) / sizeof(a3[0]); i++) *a3[i] = ralloc(n3);
        if (c->package == NGM_PKG_ORIGINAL) { g->radh = ralloc(n3); g->swnet = ralloc(n2); g->lwdn = ralloc(n2); }
        g->wf = ralloc(n2 * (nz + 1));
        if (M->nf > 4) { g->qi = ralloc(n3); g->sdot = (float *)calloc(n3 + n2, sizeof(float)); }
        if (c->package == NGM_PKG_MODERN) { g->hills = (float *)calloc(n2, sizeof(float)); g->open = (float *)calloc(n2, sizeof(float)); }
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
    else ngm_rk_setup(M);
    if (c->package == NGM_PKG_MODERN) ngm_phys_setup(M);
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
                      g->phps, g->w1, g->w2, g->prec, g->precc, g->frozen[0], g->frozen[1], g->frozen[2],
                      g->cldfrac, g->shf, g->lhf, g->swe, g->tsnow, g->ts1, g->ts2, g->soilw,
                      g->u, g->v, g->th, g->q, g->qi, g->q0, g->thvp, g->phip, g->wf, g->radh, g->swnet, g->lwdn, g->gwx, g->gwy, g->gex, g->gey, g->godd, g->sponge, g->bw, g->bold, g->bnew };
        for (size_t i = 0; i < sizeof(a) / sizeof(a[0]); i++) free(a[i]);
        free(g->gidx); free(g->gsrc); free(g->isghost); free(g->lacks); free(g->bidx); free(g->bpar); free(g->covered);
        float *f[] = { g->fm, g->fm2, g->fcor, g->fmx, g->fmy, g->fsun, g->fsunc, g->fsuns, g->hills, g->open, g->sdot };
        for (size_t i = 0; i < sizeof(f) / sizeof(f[0]); i++) free(f[i]);
        free(g->col);
        if (g->ud) ngm_lw_free(g);
    }
    ngm_rk_free(M);
    ngm_assim_free(M);
    ngm_quiet_free(M);
    ngm_edge_free(M);
    ngm_follow_free(M);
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
    if (M->cfg.south > 0) {
        real *x[4] = { g->u, g->v, g->th, g->q };
        for (int c = 0; M->edge && c < 1 + 4 * nz; c++) {
            const int *at;
            const float *from;
            const int m = ngm_edge_row(M, c, &at, &from);
            real *to = c ? x[(c - 1) % 4] + (size_t)((c - 1) / 4) * n2 : g->ps;
            for (int i = 0; i < m; i++) to[at[i]] = from[i];
        }
        if (g->qi) for (size_t i = 0; i < (size_t)n2 * nz; i++) if (g->isghost[i % n2]) g->qi[i] = 0;
        return;
    }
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
            if (g->qi) {
                real *c = g->qi + (size_t)k * n2;
                c[d] = w00 * c[s] + w10 * c[s + 1] + w01 * c[s + nx] + w11 * c[s + nx + 1];
            }
        }
    }
}

/* give a surface field on the outermost grid the same equatorial symmetry as the flow */
void ngm_equator_fill(NgmGrid *g, real *f)
{
    if (g->ud) { ngm_lw_equator_fill(g, f); return; }
    if (!g->gsrc) return;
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

static inline double from_parent(const real *p, int pnx, int hx, int hy)
{
    if (!hx && !hy) return *p;
    if (hx && !hy) return cub4(p, 1);
    if (!hx && hy) return cub4(p, pnx);
    double a = cub4(p - pnx, 1), b = cub4(p, 1), c = cub4(p + pnx, 1), d = cub4(p + 2 * pnx, 1);
    return (9.0 * (b + c) - (a + d)) * (1.0 / 16.0);
}

/* sample the parent's current state at the nest's boundary band: dst holds one row of numbers for surface pressure, and
 * then one for each field of each layer */
static void band_fetch(NgmModel *M, NgmGrid *g, real *dst)
{
    NgmGrid *p = &M->g[g->parent];
    const int nf = M->nf, nb = g->nband, pnx = p->nx, rows = 1 + nf * M->nz, *at = g->bpar, *end = g->bend;
    const size_t pn2 = (size_t)p->nx * p->ny;
    const real *x[5] = { p->u, p->v, p->th, p->q, p->qi };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int c = 0; c < rows; c++) {
        const real *P = c ? x[(c - 1) % nf] + (c - 1) / nf * pn2 : p->ps;
        real *o = dst + (size_t)c * nb;
        for (int part = 0, m = 0; part < 8; part++) for (; m < end[part]; m++) o[m] = from_parent(P + at[m], pnx, part % 2, part / 2 % 2);
        if (c && (c - 1) % nf > 2) for (int m = 0; m < nb; m++) o[m] = o[m] > 0 ? o[m] : 0;       /* no less than no moisture */
    }
}

/* the outer rows of a nest are its parent's, and the next ones are drawn towards them */
static void nest_bc(NgmModel *M, NgmGrid *g, double frac, int relax)
{
    const int nf = M->nf, nb = g->nband, n = relax ? nb : g->nspec, rows = 1 + nf * M->nz, *at = g->bidx;
    const size_t n2 = (size_t)g->nx * g->ny;
    real *x[5] = { g->u, g->v, g->th, g->q, g->qi };
    const double tau = (g->bsub + frac) / g->steps;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int c = 0; c < rows; c++) {
        real *v = c ? x[(c - 1) % nf] + (c - 1) / nf * n2 : g->ps;
        const real *a = g->bold + (size_t)c * nb, *b = g->bnew + (size_t)c * nb, *w = g->bw;
        for (int m = 0; m < n; m++) v[at[m]] += w[m] * (a[m] + tau * (b[m] - a[m]) - v[at[m]]);
    }
}

/* nest -> parent: full-weighting average of the nine fine points around each coincident point */
static inline double restrict9(const real *f, int nx)
{
    return 0.25 * f[0] + 0.125 * (f[-1] + f[1] + f[-nx] + f[nx]) +
           0.0625 * (f[-nx - 1] + f[-nx + 1] + f[nx - 1] + f[nx + 1]);
}

static void average_down(const NgmGrid *g, const real *f, const NgmGrid *p, real *to)
{
    for (int j = NGM_NFB; j <= g->ny - 1 - NGM_NFB; j += 2) {
        const real *x = f + (size_t)j * g->nx;
        real *y = to + (size_t)(g->pj0 + j / 2) * p->nx + g->pi0;
        for (int i = NGM_NFB; i <= g->nx - 1 - NGM_NFB; i += 2) y[i / 2] = restrict9(x + i, g->nx);
    }
}

static void feedback(NgmModel *M, NgmGrid *g)
{
    NgmGrid *p = &M->g[g->parent];
    const int nf = M->nf, rows = 2 + nf * M->nz;
    const size_t n2 = (size_t)g->nx * g->ny, pn2 = (size_t)p->nx * p->ny;
    const real *x[5] = { g->u, g->v, g->th, g->q, g->qi };
    real *y[5] = { p->u, p->v, p->th, p->q, p->qi };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int c = 0; c < rows; c++) {
        if (c < 2) average_down(g, c ? g->tg : g->ps, p, c ? p->tg : p->ps);
        else average_down(g, x[(c - 2) % nf] + (c - 2) / nf * n2, p, y[(c - 2) % nf] + (c - 2) / nf * pn2);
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
                    const size_t pij = (size_t)(g->pj0 + j / 2) * p->nx + g->pi0 + i / 2;
                    double pv = from_parent(p->phis + pij, p->nx, i & 1, j & 1);
                    g->phis[ij] += w * (pv - g->phis[ij]);
                    pv = from_parent(p->land + pij, p->nx, i & 1, j & 1);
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
        memcpy(g->bnew, g->bold, sizeof(real) * (size_t)g->nband * (1 + M->nf * M->nz));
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

/* the change of surface pressure, into dps, and sigma-dot times surface pressure at the interfaces, into wf */
void ngm_vertical_motion(NgmModel *M, NgmGrid *g)
{
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    const double c1 = (2.0 / 3.0) / g->dx, c2 = (1.0 / 12.0) / g->dx;
    real *us = g->w1, *vs = g->w2, *wf = g->wf;
    memset(wf, 0, sizeof(real) * n2 * (nz + 1));
    for (int k = 0; k < nz; k++) {
        const real *u = g->u + k * n2, *v = g->v + k * n2;
        for (size_t ij = 0; ij < n2; ij++) {
            const double f = g->ps[ij] * g->rmap[ij];
            us[ij] = f * u[ij];
            vs[ij] = f * v[ij];
        }
        for (int j = 2; j < ny - 2; j++)
            for (int i = 2; i < nx - 2; i++) {
                const size_t ij = (size_t)j * nx + i;
                const real *w = wf + k * n2 + ij;
                wf[(k + 1) * n2 + ij] = w[0] + g->map2[ij] * (DX4(us) + DY4(vs)) * M->dsig[k];      /* mass divergence so far */
            }
    }
    for (size_t ij = 0; ij < n2; ij++) {
        const double s = wf[nz * n2 + ij];
        g->dps[ij] = -s;
        for (int k = 1; k <= nz; k++) wf[k * n2 + ij] = k < nz ? M->sigh[k] * s - wf[k * n2 + ij] : 0.0;
    }
}

static void step_grid(NgmModel *M, NgmGrid *g)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    const int both = g->dtp > 1.5 * g->dt;        /* the physics takes two steps at once */
    const int second = g->parent < 0 ? M->nstep & 1 : g->bsub;
    if (M->cfg.package == NGM_PKG_ORIGINAL && (!both || !second)) {
        /* its convection works with the moisture that gathers from one call to the next */
        memcpy(g->ps0, g->ps, sizeof(real) * n2);
        memcpy(g->q0, g->q, sizeof(real) * n2 * M->nz);
    }
    ngm_rk_step(M, g);
    if (M->cfg.physics && (!both || second)) {
        if (g->qi) ngm_drift(M, g);
        ngm_physics(M, g);
        ngm_learned_add(M, g);
    }
    if (M->inc) ngm_feed_in(M, g, g->dt);
    if (g->parent < 0) { ngm_edge_draw(M); equator_bc(M, g); }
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
        for (int sub = 0; sub < ch->steps; sub++) {
            ch->bsub = sub;
            advance(M, g->child[c]);
        }
        feedback(M, ch);
    }
    if (g->parent < 0 && g->nchild) equator_bc(M, g);
}

/* The mean pressure on the ground of the hemisphere, or of its part north of a latitude.  With an equator that no air can cross
 * it has to stay as it is, but the modern numerics let some 0.2 hPa a day slip away. */
static double mean_pressure(const NgmGrid *g, double north)
{
    double sum = 0, area = 0;
    for (int j = 2; j < g->ny - 2; j++)
        for (int i = 2; i < g->nx - 2; i++) {
            const size_t ij = (size_t)j * g->nx + i;
            if (g->isghost[ij] || g->lat[ij] < north) continue;
            sum += g->ps[ij] / g->map2[ij];
            area += 1.0 / g->map2[ij];
        }
    return sum / area;
}

/* The tropics as a whole.
 *
 * With a wall at the equator no air crosses it, while much of the heat of the real tropics does, in air that has risen in the
 * thunderstorms on the other side.  Left alone, the model's air high up over the tropics cooled by 2 C in two days.  More
 * air flowed in above it, and so the pressure rose there, by 1.5 hPa, and fell farther north.  So once every hour the mean
 * pressure of the tropics, and the mean temperature and moisture of each of their layers, go back by a sixth of the way to
 * what they were at the start.  Every place gets the same correction, and a hurricane goes its way as before.  NMC did the
 * like with the temperature of the whole hemisphere (see ngm_hold_mean).  An outermost grid that goes on beyond the equator is
 * held in the same way. */
static double tropical(const NgmGrid *g, size_t ij)     /* 1 south of 15N, 0 north of 30N */
{
    const double lat = fabs(g->lat[ij]);
    return lat < 15 ? 1 : (lat < 30 ? 0.5 + 0.5 * cos((lat - 15) / 15 * NGM_PI) : 0);
}

static void tropical_means(const NgmModel *M, double *mean)
{
    const NgmGrid *g = &M->g[0];
    const size_t n2 = (size_t)g->nx * g->ny;
    const int nz = M->nz;
    double area = 0;
    for (int m = 0; m < 1 + 2 * nz; m++) mean[m] = 0;
    for (int j = 2; j < g->ny - 2; j++)
        for (int i = 2; i < g->nx - 2; i++) {
            const size_t ij = (size_t)j * g->nx + i;
            const double w = g->isghost[ij] ? 0 : tropical(g, ij) / g->map2[ij];
            if (w <= 0) continue;
            const double sk = pow(g->ps[ij] / NGM_P0, NGM_KAPPA);
            area += w;
            mean[0] += w * g->ps[ij];
            for (int k = 0; k < nz; k++) {
                mean[1 + k] += w * g->th[k * n2 + ij] * sk;     /* the temperature, but for a factor of the layer */
                mean[1 + nz + k] += w * g->q[k * n2 + ij];
            }
        }
    for (int m = 0; m < 1 + 2 * nz; m++) mean[m] /= area;
}

static void hold_tropics(NgmModel *M)
{
    const int nz = M->nz;
    double now[1 + 2 * NGM_NZMAX];
    tropical_means(M, now);
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) {
            const double w = tropical(g, ij) / 6;
            if (w <= 0) continue;
            const double was = pow(g->ps[ij] / NGM_P0, NGM_KAPPA);
            g->ps[ij] += w * (M->tropics[0] - now[0]);
            const double is = pow(g->ps[ij] / NGM_P0, NGM_KAPPA);
            for (int k = 0; k < nz; k++) {
                real *th = g->th + k * n2 + ij, *q = g->q + k * n2 + ij;
                *th = (*th * was + w * (M->tropics[1 + k] - now[1 + k])) / is;
                *q = fmax(*q + w * (M->tropics[1 + nz + k] - now[1 + nz + k]), 0);
            }
        }
    }
}

/* Where there is no wall, air does flow from one hemisphere to the other, but the mean pressure north of this latitude changes by
 * only a few tenths of a hPa in two days (ERA5).  It is held as it was at the start. */
#define NORTH 15.0

static void plain_step(NgmModel *M)
{
    const int steady = M->cfg.hold_mean && (M->cfg.physics & NGM_PHYS_RADIATION);
    const int hold = steady && M->cfg.package == NGM_PKG_ORIGINAL, tropics = steady && M->cfg.package == NGM_PKG_MODERN;
    if (hold && M->nstep == 0) ngm_hold_mean(M);      /* note the mean at the start */
    if (tropics && M->nstep == 0) tropical_means(M, M->tropics);
    if (M->cfg.numerics == NGM_NUM_ORIGINAL) ngm_lw_step(M);
    else {
        const double north = M->cfg.south > 0 ? NORTH : -90, hourly = 3600.0 / M->g[0].dt;     /* steps in an hour */
        const double before = mean_pressure(&M->g[0], north);
        if (M->nstep == 0) M->mass = before;
        ngm_edge_tide(M);
        advance(M, 0);
        if (tropics && floor((M->nstep + 1) / hourly + 1e-6) > floor(M->nstep / hourly + 1e-6)) hold_tropics(M);
        const double now = mean_pressure(&M->g[0], north), lost = M->cfg.south > 0 ? M->mass - now : before - now;
        for (int gi = 0; gi < M->ngrids; gi++) {
            NgmGrid *g = &M->g[gi];
            if (M->cfg.south > 0) for (int ij = 0; ij < g->nx * g->ny; ij++) g->ps[ij] += lost * fmin(fmax((g->lat[ij] - north) / 10 + 0.5, 0), 1);
            else for (int ij = 0; ij < g->nx * g->ny; ij++) g->ps[ij] += lost;
        }
    }
#ifndef NGM_WASM
    ngm_follow_step(M);
#endif
    M->time += M->g[0].dt;
    M->nstep++;
    if (hold) ngm_hold_mean(M);
    /* stability watchdog */
    for (int gi = 0; gi < M->ngrids; gi++) {
        const NgmGrid *g = &M->g[gi];
        const int n2 = g->nx * g->ny;
        for (int ij = 0; ij < n2; ij += 7)
            if (!(g->ps[ij] > 2.0e4 && g->ps[ij] < 1.2e5)) { M->blown = 1; break; }
    }
}

void ngm_step(NgmModel *M)
{
    if (M->unsettled) { M->unsettled = 0; ngm_quiet_begin(M); }
    if (M->quiet) ngm_quiet_step(M, plain_step);
    else plain_step(M);
}

double ngm_qsat(double T, double p)
{
    double es = 611.2 * exp(17.67 * (T - 273.15) / (T - 29.65));
    if (es > 0.5 * p) es = 0.5 * p;
    return NGM_EPS * es / (p - (1.0 - NGM_EPS) * es);
}
