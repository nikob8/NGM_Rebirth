/*
 * ngm_rk.c - the modern numerics: fourth-order centred differences in the horizontal, third-order upstream ones
 * in the vertical, three-stage Runge-Kutta steps, and a fourth-order filter once per step.
 *
 * Every stage first carries pressure, temperature and moisture on, and then pushes the wind with the pressure
 * force of a mix of their values before and after ("forward-backward").  That keeps gravity waves, which limit
 * the step, stable with steps longer than a common four-stage scheme allows, for three quarters of its work.
 * The scheme is the FB-RK(3,2) of Lilly et al. (2023), with a mix of our own that suits the winds and the map.
 *
 * The state between steps is kept in double precision, like everything else in the model.  Inside a step
 * the wind, temperature and moisture are in single precision, which is more than the scheme can use and
 * lets the processor work on twice as many points at a time.  Surface pressure stays in double precision.
 *
 * Both halves of a stage go through the grid in strips of a few rows, and through a strip from the ground up,
 * so that what one layer leaves for the next is still in the processor's cache.
 */
#include "ngm.h"

#ifdef _OPENMP
#ifdef NGM_WASM
int omp_get_max_threads(void), omp_get_thread_num(void);        /* ngm_threads.c */
#else
#include <omp.h>
#endif
#define THREADS omp_get_max_threads()
#define THREAD  omp_get_thread_num()
#else
#define THREADS 1
#define THREAD  0
#endif

/* the rows of one field never overlap those of another: tell the compiler, so that it can use its vectors */
#if defined(__clang__)
#define ROW _Pragma("clang loop vectorize(assume_safety)")
#elif defined(__GNUC__)
#define ROW _Pragma("GCC ivdep")
#else
#define ROW
#endif

#define STRIP 16      /* rows done together */

/* one stage of a step: u, v, potential temperature and moisture [nz*ny*nx], and surface pressure */
typedef struct { float *x[4]; real *ps; } Stage;

struct NgmWork {
    Stage s[3];
    float *sk, *tr0, *tr1, *php;                /* functions of surface pressure, [ny*nx] */
    real *ph, *lnp, *s1;
    float *strip;                               /* scratch of one strip, for each thread  */
    size_t nstrip;
    void *all;
};

static void *cut(char **p, size_t bytes)
{
    void *q = *p;
    *p += (bytes + 63) & ~(size_t)63;
    return q;
}

/* the map in single precision, and work space for the largest grid: the grids are stepped one at a time and share it */
void ngm_rk_setup(NgmModel *M)
{
    size_t n2 = 0, nx = 0;
    const size_t nz = M->nz;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n = (size_t)g->nx * g->ny;
        float **to[] = { &g->fm, &g->fm2, &g->fcor, &g->fmx, &g->fmy };
        const real *from[] = { g->mapf, g->map2, g->cor, g->dmdx, g->dmdy };
        for (int f = 0; f < 5; f++) {
            float *x = *to[f] = (float *)calloc(n, sizeof(float));
            for (size_t ij = 0; ij < n; ij++) x[ij] = (float)from[f][ij];
        }
        if (n > n2) n2 = n;
        if ((size_t)g->nx > nx) nx = g->nx;
    }
    struct NgmWork *W = M->work = (struct NgmWork *)calloc(1, sizeof *W);
    const size_t f3 = n2 * nz * sizeof(float) + 64, f2 = n2 * sizeof(float) + 64, d2 = n2 * sizeof(real) + 64;
    W->nstrip = (nz * STRIP + 8 * (STRIP + 4)) * nx + 1024;
    char *p = (char *)(W->all = calloc(1, 12 * f3 + 4 * f2 + 6 * d2 + THREADS * W->nstrip * sizeof(float) + 4096));
    p += 64 - ((size_t)p & 63);
    for (int s = 0; s < 3; s++) {
        for (int f = 0; f < 4; f++) W->s[s].x[f] = (float *)cut(&p, f3);
        W->s[s].ps = (real *)cut(&p, d2);
    }
    W->sk = (float *)cut(&p, f2); W->tr0 = (float *)cut(&p, f2); W->tr1 = (float *)cut(&p, f2);
    W->php = (float *)cut(&p, f2);
    W->ph = (real *)cut(&p, d2); W->lnp = (real *)cut(&p, d2); W->s1 = (real *)cut(&p, d2);
    W->strip = (float *)p;
}

void ngm_rk_free(NgmModel *M)
{
    if (!M->work) return;
    free(M->work->all);
    free(M->work);
}

/* the reference atmosphere and other functions of the surface pressure */
static void columns(const NgmModel *M, const NgmGrid *g, const real *ps)
{
    struct NgmWork *W = M->work;
    const int nx = g->nx;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < g->ny; j++) {
        const size_t o = (size_t)j * nx;
        const real *p = ps + o, *phis = g->phis + o;
        float *sk = W->sk + o, *tr0 = W->tr0 + o, *tr1 = W->tr1 + o, *php = W->php + o;
        ROW for (int i = 0; i < nx; i++) {
            const double l = near_log(p[i] * (1.0 / NGM_P0)), k = near_exp(NGM_KAPPA * l), s = near_exp(NGM_GAM1 * l), r = 1.0 / k;
            sk[i] = (float)k;
            /* the reference temperature over the Exner function, which the layers take off their own */
            tr0[i] = (float)(NGM_TREF_B * r);
            tr1[i] = (float)(NGM_TREF_A * s * r);
            /* surface geopotential relative to the reference atmosphere */
            php[i] = (float)(phis[i] + NGM_RD * NGM_TREF_B * l - (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - s));
        }
    }
}

#define W1 (2.0f / 3.0f)
#define W2 (1.0f / 12.0f)
#define DX(f) (W1 * ((f)[i + 1] - (f)[i - 1]) - W2 * ((f)[i + 2] - (f)[i - 2]))
#define DY(f) (W1 * ((f)[i + nx] - (f)[i - nx]) - W2 * ((f)[i + 2 * nx] - (f)[i - 2 * nx]))

/* The first half of a stage, rows ja to jb - 1 of: out = start + dt * (all but the pressure force, at in).
 *
 * In the vertical, half of the difference across an interface counts for the layer above it and half for the one below,
 * as in a centred scheme.  For the layer that the air flows into, a sixth of the third difference around the interface
 * is taken off.  That makes the scheme third-order and lets it lean upstream, which keeps it smooth.  The interfaces next
 * to the top and to the ground have no room for a third difference.  Centred differences would run away there under
 * steady ascent or descent, so these two lean fully upstream.
 *
 * To lean upstream is to smooth, and air that is merely layered as usual should not be smoothed.  So with the potential
 * temperature all this acts on the departure from the reference atmosphere only. */
static void carry(const NgmModel *M, const NgmGrid *g, const Stage *start, const Stage *in, const Stage *out,
                  double dt, int ja, int jb, float *room)
{
    const int nx = g->nx, nz = M->nz, rows = jb - ja, n = rows * nx, wide = (rows + 4) * nx;
    const size_t n2 = (size_t)nx * g->ny, o = (size_t)ja * nx, lo = o - 2 * nx;      /* lo: two rows further out */
    const float rdx = (float)(1.0 / g->dx), adt = (float)dt;
    float *div = room, *sum = div + (size_t)nz * n, *top = sum + n, *bot = top + n, *us = bot + n, *vs = us + wide, *pm = vs + wide;
    float *a = pm + wide, *b = a + nx, *a3 = b + nx, *b3 = a3 + nx, *mu = b3 + nx, *mv = mu + nx, *fs = mv + nx;

    {
        const real *p = in->ps + lo, *rm = g->rmap + lo;
        ROW for (int i = 0; i < wide; i++) pm[i] = (float)(p[i] * rm[i]);
    }
    /* mass divergence in each layer, and its sum over the column */
    memset(sum, 0, sizeof(float) * n);
    for (int k = 0; k < nz; k++) {
        const float *u = in->x[0] + k * n2 + lo, *v = in->x[1] + k * n2 + lo, ds = (float)M->dsig[k];
        ROW for (int i = 0; i < wide; i++) { us[i] = pm[i] * u[i]; vs[i] = pm[i] * v[i]; }
        for (int j = 0; j < rows; j++) {
            const float *m2 = g->fm2 + o + j * nx, *x = us + (j + 2) * nx, *y = vs + (j + 2) * nx;
            float *d = div + (size_t)k * n + j * nx, *s = sum + j * nx;
            ROW for (int i = 2; i < nx - 2; i++) {
                d[i] = m2[i] * rdx * (DX(x) + DY(y));
                s[i] += ds * d[i];
            }
        }
    }
    for (int j = 0; j < rows; j++) {
        const real *p0 = start->ps + o + j * nx;
        const float *s = sum + j * nx;
        real *p = out->ps + o + j * nx;
        ROW for (int i = 2; i < nx - 2; i++) p[i] = p0[i] - dt * s[i];
    }

    memset(bot, 0, sizeof(float) * n);
    for (int k = nz - 1; k >= 0; k--) {
        const size_t ok = k * n2;
        /* sigma-dot (times surface pressure) at the top of the layer */
        if (k) {
            const float ds = (float)M->dsig[k], *d = div + (size_t)k * n;
            ROW for (int i = 0; i < n; i++) top[i] = bot[i] + ds * (d[i] - sum[i]);
        } else memset(top, 0, sizeof(float) * n);
        if (g->sdot && dt > 0.9 * g->dt) memcpy(g->sdot + ok + o, top, sizeof(float) * n);     /* the last stage: for ngm_moist.c */

        const float rds = (float)(0.5 / M->dsig[k]);
        /* are there two layers on either side of the interface above, and of the one below? */
        const float ct = k >= 2 && k <= nz - 2, cb = k >= 1 && k <= nz - 3;
        const long up = k > 0 ? -(long)n2 : 0, dn = k < nz - 1 ? (long)n2 : 0, up2 = k > 1 ? 2 * up : up, dn2 = k < nz - 2 ? 2 * dn : dn;
        /* differences and third differences of the reference atmosphere, for the factors tr0 and tr1 */
        float rb[2], rt[2], rb3[2], rt3[2];
        for (int m = 0; m < 2; m++) {
            double r[5];
            for (int l = 0; l < 5; l++) {
                const int kk = k + l - 2 < 0 ? 0 : (k + l - 2 > nz - 1 ? nz - 1 : k + l - 2);
                r[l] = (m ? M->sg1[kk] : 1.0) / M->ck[kk];
            }
            rb[m] = (float)(r[3] - r[2]);
            rt[m] = (float)(r[2] - r[1]);
            rb3[m] = (float)(r[4] - 3 * (r[3] - r[2]) - r[1]);
            rt3[m] = (float)(r[3] - 3 * (r[2] - r[1]) - r[0]);
        }
        for (int j = 0; j < rows; j++) {
            const size_t oj = o + j * nx;
            const float *x[4], *s[4], *u = in->x[0] + ok + oj, *v = in->x[1] + ok + oj, *tr0 = M->work->tr0 + oj, *tr1 = M->work->tr1 + oj;
            const float *m = g->fm + oj, *cor = g->fcor + oj, *mx = g->fmx + oj, *my = g->fmy + oj, *pt = top + j * nx, *pb = bot + j * nx;
            const real *p = in->ps + oj;
            float *z[4];
            for (int f = 0; f < 4; f++) { x[f] = in->x[f] + ok + oj; s[f] = start->x[f] + ok + oj; z[f] = out->x[f] + ok + oj; }
            ROW for (int i = 2; i < nx - 2; i++) {
                const float c = adt * rds / (float)p[i], am = adt * rdx * m[i];
                const float below = c * __builtin_fabsf(pb[i]), above = c * __builtin_fabsf(pt[i]);
                a[i] = c * pb[i] - (1 - cb) * below;
                b[i] = c * pt[i] + (1 - ct) * above;
                a3[i] = cb * (1.0f / 6) * (c * pb[i] - below);
                b3[i] = ct * (1.0f / 6) * (c * pt[i] + above);
                mu[i] = am * u[i];
                mv[i] = am * v[i];
                fs[i] = adt * (cor[i] + u[i] * my[i] - v[i] * mx[i]);
            }
#define ADVECT(f) (mu[i] * DX(f) + mv[i] * DY(f) + a[i] * ((f)[i + dn] - (f)[i]) + b[i] * ((f)[i] - (f)[i + up]) \
                   - a3[i] * ((f)[i + dn2] - 3 * ((f)[i + dn] - (f)[i]) - (f)[i + up]) \
                   - b3[i] * ((f)[i + dn] - 3 * ((f)[i] - (f)[i + up]) - (f)[i + up2]))
            ROW for (int i = 2; i < nx - 2; i++) z[0][i] = s[0][i] + (fs[i] * v[i] - ADVECT(u));
            ROW for (int i = 2; i < nx - 2; i++) z[1][i] = s[1][i] - (fs[i] * u[i] + ADVECT(v));
            ROW for (int i = 2; i < nx - 2; i++) {
                /* what of this is the reference atmosphere's and has to be left out */
                const float c = adt * rds / (float)p[i];
                const float layered = (1 - ct) * c * __builtin_fabsf(pt[i]) * (tr0[i] * rt[0] + tr1[i] * rt[1])
                                      - (1 - cb) * c * __builtin_fabsf(pb[i]) * (tr0[i] * rb[0] + tr1[i] * rb[1])
                                      - a3[i] * (tr0[i] * rb3[0] + tr1[i] * rb3[1]) - b3[i] * (tr0[i] * rt3[0] + tr1[i] * rt3[1]);
                z[2][i] = s[2][i] - (ADVECT(x[2]) - layered);
            }
            ROW for (int i = 2; i < nx - 2; i++) z[3][i] = s[3][i] - ADVECT(x[3]);
        }
        float *swap = top; top = bot; bot = swap;
    }
}

/* The second half, rows ja to jb - 1 of: the winds of out, pushed for a time dt by the pressure force of a mix
 * of the stages s, with the weights w and the surface pressure that columns() was given */
static void push(const NgmModel *M, const NgmGrid *g, const Stage *const s[3], const double w[3], const Stage *out,
                 double dt, int ja, int jb, float *room)
{
    const struct NgmWork *W = M->work;
    const int nx = g->nx, nz = M->nz, rows = jb - ja, n = rows * nx, wide = (rows + 4) * nx;
    const size_t n2 = (size_t)nx * g->ny, o = (size_t)ja * nx, lo = o - 2 * nx;
    const float rdx = (float)(1.0 / g->dx), adt = (float)dt, w0 = (float)w[0], w1 = (float)w[1], w2 = (float)w[2];
    const float *sk = W->sk + lo, *tr0 = W->tr0 + lo, *tr1 = W->tr1 + lo, *php = W->php + lo;
    float *skx = room, *sky = skx + n, *tv = sky + n, *tvb = tv + wide, *ph = tvb + wide;

    for (int j = 0; j < rows; j++) {
        const float *f = sk + (j + 2) * nx;
        float *x = skx + j * nx, *y = sky + j * nx;
        ROW for (int i = 2; i < nx - 2; i++) { x[i] = rdx * DX(f); y[i] = rdx * DY(f); }
    }
    for (int k = nz - 1; k >= 0; k--) {
        const size_t ok = k * n2;
        const float *t0 = s[0]->x[2] + ok + lo, *t1 = s[1]->x[2] + ok + lo, *t2 = s[2]->x[2] + ok + lo;
        const float *q0 = s[0]->x[3] + ok + lo, *q1 = s[1]->x[3] + ok + lo, *q2 = s[2]->x[3] + ok + lo;
        const float rck = (float)(1.0 / M->ck[k]), sg = (float)(M->sg1[k] / M->ck[k]);
        /* virtual potential temperature and geopotential, both as departures from the reference */
#define VIRTUAL(t, q) ((t)[i] * (1.0f + 0.608f * (q)[i]))
        if (w[1] != 0.0) {
            ROW for (int i = 0; i < wide; i++) tv[i] = w0 * VIRTUAL(t0, q0) + w1 * VIRTUAL(t1, q1) + w2 * VIRTUAL(t2, q2) - (tr0[i] * rck + tr1[i] * sg);
        } else {
            ROW for (int i = 0; i < wide; i++) tv[i] = w0 * VIRTUAL(t0, q0) + w2 * VIRTUAL(t2, q2) - (tr0[i] * rck + tr1[i] * sg);
        }
#undef VIRTUAL
        if (k == nz - 1) {
            const float d = (float)(NGM_CP * (1.0 - M->ck[k]));
            ROW for (int i = 0; i < wide; i++) ph[i] = php[i] + d * tv[i] * sk[i];
        } else {
            const float d = (float)(NGM_CP * 0.5 * (M->ck[k + 1] - M->ck[k]));
            ROW for (int i = 0; i < wide; i++) ph[i] += d * (tv[i] + tvb[i]) * sk[i];
        }
        const float pgc = (float)(NGM_CP * M->ck[k]);
        for (int j = 0; j < rows; j++) {
            const size_t oj = o + j * nx;
            const float *m = g->fm + oj, *x = skx + j * nx, *y = sky + j * nx, *t = tv + (j + 2) * nx, *p = ph + (j + 2) * nx;
            float *u = out->x[0] + ok + oj, *v = out->x[1] + ok + oj;
            ROW for (int i = 2; i < nx - 2; i++) {
                const float am = adt * m[i], pg = pgc * t[i];
                u[i] -= am * (rdx * DX(p) + pg * x[i]);
                v[i] -= am * (rdx * DY(p) + pg * y[i]);
            }
        }
        float *swap = tv; tv = tvb; tvb = swap;
    }
}

/* ------------------------------------------------------------------ */
/* edges of the grids between the stages                               */
/* ------------------------------------------------------------------ */

/* points beyond the equator take the values of their mirror points, as equator_bc() does for the state:
 * the winds (wind = 1), or pressure, temperature and moisture (wind = 0) */
static void stage_equator(const NgmModel *M, const NgmGrid *g, const Stage *s, int wind)
{
    const int nx = g->nx, n = g->nghost;
    const size_t n2 = (size_t)nx * g->ny;
    if (M->edge) {
        for (int c = 0; c < 1 + 4 * M->nz; c++) {
            const int f = (c - 1) % 4, *at;
            const float *from;
            if (c ? (f < 2) != wind : wind) continue;
            const int m = ngm_edge_row(M, c, &at, &from);
            float *to = s->x[c ? f : 0] + (c - 1) / 4 * n2;
            if (c) for (int i = 0; i < m; i++) to[at[i]] = from[i];
            else for (int i = 0; i < m; i++) s->ps[at[i]] = from[i];
        }
        return;
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = wind ? 0 : -1; k < M->nz; k++) {
        for (int m = 0; m < n; m++) {
            const int d = g->gidx[m], c = g->gsrc[m];
            const float wx = (float)g->gwx[m], wy = (float)g->gwy[m];
            const float w00 = (1 - wx) * (1 - wy), w10 = wx * (1 - wy), w01 = (1 - wx) * wy, w11 = wx * wy;
#define MIRROR(f) (w00 * (f)[c] + w10 * (f)[c + 1] + w01 * (f)[c + nx] + w11 * (f)[c + nx + 1])
            if (k < 0) { s->ps[d] = MIRROR(s->ps); continue; }
            if (wind) {
                float *u = s->x[0] + k * n2, *v = s->x[1] + k * n2;
                const float uu = MIRROR(u), vv = MIRROR(v), ex = (float)g->gex[m], ey = (float)g->gey[m];
                const float vr = (1.0f + (float)g->godd[m]) * (uu * ex + vv * ey);
                u[d] = uu - vr * ex;
                v[d] = vv - vr * ey;
            } else {
                float *th = s->x[2] + k * n2, *q = s->x[3] + k * n2;
                const float qq = MIRROR(q);
                th[d] = MIRROR(th);
                q[d] = qq > 0 ? qq : 0;
            }
#undef MIRROR
        }
    }
}

/* the outer rows of a nest are prescribed from the parent, between its values before and after its step */
static void stage_nest(const NgmModel *M, const NgmGrid *g, const Stage *s, double frac, int wind)
{
    const int nf = M->nf, n = g->nspec, *at = g->bidx;
    const size_t n2 = (size_t)g->nx * g->ny, nb = g->nband;
    const double tau = (g->bsub + frac) / g->steps;
    if (!wind) {
        const real *a = g->bold, *b = g->bnew;
        for (int m = 0; m < n; m++) s->ps[at[m]] = a[m] + tau * (b[m] - a[m]);
    }
    for (int k = 0; k < M->nz; k++)
        for (int f = wind ? 0 : 2; f < (wind ? 2 : 4); f++) {
            const size_t c = (1 + nf * k + f) * nb;
            const real *a = g->bold + c, *b = g->bnew + c;
            float *x = s->x[f] + k * n2;
            for (int m = 0; m < n; m++) x[at[m]] = (float)(a[m] + tau * (b[m] - a[m]));
        }
}

/* ------------------------------------------------------------------ */
/* the filter                                                          */
/* ------------------------------------------------------------------ */

#define D4(f) ((f)[i - 2] + (f)[i + 2] + (f)[i - 2 * nx] + (f)[i + 2 * nx] \
               - 4 * ((f)[i - 1] + (f)[i + 1] + (f)[i - nx] + (f)[i + nx]) + 12 * (f)[i])
#define D2(f) ((f)[i - 1] + (f)[i + 1] + (f)[i - nx] + (f)[i + nx] - 4 * (f)[i])

/* Fourth-order filter, from the last stage of a step into the state.  It works along the sigma surfaces,
 * which slope with the ground, and must not mix the air of valleys and mountains there.  So surface pressure
 * and temperature are filtered as departures from the reference atmosphere, which leaves an atmosphere at
 * rest alone, and moisture with a correction for the change of pressure along the surface.  Without that
 * correction the filter carries moist air up the slopes and rains it out on the mountains.
 *
 * It is stronger where the wind changes much from point to point, as in the MM5 (Grell et al. 1994).  There a
 * constant filter can lose against the noise that the differences make, and the forecast breaks down. */
static void filter(const NgmModel *M, NgmGrid *g, const Stage *in)
{
    struct NgmWork *W = M->work;
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    /* the nests need more of it: convection works at the scale of their grid, and at 0.004 per step it can
     * grow from one step to the next until the forecast breaks down.  An outermost grid that goes on beyond the equator
     * takes twice as many steps, and gets half as much in each */
    const double k4 = M->cfg.k4 > 0 ? M->cfg.k4 * (g->parent >= 0 ? 1.5 : M->cfg.south > 0 ? 0.5 : 1.0) : 0.0, k2 = k4 > 0 ? 0.03 : 0.0;
    const real *sp = g->sponge;                     /* a belt of second-order smoothing next to the equatorial wall */
    columns(M, g, in->ps);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < ny; j++) {
        const size_t o = (size_t)j * nx;
        ROW for (int i = 0; i < nx; i++) {
            const double l = near_log(in->ps[o + i] * (1.0 / NGM_P0)), s = near_exp(NGM_GAM1 * l);
            W->lnp[o + i] = l;
            W->s1[o + i] = s;
            W->ph[o + i] = g->phis[o + i] + NGM_RD * NGM_TREF_B * l - (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - s);
        }
    }
    float *d4lnp = W->php;           /* free until the next stage: the fourth differences of ln(p) */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 2; j < ny - 2; j++) {
        const size_t o = (size_t)j * nx;
        const real *ph = W->ph + o, *lnp = W->lnp + o, *s1 = W->s1 + o, *p = in->ps + o;
        real *ps = g->ps + o;
        float *dl = d4lnp + o;
        ROW for (int i = 2; i < nx - 2; i++) {
            const double d = k4 * D4(ph) - (sp ? k2 * sp[o + i] : 0.0) * D2(ph);
            dl[i] = (float)D4(lnp);
            ps[i] = p[i] - d * p[i] / (NGM_RD * (NGM_TREF_B + NGM_TREF_A * s1[i]));
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nz; k++) {
        real *state[4] = { g->u, g->v, g->th, g->q };
        const Stage *free = &W->s[W->s[1].ps == in->ps ? 2 : 1];            /* a stage that is done with */
        float *t1 = free->x[0] + k * n2, *c4 = free->x[1] + k * n2;
        const float rck = (float)(1.0 / M->ck[k]), sg = (float)(M->sg1[k] / M->ck[k]);
        const float c0 = (float)k4, cd = k4 > 0 ? (float)(0.08 * g->dt / (2 * g->dx)) : 0.0f, most = 1.0f / 64;
        for (int j = 2; j < ny - 2; j++) {
            const size_t o = (size_t)j * nx;
            const float *u = in->x[0] + k * n2 + o, *v = in->x[1] + k * n2 + o, *m = g->fm + o;
            float *c = c4 + o;
            ROW for (int i = 2; i < nx - 2; i++) {
                const float stretch = (u[i + 1] - u[i - 1]) - (v[i + nx] - v[i - nx]), shear = (v[i + 1] - v[i - 1]) + (u[i + nx] - u[i - nx]);
                const float x = c0 + cd * m[i] * __builtin_sqrtf(stretch * stretch + shear * shear);
                c[i] = x < most ? x : most;
            }
        }
        for (int f = 0; f < 4; f++) {
            const float *x = in->x[f] + k * n2, *y = x;
            if (f == 2) {
                ROW for (size_t i = 0; i < n2; i++) t1[i] = x[i] - (W->tr0[i] * rck + W->tr1[i] * sg);
                y = t1;
            }
            const size_t up = k > 0 ? n2 : 0, dn = k < nz - 1 ? n2 : 0;
            const float r = (float)(1.0 / log(M->sigf[k + (dn > 0)] / M->sigf[k - (up > 0)]));
            for (int j = 2; j < ny - 2; j++) {
                const size_t o = (size_t)j * nx;
                const float *a = x + o, *d = y + o, *dl = d4lnp + o, *c = c4 + o;
                const real *lnp = W->lnp + o;
                real *z = state[f] + k * n2 + o;
                if (f == 3) {
                    /* less what comes from the pressure alone: dq/dln(p) in the column, times the differences of ln(p) */
                    ROW for (int i = 2; i < nx - 2; i++) {
                        const float w = a[i] - c[i] * (D4(d) - r * (a[i + dn] - a[i - up]) * dl[i]);
                        z[i] = w > 0 ? w : 0;
                    }
                } else {
                    ROW for (int i = 2; i < nx - 2; i++) z[i] = a[i] - c[i] * D4(d);
                }
                if (sp) for (int i = 2; i < nx - 2; i++) {
                    if (sp[o + i] <= 0) continue;
                    z[i] += k2 * sp[o + i] * (D2(d) - (f == 3 ? r * (a[i + dn] - a[i - up]) * D2(lnp) : 0.0));
                    if (f == 3 && z[i] < 0) z[i] = 0;
                }
            }
        }
    }
}

/* ------------------------------------------------------------------ */

/* a stage: from the values in, over a time dt from the start of the step, to the values out */
static void stage(const NgmModel *M, const NgmGrid *g, const Stage *start, const Stage *in, const Stage *out,
                  double frac, const double w[3])
{
    struct NgmWork *W = M->work;
    const int nx = g->nx, last = g->ny - 2, ns = (last - 2 + STRIP - 1) / STRIP;
    const double dt = g->dt * frac;
    const Stage *mix[3] = { out, in, start };
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = 0; s < ns; s++) {
        const int ja = 2 + s * STRIP, jb = ja + STRIP < last ? ja + STRIP : last;
        carry(M, g, start, in, out, dt, ja, jb, W->strip + THREAD * W->nstrip);
    }
    if (g->parent < 0) stage_equator(M, g, out, 0);
    else stage_nest(M, g, out, frac, 0);

    real *ps = W->s1;
    const real *p0 = out->ps, *p1 = in->ps, *p2 = start->ps;
    ROW for (size_t ij = 0; ij < (size_t)nx * g->ny; ij++) ps[ij] = w[0] * p0[ij] + w[1] * p1[ij] + w[2] * p2[ij];
    columns(M, g, ps);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = 0; s < ns; s++) {
        const int ja = 2 + s * STRIP, jb = ja + STRIP < last ? ja + STRIP : last;
        push(M, g, mix, w, out, dt, ja, jb, W->strip + THREAD * W->nstrip);
    }
    if (g->parent < 0) stage_equator(M, g, out, 1);
    else stage_nest(M, g, out, frac, 1);
}

/* one step of the dynamics of one grid, up to and including the filter */
void ngm_rk_step(NgmModel *M, NgmGrid *g)
{
    /* The weights of the values after a stage, before it and at the start of the step in the pressure force.
     * Of those tried, these keep all waves stable for the longest step, when the wind blows at up to 40 m/s
     * at the equator and 130 m/s near 35 N: c dt / dx up to 1.49 along a grid axis at the equator, where c is
     * the fastest wave's speed of 330 m/s and dx the true distance.  Four Runge-Kutta stages allow 1.29. */
    static const double mix[3][3] = { { 0.35, 0.0, 0.65 }, { 0.60, 0.0, 0.40 }, { 0.20, 0.60, 0.20 } };
    const size_t n2 = (size_t)g->nx * g->ny;
    const int nz = M->nz;
    const Stage *s0 = &M->work->s[0], *s1 = &M->work->s[1], *s2 = &M->work->s[2];
    const real *state[4] = { g->u, g->v, g->th, g->q };
    memcpy(s0->ps, g->ps, sizeof(real) * n2);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nz; k++)
        for (int f = 0; f < 4; f++) {
            const real *x = state[f] + k * n2;
            float *y = s0->x[f] + k * n2;
            ROW for (size_t i = 0; i < n2; i++) y[i] = (float)x[i];
        }
    columns(M, g, s0->ps);
    stage(M, g, s0, s0, s1, 1.0 / 3, mix[0]);
    stage(M, g, s0, s1, s2, 1.0 / 2, mix[1]);
    stage(M, g, s0, s2, s1, 1.0, mix[2]);
    filter(M, g, s1);
}
