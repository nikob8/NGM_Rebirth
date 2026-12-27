/*
 * ngm_rk.c - the modern numerics: fourth-order centred differences in the horizontal, second-order in the
 * vertical, low-storage Runge-Kutta steps, and a fourth-order filter once per step.
 *
 * The state between steps is kept in double precision, like everything else in the model.  Inside a step
 * the wind, temperature and moisture are in single precision, which is more than the scheme can use and
 * lets the processor work on twice as many points at a time.  Surface pressure stays in double precision.
 *
 * Each stage goes through the grid in strips of a few rows, and through a strip from the ground up, so that
 * what one layer leaves for the next is still in the processor's cache.
 */
#include "ngm.h"

#ifdef _OPENMP
#include <omp.h>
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
    float *sk, *tr0, *tr1, *php, *rps, *pm;     /* functions of surface pressure, [ny*nx] */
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
    W->nstrip = (nz * STRIP + 12 * (STRIP + 4)) * nx + 1024;
    char *p = (char *)(W->all = calloc(1, 12 * f3 + 6 * f2 + 6 * d2 + THREADS * W->nstrip * sizeof(float) + 4096));
    p += 64 - ((size_t)p & 63);
    for (int s = 0; s < 3; s++) {
        for (int f = 0; f < 4; f++) W->s[s].x[f] = (float *)cut(&p, f3);
        W->s[s].ps = (real *)cut(&p, d2);
    }
    W->sk = (float *)cut(&p, f2); W->tr0 = (float *)cut(&p, f2); W->tr1 = (float *)cut(&p, f2);
    W->php = (float *)cut(&p, f2); W->rps = (float *)cut(&p, f2); W->pm = (float *)cut(&p, f2);
    W->ph = (real *)cut(&p, d2); W->lnp = (real *)cut(&p, d2); W->s1 = (real *)cut(&p, d2);
    W->strip = (float *)p;
}

void ngm_rk_free(NgmModel *M)
{
    if (!M->work) return;
    free(M->work->all);
    free(M->work);
}

/* what the layers need to know of the surface pressure */
static void columns(const NgmModel *M, const NgmGrid *g, const real *ps)
{
    struct NgmWork *W = M->work;
    const int nx = g->nx;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 0; j < g->ny; j++) {
        const size_t o = (size_t)j * nx;
        const real *p = ps + o, *phis = g->phis + o, *rm = g->rmap + o;
        float *sk = W->sk + o, *tr0 = W->tr0 + o, *tr1 = W->tr1 + o, *php = W->php + o, *rps = W->rps + o, *pm = W->pm + o;
        ROW for (int i = 0; i < nx; i++) {
            const double l = near_log(p[i] * (1.0 / NGM_P0)), k = near_exp(NGM_KAPPA * l), s = near_exp(NGM_GAM1 * l), r = 1.0 / k;
            sk[i] = (float)k;
            /* the reference temperature over the Exner function, which the layers take off their own */
            tr0[i] = (float)(NGM_TREF_B * r);
            tr1[i] = (float)(NGM_TREF_A * s * r);
            /* surface geopotential relative to the reference atmosphere */
            php[i] = (float)(phis[i] + NGM_RD * NGM_TREF_B * l - (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - s));
            rps[i] = (float)(1.0 / p[i]);
            pm[i] = (float)(p[i] * rm[i]);
        }
    }
}

#define W1 (2.0f / 3.0f)
#define W2 (1.0f / 12.0f)
#define DX(f) (W1 * ((f)[i + 1] - (f)[i - 1]) - W2 * ((f)[i + 2] - (f)[i - 2]))
#define DY(f) (W1 * ((f)[i + nx] - (f)[i - nx]) - W2 * ((f)[i + 2 * nx] - (f)[i - 2 * nx]))

/* rows ja to jb - 1 of: out = start + dt * (tendency at in) */
static void strip(const NgmModel *M, const NgmGrid *g, const Stage *start, const Stage *in, const Stage *out,
                  double dt, int ja, int jb, float *room)
{
    const struct NgmWork *W = M->work;
    const int nx = g->nx, nz = M->nz, rows = jb - ja, n = rows * nx;
    const size_t n2 = (size_t)nx * g->ny, o = (size_t)ja * nx, lo = o - 2 * nx;      /* lo: two rows further out */
    const int wide = (rows + 4) * nx;
    const float rdx = (float)(1.0 / g->dx), adt = (float)dt;
    float *div = room, *sum = div + (size_t)nz * n, *top = sum + n, *bot = top + n, *skx = bot + n, *sky = skx + n;
    float *us = sky + n, *vs = us + wide, *tv = vs + wide, *tvb = tv + wide, *ph = tvb + wide;
    float *row = ph + wide;
    float *a = row, *b = a + nx, *mu = b + nx, *mv = mu + nx, *fs = mv + nx, *pg = fs + nx, *md = pg + nx;

    /* mass divergence in each layer, and its sum over the column */
    memset(sum, 0, sizeof(float) * n);
    for (int k = 0; k < nz; k++) {
        const float *u = in->x[0] + k * n2 + lo, *v = in->x[1] + k * n2 + lo, *pm = W->pm + lo, ds = (float)M->dsig[k];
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
        const float *s = sum + j * nx, *sk = W->sk + o + j * nx;
        real *p = out->ps + o + j * nx;
        float *x = skx + j * nx, *y = sky + j * nx;
        ROW for (int i = 2; i < nx - 2; i++) {
            p[i] = p0[i] - dt * s[i];
            x[i] = rdx * DX(sk);
            y[i] = rdx * DY(sk);
        }
    }

    memset(bot, 0, sizeof(float) * n);
    for (int k = nz - 1; k >= 0; k--) {
        const size_t ok = k * n2;
        /* virtual potential temperature and geopotential, both as departures from the reference */
        const float *th = in->x[2] + ok + lo, *q = in->x[3] + ok + lo, *sk = W->sk + lo, *tr0 = W->tr0 + lo, *tr1 = W->tr1 + lo;
        const float rck = (float)(1.0 / M->ck[k]), sg = (float)(M->sg1[k] / M->ck[k]);
        ROW for (int i = 0; i < wide; i++) tv[i] = th[i] * (1.0f + 0.608f * q[i]) - (tr0[i] * rck + tr1[i] * sg);
        if (k == nz - 1) {
            const float d = (float)(NGM_CP * (1.0 - M->ck[k])), *php = W->php + lo;
            ROW for (int i = 0; i < wide; i++) ph[i] = php[i] + d * tv[i] * sk[i];
        } else {
            const float d = (float)(NGM_CP * 0.5 * (M->ck[k + 1] - M->ck[k]));
            ROW for (int i = 0; i < wide; i++) ph[i] += d * (tv[i] + tvb[i]) * sk[i];
        }
        /* sigma-dot (times surface pressure) at the top of the layer */
        if (k) {
            const float ds = (float)M->dsig[k], *d = div + (size_t)k * n;
            ROW for (int i = 0; i < n; i++) top[i] = bot[i] + ds * (d[i] - sum[i]);
        } else memset(top, 0, sizeof(float) * n);

        const float pgc = (float)(NGM_CP * M->ck[k]), rds = (float)(0.5 / M->dsig[k]);
        const float wt = (float)M->upw[k], wb = (float)M->upw[k + 1];
        const long up = k > 0 ? -(long)n2 : 0, dn = k < nz - 1 ? (long)n2 : 0;
        for (int j = 0; j < rows; j++) {
            const size_t oj = o + j * nx;
            const float *u = in->x[0] + ok + oj, *v = in->x[1] + ok + oj, *t = in->x[2] + ok + oj, *r = in->x[3] + ok + oj;
            const float *m = g->fm + oj, *cor = g->fcor + oj, *mx = g->fmx + oj, *my = g->fmy + oj, *rp = W->rps + oj;
            const float *pt = top + j * nx, *pb = bot + j * nx, *x = skx + j * nx, *y = sky + j * nx;
            const float *tj = tv + (j + 2) * nx, *pj = ph + (j + 2) * nx;
            ROW for (int i = 2; i < nx - 2; i++) {
                const float c = adt * rds * rp[i], am = adt * m[i];
                /* vertical advection, weighted towards the upstream side of each interface */
                a[i] = c * (pb[i] - wb * __builtin_fabsf(pb[i]));
                b[i] = c * (pt[i] + wt * __builtin_fabsf(pt[i]));
                md[i] = am * rdx;
                mu[i] = am * rdx * u[i];
                mv[i] = am * rdx * v[i];
                fs[i] = adt * (cor[i] + u[i] * my[i] - v[i] * mx[i]);
                pg[i] = am * pgc * tj[i];
            }
#define ADVECT(f) (mu[i] * DX(f) + mv[i] * DY(f) + a[i] * ((f)[i + dn] - (f)[i]) + b[i] * ((f)[i] - (f)[i + up]))
            {
                const float *s = start->x[0] + ok + oj;
                float *z = out->x[0] + ok + oj;
                ROW for (int i = 2; i < nx - 2; i++) z[i] = s[i] + (fs[i] * v[i] - ADVECT(u) - (md[i] * DX(pj) + pg[i] * x[i]));
            }
            {
                const float *s = start->x[1] + ok + oj;
                float *z = out->x[1] + ok + oj;
                ROW for (int i = 2; i < nx - 2; i++) z[i] = s[i] - (fs[i] * u[i] + ADVECT(v) + (md[i] * DY(pj) + pg[i] * y[i]));
            }
            {
                const float *s = start->x[2] + ok + oj, *s2 = start->x[3] + ok + oj;
                float *z = out->x[2] + ok + oj, *z2 = out->x[3] + ok + oj;
                ROW for (int i = 2; i < nx - 2; i++) z[i] = s[i] - ADVECT(t);
                ROW for (int i = 2; i < nx - 2; i++) z2[i] = s2[i] - ADVECT(r);
            }
        }
        float *swap = tv; tv = tvb; tvb = swap;
        swap = top; top = bot; bot = swap;
    }
}

static void stage(const NgmModel *M, const NgmGrid *g, const Stage *start, const Stage *in, const Stage *out, double dt)
{
    const int last = g->ny - 2, ns = (last - 2 + STRIP - 1) / STRIP;
    columns(M, g, in->ps);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int s = 0; s < ns; s++) {
        const int ja = 2 + s * STRIP, jb = ja + STRIP < last ? ja + STRIP : last;
        strip(M, g, start, in, out, dt, ja, jb, M->work->strip + THREAD * M->work->nstrip);
    }
}

/* ------------------------------------------------------------------ */
/* edges of the grids between the stages                               */
/* ------------------------------------------------------------------ */

/* points beyond the equator take the values of their mirror points, as equator_bc() does for the state */
static void stage_equator(const NgmModel *M, const NgmGrid *g, const Stage *s)
{
    const int nx = g->nx, n = g->nghost;
    const size_t n2 = (size_t)nx * g->ny;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = -1; k < M->nz; k++) {
        for (int m = 0; m < n; m++) {
            const int d = g->gidx[m], c = g->gsrc[m];
            const float wx = (float)g->gwx[m], wy = (float)g->gwy[m];
            const float w00 = (1 - wx) * (1 - wy), w10 = wx * (1 - wy), w01 = (1 - wx) * wy, w11 = wx * wy;
#define MIRROR(f) (w00 * (f)[c] + w10 * (f)[c + 1] + w01 * (f)[c + nx] + w11 * (f)[c + nx + 1])
            if (k < 0) { s->ps[d] = MIRROR(s->ps); continue; }
            float *u = s->x[0] + k * n2, *v = s->x[1] + k * n2, *th = s->x[2] + k * n2, *q = s->x[3] + k * n2;
            const float uu = MIRROR(u), vv = MIRROR(v), qq = MIRROR(q), ex = (float)g->gex[m], ey = (float)g->gey[m];
            const float vr = (1.0f + (float)g->godd[m]) * (uu * ex + vv * ey);
            u[d] = uu - vr * ex;
            v[d] = vv - vr * ey;
            th[d] = MIRROR(th);
            q[d] = qq > 0 ? qq : 0;
#undef MIRROR
        }
    }
}

/* the outer rows of a nest are prescribed from the parent, between its values before and after its step */
static void stage_nest(const NgmModel *M, const NgmGrid *g, const Stage *s, double frac)
{
    const int nz = M->nz, w = 1 + 4 * nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    const double tau = 0.5 * (g->bsub + frac);
    for (int m = 0; m < g->nspec; m++) {
        const int ij = g->bidx[m];
        const real *a = g->bold + (size_t)m * w, *b = g->bnew + (size_t)m * w;
        s->ps[ij] = a[0] + tau * (b[0] - a[0]);
        for (int k = 0; k < nz; k++)
            for (int f = 0; f < 4; f++) {
                const int c = 1 + 4 * k + f;
                s->x[f][k * n2 + ij] = (float)(a[c] + tau * (b[c] - a[c]));
            }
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
 * correction the filter carries moist air up the slopes and rains it out on the mountains. */
static void filter(const NgmModel *M, NgmGrid *g, const Stage *in)
{
    struct NgmWork *W = M->work;
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    /* the nests need more of it: convection works at the scale of their grid, and at 0.004 per step it can
     * grow from one step to the next until the forecast breaks down */
    const double k4 = M->cfg.k4 > 0 ? M->cfg.k4 * (g->parent < 0 ? 1.0 : 1.5) : 0.0, k2 = k4 > 0 ? 0.03 : 0.0;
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
    float *flnp = W->php;            /* free until the next stage: the filter's work on ln(p) */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 2; j < ny - 2; j++) {
        const size_t o = (size_t)j * nx;
        const real *ph = W->ph + o, *lnp = W->lnp + o, *s1 = W->s1 + o, *p = in->ps + o;
        real *ps = g->ps + o;
        float *fl = flnp + o;
        ROW for (int i = 2; i < nx - 2; i++) {
            const double s = sp ? k2 * sp[o + i] : 0.0;
            const double d = k4 * D4(ph) - s * D2(ph);
            fl[i] = (float)(k4 * D4(lnp) - s * D2(lnp));
            ps[i] = p[i] - d * p[i] / (NGM_RD * (NGM_TREF_B + NGM_TREF_A * s1[i]));
        }
    }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int k = 0; k < nz; k++) {
        real *state[4] = { g->u, g->v, g->th, g->q };
        float *t1 = W->s[W->s[1].ps == in->ps ? 2 : 1].x[0] + k * n2;       /* a stage that is done with */
        const float c4 = (float)k4, rck = (float)(1.0 / M->ck[k]), sg = (float)(M->sg1[k] / M->ck[k]);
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
                const float *a = x + o, *d = y + o, *fl = flnp + o;
                real *z = state[f] + k * n2 + o;
                if (f == 3) {
                    /* less what comes from the pressure alone: dq/dln(p) in the column, times the filter on ln(p) */
                    ROW for (int i = 2; i < nx - 2; i++) {
                        const float w = a[i] - c4 * D4(d) + r * (a[i + dn] - a[i - up]) * fl[i];
                        z[i] = w > 0 ? w : 0;
                    }
                } else {
                    ROW for (int i = 2; i < nx - 2; i++) z[i] = a[i] - c4 * D4(d);
                }
                if (sp) for (int i = 2; i < nx - 2; i++) {
                    if (sp[o + i] <= 0) continue;
                    z[i] += k2 * sp[o + i] * D2(d);
                    if (f == 3 && z[i] < 0) z[i] = 0;
                }
            }
        }
    }
}

/* ------------------------------------------------------------------ */

/* one step of the dynamics of one grid, up to and including the filter */
void ngm_rk_step(NgmModel *M, NgmGrid *g)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    const int nz = M->nz, ns = M->cfg.nstage;
    const Stage *s0 = &M->work->s[0], *in = s0, *out = &M->work->s[1];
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
    for (int s = 0; s < ns; s++) {
        const double frac = 1.0 / (ns - s);
        stage(M, g, s0, in, out, g->dt * frac);
        if (g->parent < 0) stage_equator(M, g, out);
        else stage_nest(M, g, out, frac);
        in = out;
        out = in == &M->work->s[1] ? &M->work->s[2] : &M->work->s[1];
    }
    filter(M, g, in);
}
