/*
 * ngm_wasm.c - the handful of entry points a web page needs to drive the model
 */
#include "ngm.h"

void ngm_heap_reset(void);

static NgmModel *M, *V;
static NgmConfig cfg;
static float *diagbuf;
static size_t diagcap;
static int dt_given;

#define EXPORT __attribute__((visibility("default")))

/* start over: everything allocated so far is dropped */
EXPORT void ngm_w_reset(void) { ngm_heap_reset(); M = V = 0; diagbuf = 0; diagcap = 0; }

EXPORT void *ngm_w_alloc(int n) { return malloc((size_t)n); }

EXPORT void ngm_w_config(int layout, double dt, double k4, double rhcrit, int physics)
{
    ngm_default_config(&cfg, layout);
    dt_given = dt > 0;
    if (dt_given) cfg.dt0 = dt;
    if (k4 >= 0) cfg.k4 = k4;
    if (rhcrit > 0) cfg.rhcrit = rhcrit;
    if (physics >= 0) cfg.physics = physics;
}

/* which numerics the next run uses: 0 modern (the default), 1 original NGM.  Call it after
 * ngm_w_config, which starts from the defaults.  A time step given there is kept; otherwise
 * the numerics bring their own. */
EXPORT void ngm_w_numerics(int numerics)
{
    const double dt = cfg.dt0;
    ngm_set_numerics(&cfg, numerics);
    if (dt_given) cfg.dt0 = dt;
}

static int load(NgmModel **pm, const void *buf, int n, int setdate)
{
    NgmAnalysis a;
    int date[4];
    float *owned;
    int rc = ngm_parse_analysis(buf, (size_t)n, &a, date, &owned);
    if (rc) return rc;
    if (setdate) { cfg.year = date[0]; cfg.month = date[1]; cfg.day = date[2]; cfg.hour = date[3]; }
    if (!*pm) *pm = ngm_create(&cfg);
    if (!*pm) return -5;
    return ngm_init_analysis(*pm, &a);
}

/* start the forecast model from an analysis file held at buf */
EXPORT int ngm_w_init_analysis(const void *buf, int n) { M = 0; return load(&M, buf, n, 1); }

/* put a verifying analysis on the model grids (a second model instance, never stepped) */
EXPORT int ngm_w_load_verification(const void *buf, int n) { return load(&V, buf, n, 0); }

EXPORT int ngm_w_init_ideal(int kind)
{
    cfg.year = 2000; cfg.month = 3; cfg.day = 21; cfg.hour = 0;
    if (kind == 0) cfg.physics = 0;
    M = ngm_create(&cfg);
    if (!M) return -5;
    if (kind == 0) ngm_init_baroclinic(M, 0, 20.0, 40.0, 1.0);
    else ngm_init_baroclinic(M, 1, 20.0, 40.0, 3.0);
    return 0;
}

/* advance n steps of the outermost grid; returns 1 if the run has gone unstable */
EXPORT int ngm_w_step(int n)
{
    for (int i = 0; i < n && !M->blown; i++) ngm_step(M);
    return M->blown;
}

EXPORT double ngm_w_time(void) { return M->time; }
EXPORT int    ngm_w_ngrids(void) { return M->ngrids; }
EXPORT int    ngm_w_nlayers(void) { return M->nz; }
EXPORT int    ngm_w_nfields(void) { return NGM_F_COUNT; }
EXPORT double ngm_w_re(void) { return M->re; }
EXPORT double ngm_w_lonc(void) { return M->cfg.lonc; }

/* what: 0 nx, 1 ny, 2 dx, 3 x0, 4 y0, 5 dt, 6 parent */
EXPORT double ngm_w_grid(int gi, int what)
{
    NgmGrid *g = &M->g[gi];
    switch (what) {
    case 0: return g->nx;
    case 1: return g->ny;
    case 2: return g->dx;
    case 3: return g->x0;
    case 4: return g->y0;
    case 5: return g->dt;
    default: return g->parent;
    }
}

/* one output field on one grid; which = 0 forecast, 1 verifying analysis */
EXPORT float *ngm_w_diag(int which, int gi, int field)
{
    NgmModel *m = which ? V : M;
    if (!m) return 0;
    size_t n2 = (size_t)m->g[gi].nx * m->g[gi].ny;
    if (n2 > diagcap) { diagbuf = (float *)malloc(n2 * sizeof(float)); diagcap = n2; }
    ngm_diag(m, gi, field, diagbuf);
    return diagbuf;
}
