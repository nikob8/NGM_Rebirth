/*
 * ngm.h - a compact re-creation of the NMC Nested Grid Model (NGM)
 *
 * Hydrostatic primitive equations, sigma coordinate, 16 layers, nested
 * polar-stereographic grids with two-way interaction, NGM-style physics.
 *
 * The core has no dependency beyond a handful of libm functions, so the same
 * source builds as a native program and as a freestanding WebAssembly module.
 */
#ifndef NGM_H
#define NGM_H

#include <stddef.h>

#ifdef NGM_WASM
/* freestanding build: maths comes from the host, memory from a bump allocator */
double sin(double), cos(double), tan(double), exp(double), log(double);
double pow(double, double), atan2(double, double), asin(double), atan(double);
#define sqrt  __builtin_sqrt
#define fabs  __builtin_fabs
#define floor __builtin_floor
void *malloc(size_t n);
void *calloc(size_t n, size_t m);
void  free(void *p);
void *memset(void *d, int c, size_t n);
void *memcpy(void *d, const void *s, size_t n);
int   memcmp(const void *a, const void *b, size_t n);
#else
#include <math.h>
#include <stdlib.h>
#include <string.h>
#endif

typedef double real;

#define NGM_NZMAX    32
#define NGM_MAXGRIDS 4

/* physical constants */
#define NGM_PI     3.14159265358979323846
#define NGM_D2R    (NGM_PI / 180.0)
#define NGM_RD     287.04
#define NGM_CP     1004.6
#define NGM_KAPPA  (NGM_RD / NGM_CP)
#define NGM_G      9.80665
#define NGM_AE     6.3712e6
#define NGM_OMEGA  7.292e-5
#define NGM_P0     1.0e5
#define NGM_LV     2.5e6
#define NGM_RV     461.5
#define NGM_EPS    0.622
#define NGM_SIGSB  5.67e-8

/* reference atmosphere used to cut pressure-gradient error over terrain:
 * T_ref(p) = TB + TA (p/p0)^GAM1 */
#define NGM_TREF_A 98.0
#define NGM_TREF_B 190.0
#define NGM_GAM1   0.7

/* nest boundary zone, in rows of the nested grid */
#define NGM_NSPEC  2      /* rows whose values are prescribed from the parent */
#define NGM_NRELAX 5      /* rows relaxed towards the parent                   */
#define NGM_NBAND  (NGM_NSPEC + NGM_NRELAX)
#define NGM_NFB    4      /* feedback to the parent starts this far inside     */

/* physics switches */
#define NGM_PHYS_SURFACE   1
#define NGM_PHYS_VDIFF     2
#define NGM_PHYS_RADIATION 4
#define NGM_PHYS_KUO       8
#define NGM_PHYS_LSCOND   16
#define NGM_PHYS_DRYADJ   32
#define NGM_PHYS_ALL      63

typedef struct {
    int nx, ny;       /* points                                               */
    int parent;       /* index of the parent grid, -1 for the outermost      */
    int pi0, pj0;     /* parent index of this grid's point (0,0)             */
} NgmGridSpec;

typedef struct {
    int    nz;
    double sigh[NGM_NZMAX + 1];   /* interface sigma = p/ps, 0 at top, 1 at ground */
    int    ngrids;
    NgmGridSpec gs[NGM_MAXGRIDS];
    double dx0;        /* outermost grid spacing at 60N (m)                    */
    double ipole, jpole; /* pole position in outermost-grid index units        */
    double lonc;       /* longitude (deg E) that points straight down the map  */
    double dt0;        /* outermost grid time step (s); halves on each nest    */
    int    nstage;     /* Runge-Kutta stages (3 or 4)                          */
    double k4;         /* fourth-order filter coefficient per step            */
    double rhcrit;     /* saturation criterion for grid-scale condensation    */
    int    physics;    /* NGM_PHYS_* bits                                      */
    int    year, month, day;
    double hour;       /* start time (UTC) for the solar geometry              */
} NgmConfig;

typedef struct {
    int id, parent, nchild, child[NGM_MAXGRIDS];
    int nx, ny, pi0, pj0;
    double dx, dt, x0, y0;       /* x0,y0: map coordinates (m) of point (0,0), pole at origin */
    double time;                 /* seconds since start                          */
    int bsub;                    /* which half of the parent step we are in      */

    /* geometry and surface description, [ny*nx] */
    real *lat, *lon, *mapf, *rmap, *map2, *cor, *dmdx, *dmdy;
    real *phis, *land, *z0, *tg, *tdeep, *alb, *wet, *ice;

    /* prognostic variables */
    real *ps;                    /* surface pressure (Pa), [ny*nx]               */
    real *u, *v, *th, *q;        /* [nz*ny*nx]; k = 0 is the top layer            */

    /* work space */
    real *ps0, *u0, *v0, *th0, *q0;
    real *dps, *du, *dv, *dth, *dq;
    real *sk, *s1, *phps, *skx, *sky, *w1, *w2;
    real *thvp, *phip, *div, *wf;

    /* accumulated diagnostics, [ny*nx] */
    real *prec, *precc;          /* total and convective precipitation (mm)       */
    real *cldfrac;               /* diagnosed total cloud fraction                */
    real *shf, *lhf;

    /* equator symmetry (outermost grid only) */
    int nghost;
    int *gidx, *gsrc;
    real *gwx, *gwy, *gex, *gey, *godd;
    unsigned char *isghost;
    real *sponge;                /* weight of the extra smoothing near the equator */

    /* nest boundary band */
    int nband;
    int *bidx, *bdist;
    real *bold, *bnew;
    /* parent points covered by a nest (their own physics is skipped) */
    unsigned char *covered;
} NgmGrid;

typedef struct {
    NgmConfig cfg;
    int nz, ngrids;
    double sigh[NGM_NZMAX + 1], dsig[NGM_NZMAX], sigf[NGM_NZMAX];
    double ck[NGM_NZMAX], sg1[NGM_NZMAX];
    double upw[NGM_NZMAX + 1];  /* upstream weight of vertical advection per interface */
    double re;                  /* map radius of the equator (m)                 */
    double time;                /* seconds since start                           */
    long   nstep;
    int    blown;               /* set when the integration has gone unstable    */
    NgmGrid g[NGM_MAXGRIDS];
} NgmModel;

/* lat-lon pressure-level analysis handed to ngm_init_analysis */
typedef struct {
    int nlat, nlon, nlev;
    double lat0, dlat, lon0, dlon;   /* degrees; lat index 0 is lat0                  */
    const float *plev;               /* hPa, any order                                */
    const float *z, *t, *u, *v, *q;  /* [nlev][nlat][nlon]; z in m, q in kg/kg        */
    const float *zs, *lsm, *tsfc, *ice; /* [nlat][nlon]; terrain (m), land 0..1, K   */
} NgmAnalysis;

/* output fields */
enum {
    NGM_F_MSLP = 0,   /* hPa                                   */
    NGM_F_Z500,       /* m                                     */
    NGM_F_AVOR500,    /* absolute vorticity, 1e-5 s-1          */
    NGM_F_THICK,      /* 1000-500 hPa thickness, m             */
    NGM_F_Z700,       /* m                                     */
    NGM_F_RH700,      /* mean relative humidity 850-500 hPa, % */
    NGM_F_PRECIP,     /* accumulated precipitation, mm         */
    NGM_F_OMEGA700,   /* vertical velocity, microbar s-1       */
    NGM_F_T850,       /* deg C                                 */
    NGM_F_TSFC,       /* lowest-layer temperature, deg C       */
    NGM_F_USFC,       /* lowest-layer wind, earth-relative m/s */
    NGM_F_VSFC,
    NGM_F_WIND250,    /* wind speed at 250 hPa, m/s            */
    NGM_F_PSFC,       /* surface pressure, hPa                 */
    NGM_F_ZS,         /* terrain height, m                     */
    NGM_F_LAND,
    NGM_F_COUNT
};

/* core */
void   ngm_default_config(NgmConfig *c, int layout);   /* 0: A only, 1: A+B, 2: A+B+C, 3: 1991 two-grid */
NgmModel *ngm_create(const NgmConfig *c);
void   ngm_destroy(NgmModel *M);
void   ngm_step(NgmModel *M);                           /* one outermost-grid time step */
void   ngm_sync_grids(NgmModel *M);                     /* make nests and parents agree  */
void   ngm_xy_to_latlon(const NgmModel *M, double x, double y, double *lat, double *lon);
void   ngm_latlon_to_xy(const NgmModel *M, double lat, double lon, double *x, double *y);
void   ngm_apply_bc(NgmModel *M, NgmGrid *g, double frac);
void   ngm_merge_terrain(NgmModel *M);
void   ngm_equator_fill(NgmGrid *g, real *f);
double ngm_qsat(double T, double p);
void   ngm_hydrostatic(NgmModel *M, NgmGrid *g);   /* fills thvp, phip, sk, s1 */
void   ngm_tendencies(NgmModel *M, NgmGrid *g);    /* fills dps, wf, du, dv, dth, dq */

/* initial states */
void   ngm_init_baroclinic(NgmModel *M, int moist, double pert_lon, double pert_lat, double pert_amp);
void   ngm_init_rest(NgmModel *M, double mountain_height);
void   ngm_init_rest_at(NgmModel *M, double mountain_height, double lat0, double lon0, double halfwidth, int tropical);
int    ngm_init_analysis(NgmModel *M, const NgmAnalysis *A);
int    ngm_parse_analysis(const void *buf, size_t nbytes, NgmAnalysis *a, int date[4], float **owned);

/* physics */
void   ngm_physics(NgmModel *M, NgmGrid *g);

/* diagnostics */
void   ngm_diag(NgmModel *M, int grid, int field, float *out);
void   ngm_stats(NgmModel *M, int grid, double *psmin, double *psmax, double *vmax, double *mass);
const char *ngm_field_name(int field);

#endif
