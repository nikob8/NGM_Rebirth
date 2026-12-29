/*
 * ngm.h - a compact re-creation of the NMC Nested Grid Model (NGM)
 *
 * Hydrostatic primitive equations, sigma coordinate, 16 or 25 layers, nested
 * polar-stereographic grids with two-way interaction, NGM-style physics.
 *
 * Two sets of numerics share everything else: "modern" (fourth-order differences
 * and Runge-Kutta on an unstaggered grid, ngm_core.c) and "original" (the NGM's
 * own two-step Lax-Wendroff scheme on its staggered grid, ngm_lw.c).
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
static inline double fmin(double a, double b) { return a < b ? a : b; }
static inline double fmax(double a, double b) { return a > b ? a : b; }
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

/* numerics */
#define NGM_NUM_MODERN   0   /* fourth-order differences, Runge-Kutta, unstaggered grid, weak filter  */
#define NGM_NUM_ORIGINAL 1   /* the NGM's two-step Lax-Wendroff scheme on the Eliassen staggered grid,
                                with its smoothing, nesting and equator (Phillips 1979, Hoke et al. 1989) */

/* terrain and coasts under the nested grids */
#define NGM_TERRAIN_MEAN   0  /* the mean height of the land around each point, and the grid's own coasts (ngm_terrain.c) */
#define NGM_TERRAIN_SMOOTH 1  /* the starting analysis's own, which are coarse; its heights smoothed twice */

/* precipitation types; what is none of the first three is rain */
#define NGM_SNOW          0
#define NGM_SLEET         1
#define NGM_FREEZING_RAIN 2
#define NGM_RAIN          3

/* column physics */
#define NGM_PKG_MODERN   0   /* this project's own (ngm_phys.c)                                       */
#define NGM_PKG_ORIGINAL 1   /* the operational NGM's, from the reports that describe it (ngm_phys86.c) */

/* ln(x) for x between 0.25 and 1.3, and exp(y) for y between -1 and 0.3, both to about 1e-10: written out,
 * because the compiler can then work on several columns at a time */
static inline double near_log(double x)
{
    const double t = (x - 0.8) / (x + 0.8), s = t * t;
    return -0.22314355131420975577 + 2.0 * t * (1.0 + s * (1.0 / 3 + s * (1.0 / 5 + s * (1.0 / 7 + s * (1.0 / 9 + s * (1.0 / 11
           + s * (1.0 / 13 + s * (1.0 / 15 + s * (1.0 / 17 + s * (1.0 / 19 + s * (1.0 / 21 + s / 23)))))))))));
}
static inline double near_exp(double y)
{
    return 1.0 + y * (1.0 + y / 2 * (1.0 + y / 3 * (1.0 + y / 4 * (1.0 + y / 5 * (1.0 + y / 6 * (1.0 + y / 7 * (1.0 + y / 8
           * (1.0 + y / 9 * (1.0 + y / 10 * (1.0 + y / 11 * (1.0 + y / 12)))))))))));
}

typedef struct {
    int nx, ny;       /* points                                               */
    int parent;       /* index of the parent grid, -1 for the outermost      */
    int pi0, pj0;     /* parent index of this grid's point (0,0); with the original
                         numerics the point lies a quarter of a parent gridlength
                         to the lower left of that, as the NGM placed its grids */
} NgmGridSpec;

typedef struct {
    int    nz;
    double sigh[NGM_NZMAX + 1];   /* interface sigma = p/ps, 0 at top, 1 at ground */
    int    ngrids;
    NgmGridSpec gs[NGM_MAXGRIDS];
    double dx0;        /* outermost grid spacing at 60N (m)                    */
    double ipole, jpole; /* pole position in outermost-grid index units        */
    double lonc;       /* longitude (deg E) that points straight down the map  */
    double south;      /* modern: how far beyond the equator the outermost grid goes (degrees; ngm_edge.c); 0: it ends in a wall there */
    double dt0;        /* outermost grid time step (s); halves on each nest, but not from the outermost to the next with `south` */
    int    numerics;   /* NGM_NUM_MODERN or NGM_NUM_ORIGINAL                   */
    int    terrain;    /* NGM_TERRAIN_MEAN or NGM_TERRAIN_SMOOTH; ngm_set_numerics picks the one that belongs to the numerics */
    double k4;         /* modern: fourth-order filter coefficient per step; the nests get 1.5 times that, and an outermost grid with `south` half */
    double smooth_hours; /* original: hours between passes of the NGM smoothing (0.5 as in 1988; 3 in 1979; 0 = never) */
    int    smooth_outer; /* original: smooth the hemispheric grid too (default 0: the NGM did not) */
    int    package;    /* NGM_PKG_MODERN or NGM_PKG_ORIGINAL; ngm_set_numerics picks the one that belongs to the numerics */
    double quiet;      /* modern: seconds over which a digital filter calms the start from an analysis (21600), 0 = none */
    int    learned;    /* modern, beyond the equator: 1 = take out what the model gets wrong every time (ngm_learn.c) */
    double rhcrit;     /* modern package: saturation criterion for grid-scale condensation */
    double rad_every;  /* original package: seconds between radiation calculations */
    int    hold_mean;  /* original package: 1 holds the hemispheric mean potential temperature of each
                          layer, as NMC did from October 1987; 0 lets the model cool, as before that.
                          Modern package: 1 holds the mean pressure, temperature and moisture of the tropics */
    int    physics;    /* NGM_PHYS_* bits                                      */
    int    year, month, day;
    double hour;       /* start time (UTC) for the solar geometry              */
} NgmConfig;

typedef struct {
    int id, parent, nchild, child[NGM_MAXGRIDS];
    int nx, ny, pi0, pj0;
    double dx, dt, x0, y0;       /* x0,y0: map coordinates (m) of point (0,0), pole at origin */
    double dtp;                  /* the time that each call of the physics stands for: a step, or two of them */
    double time;                 /* seconds since start                          */
    int steps, bsub;             /* steps in one of the parent's, and in which of them we are */

    /* geometry and surface description, [ny*nx] */
    real *lat, *lon, *mapf, *rmap, *map2, *cor, *dmdx, *dmdy;
    real *phis, *land, *z0, *tg, *tdeep, *alb, *wet, *ice;
    float *fm, *fm2, *fcor, *fmx, *fmy;   /* modern: mapf, map2, cor, dmdx and dmdy in single precision */
    float *fsun, *fsunc, *fsuns;          /* modern package: sine of the latitude; its cosine times that and the sine of the longitude */
    float *hills;                         /* modern package: height of the mountains within the grid square above the mean ground (m) */
    /* modern package: what lies under the air (ngm_ground.c) */
    float *open;                          /* how open the land is: 0 in a forest, 1 in fields and deserts */
    real *swe, *tsnow;                    /* water in the snow on the ground (kg/m2), and the temperature of the snow (K) */
    real *ts1, *ts2, *soilw;              /* temperature of the soil 0-7 and 7-28 cm deep (tdeep: 28-100 cm), and how wet it is, 0..1 */
    int *col, ncol;                       /* the points whose physics this grid does itself */
    float *sdot;                          /* with qi: sigma-dot times surface pressure at the interfaces in the last step (Pa/s) */

    /* prognostic variables */
    real *ps;                    /* surface pressure (Pa), [ny*nx]               */
    real *u, *v, *th, *q;        /* [nz*ny*nx]; k = 0 is the top layer            */
    real *qi;                    /* modern numerics with the modern package: snow on its way down (kg/kg), else 0 */

    /* work space */
    real *ps0, *q0;              /* surface pressure and moisture before the step  */
    real *dps, *sk, *s1, *phps, *w1, *w2;
    real *thvp, *phip, *wf;

    /* accumulated diagnostics, [ny*nx] */
    real *prec, *precc;          /* total and convective precipitation (mm)       */
    real *frozen[3];             /* the part of it that fell as NGM_SNOW, NGM_SLEET and NGM_FREEZING_RAIN (mm) */
    real *cldfrac;               /* diagnosed total cloud fraction                */
    real *shf, *lhf;

    /* ---- original physics only (ngm_phys86.c) ---- */
    real *radh;                  /* heating by radiation (K/s), [nz*ny*nx], held between calls   */
    real *swnet, *lwdn;          /* sunlight absorbed and longwave received by the ground (W/m2) */
    double radtime;              /* model time at which the radiation is next worked out         */

    /* equator symmetry (outermost grid only) */
    int nghost;
    int *gidx, *gsrc;
    real *gwx, *gwy, *gex, *gey, *godd;
    unsigned char *isghost;
    float *lacks;               /* what the model lacks at this time of the year, per second (ngm_learn.c): the surface pressure, and then
                                 * layer by layer the winds, potential temperature and moisture; else 0 */
    real *sponge;                /* weight of the extra smoothing near the equator */

    /* nest boundary band */
    int nband, nspec;            /* points of the band; the first nspec are the prescribed rows */
    int *bidx, *bpar, bend[8];   /* place in the grid, and in the parent; ends of the parts of the band (setup_band) */
    real *bw, *bold, *bnew;      /* weight of the parent's values; the values before and after its step */
    /* parent points covered by a nest (their own physics is skipped) */
    unsigned char *covered;

    /* ---- original numerics only (ngm_lw.c) ----
     * The grid is staggered as in the NGM (Eliassen's arrangement, Arakawa's D grid):
     * H points (ps, th, q) at (i, j), u at (i, j+1/2), v at (i+1/2, j).  The half-step
     * values sit at the box centres (i+1/2, j+1/2), with u at the v points and v at the
     * u points.  Arrays keep the size nx*ny; index (i, j) of a staggered array means the
     * point half a gridlength beyond H point (i, j).  u and v above hold the winds
     * averaged to the H points, for the physics and the charts. */
    real *ud, *vd;                         /* the forecast winds on the staggered points   */
    real *psh, *thh, *qh, *uh, *vh;        /* values at the half step                       */
    real *phisc, *skc, *rtc, *phipc;       /* at the box centres: terrain, (H/p0)^kappa, R T, geopotential */
    real *fx, *fy;                         /* mass fluxes at the half step                  */
    real *cmix;                            /* exchange coefficients for momentum, from the physics */
    real *mapu, *mapv, *mapc;              /* map factor averaged to the u, v and centre points */
    real *hu, *hv, *hc;                    /* surface pressure averaged likewise            */
    real *u0, *v0, *du, *dth, *div;        /* work space */
    unsigned char *fch, *fcu, *fcv;        /* 1 where an H, u or v point is forecast, 0 where it is
                                              filled from the parent, from a nest or across the equator */
    /* equator symmetry: the points filled from their image in the northern hemisphere */
    int ngh, ngu, ngv;
    int *ghdst, *ghsrc, *gudst, *gusu, *gusv, *gvdst, *gvsu, *gvsv;
    real *ghw, *guw, *gvw;                 /* 6 numbers per point: 4 weights, cos and sin of twice the longitude */
} NgmGrid;

typedef struct {
    NgmConfig cfg;
    int nz, ngrids;
    int nf;                     /* fields that the grids hand to each other: 5 with qi, else 4 */
    double sigh[NGM_NZMAX + 1], dsig[NGM_NZMAX], sigf[NGM_NZMAX];
    double ck[NGM_NZMAX], sg1[NGM_NZMAX];
    double ckh[NGM_NZMAX + 1];  /* sigma^kappa at the interfaces                 */
    double re;                  /* map radius of the equator (m)                 */
    double time;                /* seconds since start                           */
    long   nstep;
    double thmean[NGM_NZMAX];   /* hemispheric mean potential temperature at the start, for cfg.hold_mean */
    double tropics[1 + 2 * NGM_NZMAX];  /* modern: means near the equator at the start: pressure, then temperature and moisture of the layers */
    double mass;                /* with cfg.south: the mean pressure north of the tropics at the start (Pa) */
    int    blown;               /* set when the integration has gone unstable    */
    NgmGrid g[NGM_MAXGRIDS];
    struct NgmWork *work;       /* modern: work space of ngm_rk.c                */
    struct NgmIncrement *inc;   /* the correction that observations have asked for (ngm_assim.c), else 0 */
    struct NgmEdge *edge;       /* with cfg.south: the state at the start near the southern edge (ngm_edge.c), else 0 */
    struct NgmFollow *follow;   /* a run that follows the analyses, to learn from (ngm_learn.c), else 0 */
    struct NgmQuiet *quiet;     /* the digital filter while it is at work (ngm_quiet.c), else 0 */
    int    unsettled;           /* the filter is to begin with the next step: after ngm_init_analysis, and after ngm_assimilate if that
                                 * has changed the state at once with the filter at work */
} NgmModel;

/* pressure measured at stations, for ngm_assimilate */
#define NGM_OBS_COMPARE  0      /* only compared with                             */
#define NGM_OBS_USE      1      /* used                                           */
#define NGM_OBS_REJECTED 2      /* was to be used, but does not fit its neighbours */
#define NGM_OBS_OUTSIDE  3      /* the nested grids do not reach it               */
typedef struct {
    double lat, lon, height, p; /* degrees, m, and the pressure there (Pa)        */
    int    use;                 /* NGM_OBS_*                                      */
    double zs, guess, analysis; /* filled in: the model's ground there (m), and its pressure at the station before and after (Pa).
                                 * ngm_assimilate counts in both what is still to come of an earlier correction */
} NgmObs;

/* what the optimum interpolation takes for granted; errors are of the logarithm of pressure, in thousandths,
 * which is as good as hPa at sea level */
typedef struct {
    double spread;              /* distance at which the errors of the first guess are half alike (m) */
    double err_guess, err_obs;  /* standard errors of the first guess and of a station       */
    double err_height;          /* and what a station's adds for every metre between its height and the model's ground */
    double reject;              /* stations further off what their neighbours say than this many standard errors are left out */
    double hours;               /* the correction is fed in evenly over this time; 0, or before a filter that is to begin: at once */
    double wind;                /* how much of the wind that balances it goes with it: 1 all, 0 none */
    double fade;                /* how fast it fades with height: as sigma to this power      */
} NgmAssim;

/* lat-lon pressure-level analysis handed to ngm_init_analysis */
typedef struct {
    int nlat, nlon, nlev;
    double lat0, dlat, lon0, dlon;   /* degrees; lat index 0 is lat0                  */
    const float *plev;               /* hPa, any order                                */
    const float *z, *t, *u, *v, *q;  /* [nlev][nlat][nlon]; z in m, q in kg/kg        */
    const float *zs, *lsm, *tsfc, *ice; /* [nlat][nlon]; terrain (m), land 0..1, K   */
    const float *snow, *tsoil[3], *soilw; /* the same; water in the snow (kg/m2), temperature of the soil 0-7, 7-28 and 28-100 cm
                                           * deep (K), and how wet it is, from 0, where plants wilt, to 1.  0 if there are none */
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
    NGM_F_SNOW,       /* the parts of NGM_F_PRECIP that fell as snow, */
    NGM_F_SLEET,      /* as sleet (ice pellets)                       */
    NGM_F_FRZRAIN,    /* and as freezing rain, mm of water            */
    NGM_F_T2M,        /* temperature 2 m above the ground, deg C      */
    NGM_F_U10,        /* wind 10 m above it, earth-relative m/s       */
    NGM_F_V10,
    NGM_F_COUNT
};

/* core */
#define NGM_LAYOUT_1985 2     /* grids A, B and C at 363, 182 and 91 km; 0: A alone, 1: A and B */
#define NGM_LAYOUT_1991 3     /* 182 km, and a larger inner grid at 91 km */
#define NGM_LAYOUT_2026 4     /* A, B and C at 182, 91 and 45 km, as the modern mode had them in the last days of 2026 */
#define NGM_LAYOUT_FINE 5     /* the same with a larger grid C, and B a little larger */
#define NGM_LAYOUT_WIDE 6     /* the same with a grid A that goes on to 18S, for the modern numerics; 7: without C */
void   ngm_default_config(NgmConfig *c, int layout);
void   ngm_set_numerics(NgmConfig *c, int numerics);   /* choose the numerics, and what goes with them */
int    ngm_set_layers(NgmConfig *c, int nz);            /* modern numerics: 25 layers (the default), 24 or 16 */
NgmModel *ngm_create(const NgmConfig *c);
void   ngm_destroy(NgmModel *M);
void   ngm_step(NgmModel *M);                           /* one outermost-grid time step */
void   ngm_sync_grids(NgmModel *M);                     /* make nests and parents agree  */
void   ngm_xy_to_latlon(const NgmModel *M, double x, double y, double *lat, double *lon);
void   ngm_latlon_to_xy(const NgmModel *M, double lat, double lon, double *x, double *y);
void   ngm_merge_terrain(NgmModel *M);
void   ngm_equator_fill(NgmGrid *g, real *f);
double ngm_qsat(double T, double p);
void   ngm_hydrostatic(NgmModel *M, NgmGrid *g);   /* fills thvp, phip, sk, s1 */
void   ngm_hydrostatic_at(const NgmModel *M, int n2, const real *ps, const real *th, const real *q, const real *phis,
                          real *sk, real *s1, real *phps, real *thvp, real *phip);
void   ngm_vertical_motion(NgmModel *M, NgmGrid *g);   /* fills dps and wf */

/* modern numerics (ngm_rk.c) */
void   ngm_rk_setup(NgmModel *M);                  /* once every grid exists */
void   ngm_rk_free(NgmModel *M);
void   ngm_rk_step(NgmModel *M, NgmGrid *g);       /* one step of the dynamics of one grid, with the filter */

void   ngm_ground_start(NgmGrid *g, size_t ij);    /* modern package: what lies under the surface, at the start (ngm_ground.c) */

/* original numerics (ngm_lw.c) */
void   ngm_lw_setup(NgmModel *M, NgmGrid *g);      /* allocate the staggered-grid arrays of one grid */
void   ngm_lw_finish_setup(NgmModel *M);           /* which points are forecast, once every grid exists */
void   ngm_lw_free(NgmGrid *g);
void   ngm_lw_step(NgmModel *M);                   /* one outermost-grid step of all grids, in the NGM's order */
void   ngm_lw_sync(NgmModel *M);                   /* fill every point that is not forecast */
void   ngm_lw_dynamics(NgmModel *M, NgmGrid *g);   /* one Lax-Wendroff step of ps, th, q, ud, vd */
void   ngm_lw_smooth(NgmModel *M, NgmGrid *g);     /* the NGM's smoothing of u, v, th and q */
void   ngm_lw_to_mass_points(NgmModel *M, NgmGrid *g);   /* u, v from ud, vd */
void   ngm_lw_vertical_motion(NgmModel *M, NgmGrid *g);  /* dps and wf for the vertical-velocity chart */
void   ngm_staggered_xy(const NgmGrid *g, int which, int i, int j, double *x, double *y);  /* which: 0 u point, 1 v point, 2 box centre, 3 H point */
void   ngm_lw_equator(NgmModel *M, NgmGrid *g);
void   ngm_lw_equator_fill(NgmGrid *g, real *f);
void   ngm_lw_merge_terrain(NgmModel *M);

/* initial states */
void   ngm_init_baroclinic(NgmModel *M, int moist, double pert_lon, double pert_lat, double pert_amp);
void   ngm_init_rest(NgmModel *M, double mountain_height);
void   ngm_init_rest_at(NgmModel *M, double mountain_height, double lat0, double lon0, double halfwidth, int tropical);
int    ngm_init_analysis(NgmModel *M, const NgmAnalysis *A);
int    ngm_parse_analysis(const void *buf, size_t nbytes, NgmAnalysis *a, int date[4], float **owned);

/* physics */
void   ngm_physics(NgmModel *M, NgmGrid *g);     /* one step of the package chosen in the configuration */
void   ngm_phys_setup(NgmModel *M);              /* the modern package, once every grid exists */
void   ngm_drift(const NgmModel *M, NgmGrid *g); /* the wind carries falling snow along */
void   ngm_physics86(NgmModel *M, NgmGrid *g);   /* the original package */
void   ngm_hold_mean(NgmModel *M);               /* its hourly correction of the mean temperature */

/* tables of the mean height of the land around points one grid length apart, and of how much of the box around
 * each is land (ngm_terrain.c, made by tools/make_terrain.py) */
typedef struct {
    double dx;              /* the grid length (m)                                         */
    int nx, ny, i0, j0;     /* points, and the first one's place in grid lengths from the pole */
    const short *h;         /* heights (m), [ny*nx]                                        */
    const char *land;       /* share of land in twentieths, from 'a' for none to 'u' for all, [ny*(nx+1)] */
} NgmTerrain;
#define NGM_NTERRAIN 2
extern const NgmTerrain ngm_terrain[NGM_NTERRAIN];      /* the coarser one first */

/* and tables of how rough the land in the box around each point is: the spread of its heights about the grid's own,
 * and the roughness length that the plants on it make */
typedef struct {
    double dx;
    int nx, ny, i0, j0;     /* as above */
    const char *rough;      /* 'a' for less than 20 m, 'b' for 20 m, and 20% more with every letter, [ny*(nx+1)] */
    const char *cover;      /* 'a' where there is no land, 'b' for 5 mm, and 30% more with every letter */
} NgmRoughness;
#define NGM_NROUGHNESS 3
extern const NgmRoughness ngm_roughness[NGM_NROUGHNESS];        /* the coarsest one first; it covers the hemisphere */

/* precipitation type (ngm_ptype.c), for both packages */
int    ngm_precip_type(const NgmModel *M, double ps, const double *T, const double *q);   /* NGM_SNOW ... NGM_RAIN */
void   ngm_add_precip(const NgmModel *M, NgmGrid *g, size_t ij, double rain, double conv, const double *T, const double *q);
void   ngm_add_rain_and_snow(const NgmModel *M, NgmGrid *g, size_t ij, double rain, double snow, double conv, const double *T, const double *q);

/* the parts of the original package that work on one column (layers from the top, SI units) */
int    ngm_mixed_layer(const NgmModel *M, double *th, double *q, double h, double e, double w);
void   ngm_dry_adjust(const NgmModel *M, double *th);
double ngm_kuo(const NgmModel *M, double ps, double dt, const double *dhq, double *T, double *q);
double ngm_gridscale_rain(const NgmModel *M, double ps, double *T, double *q);

/* the NGM's radiation codes (ngm_rad.c); layers count from the top, pressures in hPa */
typedef struct { double flux, decl, eqt; } NgmSun;     /* solar flux (W/m2), declination (radians), equation of time (hours) */
void   ngm_rad_sun(double day, NgmSun *s);
void   ngm_rad_ozone(double lat, double day, int n, const double *p, double *cm);
void   ngm_rad_longwave(int n, const double *pi, const double *p, const double *T, const double *Ti, const double *q,
                        const double *o3, const double *cld, double Ts, double co2, double *up, double *dn);
double ngm_rad_solar(int n, const double *pi, const double *T, const double *q, const double *ozone, const double *tau,
                     double cover, double w0, double s0, double mu, double adir, double adif, double *absd);

/* the southern edge of an outermost grid that goes on beyond the equator (ngm_edge.c) */
void   ngm_edge_start(NgmModel *M, int with_tide);
void   ngm_edge_tide(NgmModel *M);
int    ngm_edge_row(const NgmModel *M, int c, const int **at, const float **values);
void   ngm_edge_draw(NgmModel *M);
void   ngm_edge_free(NgmModel *M);

/* what the model gets wrong every time (ngm_learn.c, and the table of ngm_learned.c, which tools/learn.py writes) */
#define NGM_LEARNED_POINTS (47 * 47)
extern const int ngm_learned_side, ngm_learned_layers, ngm_learned_patterns;
extern const float ngm_learned_unit[];
extern const short ngm_learned_weight[];
extern const signed char ngm_learned_pattern[];
int    ngm_learned_start(NgmModel *M);
void   ngm_learned_add(NgmModel *M, NgmGrid *g);
/* runs that follow the analyses, to find out; not in the browser */
int    ngm_follow_begin(NgmModel *M, const NgmModel *first, double tau);
void   ngm_follow_free(NgmModel *M);
void   ngm_follow_on(NgmModel *M, const NgmModel *A, double to);
double ngm_follow_until(const NgmModel *M);
void   ngm_follow_step(NgmModel *M);
int    ngm_follow_write(const NgmModel *M, const char *path);

/* a quieter start (ngm_quiet.c) */
int    ngm_quiet_half(const NgmModel *M);
void   ngm_quiet_begin(NgmModel *M);
void   ngm_quiet_step(NgmModel *M, void (*step)(NgmModel *));
void   ngm_quiet_free(NgmModel *M);

/* observations (ngm_assim.c) */
void   ngm_assim_defaults(NgmAssim *a);
void   ngm_assim_free(NgmModel *M);
void   ngm_compare(NgmModel *M, NgmObs *o, int n);                         /* fills in what the model has at the stations */
int    ngm_assimilate(NgmModel *M, const NgmAssim *a, NgmObs *o, int n);   /* the number of stations used, -1 if out of memory */
void   ngm_feed_in(NgmModel *M, NgmGrid *g, double dt);                    /* the share of the correction for dt seconds */

/* diagnostics */
double ngm_pressure_at(NgmModel *M, const NgmGrid *g, size_t ij, double z);  /* pressure of a column at height z (m), after ngm_hydrostatic */
void   ngm_diag(NgmModel *M, int grid, int field, float *out);
void   ngm_diag_at(NgmModel *M, int grid, char part, double P, float *out);  /* wind, height or vorticity at a pressure (Pa); not in the browser */
void   ngm_diag_layer(NgmModel *M, int grid, char part, int layer, float *out);  /* temperature, dew point or wind in a layer; not in the browser */
void   ngm_stats(NgmModel *M, int grid, double *psmin, double *psmax, double *vmax, double *mass);
const char *ngm_field_name(int field);

#endif
