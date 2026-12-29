/*
 * ngm_diag.c - output fields on pressure levels and summary statistics
 */
#include "ngm_rows.h"

static const char *names[NGM_F_COUNT] = {
    "mslp", "z500", "avor500", "thick", "z700", "rh", "precip", "omega700",
    "t850", "tsfc", "usfc", "vsfc", "wind250", "psfc", "zs", "land",
    "snow", "sleet", "frzrain", "t2m", "u10", "v10"
};

const char *ngm_field_name(int f) { return (f >= 0 && f < NGM_F_COUNT) ? names[f] : "?"; }

#define LAPSE 0.0065
#define RGAM  (NGM_RD * LAPSE / NGM_G)

static inline double phi_ref(double p)
{
    double x = p / NGM_P0;
    return -NGM_RD * NGM_TREF_B * log(x) + (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - pow(x, NGM_GAM1));
}

/* One column.  What a field needs of its layers is worked out when it is asked for. */
typedef struct {
    const NgmModel *M;
    const NgmGrid *g;
    size_t ij, n2;
    double ps, zs;
} Col;

/* pressure, temperature and geopotential at the middle of layer k */
static inline double p_of(const Col *c, int k) { return c->M->sigf[k] * c->ps; }
static inline double t_of(const Col *c, int k) { return c->g->th[k * c->n2 + c->ij] * c->M->ck[k] * c->g->sk[c->ij]; }
static inline double phi_of(const Col *c, int k) { return phi_ref(p_of(c, k)) + c->g->phip[k * c->n2 + c->ij]; }

/* the layer above pressure P, and the place of P between it and the next one down (linear in ln p) */
static inline int layer_above(const Col *c, double P, double *f)
{
    int k = 0;
    while (k < c->M->nz - 2 && p_of(c, k + 1) < P) k++;
    *f = log(P / p_of(c, k)) / log(p_of(c, k + 1) / p_of(c, k));
    return k;
}

/* What is read off below the ground, sea-level pressure among it, goes by the temperature of the air near the ground:
 * that at NEAR times the surface pressure, where the lowest of the NGM's 16 layers has its middle.  A thinner lowest
 * layer cools so much more at night that by its temperature the pressure over the mountains would rise and fall. */
#define NEAR 0.9825
static double near_ground(const Col *c, double *p)
{
    const int kb = c->M->nz - 1;
    if (c->M->nz <= 16) { *p = p_of(c, kb); return t_of(c, kb); }
    double f;
    int k = layer_above(c, *p = NEAR * c->ps, &f);
    return t_of(c, k) + f * (t_of(c, k + 1) - t_of(c, k));
}

static double height_at(const Col *c, double P)
{
    const int kb = c->M->nz - 1;
    if (P >= p_of(c, kb)) {
        if (P <= c->ps) return (phi_of(c, kb) - NGM_RD * t_of(c, kb) * log(P / p_of(c, kb))) / NGM_G;
        double pn, Tn = near_ground(c, &pn), Ts = Tn * pow(c->ps / pn, RGAM);
        return c->zs + (Ts / LAPSE) * (1.0 - pow(P / c->ps, RGAM));
    }
    double f;
    int k = layer_above(c, P, &f);
    if (f < 0) f = 0;
    double phi = phi_of(c, k), bend = 0.0;
    /* Between two layers the height is not quite linear in ln p, because the temperature changes on the way.  With the
     * NGM's layers that makes up to 15 m, which its charts, and those of the 16 layers here, are without. */
    if (c->M->nz > 16) bend = 0.5 * NGM_RD * (t_of(c, k + 1) - t_of(c, k)) * log(p_of(c, k + 1) / p_of(c, k)) * f * (1.0 - f);
    return (phi + f * (phi_of(c, k + 1) - phi) + bend) / NGM_G;
}

/* pressure at height z: read off the layers above the ground, and below it as sea-level pressure is */
double ngm_pressure_at(NgmModel *M, const NgmGrid *g, size_t ij, double z)
{
    const Col c = { M, g, ij, (size_t)g->nx * g->ny, g->ps[ij], g->phis[ij] / NGM_G };
    if (z <= c.zs) {
        double pn, Tn = near_ground(&c, &pn), Ts = Tn * pow(c.ps / pn, RGAM);
        return c.ps * pow(1.0 + LAPSE * (c.zs - z) / Ts, 1.0 / RGAM);
    }
    double lp0 = log(c.ps), z0 = c.zs;
    for (int k = M->nz - 1; k >= 0; k--) {
        const double lp1 = log(p_of(&c, k)), z1 = phi_of(&c, k) / NGM_G;
        if (z <= z1 || k == 0) return exp(lp0 + (z - z0) / (z1 - z0) * (lp1 - lp0));
        lp0 = lp1; z0 = z1;
    }
    return c.ps;
}

/* interpolate a layer quantity to pressure P (linear in ln p, held constant outside) */
static double layer_at(const Col *c, const real *x, double P)
{
    const int kb = c->M->nz - 1;
    if (P >= p_of(c, kb)) return x[(size_t)kb * c->n2 + c->ij];
    if (P <= p_of(c, 0)) return x[c->ij];
    double f;
    int k = layer_above(c, P, &f);
    const double *y = x + k * c->n2 + c->ij;
    return y[0] + f * (y[c->n2] - y[0]);
}

static double temp_at(const Col *c, double P)
{
    double f, pn;
    const double Tn = near_ground(c, &pn);
    if (P >= pn) return Tn * pow(P / pn, RGAM);
    int k = layer_above(c, P, &f);
    if (f < 0) f = 0;
    return t_of(c, k) + f * (t_of(c, k + 1) - t_of(c, k));
}

/* Between the ground and the lowest layer, 30 m up and more: the temperature 2 m above the ground (K), and the wind 10 m
 * above it as a share of that of the layer, by the exchange between the two (Geleyn 1988).  At the start the temperature of
 * the ground is that of the analysis at 2 m, but only on land: that of the sea and of its ice is their own. */
static double at_2m(const Col *c, double *wind)
{
    const NgmGrid *g = c->g;
    const int kb = c->M->nz - 1, land = g->land[c->ij] > 0.5, solid = land || g->ice[c->ij] > 0.5;
    const size_t o = (size_t)kb * c->n2 + c->ij;
    const double T = t_of(c, kb), q = g->q[o], sk = g->sk[c->ij], ts = g->tg[c->ij], v = sqrt(g->u[o] * g->u[o] + g->v[o] * g->v[o]);
    const double zl = NGM_RD * T * (1 + 0.608 * q) / NGM_G * -log(c->M->sigf[kb]), th = T / (c->M->ck[kb] * sk);
    const double thv = th * (1 + 0.608 * q), ground = ts / sk * (1 + 0.608 * (solid ? q : ngm_qsat(ts, c->ps)));
    const Exchange x = exchange((float)zl, (float)fmax(v, 1.0), (float)thv, (float)ground, solid, (float)g->z0[c->ij],
                                land && g->hills ? g->hills[c->ij] : 0, land && g->open ? g->open[c->ij] : 1);
#define SHARE(z, n, b) ((log(1 + (z) / zl * (exp(n) - 1)) - (x.rib >= 0 ? (z) / zl * ((n) - (b)) : log(1 + (z) / zl * (exp((n) - (b)) - 1)))) / (b))
    *wind = SHARE(10, x.nm, x.bm);
    if (g->time <= 0 && land) return ts;
    return (ts / sk + SHARE(2, x.nh, x.bh) * (th - ts / sk)) * sk;       /* at the pressure of the ground: 2 m make 0.02 degrees */
}

/* absolute vorticity at pressure P, 1e-5/s */
static void vorticity_at(NgmModel *M, NgmGrid *g, double P, float *out)
{
    const int nx = g->nx, ny = g->ny;
    Col c = { M, g, 0, (size_t)nx * ny, 0, 0 };
    real *u = g->w1, *v = g->w2;
    for (size_t ij = 0; ij < c.n2; ij++) {
        c.ij = ij; c.ps = g->ps[ij];
        u[ij] = layer_at(&c, g->u, P) * g->rmap[ij];
        v[ij] = layer_at(&c, g->v, P) * g->rmap[ij];
    }
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            int ii = i < 1 ? 1 : (i > nx - 2 ? nx - 2 : i), jj = j < 1 ? 1 : (j > ny - 2 ? ny - 2 : j);
            int ij = jj * nx + ii;
            double zeta = g->map2[ij] * ((v[ij + 1] - v[ij - 1]) - (u[ij + nx] - u[ij - nx])) / (2.0 * g->dx);
            out[j * nx + i] = (float)((zeta + g->cor[ij]) * 1.0e5);
        }
}

void ngm_diag(NgmModel *M, int gi, int field, float *out)
{
    NgmGrid *g = &M->g[gi];
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    Col c = { M, g, 0, n2, 0, 0 };

    switch (field) {
    case NGM_F_OMEGA700:
        if (g->ud) ngm_lw_vertical_motion(M, g);
        else ngm_vertical_motion(M, g);
        break;
    case NGM_F_MSLP: case NGM_F_Z500: case NGM_F_THICK: case NGM_F_Z700: case NGM_F_RH700: case NGM_F_T850: case NGM_F_TSFC:
    case NGM_F_T2M: case NGM_F_U10: case NGM_F_V10:
        ngm_hydrostatic(M, g);      /* temperature and heights */
    }

    if (field == NGM_F_AVOR500) {
        vorticity_at(M, g, 5.0e4, out);
        return;
    }

    for (size_t ij = 0; ij < n2; ij++) {
        double v = 0.0;
        c.ij = ij; c.ps = g->ps[ij]; c.zs = g->phis[ij] / NGM_G;
        switch (field) {
        case NGM_F_MSLP: {
            double pn, Tn = near_ground(&c, &pn), Ts = Tn * pow(c.ps / pn, RGAM);
            v = 0.01 * c.ps * pow(1.0 + LAPSE * c.zs / Ts, 1.0 / RGAM);
            break;
        }
        case NGM_F_Z500: v = height_at(&c, 5.0e4); break;
        case NGM_F_Z700: v = height_at(&c, 7.0e4); break;
        case NGM_F_THICK: v = height_at(&c, 5.0e4) - height_at(&c, 1.0e5); break;
        case NGM_F_T850: v = temp_at(&c, 8.5e4) - 273.15; break;
        case NGM_F_TSFC: v = t_of(&c, nz - 1) - 273.15; break;
        case NGM_F_PSFC: v = 0.01 * c.ps; break;
        case NGM_F_ZS: v = c.zs; break;
        case NGM_F_LAND: v = g->land[ij]; break;
        case NGM_F_PRECIP: v = g->prec[ij]; break;
        case NGM_F_SNOW: v = g->frozen[NGM_SNOW][ij]; break;
        case NGM_F_SLEET: v = g->frozen[NGM_SLEET][ij]; break;
        case NGM_F_FRZRAIN: v = g->frozen[NGM_FREEZING_RAIN][ij]; break;
        case NGM_F_RH700: {
            double s = 0, w = 0;
            for (int k = 0; k < nz; k++) {
                if (p_of(&c, k) < 4.7e4) continue;
                double rh = g->q[k * n2 + ij] / ngm_qsat(t_of(&c, k), p_of(&c, k));
                if (rh > 1) rh = 1;
                s += rh * M->dsig[k]; w += M->dsig[k];
            }
            v = w > 0 ? 100.0 * s / w : 0.0;
            break;
        }
        case NGM_F_OMEGA700: {
            /* omega = sigma (dps/dt + V.grad ps) + ps sigma-dot, on the layer nearest 700 hPa */
            int i = (int)(ij % nx), j = (int)(ij / nx);
            if (i < 2 || j < 2 || i > nx - 3 || j > ny - 3) { v = 0; break; }
            int k = 0;
            while (k < nz - 1 && p_of(&c, k) < 7.0e4) k++;
            double dpx = (g->ps[ij + 1] - g->ps[ij - 1]) / (2.0 * g->dx);
            double dpy = (g->ps[ij + nx] - g->ps[ij - nx]) / (2.0 * g->dx);
            double adv = g->mapf[ij] * (g->u[k * n2 + ij] * dpx + g->v[k * n2 + ij] * dpy);
            double sd = 0.5 * (g->wf[k * n2 + ij] + g->wf[(k + 1) * n2 + ij]);
            v = 10.0 * (M->sigf[k] * (g->dps[ij] + adv) + sd);
            break;
        }
        case NGM_F_T2M: { double wind; v = at_2m(&c, &wind) - 273.15; break; }
        case NGM_F_USFC: case NGM_F_VSFC: case NGM_F_U10: case NGM_F_V10: {
            double lam = (g->lon[ij] - M->cfg.lonc - 90.0) * NGM_D2R, s = sin(lam), cs = cos(lam);
            double ug = g->u[(size_t)(nz - 1) * n2 + ij], vg = g->v[(size_t)(nz - 1) * n2 + ij], wind = 1;
            if (field == NGM_F_U10 || field == NGM_F_V10) at_2m(&c, &wind);
            v = wind * (field == NGM_F_USFC || field == NGM_F_U10 ? (-ug * s + vg * cs) : (-ug * cs - vg * s));
            break;
        }
        case NGM_F_WIND250: {
            double uu = layer_at(&c, g->u, 2.5e4), vv = layer_at(&c, g->v, 2.5e4);
            v = sqrt(uu * uu + vv * vv);
            break;
        }
        default: v = 0;
        }
        out[ij] = (float)v;
    }
}

void ngm_stats(NgmModel *M, int gi, double *psmin, double *psmax, double *vmax, double *mass)
{
    NgmGrid *g = &M->g[gi];
    const int nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    double mn = 1e30, mx = -1e30, vm = 0, ms = 0, ar = 0;
    for (size_t ij = 0; ij < n2; ij++) {
        if (g->isghost && g->isghost[ij]) continue;
        double p = g->ps[ij];
        if (p < mn) mn = p;
        if (p > mx) mx = p;
        double a = 1.0 / g->map2[ij];
        ms += p * a; ar += a;
        for (int k = 0; k < nz; k++) {
            double uu = g->u[k * n2 + ij], vv = g->v[k * n2 + ij], s = uu * uu + vv * vv;
            if (s > vm) vm = s;
        }
    }
    *psmin = mn; *psmax = mx; *vmax = sqrt(vm); *mass = ms / ar;
}

#ifndef NGM_WASM
/* at pressure P (Pa): 'u' or 'v', the wind towards the east or the north (m/s), 'z', the height (m), or 'a', the absolute vorticity
 * (1e-5/s).  Below the lowest layer the wind is that of this layer, and above the highest one that of the highest. */
void ngm_diag_at(NgmModel *M, int gi, char part, double P, float *out)
{
    NgmGrid *g = &M->g[gi];
    Col c = { M, g, 0, (size_t)g->nx * g->ny, 0, 0 };
    if (part == 'a') { vorticity_at(M, g, P, out); return; }
    if (part == 'z') ngm_hydrostatic(M, g);
    for (size_t ij = 0; ij < c.n2; ij++) {
        c.ij = ij; c.ps = g->ps[ij]; c.zs = g->phis[ij] / NGM_G;
        if (part == 'z') {          /* above the middle of the highest layer by the temperature of that layer */
            const double up = fmin(0.0, log(P / p_of(&c, 0)));
            out[ij] = (float)(height_at(&c, P) - NGM_RD * t_of(&c, 0) * up / NGM_G);
            continue;
        }
        const double lam = (g->lon[ij] - M->cfg.lonc - 90.0) * NGM_D2R, s = sin(lam), cs = cos(lam);
        const double u = layer_at(&c, g->u, P), v = layer_at(&c, g->v, P);
        out[ij] = (float)(part == 'u' ? -u * s + v * cs : -u * cs - v * s);
    }
}

/* How far the dew point (over water, Bolton 1980) is below the temperature T (K) at pressure p (Pa) */
static double below(double T, double q, double p)
{
    const double e = fmax(q, 1e-7) * p / (NGM_EPS + (1 - NGM_EPS) * q), l = log(e / 611.2), t = T - 273.15;
    return fmax(0.0, t - 243.5 * l / (17.67 - l));
}

/* The air above every point as the model has it, for soundings: 't', the temperature (C), 'd', how far the dew point is below it, or
 * 'u' or 'v', the wind towards the east or the north (m/s), in the middle of layer k; with k = nz the first two 2 m above the ground */
void ngm_diag_layer(NgmModel *M, int gi, char part, int k, float *out)
{
    NgmGrid *g = &M->g[gi];
    const int kb = M->nz - 1, low = k > kb;
    Col c = { M, g, 0, (size_t)g->nx * g->ny, 0, 0 };
    if (part == 't' || part == 'd') ngm_hydrostatic(M, g);
    for (size_t ij = 0; ij < c.n2; ij++) {
        const size_t o = (size_t)(low ? kb : k) * c.n2 + ij;
        c.ij = ij; c.ps = g->ps[ij]; c.zs = g->phis[ij] / NGM_G;
        if (part == 't' || part == 'd') {
            double wind;
            const double T = low ? at_2m(&c, &wind) : t_of(&c, k), p = low ? c.ps : p_of(&c, k);
            out[ij] = (float)(part == 't' ? T - 273.15 : below(T, g->q[o], p));
            continue;
        }
        const double lam = (g->lon[ij] - M->cfg.lonc - 90.0) * NGM_D2R, s = sin(lam), cs = cos(lam), u = g->u[o], v = g->v[o];
        out[ij] = (float)(part == 'u' ? -u * s + v * cs : -u * cs - v * s);
    }
}
#endif
