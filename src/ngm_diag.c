/*
 * ngm_diag.c - output fields on pressure levels and summary statistics
 */
#include "ngm.h"

static const char *names[NGM_F_COUNT] = {
    "mslp", "z500", "avor500", "thick", "z700", "rh", "precip", "omega700",
    "t850", "tsfc", "usfc", "vsfc", "wind250", "psfc", "zs", "land",
    "snow", "sleet", "frzrain"
};

const char *ngm_field_name(int f) { return (f >= 0 && f < NGM_F_COUNT) ? names[f] : "?"; }

#define LAPSE 0.0065
#define RGAM  (NGM_RD * LAPSE / NGM_G)

static inline double phi_ref(double p)
{
    double x = p / NGM_P0;
    return -NGM_RD * NGM_TREF_B * log(x) + (NGM_RD * NGM_TREF_A / NGM_GAM1) * (1.0 - pow(x, NGM_GAM1));
}

/* one column: pressure, temperature and geopotential at the layer mid-points */
typedef struct {
    double ps, p[NGM_NZMAX], T[NGM_NZMAX], phi[NGM_NZMAX], zs;
} Col;

static void column(NgmModel *M, NgmGrid *g, int ij, Col *c)
{
    const int nz = M->nz;
    const size_t n2 = (size_t)g->nx * g->ny;
    c->ps = g->ps[ij];
    c->zs = g->phis[ij] / NGM_G;
    for (int k = 0; k < nz; k++) {
        c->p[k] = M->sigf[k] * c->ps;
        c->T[k] = g->th[k * n2 + ij] * M->ck[k] * g->sk[ij];
        c->phi[k] = phi_ref(c->p[k]) + g->phip[k * n2 + ij];
    }
}

static double height_at(const NgmModel *M, const Col *c, double P)
{
    const int nz = M->nz;
    if (P >= c->p[nz - 1]) {
        double Tl = c->T[nz - 1];
        if (P <= c->ps) return (c->phi[nz - 1] - NGM_RD * Tl * log(P / c->p[nz - 1])) / NGM_G;
        double Ts = Tl * pow(c->ps / c->p[nz - 1], RGAM);
        return c->zs + (Ts / LAPSE) * (1.0 - pow(P / c->ps, RGAM));
    }
    int k = 0;
    while (k < nz - 2 && c->p[k + 1] < P) k++;
    double f = log(P / c->p[k]) / log(c->p[k + 1] / c->p[k]);
    if (f < 0) f = 0;
    return (c->phi[k] + f * (c->phi[k + 1] - c->phi[k])) / NGM_G;
}

/* interpolate a layer quantity to pressure P (linear in ln p, held constant outside) */
static double layer_at(const NgmModel *M, const Col *c, const real *x, size_t n2, int ij, double P)
{
    const int nz = M->nz;
    if (P >= c->p[nz - 1]) return x[(size_t)(nz - 1) * n2 + ij];
    if (P <= c->p[0]) return x[ij];
    int k = 0;
    while (k < nz - 2 && c->p[k + 1] < P) k++;
    double f = log(P / c->p[k]) / log(c->p[k + 1] / c->p[k]);
    return x[k * n2 + ij] + f * (x[(k + 1) * n2 + ij] - x[k * n2 + ij]);
}

static double temp_at(const NgmModel *M, const Col *c, double P)
{
    const int nz = M->nz;
    if (P >= c->p[nz - 1]) return c->T[nz - 1] * pow(P / c->p[nz - 1], RGAM);
    int k = 0;
    while (k < nz - 2 && c->p[k + 1] < P) k++;
    double f = log(P / c->p[k]) / log(c->p[k + 1] / c->p[k]);
    if (f < 0) f = 0;
    return c->T[k] + f * (c->T[k + 1] - c->T[k]);
}

void ngm_diag(NgmModel *M, int gi, int field, float *out)
{
    NgmGrid *g = &M->g[gi];
    const int nx = g->nx, ny = g->ny, nz = M->nz;
    const size_t n2 = (size_t)nx * ny;
    Col c;

    if (field == NGM_F_OMEGA700) {
        if (g->ud) ngm_lw_vertical_motion(M, g);
        else ngm_tendencies(M, g);
    } else ngm_hydrostatic(M, g);

    if (field == NGM_F_AVOR500) {
        real *u5 = g->w1, *v5 = g->w2;
        for (size_t ij = 0; ij < n2; ij++) {
            column(M, g, (int)ij, &c);
            u5[ij] = layer_at(M, &c, g->u, n2, (int)ij, 5.0e4) * g->rmap[ij];
            v5[ij] = layer_at(M, &c, g->v, n2, (int)ij, 5.0e4) * g->rmap[ij];
        }
        for (int j = 0; j < ny; j++)
            for (int i = 0; i < nx; i++) {
                int ii = i < 1 ? 1 : (i > nx - 2 ? nx - 2 : i), jj = j < 1 ? 1 : (j > ny - 2 ? ny - 2 : j);
                int ij = jj * nx + ii;
                double zeta = g->map2[ij] * ((v5[ij + 1] - v5[ij - 1]) - (u5[ij + nx] - u5[ij - nx])) / (2.0 * g->dx);
                out[j * nx + i] = (float)((zeta + g->cor[ij]) * 1.0e5);
            }
        return;
    }

    for (size_t ij = 0; ij < n2; ij++) {
        double v = 0.0;
        column(M, g, (int)ij, &c);
        switch (field) {
        case NGM_F_MSLP: {
            double Ts = c.T[nz - 1] * pow(c.ps / c.p[nz - 1], RGAM);
            v = 0.01 * c.ps * pow(1.0 + LAPSE * c.zs / Ts, 1.0 / RGAM);
            break;
        }
        case NGM_F_Z500: v = height_at(M, &c, 5.0e4); break;
        case NGM_F_Z700: v = height_at(M, &c, 7.0e4); break;
        case NGM_F_THICK: v = height_at(M, &c, 5.0e4) - height_at(M, &c, 1.0e5); break;
        case NGM_F_T850: v = temp_at(M, &c, 8.5e4) - 273.15; break;
        case NGM_F_TSFC: v = c.T[nz - 1] - 273.15; break;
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
                if (c.p[k] < 4.7e4) continue;
                double rh = g->q[k * n2 + ij] / ngm_qsat(c.T[k], c.p[k]);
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
            while (k < nz - 1 && c.p[k] < 7.0e4) k++;
            double dpx = (g->ps[ij + 1] - g->ps[ij - 1]) / (2.0 * g->dx);
            double dpy = (g->ps[ij + nx] - g->ps[ij - nx]) / (2.0 * g->dx);
            double adv = g->mapf[ij] * (g->u[k * n2 + ij] * dpx + g->v[k * n2 + ij] * dpy);
            double sd = 0.5 * (g->wf[k * n2 + ij] + g->wf[(k + 1) * n2 + ij]);
            v = 10.0 * (M->sigf[k] * (g->dps[ij] + adv) + sd);
            break;
        }
        case NGM_F_USFC: case NGM_F_VSFC: {
            double lam = (g->lon[ij] - M->cfg.lonc - 90.0) * NGM_D2R, s = sin(lam), cs = cos(lam);
            double ug = g->u[(size_t)(nz - 1) * n2 + ij], vg = g->v[(size_t)(nz - 1) * n2 + ij];
            v = field == NGM_F_USFC ? (-ug * s + vg * cs) : (-ug * cs - vg * s);
            break;
        }
        case NGM_F_WIND250: {
            double uu = layer_at(M, &c, g->u, n2, (int)ij, 2.5e4), vv = layer_at(M, &c, g->v, n2, (int)ij, 2.5e4);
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
