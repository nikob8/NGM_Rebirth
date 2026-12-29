/*
 * ngm_init.c - initial states: idealised test cases and real analyses
 */
#include "ngm.h"

static void earth_to_grid(const NgmModel *M, double lon, double ue, double vn, double *ug, double *vg)
{
    double lam = (lon - M->cfg.lonc - 90.0) * NGM_D2R;
    double s = sin(lam), c = cos(lam);
    *ug = -ue * s - vn * c;
    *vg = ue * c - vn * s;
}

static void smooth121(real *f, int nx, int ny, real *tmp, int passes)
{
    for (int p = 0; p < passes; p++) {
        memcpy(tmp, f, sizeof(real) * nx * ny);
        for (int j = 1; j < ny - 1; j++)
            for (int i = 1; i < nx - 1; i++) {
                int ij = j * nx + i;
                f[ij] = 0.25 * tmp[ij] + 0.125 * (tmp[ij - 1] + tmp[ij + 1] + tmp[ij - nx] + tmp[ij + nx]) +
                        0.0625 * (tmp[ij - nx - 1] + tmp[ij - nx + 1] + tmp[ij + nx - 1] + tmp[ij + nx + 1]);
            }
    }
}

/* ------------------------------------------------------------------ */
/* Jablonowski-Williamson (2006) baroclinic wave                       */
/* ------------------------------------------------------------------ */

/* zonal wind of the test at one place, with the perturbation that starts the wave */
static double jw_wind(double lat, double lon, double eta, double pert_lon, double pert_lat, double pert_amp)
{
    const double u0 = 35.0, eta0 = 0.252, a = NGM_AE;
    double phi = lat * NGM_D2R, sp = sin(phi), cp = cos(phi);
    double pl = pert_lon * NGM_D2R, pp = pert_lat * NGM_D2R;
    double cd = sin(pp) * sp + cos(pp) * cp * cos(lon * NGM_D2R - pl);
    if (cd > 1) cd = 1;
    if (cd < -1) cd = -1;
    double rr = a * atan2(sqrt(1 - cd * cd), cd) / (a / 10.0);
    double ce = cos((eta - eta0) * NGM_PI / 2.0), s2 = sin(2.0 * phi);
    return u0 * pow(ce, 1.5) * s2 * s2 + pert_amp * exp(-rr * rr);
}

/* original numerics: the same wind evaluated at the staggered wind points */
static void jw_stagger(NgmModel *M, double pert_lon, double pert_lat, double pert_amp)
{
    const int nz = M->nz;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        if (!g->ud) continue;
        const size_t n2 = (size_t)g->nx * g->ny;
        for (int which = 0; which < 2; which++)
            for (int j = 0; j < g->ny; j++)
                for (int i = 0; i < g->nx; i++) {
                    double x, y, lat, lon, ug, vg;
                    ngm_staggered_xy(g, which, i, j, &x, &y);
                    ngm_xy_to_latlon(M, x, y, &lat, &lon);
                    for (int k = 0; k < nz; k++) {
                        earth_to_grid(M, lon, jw_wind(lat, lon, M->sigf[k], pert_lon, pert_lat, pert_amp), 0.0, &ug, &vg);
                        if (which) g->vd[k * n2 + (size_t)j * g->nx + i] = vg;
                        else g->ud[k * n2 + (size_t)j * g->nx + i] = ug;
                    }
                }
    }
}

void ngm_init_baroclinic(NgmModel *M, int moist, double pert_lon, double pert_lat, double pert_amp)
{
    const double u0 = 35.0, eta0 = 0.252, etat = 0.2, T0 = 288.0, gam = 0.005, dT = 4.8e5;
    const double a = NGM_AE, om = NGM_OMEGA;
    const int nz = M->nz;
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) {
            double phi = g->lat[ij] * NGM_D2R, lon = g->lon[ij];
            double sp = sin(phi), cp = cos(phi);
            double A1 = -2.0 * pow(sp, 6) * (cp * cp + 1.0 / 3.0) + 10.0 / 63.0;
            double A2 = 1.6 * cp * cp * cp * (sp * sp + 2.0 / 3.0) - NGM_PI / 4.0;
            double c0 = pow(cos((1.0 - eta0) * NGM_PI / 2.0), 1.5);
            g->phis[ij] = u0 * c0 * (A1 * u0 * c0 + A2 * a * om);
            g->ps[ij] = NGM_P0;
            g->land[ij] = 0.0;
            /* great-circle distance to the perturbation centre */
            double pl = pert_lon * NGM_D2R, pp = pert_lat * NGM_D2R;
            double cd = sin(pp) * sp + cos(pp) * cp * cos(lon * NGM_D2R - pl);
            if (cd > 1) cd = 1;
            if (cd < -1) cd = -1;
            double rr = a * atan2(sqrt(1 - cd * cd), cd) / (a / 10.0);
            double up = pert_amp * exp(-rr * rr);
            for (int k = 0; k < nz; k++) {
                double eta = M->sigf[k], ev = (eta - eta0) * NGM_PI / 2.0;
                double ce = cos(ev);
                double tbar = T0 * pow(eta, NGM_RD * gam / NGM_G);
                if (eta < etat) tbar += dT * pow(etat - eta, 5);
                double T = tbar + 0.75 * (eta * NGM_PI * u0 / NGM_RD) * sin(ev) * sqrt(ce) *
                           (A1 * 2.0 * u0 * pow(ce, 1.5) + A2 * a * om);
                double s2 = sin(2.0 * phi);
                double ue = u0 * pow(ce, 1.5) * s2 * s2 + up;
                double ug, vg;
                earth_to_grid(M, lon, ue, 0.0, &ug, &vg);
                size_t o = (size_t)k * n2 + ij;
                g->u[o] = ug;
                g->v[o] = vg;
                double qv = 0.0;
                if (moist) {
                    double rh = 0.85 * pow(eta, 1.5);
                    qv = rh * ngm_qsat(T, eta * NGM_P0);
                    if (qv > 0.02) qv = 0.02;
                    T = T / (1.0 + 0.608 * qv);   /* keep the virtual temperature of the balanced state */
                }
                g->q[o] = qv;
                g->th[o] = T / M->ck[k];
            }
            /* aquaplanet with sea temperature tied to the lowest-layer air */
            double Ts = g->th[(size_t)(nz - 1) * n2 + ij] * M->ck[nz - 1] + 1.0;
            g->tg[ij] = g->tdeep[ij] = Ts;
            g->z0[ij] = 1e-4; g->alb[ij] = 0.08; g->wet[ij] = 1.0;
        }
    }
    jw_stagger(M, pert_lon, pert_lat, pert_amp);
    ngm_edge_start(M, 0);
    ngm_merge_terrain(M);
    ngm_sync_grids(M);
}

/* ------------------------------------------------------------------ */
/* atmosphere at rest over a mountain (checks the pressure-gradient force) */
/* ------------------------------------------------------------------ */

static double rest_temp(double p, int tropical)
{
    if (!tropical) {
        double T = 288.0 * pow(p / NGM_P0, 0.19);
        return T < 210.0 ? 210.0 : T;
    }
    /* warm troposphere, sharp cold tropopause at 100 hPa, stratosphere warming upward */
    if (p >= 1.0e4) return 300.0 * pow(p / NGM_P0, 0.19);
    return 300.0 * pow(0.1, 0.19) * pow(1.0e4 / p, 0.1);
}

/* height of pressure p in the resting atmosphere, by numerical integration */
static double rest_ps(double zs, int tropical)
{
    /* integrate d(ln p) = -g dz / (R T) upward from 1000 hPa in small steps */
    double lp = log(NGM_P0), z = 0.0;
    const double dz = 5.0;
    while (z < zs) {
        double h = zs - z < dz ? zs - z : dz;
        double T = rest_temp(exp(lp), tropical);
        lp -= NGM_G * h / (NGM_RD * T);
        z += h;
    }
    return exp(lp);
}

void ngm_init_rest_at(NgmModel *M, double mountain_height, double lat0, double lon0, double halfwidth, int tropical)
{
    const int nz = M->nz;
    double xm, ym;
    ngm_latlon_to_xy(M, lat0, lon0, &xm, &ym);
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) {
            double x = g->x0 + (ij % g->nx) * g->dx, y = g->y0 + (ij / g->nx) * g->dx;
            double r2 = ((x - xm) * (x - xm) + (y - ym) * (y - ym)) / (halfwidth * halfwidth);
            g->phis[ij] = NGM_G * mountain_height * exp(-r2);
            g->land[ij] = g->phis[ij] > 50.0 ? 1.0 : 0.0;
        }
    }
    ngm_merge_terrain(M);
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) {
            double ps = rest_ps(g->phis[ij] / NGM_G, tropical);
            g->ps[ij] = ps;
            double sk = pow(ps / NGM_P0, NGM_KAPPA);
            for (int k = 0; k < nz; k++) {
                size_t o = (size_t)k * n2 + ij;
                /* layer-mean temperature of the resting profile */
                double T = 0;
                for (int s = 0; s < 8; s++) {
                    double sg = M->sigh[k] + (s + 0.5) / 8.0 * M->dsig[k];
                    T += rest_temp(sg * ps, tropical) / 8.0;
                }
                g->th[o] = T / (M->ck[k] * sk);
                g->u[o] = g->v[o] = g->q[o] = 0.0;
            }
            g->tg[ij] = g->tdeep[ij] = rest_temp(ps, tropical);
        }
        if (g->ud) {
            memset(g->ud, 0, sizeof(real) * n2 * nz);
            memset(g->vd, 0, sizeof(real) * n2 * nz);
        }
    }
    ngm_edge_start(M, 0);
    ngm_sync_grids(M);
}

void ngm_init_rest(NgmModel *M, double mountain_height)
{
    ngm_init_rest_at(M, mountain_height, 40.0, -105.0, 1.0e6, 0);
}

/* ------------------------------------------------------------------ */
/* real analysis on pressure levels                                    */
/* ------------------------------------------------------------------ */

typedef struct { int i0, i1, j0, j1; double wx, wy; } LLW;

static void ll_weights(const NgmAnalysis *A, double lat, double lon, LLW *w)
{
    double fj = (lat - A->lat0) / A->dlat;
    if (fj < 0) fj = 0;
    if (fj > A->nlat - 1) fj = A->nlat - 1;
    int j0 = (int)floor(fj);
    if (j0 > A->nlat - 2) j0 = A->nlat - 2;
    w->j0 = j0; w->j1 = j0 + 1; w->wy = fj - j0;
    double fi = (lon - A->lon0) / A->dlon;
    double per = 360.0 / A->dlon;
    while (fi < 0) fi += per;
    while (fi >= per) fi -= per;
    int i0 = (int)floor(fi);
    w->wx = fi - i0;
    w->i0 = i0 % A->nlon;
    w->i1 = (i0 + 1) % A->nlon;
}

static inline double ll_get(const float *f, int nlon, const LLW *w)
{
    return (1 - w->wy) * ((1 - w->wx) * f[w->j0 * nlon + w->i0] + w->wx * f[w->j0 * nlon + w->i1]) +
           w->wy * ((1 - w->wx) * f[w->j1 * nlon + w->i0] + w->wx * f[w->j1 * nlon + w->i1]);
}

/* The same between four by four points, with polynomials of the third degree.  A straight line from point to point
 * cuts the top off every ridge and fills every trough.  `within` keeps the value between those of the four points
 * around, for moisture, which can change so much from one point to the next that the polynomials overshoot. */
static double ll_cubic(const NgmAnalysis *A, const float *f, const LLW *w, int within)
{
    if (w->j0 < 1 || w->j0 > A->nlat - 3) return ll_get(f, A->nlon, w);
    const double x = w->wx, y = w->wy;
    const double cx[4] = { -x * (x - 1) * (x - 2) / 6, (x + 1) * (x - 1) * (x - 2) / 2, -(x + 1) * x * (x - 2) / 2, (x + 1) * x * (x - 1) / 6 };
    const double cy[4] = { -y * (y - 1) * (y - 2) / 6, (y + 1) * (y - 1) * (y - 2) / 2, -(y + 1) * y * (y - 2) / 2, (y + 1) * y * (y - 1) / 6 };
    double sum = 0, lo = 1e30, hi = -1e30;
    for (int b = 0; b < 4; b++)
        for (int a = 0; a < 4; a++) {
            const double v = f[(size_t)(w->j0 + b - 1) * A->nlon + (w->i0 + a - 1 + A->nlon) % A->nlon];
            sum += cy[b] * cx[a] * v;
            if (a == 0 || a == 3 || b == 0 || b == 3) continue;
            if (v < lo) lo = v;
            if (v > hi) hi = v;
        }
    return !within ? sum : sum < lo ? lo : sum > hi ? hi : sum;
}

static inline double field_at(const NgmAnalysis *A, const float *f, const LLW *w, int close, int within)
{
    return close ? ll_cubic(A, f, w, within) : ll_get(f, A->nlon, w);
}

/* Between two levels of the analysis, which are up to 150 mb apart, the virtual temperature is not that of a straight
 * line in ln p.  But the heights of the two say how warm the air between them is on average, by the hydrostatic
 * equation.  So it is taken from the parabola that has this mean, `more` degrees above that of the straight line, a
 * part x of the way down from level l-1 to level l.  Against ten more levels of a GFS analysis the straight line is
 * wrong by 0.6 to 1.2 degrees above the ground, and the parabola by 0.2 to 0.7. */
static double between(const double *tv, int l, double x, double more)
{
    return tv[l - 1] + x * (tv[l] - tv[l - 1]) + 6.0 * more * x * (1.0 - x);
}

/* the part of the way from level l-1 to level l where the height is z, if the air between them has these temperatures */
static double way_down(const double *lnp, const double *zc, const double *tv, int l, double more, double z)
{
    const double r = NGM_RD * (lnp[l] - lnp[l - 1]) / NGM_G;
    double x = (zc[l - 1] - z) / (zc[l - 1] - zc[l]);
    for (int n = 0; n < 3; n++) {
        const double is = zc[l - 1] - r * x * (tv[l - 1] + x * (0.5 * (tv[l] - tv[l - 1]) + more * (3.0 - 2.0 * x)));
        x += (is - z) / (r * between(tv, l, x, more));
    }
    return x;
}

/* The model has a wall at the equator with a symmetry condition, so the starting fields
 * are made symmetric there: weight 1 at the equator falling to 0 at 20N, as the NGM did.
 * Returns the weight given to the symmetric part; 0 if the analysis lacks the mirror row, or the model has no wall. */
static double sym_weight(const NgmModel *M, const NgmAnalysis *A, double lat)
{
    const double band = 20.0;
    if (lat >= band || M->cfg.south > 0) return 0.0;
    double south = A->dlat > 0 ? A->lat0 : A->lat0 + (A->nlat - 1) * A->dlat;
    if (-lat < south) return 0.0;
    return 0.5 * (1.0 + cos(NGM_PI * lat / band));
}

/* Wind along the grid axes in every layer, at a place where the surface pressure is ps.
 * The same steps as for the mass points in ngm_init_analysis; used by the original
 * numerics to read the analysis directly at the staggered wind points. */
static void analysis_wind(const NgmModel *M, const NgmAnalysis *A, int nl, const int *ord, const double *lnp,
                          double lat, double lon, double ps, double *ug, double *vg)
{
    const int nz = M->nz;
    const size_t an2 = (size_t)A->nlat * A->nlon;
    double uc[64], vc[64];
    LLW w, wm;
    if (lat < 0) lat = -lat;
    double ws = sym_weight(M, A, lat);
    ll_weights(A, lat, lon, &w);
    ll_weights(A, -lat, lon, &wm);
    for (int l = 0; l < nl; l++) {
        size_t o = (size_t)ord[l] * an2;
        uc[l] = ll_get(A->u + o, A->nlon, &w);
        vc[l] = ll_get(A->v + o, A->nlon, &w);
        if (ws > 0) {
            uc[l] += ws * 0.5 * (ll_get(A->u + o, A->nlon, &wm) - uc[l]);
            vc[l] -= ws * 0.5 * (ll_get(A->v + o, A->nlon, &wm) + vc[l]);   /* odd */
        }
    }
    double taper = (ws > 0 || lat >= 20.0) ? 1.0 : 0.5 * (1.0 - cos(NGM_PI * lat / 20.0));
    for (int k = 0; k < nz; k++) {
        double lp = log(M->sigf[k] * ps), ue, vn;
        if (lp <= lnp[0]) {
            ue = uc[0]; vn = vc[0];
        } else if (lp >= lnp[nl - 1]) {
            ue = uc[nl - 1]; vn = vc[nl - 1];
        } else {
            int l = 1;
            while (lnp[l] < lp) l++;
            double f = (lp - lnp[l - 1]) / (lnp[l] - lnp[l - 1]);
            ue = uc[l - 1] + f * (uc[l] - uc[l - 1]);
            vn = vc[l - 1] + f * (vc[l] - vc[l - 1]);
        }
        earth_to_grid(M, lon, ue, vn * taper, &ug[k], &vg[k]);
    }
}

/* Mean height of the land around a point of a nested grid with spacing dx, and how much of the box around it is
 * land, from 0 to 1, from the table in ngm_terrain.c that suits the grid.  Points of the table within dx of it
 * count, the nearer the more: on a grid with the table's own spacing that is the point itself, on one twice as
 * coarse nine of them.  Negative where the table does not reach. */
static double mean_height(double x, double y, double dx, double *land)
{
    const NgmTerrain *t = ngm_terrain;
    while (t < ngm_terrain + NGM_NTERRAIN - 1 && t[1].dx > 0.75 * dx) t++;
    const double r = dx > t->dx ? dx / t->dx : 1.0;
    const double fi = x / t->dx - t->i0, fj = y / t->dx - t->j0;
    double sum = 0, wsum = 0, share = 0;
    for (int j = (int)floor(fj - r); j <= fj + r; j++)
        for (int i = (int)floor(fi - r); i <= fi + r; i++) {
            const double wi = 1.0 - fabs(i - fi) / r, wj = 1.0 - fabs(j - fj) / r;
            if (wi < 1e-3 || wj < 1e-3) continue;
            if (i < 0 || j < 0 || i >= t->nx || j >= t->ny) return -1.0;
            sum += wi * wj * t->h[j * t->nx + i];
            share += wi * wj * (t->land[j * (t->nx + 1) + i] - 'a');
            wsum += wi * wj;
        }
    *land = share / (20.0 * wsum);
    return sum / wsum;
}

/* How rough the land in a grid square of width dx is, from the table whose grid is the most like this one: returns the
 * roughness length that its plants make (m), 0 if the table has no land there.  *hills is how high the mountains within the
 * square stand above its mean ground (m), twice the spread of the heights there, as in Lott and Miller (1997). */
static double roughness(double x, double y, double dx, float *hills)
{
    const NgmRoughness *t = ngm_roughness;
    while (t < ngm_roughness + NGM_NROUGHNESS - 1 && t[1].dx > 0.75 * dx) t++;
    for (;; t--) {                      /* a coarser one where it does not reach */
        const int i = (int)floor(x / t->dx - t->i0 + 0.5), j = (int)floor(y / t->dx - t->j0 + 0.5);
        if (i >= 0 && j >= 0 && i < t->nx && j < t->ny) {
            const int at = j * (t->nx + 1) + i, step = t->rough[at] - 'a', plants = t->cover[at] - 'a';
            *hills = step ? (float)(2.0 * 20.0 * pow(1.2, step - 1)) : 0.0f;
            return plants ? 0.005 * pow(1.3, plants - 1) : 0.0;
        }
        if (t == ngm_roughness) { *hills = 0; return 0.0; }
    }
}

/* A field of the analysis at a place on land, or on water, from the points of the analysis that are of the same
 * kind: those of the four around the place, or else the nearest within `far` grid lengths of these.  A mean of
 * all four would put water of 0 C off a frozen coast, and warm the coast.  If there are none it returns `other`.
 * A temperature on land goes from the height of the ground in the analysis to that in the model, zs, by `lapse` (K/m). */
static double of_its_kind(const NgmAnalysis *A, const float *f, double lat, double lon, int water, int far, double other, double zs, double lapse)
{
    double fi = (lon - A->lon0) / A->dlon, fj = (lat - A->lat0) / A->dlat;
    const int i0 = (int)floor(fi), j0 = (int)floor(fj);
    fi -= i0; fj -= j0;
    for (int r = 0; r <= far; r++) {
        double sum = 0, wsum = 0;
        for (int j = -r; j <= 1 + r; j++)
            for (int i = -r; i <= 1 + r; i++) {
                if (r && j > -r && j < 1 + r && i > -r && i < 1 + r) continue;        /* looked at before */
                if (j0 + j < 0 || j0 + j >= A->nlat) continue;
                const size_t o = (size_t)(j0 + j) * A->nlon + ((i0 + i) % A->nlon + A->nlon) % A->nlon;
                if ((A->lsm[o] < 0.5f) != water) continue;
                const double di = fabs(i - fi), dj = fabs(j - fj), w = r ? 1.0 / (di * di + dj * dj) : (1.0 - di) * (1.0 - dj) + 1e-6;
                sum += w * (f[o] + lapse * (A->zs[o] - zs));
                wsum += w;
            }
        if (wsum > 0) return sum / wsum;
    }
    return other;
}

/* How wet the soil is, from 0 to 1, where the analysis does not say it.  The humidity of the air some 50 to 150 hPa above
 * the ground has to tell: with the same wetness everywhere, July afternoons came out right where that air was humid, and 5
 * degrees too cool where it was dry.  With this one the error is about the same in both. */
static double soil_wetness(const NgmModel *M, const NgmGrid *g, size_t ij)
{
    const size_t n2 = (size_t)g->nx * g->ny;
    const double ps = g->ps[ij], sk = pow(ps / NGM_P0, NGM_KAPPA), top = 0.825, bottom = 0.965;
    double rh = 0, sum = 0;
    for (int k = 0; k < M->nz; k++) {
        const double a = M->sigh[k] > top ? M->sigh[k] : top, b = M->sigh[k + 1] < bottom ? M->sigh[k + 1] : bottom;
        if (b - a < 1e-9) continue;
        const size_t o = (size_t)k * n2 + ij;
        rh += (b - a) * g->q[o] / ngm_qsat(g->th[o] * M->ck[k] * sk, M->sigf[k] * ps);
        sum += b - a;
    }
    double x = (rh / sum - 0.25) / (0.80 - 0.25);
    x = x < 0 ? 0 : (x > 1 ? 1 : x);
    return x * x;
}

/* The snow and the soil of the modern package at the start, at a grid point on land.  An analysis that does not have them
 * still tells where snow is likely, by the temperature of the air; and under snow the soil is close to the freezing point,
 * however cold that air is. */
static void snow_and_soil(const NgmModel *M, NgmGrid *g, const NgmAnalysis *A, size_t ij)
{
    const double ts = g->tg[ij], zs = g->phis[ij] / NGM_G, lat = g->lat[ij], lon = g->lon[ij], lapse = 0.0065;
    const int snowy = ts < 271.0;
    if (A->snow) {
        g->swe[ij] = of_its_kind(A, A->snow, lat, lon, 0, 3, snowy ? 30.0 : 0.0, 0, 0);
        g->ts1[ij] = of_its_kind(A, A->tsoil[0], lat, lon, 0, 3, ts, zs, lapse);
        g->ts2[ij] = of_its_kind(A, A->tsoil[1], lat, lon, 0, 3, ts, zs, lapse);
        g->tdeep[ij] = of_its_kind(A, A->tsoil[2], lat, lon, 0, 3, ts, zs, lapse);
        g->soilw[ij] = of_its_kind(A, A->soilw, lat, lon, 0, 3, 0.5, 0, 0);
    } else {
        g->swe[ij] = snowy ? 30.0 : 0.0;
        g->ts1[ij] = g->ts2[ij] = g->tdeep[ij] = snowy ? 272.0 : ts;
        g->soilw[ij] = soil_wetness(M, g, ij);
    }
}

/* The air above the highest analysed level, at pressure exp(lntop), in one column (layers n2 numbers apart).
 * The wind is held constant with height up there, and the temperature has to be one that goes with such a wind:
 * the same everywhere, tmean.  The analysed temperature of the highest level, carried on upwards, will not do.
 * It is some 30 degrees lower over the pole than elsewhere, so that wind and heights do not balance in the top
 * layer, and as they adjust, pressure waves of up to 5 hPa run around the hemisphere. */
static void settle_top(const NgmModel *M, double ps, double lntop, double tmean, real *th, size_t n2)
{
    const double sk = pow(ps / NGM_P0, NGM_KAPPA);
    for (int k = M->nz - 2; k >= 0; k--) {
        const double lp = log(M->sigf[k] * ps), lq = log(M->sigf[k + 1] * ps), lt = lq > lntop ? lntop : lq;
        if (lp >= lntop) continue;
        /* the geopotential between this layer and the one below, and the model's hydrostatic relation turned around */
        const double below = th[(k + 1) * n2], dphi = NGM_RD * (below * M->ck[k + 1] * sk * (lq - lt) + tmean * (lt - lp));
        th[k * n2] = 2.0 * dphi / (NGM_CP * (M->ck[k + 1] - M->ck[k]) * sk) - below;
    }
}

/* The thirteen levels that all analyses had until the end of December 2026.  Later ones from the GFS have more, which only
 * the modern mode's 24 layers read: the original mode's forecasts stay as they were. */
static int is_standard(float p)
{
    static const float level[13] = { 50, 100, 150, 200, 250, 300, 400, 500, 600, 700, 850, 925, 1000 };
    for (int i = 0; i < 13; i++) if (fabs(p - level[i]) < 0.5) return 1;
    return 0;
}

int ngm_init_analysis(NgmModel *M, const NgmAnalysis *A)
{
    const int nz = M->nz;
    const int close = nz > 16;       /* the modern mode's 24 layers get more out of the analysis than 16 ever did */
    if (A->nlev < 3 || A->nlev > 64) return -1;
    /* the levels to read, and their order from the top down */
    int ord[64], nl = 0;
    for (int i = 0; i < A->nlev; i++) if (is_standard(A->plev[i])) ord[nl++] = i;
    if (close || nl < 13) for (nl = 0; nl < A->nlev; nl++) ord[nl] = nl;
    for (int i = 0; i < nl; i++)
        for (int j = i + 1; j < nl; j++)
            if (A->plev[ord[j]] < A->plev[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
    double lnp[64], zc[64], tc[64], uc[64], vc[64], qc[64], tv[64], more[64];
    for (int l = 0; l < nl; l++) lnp[l] = log(A->plev[ord[l]] * 100.0);
    const size_t an2 = (size_t)A->nlat * A->nlon;
    double tmean = 0, wsum = 0;      /* mean temperature of the northern hemisphere at the highest level */
    for (int j = 0; j < A->nlat; j++) {
        const double lat = A->lat0 + j * A->dlat, w = lat < 0 ? 0.0 : cos(lat * NGM_D2R);
        for (int i = 0; i < A->nlon; i++) { tmean += w * A->t[(size_t)ord[0] * an2 + (size_t)j * A->nlon + i]; wsum += w; }
    }
    tmean /= wsum;

    const int wall = !(M->cfg.south > 0);
    /* surface description first, so that terrain can be reconciled between grids */
    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        const int mean = M->cfg.terrain == NGM_TERRAIN_MEAN && g->parent >= 0;
        for (size_t ij = 0; ij < n2; ij++) {
            LLW w, wm;
            double lat = g->lat[ij] < 0 && wall ? -g->lat[ij] : g->lat[ij];
            double ws = sym_weight(M, A, lat);
            ll_weights(A, lat, g->lon[ij], &w);
            ll_weights(A, -lat, g->lon[ij], &wm);
            double zs = ll_get(A->zs, A->nlon, &w);
            double lsm = ll_get(A->lsm, A->nlon, &w);
            double ice = A->ice ? ll_get(A->ice, A->nlon, &w) : 0.0;
            if (ws > 0) {
                zs += ws * 0.5 * (ll_get(A->zs, A->nlon, &wm) - zs);
                lsm += ws * 0.5 * (ll_get(A->lsm, A->nlon, &wm) - lsm);
                if (A->ice) ice += ws * 0.5 * (ll_get(A->ice, A->nlon, &wm) - ice);
            }
            if (mean) {
                double share, h = mean_height(g->x0 + (double)(ij % g->nx) * g->dx, g->y0 + (double)(ij / g->nx) * g->dx, g->dx, &share);
                if (h >= 0) { zs = h; lsm = share; }
            }
            if (M->cfg.terrain == NGM_TERRAIN_MEAN && A->ice) ice = lsm > 0.5 ? 0.0 : of_its_kind(A, A->ice, lat, g->lon[ij], 1, 3, ice, 0, 0);
            g->phis[ij] = NGM_G * (zs > 0 ? zs : 0.0);
            g->land[ij] = lsm;
            g->ice[ij] = ice;
        }
        /* remove the two-gridlength component the unstaggered grid cannot carry (the table has none) */
        if (!mean) smooth121(g->phis, g->nx, g->ny, g->w1, gi == 0 ? 1 : 2);
        /* and soften the mountains that stand against the equatorial wall, or the edge */
        memcpy(g->w2, g->phis, sizeof(real) * n2);
        smooth121(g->w2, g->nx, g->ny, g->w1, 4);
        for (size_t ij = 0; ij < n2; ij++) {
            double lat = wall ? fabs(g->lat[ij]) : fmax(g->lat[ij] + M->cfg.south, 0);
            if (lat < 12.0) g->phis[ij] += 0.5 * (1.0 + cos(NGM_PI * lat / 12.0)) * (g->w2[ij] - g->phis[ij]);
        }
        for (size_t ij = 0; ij < n2; ij++) if (g->phis[ij] < 0) g->phis[ij] = 0;
    }
    ngm_merge_terrain(M);

    for (int gi = 0; gi < M->ngrids; gi++) {
        NgmGrid *g = &M->g[gi];
        const size_t n2 = (size_t)g->nx * g->ny;
        for (size_t ij = 0; ij < n2; ij++) {
            LLW w, wm;
            double lat = g->lat[ij] < 0 && wall ? -g->lat[ij] : g->lat[ij], lon = g->lon[ij];
            double ws = sym_weight(M, A, lat);
            ll_weights(A, lat, lon, &w);
            ll_weights(A, -lat, lon, &wm);
            for (int l = 0; l < nl; l++) {
                size_t o = (size_t)ord[l] * an2;
                zc[l] = field_at(A, A->z + o, &w, close, 0);
                tc[l] = field_at(A, A->t + o, &w, close, 0);
                uc[l] = field_at(A, A->u + o, &w, close, 0);
                vc[l] = field_at(A, A->v + o, &w, close, 0);
                qc[l] = field_at(A, A->q + o, &w, close, 1);
                if (ws > 0) {
                    zc[l] += ws * 0.5 * (field_at(A, A->z + o, &wm, close, 0) - zc[l]);
                    tc[l] += ws * 0.5 * (field_at(A, A->t + o, &wm, close, 0) - tc[l]);
                    uc[l] += ws * 0.5 * (field_at(A, A->u + o, &wm, close, 0) - uc[l]);
                    qc[l] += ws * 0.5 * (field_at(A, A->q + o, &wm, close, 1) - qc[l]);
                    vc[l] -= ws * 0.5 * (field_at(A, A->v + o, &wm, close, 0) + vc[l]);   /* odd */
                }
            }
            for (int l = 0; close && l < nl; l++) {
                tv[l] = tc[l] * (1.0 + 0.608 * qc[l]);
                if (l) more[l] = NGM_G * (zc[l - 1] - zc[l]) / (NGM_RD * (lnp[l] - lnp[l - 1])) - 0.5 * (tv[l - 1] + tv[l]);
            }
            /* surface pressure: where the analysed height equals the model terrain */
            double zs = g->phis[ij] / NGM_G, lps;
            const double ground = ll_get(A->zs, A->nlon, &w);
            if (zs <= zc[nl - 1]) {
                /* below the lowest analysed level: extrapolate with a standard lapse rate */
                double T1 = close ? tv[nl - 1] : tc[nl - 1], dz = zc[nl - 1] - zs;
                double Tm = T1 + 0.5 * 0.0065 * dz;
                lps = lnp[nl - 1] + NGM_G * dz / (NGM_RD * Tm);
            } else {
                int l = nl - 1;
                while (l > 1 && zc[l - 1] < zs) l--;
                /* between levels l-1 (above) and l (below): linear in ln p */
                double f = (zs - zc[l]) / (zc[l - 1] - zc[l]);
                if (close) f = 1.0 - way_down(lnp, zc, tv, l, more[l], zs);
                lps = lnp[l] + f * (lnp[l - 1] - lnp[l]);
            }
            double ps = exp(lps);
            g->ps[ij] = ps;
            double sk = pow(ps / NGM_P0, NGM_KAPPA);
            /* without a mirror row to symmetrise against, at least taper the meridional wind */
            double taper = (!wall || ws > 0 || lat >= 20.0) ? 1.0 : 0.5 * (1.0 - cos(NGM_PI * lat / 20.0));
            for (int k = 0; k < nz; k++) {
                double lp = log(M->sigf[k] * ps);
                double T, ue, vn, qv;
                if (lp <= lnp[0]) {
                    T = tc[0]; ue = uc[0]; vn = vc[0]; qv = qc[0];
                } else if (lp >= lnp[nl - 1]) {
                    double dlp = lp - lnp[nl - 1];
                    T = tc[nl - 1] * exp(dlp * NGM_RD * 0.0065 / NGM_G);
                    ue = uc[nl - 1]; vn = vc[nl - 1]; qv = qc[nl - 1];
                } else {
                    int l = 1;
                    while (lnp[l] < lp) l++;
                    double f = (lp - lnp[l - 1]) / (lnp[l] - lnp[l - 1]);
                    T = tc[l - 1] + f * (tc[l] - tc[l - 1]);
                    ue = uc[l - 1] + f * (uc[l] - uc[l - 1]);
                    vn = vc[l - 1] + f * (vc[l] - vc[l - 1]);
                    qv = qc[l - 1] + f * (qc[l] - qc[l - 1]);
                    if (close) {
                        /* below the analysis's own ground heights and temperatures are made up, and may not fit together */
                        double above = (zc[l - 1] + f * (zc[l] - zc[l - 1]) - ground + 100.0) / 200.0;
                        above = above < 0 ? 0 : above > 1 ? 1 : above;
                        T = between(tv, l, f, above * more[l]) / (1.0 + 0.608 * qv);
                    }
                }
                if (qv < 1e-7) qv = 1e-7;
                double qs = ngm_qsat(T, M->sigf[k] * ps);
                if (qv > qs) qv = qs;
                vn *= taper;
                double ug, vg;
                earth_to_grid(M, lon, ue, vn, &ug, &vg);
                size_t o = (size_t)k * n2 + ij;
                g->u[o] = ug; g->v[o] = vg; g->q[o] = qv;
                g->th[o] = T / (M->ck[k] * sk);
            }
            if (M->cfg.numerics == NGM_NUM_MODERN) settle_top(M, ps, lnp[0], tmean, g->th + ij, n2);
            /* surface properties */
            double tair = g->th[(size_t)(nz - 1) * n2 + ij] * M->ck[nz - 1] * sk;
            double ts = A->tsfc ? ll_get(A->tsfc, A->nlon, &w) : tair;
            if (A->tsfc && ws > 0) ts += ws * 0.5 * (ll_get(A->tsfc, A->nlon, &wm) - ts);
            if (!(ts > 180.0 && ts < 340.0)) ts = tair;
            if (M->cfg.terrain == NGM_TERRAIN_MEAN && A->tsfc && ws <= 0) {
                /* of land from land, and of water from water; a lake that the analysis has no water near is as cold
                 * as the air there, and frozen if that is colder than the sea can be */
                const int water = g->land[ij] <= 0.5;
                const double t = of_its_kind(A, A->tsfc, lat, lon, water, water ? 3 : 1, 0.0, g->phis[ij] / NGM_G, water ? 0 : 0.0065);
                if (t > 180.0 && t < 340.0) ts = t;
                else if (water && ts < 271.35) g->ice[ij] = 1.0;
            }
            double land = g->land[ij], ice = g->ice[ij];
            /* ERA5 files can have the temperature of the water under sea ice, just below freezing, and on land that has
             * lakes or a coast in the same square.  In the cold such a surface is about as cold as the air. */
            if (g->hills && (land > 0.5 || (ice > 0.5 && ts > 271.0)) && ts < 273.2 && ts > tair + 3.0) ts = tair;
            g->tg[ij] = g->tdeep[ij] = ts;
            int snowy = (land > 0.5 && ts < 271.0) || ice > 0.5;
            g->alb[ij] = land > 0.5 ? (snowy ? 0.55 : 0.18) : (ice > 0.5 ? 0.60 : 0.07);
            g->wet[ij] = land > 0.5 ? (snowy ? 0.8 : 0.35) : 1.0;
            /* effective roughness of the grid square: its plants and its hills.  The modern package has a map of both, and most
             * of the hills' share is a drag of its own there (ngm_drag.c). */
            if (land <= 0.5) g->z0[ij] = ice > 0.5 ? 0.01 : 1e-4;
            else g->z0[ij] = 1.0 + 2.0 * (zs > 1000.0 ? 1.0 : zs / 1000.0);
            if (g->hills) {
                const double plants = roughness(g->x0 + (double)(ij % g->nx) * g->dx, g->y0 + (double)(ij / g->nx) * g->dx, g->dx, &g->hills[ij]);
                if (land > 0.5) {
                    const double length = plants > 0 ? plants : 0.1;
                    g->z0[ij] = length + 0.001 * fmin(g->hills[ij], 1000.0);
                    /* forests are darker than fields, and bare ground is the brightest, as in ERA5 */
                    const double open = fmin(fmax(log(0.8 / length) / log(8.0), 0), 1), bare = fmin(fmax(log(0.1 / length) / log(8.0), 0), 1);
                    g->open[ij] = (float)open;
                    g->alb[ij] = 0.145 + 0.04 * open + 0.06 * bare;
                    snow_and_soil(M, g, A, ij);
                }
                ngm_ground_start(g, ij);
            }
        }
        if (gi == 0) {
            real *sf[] = { g->land, g->ice, g->tg, g->tdeep, g->alb, g->wet, g->z0 };
            for (int f = 0; f < 7; f++) ngm_equator_fill(g, sf[f]);
        }
        if (g->ud) {
            /* original numerics: winds at the staggered points, where the surface pressure
             * is the mean of the two mass points on either side */
            const int nx = g->nx, ny = g->ny;
            double ug[NGM_NZMAX], vg[NGM_NZMAX];
            for (int which = 0; which < 2; which++)
                for (int j = 0; j < ny; j++)
                    for (int i = 0; i < nx; i++) {
                        const size_t ij = (size_t)j * nx + i;
                        const int other = which ? (i < nx - 1 ? 1 : 0) : (j < ny - 1 ? nx : 0);
                        double x, y, lat, lon;
                        ngm_staggered_xy(g, which, i, j, &x, &y);
                        ngm_xy_to_latlon(M, x, y, &lat, &lon);
                        analysis_wind(M, A, nl, ord, lnp, lat, lon, 0.5 * (g->ps[ij] + g->ps[ij + other]), ug, vg);
                        for (int k = 0; k < nz; k++) {
                            if (which) g->vd[k * n2 + ij] = vg[k];
                            else g->ud[k * n2 + ij] = ug[k];
                        }
                    }
        }
    }
    ngm_edge_start(M, 1);
    ngm_learned_start(M);
    ngm_sync_grids(M);
    M->unsettled = ngm_quiet_half(M) > 0;
    return 0;
}

/* ------------------------------------------------------------------ */
/* analysis file held in memory ("NGMA1" format, see tools/fetch_era5.py) */
/* ------------------------------------------------------------------ */

int ngm_parse_analysis(const void *buf, size_t nbytes, NgmAnalysis *a, int date[4], float **owned)
{
    const unsigned char *b = (const unsigned char *)buf;
    int dims[3];
    double geo[4];
    if (nbytes < 66 || memcmp(b, "NGMA1\n", 6) != 0) return -2;
    memcpy(dims, b + 6, 12);
    memcpy(geo, b + 18, 32);
    memcpy(date, b + 50, 16);
    int nlat = dims[0], nlon = dims[1], nlev = dims[2];
    if (nlat < 2 || nlon < 2 || nlev < 3 || nlev > 64 || nlat > 4000 || nlon > 8000) return -2;
    size_t n2 = (size_t)nlat * nlon, total = nlev + 5 * n2 * nlev + 4 * n2;
    if (nbytes < 66 + total * sizeof(float)) return -3;
    const int ground = nbytes >= 66 + (total + 5 * n2) * sizeof(float);       /* snow and soil too, which older files do not have */
    if (ground) total += 5 * n2;
    float *f = (float *)malloc(total * sizeof(float));
    if (!f) return -4;
    memcpy(f, b + 66, total * sizeof(float));
    memset(a, 0, sizeof(*a));
    a->nlat = nlat; a->nlon = nlon; a->nlev = nlev;
    a->lat0 = geo[0]; a->dlat = geo[1]; a->lon0 = geo[2]; a->dlon = geo[3];
    a->plev = f;
    float *p = f + nlev;
    a->z = p; p += n2 * nlev;
    a->t = p; p += n2 * nlev;
    a->u = p; p += n2 * nlev;
    a->v = p; p += n2 * nlev;
    a->q = p; p += n2 * nlev;
    a->zs = p; p += n2;
    a->lsm = p; p += n2;
    a->tsfc = p; p += n2;
    a->ice = p; p += n2;
    if (ground) {
        a->snow = p; p += n2;
        for (int i = 0; i < 3; i++) { a->tsoil[i] = p; p += n2; }
        a->soilw = p;
    }
    *owned = f;
    return 0;
}
