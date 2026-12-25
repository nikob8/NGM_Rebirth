/*
 * ngm_phys.c - column physics of the kind the NGM carried
 *
 *   surface fluxes         bulk aerodynamic, stability dependent (Louis 1979)
 *   vertical mixing        K-theory, Richardson-number dependent, capped
 *   ground temperature     surface energy balance with a diurnal cycle
 *   radiation              simple solar and longwave with diagnosed cloud
 *   moist convection       Kuo scheme driven by column moisture convergence
 *   grid-scale rain        condensation above a relative-humidity criterion,
 *                          with evaporation of falling rain
 *   dry convective adjustment
 */
#include "ngm.h"

#define NZ NGM_NZMAX

static void tridiag(int n, const double *a, const double *b, const double *c, double *d, double *x)
{
    double cp[NZ], dp[NZ];
    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];
    for (int i = 1; i < n; i++) {
        double m = 1.0 / (b[i] - a[i] * cp[i - 1]);
        cp[i] = c[i] * m;
        dp[i] = (d[i] - a[i] * dp[i - 1]) * m;
    }
    x[n - 1] = dp[n - 1];
    for (int i = n - 2; i >= 0; i--) x[i] = dp[i] - cp[i] * x[i + 1];
}

static int day_of_year(int y, int m, int d)
{
    static const int cum[12] = { 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 };
    int n = cum[(m < 1 ? 1 : (m > 12 ? 12 : m)) - 1] + d;
    if (m > 2 && ((y % 4 == 0 && y % 100 != 0) || y % 400 == 0)) n++;
    return n;
}

void ngm_physics(NgmModel *M, NgmGrid *g)
{
    if (M->cfg.package == NGM_PKG_ORIGINAL) { ngm_physics86(M, g); return; }
    const int nz = M->nz, nx = g->nx, ny = g->ny;
    const size_t n2 = (size_t)nx * ny;
    const double dt = g->dt, rdt = 1.0 / dt;
    const int phys = M->cfg.physics;
    const double rhc = M->cfg.rhcrit;
    const double LCP = NGM_LV / NGM_CP;

    /* sun */
    const double hours = M->cfg.hour + g->time / 3600.0;
    const double doy = day_of_year(M->cfg.year, M->cfg.month, M->cfg.day) + hours / 24.0;
    const double decl = 0.4093 * sin(2.0 * NGM_PI * (doy - 81.0) / 365.0);
    const double s0 = 1367.0 * (1.0 + 0.033 * cos(2.0 * NGM_PI * doy / 365.0));
    const double utc = hours - 24.0 * floor(hours / 24.0);

    double lnr[NZ], lnr0;
    lnr0 = -log(M->sigf[nz - 1]);
    for (int k = 0; k < nz - 1; k++) lnr[k] = log(M->sigf[k + 1] / M->sigf[k]);

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int j = 2; j < ny - 2; j++) {
        for (int i = 2; i < nx - 2; i++) {
            const size_t ij = (size_t)j * nx + i;
            if (g->isghost && g->isghost[ij]) continue;
            if (g->covered[ij]) continue;

            double T[NZ], q[NZ], u[NZ], v[NZ], p[NZ], dp[NZ], ex[NZ], z[NZ], thv[NZ];
            const double ps = g->ps[ij];
            const double sk = pow(ps / NGM_P0, NGM_KAPPA);
            for (int k = 0; k < nz; k++) {
                const size_t o = (size_t)k * n2 + ij;
                ex[k] = M->ck[k] * sk;
                p[k] = M->sigf[k] * ps;
                dp[k] = M->dsig[k] * ps;
                T[k] = g->th[o] * ex[k];
                q[k] = g->q[o] > 0 ? g->q[o] : 0;
                u[k] = g->u[o];
                v[k] = g->v[o];
            }
            /* height of the layer mid-points above the ground */
            z[nz - 1] = NGM_RD * T[nz - 1] * (1.0 + 0.608 * q[nz - 1]) / NGM_G * lnr0;
            for (int k = nz - 2; k >= 0; k--)
                z[k] = z[k + 1] + NGM_RD * 0.5 * (T[k] * (1.0 + 0.608 * q[k]) + T[k + 1] * (1.0 + 0.608 * q[k + 1])) / NGM_G * lnr[k];

            const int kb = nz - 1;
            const double land = g->land[ij], ice = g->ice[ij];
            const int solid = land > 0.5 || ice > 0.5;
            double tg = g->tg[ij];

            /* ---- cloud diagnosed from relative humidity ---- */
            double cl = 0, cm = 0, chi = 0;
            for (int k = 1; k < nz; k++) {
                double sg = M->sigf[k];
                if (sg < 0.15 || sg > 0.97) continue;
                double rh = q[k] / ngm_qsat(T[k], p[k]);
                double r0 = sg > 0.7 ? 0.80 : (sg > 0.4 ? 0.65 : 0.60);
                double c = (rh - r0) / (1.0 - r0);
                c = c < 0 ? 0 : (c > 1 ? 1 : c);
                c *= c;
                if (sg > 0.7) { if (c > cl) cl = c; }
                else if (sg > 0.4) { if (c > cm) cm = c; }
                else { if (c > chi) chi = c; }
            }
            g->cldfrac[ij] = 1.0 - (1.0 - cl) * (1.0 - cm) * (1.0 - chi);

            /* ---- radiation ---- */
            double swabs = 0, lwdn = 0;
            if (phys & NGM_PHYS_RADIATION) {
                double phi = g->lat[ij] * NGM_D2R;
                double hang = ((utc - 12.0) * 15.0 + g->lon[ij]) * NGM_D2R;
                double cosz = sin(phi) * sin(decl) + cos(phi) * cos(decl) * cos(hang);
                if (cosz < 0) cosz = 0;
                double sdn = s0 * cosz * (0.60 + 0.20 * cosz) * (1.0 - 0.60 * cl) * (1.0 - 0.45 * cm) * (1.0 - 0.20 * chi);
                swabs = (1.0 - g->alb[ij]) * sdn;
                double e = q[kb] * p[kb] / (NGM_EPS + 0.378 * q[kb]) * 0.01;      /* vapour pressure, hPa */
                double eclr = 1.24 * pow(e / T[kb] + 1e-6, 1.0 / 7.0);
                if (eclr > 0.95) eclr = 0.95;
                double ceff = 0.9 * cl + (1.0 - cl) * (0.6 * cm + (1.0 - cm) * 0.2 * chi);
                lwdn = NGM_SIGSB * T[kb] * T[kb] * T[kb] * T[kb] * (eclr + (1.0 - eclr) * ceff);
                /* tropospheric heating rates: longwave cooling and solar absorption */
                /* cooling is weaker in cold, dry air: 0.6 K/day at 230 K rising to 1.6 K/day at 290 K */
                const double swh = 0.11 * s0 * cosz * NGM_G / (NGM_CP * 0.8 * ps);
                for (int k = 0; k < nz; k++) {
                    double sg = M->sigf[k];
                    double w = sg > 0.25 ? 1.0 : (sg < 0.10 ? 0.0 : (sg - 0.10) / 0.15);
                    double tw = (T[k] - 230.0) / 60.0;
                    if (tw < 0) tw = 0; else if (tw > 1) tw = 1;
                    double cool = -(0.6 + 1.0 * tw) / 86400.0;
                    T[k] += dt * w * (cool + swh);
                }
            }

            /* ---- surface exchange and vertical mixing ---- */
            double shf = 0, lhf = 0;
            if (phys & (NGM_PHYS_SURFACE | NGM_PHYS_VDIFF)) {
                double cond[NZ + 1];   /* conductance (Pa/s) at the interface below layer k */
                for (int k = 0; k < nz; k++) thv[k] = T[k] / ex[k] * (1.0 + 0.608 * q[k]);
                for (int k = 0; k < nz - 1; k++) {
                    double kd = 0.0;
                    if (phys & NGM_PHYS_VDIFF) {
                        double dz = z[k] - z[k + 1];
                        double du = u[k] - u[k + 1], dv = v[k] - v[k + 1];
                        double sh2 = (du * du + dv * dv) / (dz * dz) + 1e-7;
                        double n2b = NGM_G * (thv[k] - thv[k + 1]) / (0.5 * (thv[k] + thv[k + 1]) * dz);
                        double ri = n2b / sh2;
                        double zi = 0.5 * (z[k] + z[k + 1]);
                        double l = 0.4 * zi / (1.0 + 0.4 * zi / 150.0);
                        double f = ri < 0 ? sqrt(1.0 - 16.0 * ri) : 1.0 / ((1.0 + 5.0 * ri) * (1.0 + 5.0 * ri));
                        kd = l * l * sqrt(sh2) * f;
                        if (kd > 50.0) kd = 50.0;       /* the NGM's cap on the exchange coefficient */
                        kd += 0.05;
                    }
                    double pi = M->sigh[k + 1] * ps, rho = pi / (NGM_RD * 0.5 * (T[k] + T[k + 1]));
                    cond[k] = rho * rho * NGM_G * NGM_G * kd / (p[k + 1] - p[k]);
                }
                /* surface layer */
                double cs_m = 0, cs_h = 0, cs_q = 0, ths = tg / sk, qss = ngm_qsat(tg, ps), beta = g->wet[ij];
                if (phys & NGM_PHYS_SURFACE) {
                    double V = sqrt(u[kb] * u[kb] + v[kb] * v[kb]);
                    if (V < 1.0) V = 1.0;
                    double zl = z[kb];
                    double tha = T[kb] / ex[kb];
                    double thva = tha * (1.0 + 0.608 * q[kb]), thvs = ths * (1.0 + 0.608 * (solid ? q[kb] : qss));
                    double rib = NGM_G * zl * (thva - thvs) / (0.5 * (thva + thvs) * V * V);
                    double z0 = g->z0[ij];
                    if (!solid) {
                        /* open water: roughness grows with the wind (Charnock) */
                        z0 = 1e-4;
                        for (int it = 0; it < 2; it++) {
                            double cn = 0.4 / log(zl / z0);
                            z0 = 0.0144 * cn * cn * V * V / NGM_G + 1.5e-5;
                        }
                    }
                    double lz = log(zl / z0), cn = (0.4 / lz) * (0.4 / lz), fm, fh;
                    if (rib < 0) {
                        double s = 9.4 * cn * sqrt(zl / z0) * sqrt(-rib);
                        fm = 1.0 - 9.4 * rib / (1.0 + 7.4 * s);
                        fh = 1.0 - 9.4 * rib / (1.0 + 5.3 * s);
                    } else {
                        fm = fh = 1.0 / ((1.0 + 4.7 * rib) * (1.0 + 4.7 * rib));
                        if (fm < 0.03) fm = fh = 0.03;
                    }
                    double rho = p[kb] / (NGM_RD * T[kb]);
                    cs_m = rho * NGM_G * cn * fm * V;
                    cs_h = rho * NGM_G * cn * fh * V / 0.74;
                    if (qss < q[kb]) beta = 1.0;      /* dew or frost forms freely */
                    cs_q = beta * cs_h;
                }
                /* original numerics: the winds live on staggered points and are mixed there
                 * (friction_tendency in ngm_lw.c), with these exchange coefficients */
                if (g->cmix) {
                    for (int k = 0; k < nz - 1; k++) g->cmix[(size_t)k * n2 + ij] = cond[k];
                    g->cmix[(size_t)(nz - 1) * n2 + ij] = cs_m;
                }
                /* implicit solve for u, v, potential temperature and humidity */
                double a[NZ], b[NZ], c[NZ], d[NZ], x[NZ];
                for (int var = 0; var < 4; var++) {
                    double csf = var < 2 ? cs_m : (var == 2 ? cs_h : cs_q);
                    double xs = var < 2 ? 0.0 : (var == 2 ? ths : qss);
                    for (int k = 0; k < nz; k++) {
                        double up = k > 0 ? cond[k - 1] : 0.0, dn = k < nz - 1 ? cond[k] : csf;
                        double m = dp[k] * rdt;
                        double xo = var == 0 ? u[k] : (var == 1 ? v[k] : (var == 2 ? T[k] / ex[k] : q[k]));
                        a[k] = -up;
                        c[k] = k < nz - 1 ? -dn : 0.0;
                        b[k] = m + up + dn;
                        d[k] = m * xo + (k == nz - 1 ? csf * xs : 0.0);
                    }
                    tridiag(nz, a, b, c, d, x);
                    for (int k = 0; k < nz; k++) {
                        if (var == 0) u[k] = x[k];
                        else if (var == 1) v[k] = x[k];
                        else if (var == 2) T[k] = x[k] * ex[k];
                        else q[k] = x[k] > 0 ? x[k] : 0;
                    }
                }
                shf = NGM_CP * cs_h / NGM_G * (ths - T[kb] / ex[kb]) * ex[kb];
                lhf = NGM_LV * cs_q / NGM_G * (qss - q[kb]);
                /* ground temperature over land and ice */
                if (solid && (phys & NGM_PHYS_RADIATION)) {
                    const double cg = 2.0e5, wd = 2.0 * NGM_PI / 86400.0;
                    double net = swabs + lwdn - 0.97 * NGM_SIGSB * tg * tg * tg * tg - shf - lhf - wd * cg * (tg - g->tdeep[ij]);
                    double dfdt = 4.0 * 0.97 * NGM_SIGSB * tg * tg * tg + NGM_CP * cs_h / NGM_G + wd * cg;
                    tg += dt * net / (cg + dt * dfdt);
                    if (g->alb[ij] > 0.5 && tg > 273.15) tg = 273.15;   /* snow and ice cannot warm past melting */
                    g->tg[ij] = tg;
                }
                g->shf[ij] = shf;
                g->lhf[ij] = lhf;
            }

            double rain = 0, rainc = 0;

            /* ---- Kuo convection ---- */
            if (phys & NGM_PHYS_KUO) {
                const double ps0 = g->ps0[ij];
                double mt = 0;
                for (int k = 0; k < nz; k++) mt += (ps * q[k] - ps0 * g->q0[(size_t)k * n2 + ij]) * M->dsig[k];
                mt *= rdt / NGM_G;                       /* column moisture convergence, kg m-2 s-1 */
                if (mt > 2.0e-5) {
                    int ks = kb;
                    double hmax = -1e30;
                    for (int k = kb; k >= 0 && M->sigf[k] > 0.80; k--) {
                        double h = NGM_CP * T[k] + NGM_G * z[k] + NGM_LV * q[k];
                        if (h > hmax) { hmax = h; ks = k; }
                    }
                    double rh = q[ks] / ngm_qsat(T[ks], p[ks]);
                    rh = rh < 0.05 ? 0.05 : (rh > 1.0 ? 1.0 : rh);
                    double tl = 1.0 / (1.0 / (T[ks] - 55.0) - log(rh) / 2840.0) + 55.0;
                    double pl = p[ks] * pow(tl / T[ks], 1.0 / NGM_KAPPA);
                    double tc[NZ];
                    int kbase = -1, ktop = -1;
                    for (int k = ks - 1; k >= 1; k--) {
                        if (p[k] > pl) continue;
                        double t = T[k], target = hmax - NGM_G * z[k], qs = 0;
                        for (int it = 0; it < 3; it++) {
                            qs = ngm_qsat(t, p[k]);
                            double f = NGM_CP * t + NGM_LV * qs - target;
                            double df = NGM_CP + NGM_LV * qs * NGM_LV / (NGM_RV * t * t);
                            t -= f / df;
                        }
                        qs = ngm_qsat(t, p[k]);
                        if (t * (1.0 + 0.608 * qs) > T[k] * (1.0 + 0.608 * q[k])) {
                            if (kbase < 0) kbase = k;
                            ktop = k;
                            tc[k] = t;
                        } else if (kbase >= 0) break;
                        else if (pl - p[k] > 1.5e4) break;      /* too much inhibition above cloud base */
                    }
                    if (kbase >= 0 && p[kbase] - p[ktop] > 2.5e4) {
                        double wh[NZ], wq[NZ], sh = 0, sq = 0, rhs = 0, ws = 0;
                        for (int k = ktop; k <= kbase; k++) {
                            double qs = ngm_qsat(T[k], p[k]);
                            double r = q[k] / qs;
                            r = r > 1 ? 1 : r;
                            rhs += r * dp[k]; ws += dp[k];
                            wh[k] = (tc[k] - T[k] > 0 ? tc[k] - T[k] : 0) * dp[k];
                            wq[k] = qs * (1.0 - r) * dp[k];
                            sh += wh[k]; sq += wq[k];
                        }
                        double rhbar = rhs / ws;
                        double bq = 2.0 * (1.0 - rhbar);              /* share that moistens (Anthes 1977) */
                        bq = bq < 0 ? 0 : (bq > 1 ? 1 : bq);
                        if (sq <= 0) bq = 0;
                        if (sh > 0) {
                            double tot = mt * dt;                      /* kg m-2 converged this step */
                            for (int k = 0; k < nz; k++) q[k] = g->q0[(size_t)k * n2 + ij] * ps0 / ps;
                            for (int k = ktop; k <= kbase; k++) {
                                T[k] += LCP * (1.0 - bq) * tot * NGM_G * wh[k] / (sh * dp[k]);
                                if (bq > 0) q[k] += bq * tot * NGM_G * wq[k] / (sq * dp[k]);
                            }
                            rainc = (1.0 - bq) * tot;
                        }
                    }
                }
            }

            /* ---- grid-scale condensation, with evaporation of the falling rain ---- */
            if (phys & NGM_PHYS_LSCOND) {
                double P = 0;
                const double evf = 1.0 - exp(-dt / 7200.0);
                for (int k = 2; k < nz; k++) {
                    double qs = ngm_qsat(T[k], p[k]), thr = rhc * qs;
                    double gam = NGM_LV * NGM_LV * thr / (NGM_CP * NGM_RV * T[k] * T[k]);
                    if (q[k] > thr) {
                        double dq = (q[k] - thr) / (1.0 + gam);
                        q[k] -= dq; T[k] += LCP * dq; P += dq * dp[k] / NGM_G;
                    } else if (P > 0) {
                        double dq = evf * (thr - q[k]) / (1.0 + gam), av = P * NGM_G / dp[k];
                        if (dq > av) dq = av;
                        q[k] += dq; T[k] -= LCP * dq; P -= dq * dp[k] / NGM_G;
                    }
                }
                rain = P > 0 ? P : 0;
            }

            /* ---- dry convective adjustment ---- */
            if (phys & NGM_PHYS_DRYADJ) {
                for (int it = 0; it < 3; it++) {
                    int changed = 0;
                    for (int k = nz - 2; k >= 0; k--) {
                        double tu = T[k] / ex[k], tl2 = T[k + 1] / ex[k + 1];
                        if (tu < tl2 - 1e-3) {
                            double wu = ex[k] * dp[k], wl = ex[k + 1] * dp[k + 1];
                            double tm = (tu * wu + tl2 * wl) / (wu + wl);
                            T[k] = tm * ex[k]; T[k + 1] = tm * ex[k + 1];
                            changed = 1;
                        }
                    }
                    if (!changed) break;
                }
            }

            for (int k = 0; k < nz; k++) {
                const size_t o = (size_t)k * n2 + ij;
                g->th[o] = T[k] / ex[k];
                g->q[o] = q[k];
                g->u[o] = u[k];
                g->v[o] = v[k];
            }
            g->prec[ij] += rain + rainc;
            g->precc[ij] += rainc;
        }
    }
}
