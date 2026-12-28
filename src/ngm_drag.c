/*
 * ngm_drag.c - the drag of the mountains that a grid is too coarse to show
 *
 * The ground of a grid is the mean height of the land around each point.  The real wind has to get past the peaks and
 * valleys as well, and that slows it down in two ways (after Lott and Miller 1997, which weather models have used in
 * one form or another ever since):
 *
 *   held back  Stable air climbs a mountain only as far as its speed allows, about U / (2 N) metres, where U is the wind
 *              and N the frequency at which air swings back when lifted.  What is further below the tops than that has
 *              to go around them or stays in the valleys, and is held back there.
 *   waves      What does go over the tops raises waves in the lee, which take momentum from the wind where they break.
 *              Here that happens in the lower layers, up to 1500 m above twice the height of the mountains.  To let a
 *              part of it go on up into the stratosphere made the winds there worse.
 *
 * Without this the westerlies over the Rockies and Asia grew 1 to 1.5 m/s too strong in two days, and with them the
 * lows and highs downstream went wrong.  How high the mountains are above and below the ground of the grid comes from
 * a table (ngm_terrain.c).  A finer grid shows more of them itself, and gets less of this.
 */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("no-trapping-math")      /* as in ngm_phys.c */
#endif
#include "ngm_rows.h"

#define HELD   2.0e-4f              /* how much of its speed the air loses per metre of its way deep in a valley */
#define WAVES  6.0e-5f              /* wave drag (Pa) for a density, N, U and mountains of 1 kg/m3, 1/s, 1 m/s and 1 m */
#define REACH  1500.0f              /* the waves break below twice the height of the mountains and this (m) */

/* slow down the winds u and v of n columns over dt seconds; z is the height of the layers above the ground */
void ngm_mountain_drag(const NgmModel *M, const NgmGrid *g, const int *at, int n, float dt, const float *ps,
                       Row *z, Row *T, Row *q, Row *ex, Row *u, Row *v)
{
    const float G = (float)NGM_G, RD = (float)NGM_RD;
    const int kb = M->nz - 1;
    Row h, um, vm, deep, thb, tht, zt, zb, dx, dy, drag, drag0;
    float any = 0;
    for (int i = 0; i < n; i++) {
        h[i] = g->hills[at[i]];
        any = most(any, h[i]);
        um[i] = vm[i] = deep[i] = 0;
    }
    if (any <= 0) return;

    /* the mean wind below the tops of the mountains, and the stability there */
#define THV(k) (T[k][i] / ex[k][i] * (1 + 0.608f * q[k][i]))
    EACH { thb[i] = tht[i] = THV(kb); zt[i] = z[kb][i]; }
    for (int k = kb; k > 0; k--) EACH {
        const float top = most(h[i], 300), in = z[k][i] < top || k == kb;
        const float thick = in * RD * T[k][i] * (float)M->dsig[k] / ((float)M->sigf[k] * G);
        um[i] += thick * u[k][i];
        vm[i] += thick * v[k][i];
        deep[i] += thick;
        const float next = z[k - 1][i] < top || k > kb - 2;
        tht[i] = next > 0 ? THV(k - 1) : tht[i];
        zt[i] = next > 0 ? z[k - 1][i] : zt[i];
    }
    EACH {
        um[i] /= deep[i];
        vm[i] /= deep[i];
        const float U = most(__builtin_sqrtf(um[i] * um[i] + vm[i] * vm[i]), 0.5f), rho = ps[i] / (RD * T[kb][i]);
        const float N = __builtin_sqrtf(least(most(G / thb[i] * (tht[i] - thb[i]) / most(zt[i] - z[kb][i], 50), 1e-6f), 1e-3f));
        const float climbs = 0.5f * U / N, over = least(h[i], climbs);
        zb[i] = h[i] - over;                                    /* the air below this is held back */
        drag[i] = drag0[i] = WAVES * rho * N * U * over * over; /* of the waves, on the ground */
        dx[i] = um[i] / U;                                      /* the direction of the wind that raises them */
        dy[i] = vm[i] / U;
    }
    for (int k = kb; k > 0; k--) {
        const float lighter = G / (float)M->dsig[k];
        EACH {
            const float below = most(zb[i] - z[k][i], 0), speed = __builtin_sqrtf(u[k][i] * u[k][i] + v[k][i] * v[k][i]);
            const float left = 1 / (1 + dt * HELD * __builtin_sqrtf(below / (z[k][i] + 0.5f * h[i] + 1)) * speed);
            u[k][i] *= left;
            v[k][i] *= left;
            /* what is left of the wave drag at the top of the layer: less with height, and above the mountains no more
             * than waves can carry that the wind there does not break */
            const float along = most(u[k][i] * dx[i] + v[k][i] * dy[i], 0), rho = (float)M->sigf[k] * ps[i] / (RD * T[k][i]);
            const float th = T[k][i] / ex[k][i], n2 = most(G / th * (T[k - 1][i] / ex[k - 1][i] - th) / (z[k - 1][i] - z[k][i]), 1e-5f);
            const float carried = z[k][i] < h[i] ? 1e9f : 0.25f * WAVES * rho * along * along * along / __builtin_sqrtf(n2);
            const float fades = drag0[i] * most(1 - 0.5f * (z[k][i] + z[k - 1][i]) / (2 * h[i] + REACH), 0);
            const float up = least(least(drag[i], carried), fades);
            const float slower = least((drag[i] - up) * lighter / ps[i] * dt, 0.5f * along);
            u[k][i] -= slower * dx[i];
            v[k][i] -= slower * dy[i];
            drag[i] = up;
        }
    }
#undef THV
}
