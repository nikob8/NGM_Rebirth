#!/usr/bin/env python3
"""Check the original-numerics scheme of src/ngm_lw.c against Phillips' own numbers.

N. A. Phillips, "The Nested Grid Model", NOAA Technical Report NWS 22 (1979), gives in
Table 8.2 the phase speed of the model's two-step Lax-Wendroff scheme relative to the true
phase speed, for a wave moving diagonally across the grid with N grid lengths per wave
length, once for pure advection and once for a gravity wave.  The table is an independent
check that the way the two steps are combined in ngm_lw.c is the way Phillips combined them.

For one wave exp(i(alpha i + beta j)) on the Eliassen grid the linearised scheme is

    half step    h' = s h - i g h            s = cos(alpha/2) cos(beta/2)   four-point average
    full step    h+ = h - 2 i g h'           g = half the frequency times the time step

so one full step multiplies the wave by   lambda = 1 - 2 g (i s + g).   For advection by a
wind with Courant numbers (sx, sy) the box differences give

    g = sx sin(alpha/2) cos(beta/2) + sy sin(beta/2) cos(alpha/2)

and for a gravity wave with Courant number mu = c dt/dx the compact differences give

    g = mu sqrt(sin(alpha/2)^2 + sin(beta/2)^2).

Three things are printed:

1. Table 8.2 against these formulas.  The report computed it for a 25 m/s wind along the
   grid diagonal, a gravity-wave speed of 310 m/s and a time step 0.9 of the largest
   stable one, which it writes as 0.71 dx/c: mu = 0.9 x 0.71 = 0.639.  Both columns are
   reproduced to all three decimals with mu = 0.640.  The entries for N = 2 and 3 match
   when the phase is taken as the principal value of the arctangent, which is evidently
   how the table was computed; with the full angle they would read 1.03 and 1.11.
2. The stability limit, found by scanning all wave numbers: c dt/dx <= 1/sqrt(2), as the
   report states.
3. What the scheme and the smoothing each do to a wave's amplitude in three hours, next to
   what the modern numerics' filter does, which is what README.md quotes when it compares
   the damping of the two.

Usage:  python3 tools/lw_table82.py
"""
import cmath
import math

TABLE = {  # N: (advection, gravity) relative phase speeds, Phillips (1979) Table 8.2
    2: (0.000, 0.000), 3: (0.104, 0.550), 4: (0.319, 0.911), 5: (0.496, 0.891), 6: (0.621, 0.902),
    8: (0.769, 0.930), 10: (0.847, 0.950), 12: (0.891, 0.963), 20: (0.960, 0.985),
}
MU = 0.640                      # gravity-wave Courant number of the table: 0.9 x 0.71, rounded
SIGMA = MU * 25.0 / 310.0       # a 25 m/s wind against a 310 m/s gravity wave
CHI = math.pi / 4               # the wind blows along the grid diagonal


def amplification(g, s):
    return 1.0 - 2.0 * g * (1j * s + g)


def gamma_advection(alpha, beta, sigma=SIGMA, chi=CHI):
    return sigma * (math.cos(chi) * math.sin(alpha / 2) * math.cos(beta / 2)
                    + math.sin(chi) * math.sin(beta / 2) * math.cos(alpha / 2))


def gamma_gravity(alpha, beta, mu=MU):
    return mu * math.hypot(math.sin(alpha / 2), math.sin(beta / 2))


def principal(lam):
    """phase by the principal value of the arctangent, as the table has it"""
    return abs(math.atan(lam.imag / lam.real)) if lam.real else math.pi / 2


def table():
    print("1. Relative phase speed, wave along the grid diagonal (Phillips 1979, Table 8.2)")
    print("    N    advection: here  table     gravity: here  table    |lambda| per step")
    worst = 0.0
    for n, (ta, tg) in TABLE.items():
        a = b = 2 * math.pi / n
        s = math.cos(a / 2) * math.cos(b / 2)
        la = amplification(gamma_advection(a, b), s)
        lg = amplification(gamma_gravity(a, b), s)
        ra = principal(la) / (SIGMA * (math.cos(CHI) * a + math.sin(CHI) * b))
        rg = principal(lg) / (MU * math.hypot(a, b))
        worst = max(worst, abs(ra - ta), abs(rg - tg))
        print("   %2d        %.3f  %.3f             %.3f  %.3f      %.3f (gravity)  %.4f (advection)"
              % (n, ra, ta, rg, tg, abs(lg), abs(la)))
    print("   largest difference from the table: %.4f\n" % worst)
    return worst


def stability():
    print("2. Largest |lambda| over all waves, gravity waves alone")
    m = 64
    for mu in (0.60, 0.70, 1 / math.sqrt(2), 0.72, 0.75):
        big = 0.0
        for i in range(1, m + 1):
            for j in range(0, m + 1):
                a, b = math.pi * i / m, math.pi * j / m
                big = max(big, abs(amplification(gamma_gravity(a, b, mu), math.cos(a / 2) * math.cos(b / 2))))
        print("   c dt/dx = %.4f   max |lambda| = %.4f   %s" % (mu, big, "stable" if big <= 1 + 1e-12 else "unstable"))
    print()


def damping():
    print("3. Amplitude left after three hours, wave along a grid line, N grid lengths long")
    print("   original numerics: 36 steps of the Lax-Wendroff scheme on grid A, for the fastest gravity wave")
    print("   (c dt/dx = 0.26 at 60N) and for a feature carried by a 25 m/s wind (0.02); the smoothing,")
    print("   1 - sin^4(pi/N) per pass, which grids B and C get and grid A does not: one pass in three")
    print("   hours in 1979, six passes (every half hour) in the operational model of 1988")
    print("   modern numerics: the fourth-order filter, 0.004 per step, over the 22.5 steps grid A takes")
    print("   in three hours and the 90 steps grid C takes")
    print("    N    original: gravity   carried   smoothing: 1979   1988     modern filter: grid A   grid C")
    for n in (2, 3, 4, 6, 8, 12, 20):
        a = 2 * math.pi / n
        s = math.cos(a / 2)
        lg = abs(amplification(gamma_gravity(a, 0.0, 0.26), s)) ** 36
        la = abs(amplification(gamma_advection(a, 0.0, 0.02, 0.0), s)) ** 36
        f4 = 1.0 - 0.004 * (2.0 - 2.0 * math.cos(a)) ** 2
        sm = 1 - math.sin(math.pi / n) ** 4
        print("   %2d            %.3f      %.3f             %.3f  %.3f                    %.3f    %.3f"
              % (n, lg, la, sm, sm ** 6, f4 ** 22.5, f4 ** 90))


if __name__ == "__main__":
    bad = table() > 0.0006
    stability()
    damping()
    raise SystemExit(1 if bad else 0)
