#!/usr/bin/env python3
"""Exact rational check of every exponent computation in PROOF.md.

No use of `assert`: every failed test calls fail(), which exits with status 1.
"""
import sys
from fractions import Fraction as Fr

DMAX = 600


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def need(cond, msg):
    if not cond:
        fail(msg)


def step(d, s, beta_e):
    """Exponent of t in the bound for n obtained in Case II, from the raw
    exponents of the incidence theorem of Lund, Sheffer and de Zeeuw:
      I <= C ( n^(s(d-1)/(ds-1)) W^(d(s-1)/(ds-1)) T^((d-1)/(ds-1)) + Tn + W ),
    with T = t^beta_e, sigma >= n/t^3, W sigma^2 >= n^3/t^3.
    Exponents of (n, t) are tracked separately."""
    D = Fr(d * s - 1)
    x_n, x_W, x_T = Fr(s * (d - 1)) / D, Fr(d * (s - 1)) / D, Fr(d - 1) / D
    # W sigma <= n^x_n W^x_W T^x_T  ->  W sigma^lam <= n^(x_n lam) T^(x_T lam)
    lam = 1 / (1 - x_W)
    need(x_T * lam == 1, f"exponent of T, d={d} s={s}")
    need(x_n * lam == s, f"exponent of n, d={d} s={s}")
    kappa = lam - 2
    need(kappa > 0, f"kappa > 0, d={d} s={s}")
    # (n^3/t^3) (n/t^3)^kappa <= n^s T
    n_exp = 3 + kappa - s
    t_exp = 3 + 3 * kappa + beta_e
    need(n_exp > 0, f"exponent of n on the left, d={d} s={s}")
    return t_exp / n_exp


def main():
    beta = {2: Fr(3)}
    for d in range(3, DMAX + 1):
        a = step(d, 2, beta[d - 1])
        need(a == 3 + Fr(d - 1, d) * beta[d - 1], f"formula for s=2, d={d}")
        cands = [(a, 2)]
        if d >= 4:
            b = step(d, 3, beta[d - 2])
            need(b == (6 * d + (d - 1) * beta[d - 2]) / Fr(d + 1), f"formula for s=3, d={d}")
            cands.append((b, 3))
        beta[d], s = min(cands)
        # Case I: n^2 <= t^3 T U (up to logarithms) must be at most t^(2 beta_d)
        for val, ss in cands:
            e = d - ss + 1
            need((3 + beta[e] + beta[d - 1]) / 2 <= val, f"Case I, d={d}, s={ss}")
    for d in range(2, DMAX + 1):
        need(Fr(3 * d, 2) <= beta[d] < Fr(3 * (d + 1), 2), f"3d/2 <= beta < 3(d+1)/2, d={d}")
        if d % 2 == 0:
            closed = Fr(3 * (d * d + 2 * d - 2), 2 * (d + 1))
        else:
            closed = Fr(3 * d * d + 6 * d - 5, 2 * (d + 1))
        need(beta[d] <= closed, f"closed form is an upper bound, d={d}")
        if d <= 4:
            need(beta[d] == closed, f"closed form is exact, d={d}")
        # closed form = 3/alpha with alpha = (2d+2)/(d^2+2d-2) or (2d+2)/(d^2+2d-5/3)
        c = Fr(2) if d % 2 == 0 else Fr(5, 3)
        need(closed == 3 / (Fr(2 * d + 2) / (d * d + 2 * d - c)), f"one third of alpha_d, d={d}")
        if d >= 3:
            need(1 / beta[d] > Fr(2, 6 * d - 7), f"better than 2/(6d-7), d={d}")
            need(1 / beta[d] > Fr(1, 3 * d - 3), f"better than 1/(3d-3), d={d}")
        need(1 / beta[d] <= Fr(1, d), f"consistent with the grid, d={d}")
    print("recursion, Case I and comparisons checked exactly for 2 <= d <=", DMAX)
    print(" d   beta_d        1/beta_d   closed form   2/(6d-7)   1/(3d-3)   2/(3d+3)   1/d")
    for d in list(range(3, 13)) + [20, 50, 100]:
        closed = Fr(3 * (d * d + 2 * d - 2), 2 * (d + 1)) if d % 2 == 0 else Fr(3 * d * d + 6 * d - 5, 2 * (d + 1))
        bs = str(beta[d]) if beta[d].denominator < 10 ** 4 else "%.6f" % float(beta[d])
        print("%3d  %-12s %.6f   %.6f      %.6f   %.6f   %.6f   %.6f" % (
            d, bs, float(1 / beta[d]), float(1 / closed),
            float(Fr(2, 6 * d - 7)), float(Fr(1, 3 * d - 3)), float(Fr(2, 3 * d + 3)), 1 / d))
    print("OK check_exponents")


if __name__ == "__main__":
    main()
