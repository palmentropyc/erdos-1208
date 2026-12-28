#!/usr/bin/env python3
"""Second program, written separately from check_lemmas.py (distance matrices,
bitmask enumeration of all subsets). Part 1 repeats the finite checks of the
deletion step; part 2 is NUMERICAL EVIDENCE only: it prints, for grids, the
ratio between the number of incidences and the bound of the incidence theorem
of Lund, Sheffer and de Zeeuw with epsilon = 0. No use of `assert`."""
import sys
import numpy as np

rng = np.random.default_rng(2026)


def stop(msg):
    print("FAIL:", msg)
    sys.exit(1)


def dist(P):
    P = np.asarray(P, dtype=np.int64)
    G = P @ P.T
    q = np.diag(G)
    return q[:, None] + q[None, :] - 2 * G


def largest_rainbow(D):
    n = len(D)
    pal = {0: frozenset()}
    best, layer = 1, {1 << i: frozenset() for i in range(n)}
    size = 1
    while layer:
        nxt = {}
        for mask, used in layer.items():
            top = mask.bit_length()
            for j in range(top, n):
                new = [int(D[j, i]) for i in range(n) if mask >> i & 1]
                if len(set(new)) == len(new) and used.isdisjoint(new):
                    nxt[mask | 1 << j] = used | frozenset(new)
        size += 1
        if nxt:
            best = size
        layer = nxt
    return best


def part1():
    cases = 0
    for d in (2, 3, 4, 5, 6):
        for rep in range(30):
            n = int(rng.integers(8, 19))
            M = int(rng.integers(1, 4))
            P = np.unique(rng.integers(0, M + 1, size=(n, d)), axis=0)
            if rep % 5 == 0:
                P = np.unique(P * np.array([1] + [0] * (d - 1)), axis=0)
            n = len(P)
            if n < 4:
                continue
            D = dist(P)
            E = X3 = 0
            tot = {}
            for a in range(n):
                v, c = np.unique(np.delete(D[a], a), return_counts=True)
                E += int((c ** 2).sum())
                X3 += int((c * (c - 1) // 2).sum())
                for x, y in zip(v.tolist(), c.tolist()):
                    tot[x] = tot.get(x, 0) + y
            eq = sum((y // 2) * (y // 2 - 1) // 2 for y in tot.values())
            X4 = eq - X3          # equal pairs of pairs, minus those sharing a point
            if X4 < 0 or 8 * X4 > n * E or 2 * X3 > E:
                stop("energy inequalities")
            R = largest_rainbow(D)
            for t in range(R + 1, n // 2 + 1):
                # q = 2t/n ; q^3 X3 + q^4 X4 > t  <=> 8 t^3 n X3 + 16 t^4 X4 > t n^4
                if not 8 * t ** 3 * n * X3 + 16 * t ** 4 * X4 > t * n ** 4:
                    stop("deletion inequality")
                if not 8 * t ** 3 * E > n ** 3:
                    stop("energy lower bound")
                cases += 1
    if cases < 100:
        stop("too few cases: %d" % cases)
    print("part 1: deletion step verified in", cases, "cases (n, t)")


def part2():
    print("part 2 (numerical evidence): grids [N]^d, spheres about grid points")
    for d, s, Ns in ((3, 2, (4, 6, 8, 10, 12, 14)), (4, 2, (3, 4, 5, 6, 7)), (4, 3, (3, 4, 5, 6, 7))):
        for N in Ns:
            ax = np.arange(N)
            P = np.stack(np.meshgrid(*[ax] * d, indexing="ij"), -1).reshape(-1, d)
            n = len(P)
            T = N ** (d - s + 1) + 1       # a k-flat has at most N^k grid points
            allc = []
            for a in range(n):
                c = np.bincount(((P - P[a]) ** 2).sum(1))
                c = c[1:]
                allc.append(c[c > 0])
            c = np.concatenate(allc)
            worst = 0.0
            sg = 1
            while sg <= c.max():
                sel = c[c >= sg]
                W, I = len(sel), int(sel.sum())
                q = d * s - 1
                A = n ** (s * (d - 1) / q) * W ** (d * (s - 1) / q) * T ** ((d - 1) / q)
                worst = max(worst, I / (A + T * n + W))
                sg *= 2
            print("  d=%d s=%d N=%2d n=%5d  max over sigma of I/(bound) = %.3f" % (d, s, N, n, worst))
            if worst > 5:
                stop("ratio larger than expected")


def control():
    """The regular simplex shows that 8 cannot be replaced by 16 in 8 X4 <= n E:
    the test must reject the stronger inequality."""
    P = np.eye(16, dtype=np.int64)
    n = 16
    D = dist(P)
    E = sum(int((np.unique(np.delete(D[a], a), return_counts=True)[1] ** 2).sum()) for a in range(n))
    X4 = 3 * (16 * 15 * 14 * 13 // 24)
    if not (8 * X4 <= n * E < 16 * X4):
        stop("control")
    print("control: 16 X4 <= n E is rejected on the regular simplex")


part1()
control()
part2()
print("OK check_b")
