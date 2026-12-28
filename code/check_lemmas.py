#!/usr/bin/env python3
"""Checks of the finite steps of PROOF.md on small point sets, exact integers.

Point sets: random, grid, collinear, coplanar, two-line and other extreme sets
in Z^d (d = 2,3,4,5), and sets of integer points on a sphere |x|^2 = R in
Z^(d+1) (a scaled copy of S^d), with and without antipodal pairs.
No use of `assert`.
"""
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations, product

random.seed(12081208)
CNT = {}


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def need(cond, name, info=""):
    CNT[name] = CNT.get(name, 0) + 1
    if not cond:
        fail(name + " " + str(info))


def d2(p, q):
    return sum((x - y) ** 2 for x, y in zip(p, q))


def rank(rows):
    m = [[Fr(x) for x in r] for r in rows]
    rk = 0
    if not m:
        return 0
    for c in range(len(m[0])):
        piv = next((i for i in range(rk, len(m)) if m[i][c] != 0), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        for i in range(len(m)):
            if i != rk and m[i][c] != 0:
                f = m[i][c] / m[rk][c]
                m[i] = [a - f * b for a, b in zip(m[i], m[rk])]
        rk += 1
        if rk == len(m):
            break
    return rk


def max_rainbow(P):
    """Largest subset with all pairwise distances distinct (depth-first search)."""
    n = len(P)
    best = [1]

    def rec(chosen, used, start):
        if len(chosen) > best[0]:
            best[0] = len(chosen)
        for i in range(start, n):
            if len(chosen) + n - i <= best[0]:
                return
            new = [d2(P[i], P[j]) for j in chosen]
            if len(set(new)) == len(new) and not used.intersection(new):
                rec(chosen + [i], used | set(new), i + 1)

    rec([], frozenset(), 0)
    return best[0]


def check(P, sphere):
    n = len(P)
    idx = range(n)
    # s[a][r] = number of points of P at squared distance r from a
    s = [{} for _ in idx]
    for a in idx:
        for b in idx:
            if a != b:
                r = d2(P[a], P[b])
                s[a][r] = s[a].get(r, 0) + 1
    E = sum(v * v for a in idx for v in s[a].values())
    need(sum(v for a in idx for v in s[a].values()) == n * (n - 1), "sum of s is n(n-1)")
    # conflicts by brute force
    pairs = list(combinations(idx, 2))
    byd = {}
    for i, j in pairs:
        byd.setdefault(d2(P[i], P[j]), []).append((i, j))
    X3 = X4 = 0
    for L in byd.values():
        for u, v in combinations(L, 2):
            if set(u) & set(v):
                X3 += 1
            else:
                X4 += 1
    need(2 * X3 <= E, "2 X3 <= E")
    need(X3 == sum(v * (v - 1) // 2 for a in idx for v in s[a].values()), "X3 = sum C(s,2)")
    need(8 * X4 <= n * E, "8 X4 <= n E")
    R = max_rainbow(P)
    t = R + 1
    if t >= 2 and n >= 2 * t:
        q = Fr(2 * t, n)
        need(q ** 3 * X3 + q ** 4 * X4 > t, "deletion inequality", (n, t))
        need(8 * t ** 3 * E > n ** 3, "E > n^3/(8 t^3)", (n, t))
    # spheres / hyperplanes
    dim = len(P[0])
    obj = {}
    for a in idx:
        for r in s[a]:
            if sphere:
                R0 = sum(x * x for x in P[a])
                c = 2 * R0 - r          # <x,a> = R0 - r/2, doubled
                key = min((P[a], c), (tuple(-x for x in P[a]), -c))
            else:
                key = (P[a], r)
            obj.setdefault(key, []).append((a, r))
    mult = max(len(v) for v in obj.values())
    need(mult <= (2 if sphere else 1), "multiplicity of a sphere/hyperplane")
    members = {k: frozenset(b for b in idx if b != v[0][0] and d2(P[v[0][0]], P[b]) == v[0][1])
               for k, v in obj.items()}
    for k, v in obj.items():
        for (a, r) in v:
            need(frozenset(b for b in idx if d2(P[a], P[b]) == r) == members[k],
                 "one hyperplane, one point set")
    for sz in (2, 3):
        tuples = list(combinations(idx, sz))
        if len(tuples) > 400:
            tuples = random.sample(tuples, 400)
        for tup in tuples:
            tset = frozenset(tup)
            through = [k for k, m in members.items() if tset <= m]
            centres = [a for a in idx
                       if len({d2(P[a], P[b]) for b in tup}) == 1 and a not in tup]
            need(len(through) <= len(centres), "spheres through s points <= equidistant centres")
            if centres:
                base = P[tup[0]]
                diffs = [tuple(x - y for x, y in zip(P[b], base)) for b in tup[1:]]
                need(rank(diffs) == sz - 1, "s points of a sphere are affinely independent", tup)
                # centres lie in a flat of dimension dim - (s-1), or in a linear
                # subspace of that dimension when P is on a sphere about 0
                if sphere:
                    need(rank([P[a] for a in centres]) <= dim - (sz - 1), "flat of centres")
                    for a in centres:
                        for w in diffs:
                            need(sum(x * y for x, y in zip(P[a], w)) == 0, "centre orthogonal")
                else:
                    c0 = P[centres[0]]
                    need(rank([tuple(x - y for x, y in zip(P[a], c0)) for a in centres])
                         <= dim - (sz - 1), "flat of centres")
    return R


def dyadic_test():
    for _ in range(3000):
        n = random.randint(2, 400)
        t = random.randint(1, 6)
        rows = []
        for _a in range(random.randint(1, 6)):     # a few centres, arbitrary partitions
            left = n - 1
            while left:
                v = random.randint(1, left)
                rows.append(v)
                left -= v
        # scale: the step only uses sum s <= n^2, s <= n and E > n^3/(8t^3)
        E = sum(v * v for v in rows)
        if 8 * t ** 3 * E <= n ** 3 or sum(rows) > n * n:
            continue
        s0 = Fr(n, 16 * t ** 3)
        need(16 * t ** 3 * sum(v * v for v in rows if v >= s0) > n ** 3, "large s carry half of E")
        L = 0
        while Fr(2) ** L * s0 <= n:
            L += 1
        need(2 ** (L - 1) <= 16 * t ** 3, "number of dyadic classes")
        ok = False
        for i in range(L):
            lo = Fr(2) ** i * s0
            W = sum(1 for v in rows if lo <= v < 2 * lo)
            if W * lo * lo * 64 * t ** 3 * L > n ** 3:
                ok = True
        need(ok, "dyadic class exists", (n, t))


def main():
    out = []
    for d in (2, 3, 4, 5):
        fams = {}
        g = list(product(range(3), repeat=d))
        for k in range(6):
            n = random.randint(8, 15)
            M = random.choice([2, 3, 5])
            fams["random%d" % k] = random.sample(list(product(range(M), repeat=d)),
                                                 min(n, M ** d))
        fams["grid"] = g[:16]
        fams["line"] = [tuple([i] + [0] * (d - 1)) for i in range(16)]
        fams["plane"] = [tuple([i, j] + [0] * (d - 2)) for i in range(4) for j in range(4)]
        fams["two lines"] = [tuple([i] + [0] * (d - 1)) for i in range(-4, 4)] + \
                            [tuple([0] * (d - 1) + [i]) for i in range(1, 9)]
        fams["cross"] = [tuple(e * (k == j) for k in range(d)) for j in range(d) for e in (1, -1, 2, -2)]
        for name, P in fams.items():
            P = list(dict.fromkeys(P))
            out.append((d, "R", name, len(P), check(P, False)))
        for R0 in (3, 5, 6, 9, 14):
            rng = int(R0 ** 0.5) + 1
            S = [x for x in product(range(-rng, rng + 1), repeat=d + 1) if sum(v * v for v in x) == R0]
            if len(S) < 8:
                continue
            Q = random.sample(S, min(15, len(S)))
            out.append((d, "S", "R0=%d" % R0, len(Q), check(Q, True)))
            half = []
            for x in Q:                         # force antipodal pairs
                half += [x, tuple(-v for v in x)]
            half = list(dict.fromkeys(half))[:16]
            out.append((d, "S", "R0=%d antipodal" % R0, len(half), check(half, True)))
    dyadic_test()
    # negative control: three collinear points are not on a sphere and their
    # difference vectors have rank 1
    P = [(0, 0, 0), (1, 0, 0), (2, 0, 0)]
    if rank([(1, 0, 0), (2, 0, 0)]) != 1:
        fail("negative control rank")
    print("point sets tested:", len(out))
    for k in sorted(CNT):
        print("  %-55s %d" % (k, CNT[k]))
    for k in ("deletion inequality", "E > n^3/(8 t^3)", "dyadic class exists",
              "s points of a sphere are affinely independent"):
        if CNT.get(k, 0) < 10:
            fail("too few cases for: " + k)
    print("OK check_lemmas")


if __name__ == "__main__":
    main()
