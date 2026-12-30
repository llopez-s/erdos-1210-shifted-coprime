"""Finite checks for version 2 of paper.tex. Run python -I -S models.py.

The analytic arguments do not require these tests. Only exact integers or
rational numbers are used. Standard library, Python 3.10 or later.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import gcd, prod


def check(ok, *info):
    if not ok:
        raise ArithmeticError(info)


def prime_list(n):
    return tuple(i for i in range(2, n+1) if all(i % p for p in range(2, i)))


def zeta(table):
    # For every mask return the sum over its submasks.
    a = list(table)
    bit = 1
    while bit < len(a):
        for j in range(len(a)):
            if j & bit:
                a[j] += a[j ^ bit]
        bit *= 2
    return a


def rosser_tables():
    """Compare the recursive definition with the ordered-prime constraints."""
    ps = prime_list(31)
    z = ps[-1]
    n = 1 << len(ps)
    masks = range(n)
    subsets = [tuple(p for i, p in reversed(list(enumerate(ps))) if m >> i & 1)
               for m in masks]
    degrees = list(map(len, subsets))
    moduli = list(map(prod, subsets))
    counts = [prod(p-1 for i, p in enumerate(ps) if not m >> i & 1)
              for m in masks]
    period = prod(ps)
    check(sum(counts) == period)

    @lru_cache(None)
    def expand(level, limit, j, sign):
        # The lower node uses the numerical endpoint, including when strict.
        if sign == -1 and level < limit**2:
            return {}
        a = {0: 1}
        for i, p in enumerate(ps[:j]):
            for mask, w in expand(level // p, p, i, -sign).items():
                key = mask | 1 << i
                check(key not in a, key)
                a[key] = -w
        return a

    def path(level, r, sign):
        # Equivalent direct rule for a descending tuple.
        if sign < 0 and level < z*z:
            return 0
        q = 1
        for i, p in enumerate(r):
            if (-1)**i == sign and q * p**3 > level:
                return 0
            q *= p
        return (-1)**len(r)

    runs = wrong = 0
    levels = {z, z*z-1, z*z, z**4, z**7, z**10}
    for v in (2**3, 5**3, 7*5**3, 17*13*11**3, 31**3, 31*29*23**3):
        levels.update((v-1, v, v+1))
    for D in sorted(levels):
        for sign in (1, -1):
            if D < (z if sign == 1 else z*z):
                continue
            recursive = expand(D, z, len(ps), sign)
            coeffs = [path(D, s, sign) for s in subsets]
            check(all(recursive.get(m, 0) == coeffs[m] for m in masks), D, sign)
            check(all(moduli[m] <= D for m in recursive), D)
            raw = sum(a * (period // q) for a, q in zip(coeffs, moduli))
            for K in range(len(ps)+2):
                keep = [a if k <= K else 0 for a, k in zip(coeffs, degrees)]
                val = zeta(keep)
                fail = sum(sign * (v - int(i == 0)) < 0 for i, v in enumerate(val))
                if (-1)**K != sign:
                    # Negative control. Cutting at the other parity can fail.
                    wrong += fail
                    continue
                check(not fail, "wrong sieve sign", D, sign, K)
                score = sum(t*c for t, c in zip(val, counts))
                check(score == sum(a * (period // q) for a, q in zip(keep, moduli)))
                check(abs(score-raw) <= sum(period//moduli[m] for m in masks
                                            if degrees[m] > K))
                runs += 1
    check(wrong > 0)
    print("Rosser", runs, "cuts x", n, "masks,", wrong,
          "failed inequalities with deliberately wrong parity")


def contraction():
    # e lies in (2.71,2.72). Bound the tail of sum 1/n! by a geometric series.
    u = Q(1)
    total = u
    for i in range(1, 9):
        u /= i
        total += u
    e = Q(272, 100)
    check(Q(271, 100) < total < total + u/8 < e)
    upper = Q(103, 100) * (4*e*e+e+1)/36 + e/300
    lower = Q(100, 103)
    check(upper < Q(97, 100) and lower < Q(98, 100))
    print("Integral comparison bounds at delta=0", upper, lower)

def martingale(ps, length, degree, step):
    """Check all martingale differences twice on an entire CRT period."""
    period = prod(ps)
    check(gcd(step, period) == 1)
    ds = tuple(37 + step*i for i in range(length))
    weights = tuple(range(length, 0, -1))
    # A signed model that includes interactions, with no imported code.
    coeff = {prod(t): (5*prod(t)+len(t)+3) % 7 - 3
             for k in range(degree+1) for t in combinations(ps, k)}
    T = [0]*period
    for q, c in coeff.items():
        for d, w in zip(ds, weights):
            for x in range(d % q, period, q):
                T[x] += c*w
    prev = [sum(T)]  # All conditional expectations here are scaled by period.
    check(prev[0] == sum(weights)*sum(c*(period//q) for q, c in coeff.items()))
    classes = sparse = dense = 0
    M = 1
    for p in ps:
        L = p*M
        cur = [L*sum(T[i::L]) for i in range(L)]
        # For a fixed old residue, sum over all future choices algebraically.
        groups = {}
        for q, c in coeff.items():
            if q % p == 0:
                a = gcd(q, M)
                f = q // (a*p)
                groups[a] = groups.get(a, 0) + c*(period//(p*f))
        for old in range(M):
            vals = [w * sum(c for a, c in groups.items() if not (old-d) % a)
                    for d, w in zip(ds, weights)]
            by_class = [0]*p
            for d, v in zip(ds, vals):
                by_class[d % p] += v
            increments = []
            constant = sum(by_class)
            for x in range(old, L, M):
                change = cur[x] - prev[old]
                check(change == p*by_class[x % p] - constant,
                      "decomposition", p, old, x)
                increments.append(change)
            check(sum(increments) == 0)
            if p > length:
                check(sum(t != 0 for t in by_class) <= length)
                check(sum(t*t for t in increments) <= p**2 * sum(t*t for t in vals))
                for m in (2, 4, 6):
                    check(sum(t**m for t in increments) <= (2*p)**m * sum(t**m for t in vals))
                sparse += 1
            else:
                check(all(abs(p*sum(w for d, w in zip(ds, weights) if d % p == i)
                              - sum(weights)) <= p*max(weights) for i in range(p)))
                dense += 1
            classes += p
        prev, M = cur, L
    check(prev == [period*t for t in T])
    return classes, sparse, dense


def test_reveals():
    ps = prime_list(13)
    counts = [martingale(order, n, k, step)
              for order in (ps, ps[::-1]) for n, k, step in
              [(1, 0, 1), (2, 2, 1), (6, 3, 17), (13, 4, 19), (25, 6, 1)]]
    edges, sparse, dense = map(sum, zip(*counts))
    check(sparse > 0 and dense > 0)
    print("Martingale differences", edges, "at", sparse, "sparse and", dense,
          "dense prefixes")


if __name__ == "__main__":
    contraction()
    rosser_tables()
    test_reveals()
    print("PASS")
