"""Exhaustive small checks for the shifted coprimality paper, not proofs at infinity.

Standard library only. Run python -I -S finite_checks.py
All comparisons are of integers or Fractions. No random seed is needed.
"""
from collections import Counter
from fractions import Fraction as Q
from math import gcd, lcm, prod


def check(ok, *trace):
    if not ok:
        raise ArithmeticError(trace)


def primes(y):
    return [p for p in range(2, y + 1) if all(p % d for d in range(2, p))]


def mobius(q):
    ps = [p for p in primes(q) if q % p == 0]
    return (-1) ** len(ps) if prod(ps) == q else 0


def phi(q):
    return sum(gcd(i, q) == 1 for i in range(1, q + 1))


def integer_optimum(n):
    # Directly enumerate sets of a, testing pairwise gcd, not residue classes.
    def visit(a, support):
        if a >= n:
            return Q(0)
        best = visit(a + 1, support)
        if gcd(a, support) == 1:
            best = max(best, Q(1, n - a) + visit(a + 1, support * a))
        return best
    return visit(1, 1)


def residue_prefixes(x, limit):
    # d uses resource p iff d = x (mod p). Only primes <= limit matter.
    ps = primes(limit)
    costs = {0: Q(0)}
    opt, lower = [Q(0)], [Q(0)]
    for d in range(1, limit + 1):
        resources = sum(1 << i for i, p in enumerate(ps) if (x - d) % p == 0)
        # For a set inside [1,d], primes > d cannot be shared.
        for mask, w in list(costs.items()):
            if not (mask & resources):
                key = mask | resources
                costs[key] = max(costs.get(key, 0), w + Q(1, d))
        opt.append(max(costs.values()))
        survivors = all((x - d) % p for p in ps if p <= d)
        lower.append(lower[-1] + (Q(1, d) if survivors else 0))
    return opt, lower


def test_optima():
    for n in range(2, 24):
        opt, lower = residue_prefixes(n, n - 1)
        check(integer_optimum(n) == opt[-1] >= lower[-1], n)
    print("GCD vs residue optima: n=2..23")
    length = 11
    ps = primes(length)
    period = prod(ps)
    ranges = {k: [] for k in (3, 5, 7, 9, 11)}
    for x in range(period):
        opt, lower = residue_prefixes(x, length)
        for k in ranges:
            ranges[k].append((opt[k], lower[k]))
        for H in (2, 4, 6):
            last = 2 * H - 1
            benchmark = sum((Q(1, d) for d in range(H, last + 1)
                             if all((x - d) % p for p in ps if p <= last)), Q(0))
            # Stronger upper test charging at most pi(z) terms of weight <= 1/H.
            for z in (2, 3, 5, 7):
                bound = Q(len(primes(z)), H)
                bound += sum((Q(1, d) for d in range(H, last + 1)
                              if all((x - d) % p for p in ps if p <= z)), Q(0))
                for f in (opt, lower):
                    check(benchmark <= f[last] - f[H - 1] <= bound, x, H, z)
    print("All", period, "residue systems, including changed optima across blocks")
    print("k, min M, max M, min L, max L")
    for k, pairs in ranges.items():
        m, ell = zip(*pairs)
        print(k, min(m), max(m), min(ell), max(ell))


def selberg_coefficients():
    # A model divisor-closed family with a restriction on the smooth part.
    family = [q for q in range(1, 14) if mobius(q) and gcd(q, 6) <= 3]
    G = sum(Q(1, phi(r)) for r in family)
    weights = {q: mobius(q) * q / G * sum(Q(1, phi(r)) for r in family if r % q == 0)
               for q in family}
    check(weights[1] == 1 and max(map(abs, weights.values())) == 1)
    c = Counter()
    for q in family:
        for r in family:
            c[lcm(q, r)] += weights[q] * weights[r]
    check(sum(v / e for e, v in c.items()) == 1 / G)
    for x in range(prod(primes(13))):
        square = sum(w for q, w in weights.items() if not x % q) ** 2
        check(square == sum(v for e, v in c.items() if not x % e), x)
        check(square >= int(gcd(x, prod(primes(13))) == 1), x)
    print("Selberg family", family, "G =", G, "mean square =", 1 / G)
    return c


def check_moment(c, H, w, m):
    # Evaluate T and T0 as one period of scaled integers. A mean over the
    # period is the independent model by CRT. Every interval start is tested.
    P = lcm(*c)
    small = gcd(P, prod(primes(w)))
    B = lcm(*range(H, 2 * H)) * lcm(*(v.denominator for v in c.values())) * P
    T = [0] * P
    T0 = [0] * small
    for e, val in c.items():
        a = gcd(e, small)
        b = e // a
        for d in range(H, 2 * H):
            weight = B * val / d
            check(weight.denominator == 1 and weight.numerator % b == 0)
            for x in range(d % e, P, e):
                T[x] += weight.numerator
            for x in range(d % a, small, a):
                T0[x] += weight.numerator // b
    for r in range(small):
        check(sum(T[r::small]) == T0[r] * (P // small), "conditional", r)
    values = [(t - T0[i % small]) ** m for i, t in enumerate(T)]
    mass = sum(values)
    check(mass > 0)
    X = max(c) ** m
    cycles, tail = divmod(X, P)
    arc = sum(values[:tail])
    biggest = arc
    for j in range(P):
        arc += values[(j + tail) % P] - values[j]
        biggest = max(biggest, arc)
    ratio = Q((cycles * mass + biggest) * P, X * mass)
    # Compare against a stronger constant 13 < 1+4*pi. Finite tests only.
    check(1 <= ratio < 13, m, X, P, ratio)
    print("moment", m, "period", P, "interval", X,
          "worst ratio in thousandths [floor]", int(1000 * ratio))


def check_variance_cost():
    # The strict exponent comparison only uses rational arithmetic.
    a = Q(499, 200)
    sigma, theta, xi = Q(1, 10**6), Q(1, 10**4), Q(1, 10**5)
    gain = (Q(1, 8) - 18 * sigma) * (1 / a - 2 * theta)
    check(gain > Q(1, 20) + xi)
    check(Q(500, 501) < Q(1997, 2000) < Q(999, 1000))
    print("saving before dyadic union bound:", gain, "> 1/20 +", xi)


if __name__ == "__main__":
    test_optima()
    check_moment(selberg_coefficients(), 16, 3, 2)
    # The period exceeds the interval length also for the fourth moment.
    check_moment({p: Q((-1)**i * p, i+1) for i, p in enumerate(primes(17))}, 16, 5, 4)
    check_variance_cost()
    print("PASS")
