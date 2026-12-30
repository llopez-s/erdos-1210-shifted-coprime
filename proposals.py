"""Finite implementation of Sections 3--5 of gaps.tex (standard library).

The toy cutoffs and rational proposal rates make the test non-vacuous.
They are NOT choices of the constants in the asymptotic proof. In particular
even seeds use sparse proposals and odd seeds stress collisions, and
the loss inside U need not exceed the total charge for distances outside U.
Run python -I -S proposals.py. The optional argument is an integer seed.
"""
from collections import Counter
from fractions import Fraction
from math import isqrt
from random import Random
import sys


def require(b, *detail):
    if not b:
        raise ArithmeticError(detail)


def primes(n):
    v = bytearray(b"\1")*(n+1)
    v[0] = v[1] = 0
    for p in range(2, isqrt(n)+1):
        if v[p]:
            v[p*p::p] = bytes((n-p*p)//p+1)
    return [p for p in range(n+1) if v[p]]


def strike(mask, p, a):
    mask[a::p] = bytes((len(mask)-1-a)//p+1)


def generate(seed, stress, start=512, last=16384, prefix=13):
    rng = Random(seed)
    ps = primes(2*last-1)
    size = 5*last+1
    survivors = bytearray(b"\1")*size
    h = {}
    counts = Counter()
    witnesses = []
    for u in ps:
        if u >= start:
            break
        h[u] = 0 if u <= prefix else rng.randrange(u)
        strike(survivors, u, h[u])
    W = start
    while W <= last:
        block = [u for u in ps if W <= u < 2*W]
        P = [p for p in block if 20*p <= 21*W]
        Q = [q for q in block if 34*W <= 20*q <= 35*W]
        I = range((12*W+9)//10, 13*W//10+1)
        require(P and Q, W)
        defaults = {u: rng.randrange(u) for u in block}
        ok = bytearray(b"\1")*size
        for u, a in defaults.items():
            strike(ok, u, a)

        pool = []
        for q in Q:
            A = [d for d in I if survivors[d] and survivors[d+2*q]]
            counts["candidate pairs"] += len(A)
            # Fixed rational rate per choice in each toy block.
            num, den = (W.bit_length()-1)**2, 4*W
            if stress and A:
                # Force frequent overlaps in this second experiment.
                num, den = 3, 4*len(A)
            require(num*len(A) <= den, W, q, len(A))
            i = rng.randrange(den)//num
            if i < len(A):
                pool.append((rng.choice(P), q, A[i]))
        counts["proposals"] += len(pool)
        clean = []
        for p, q, d in pool:
            e = d+2*q
            if not (ok[d] and ok[e]):
                counts["default veto"] += 1
            elif any(r == p and s != q for r, s, t in pool):
                counts["reused p"] += 1
            elif any((y-t) % u == 0 for r, s, t in pool if s != q
                     for y in (d, e) for u in (r, s)):
                counts["other hit"] += 1
            else:
                clean.append((p, q, d))

        h.update(defaults)
        for i, (p, q, d) in enumerate(clean):
            kind = "I" if i % 2 == 0 else "II"
            h[q] = d % q
            if kind == "II":
                h[p] = d % p
            counts[kind] += 1
            witnesses.append((W, kind, p, q, d))
        for u in block:
            strike(survivors, u, h[u])
        W *= 2
    require(counts["proposals"] == sum(counts[k] for k in (
        "default veto", "reused p", "other hit", "I", "II")))
    return ps, h, witnesses, counts


def verify(ps, h, witnesses):
    """Reconstruct an integer in the CRT class, independently of the masks."""
    n, modulus = 0, 1
    for p in ps:
        n += modulus*((h[p]-n)*pow(modulus, -1, p) % p)
        modulus *= p
    n += modulus
    require(n > 4*(ps[-1]+1), n.bit_length())
    residues = [(p, n % p) for p in ps]
    require(all(a == h[p] for p, a in residues))

    def least(d):
        return next((p for p, a in residues if d % p == a), None)

    seen, missing = set(), set()
    losses = {"I": Fraction(0), "II": Fraction(0)}
    for W, kind, p, q, d in witnesses:
        e = d+2*q
        require(not ({p, q} & seen))
        seen.update((p, q))
        require(p < d < 2*p and d < q and e < 5*W)
        require((n-d) % q == (n-e) % q == 0 and least(e) == q)
        # d,e >= W >= 512 gives log(d), log(e) > 3, so e/6 < p
        # suffices for both terms to be counted by U.
        require(W >= 512 and e < 6*p)
        if kind == "I":
            require(least(d) == q and e not in missing)
            missing.add(e)
        else:
            require(least(d) == p)
            require(all(least(i) != p for i in range(d-p, 0, -p)))
            require(all(least(i) != q for i in range(e-q, 0, -q)))
            # The next hit of p cannot be d+p, by parity. Selecting
            # d rules out EVERY term with least prime q.
            require(least(d+p) == 2)
            require(Fraction(1, d)-Fraction(1, d+2*p) > Fraction(1, e))
        losses[kind] += Fraction(1, e)
    return modulus.bit_length(), losses


def main():
    seeds = [int(sys.argv[1])] if len(sys.argv) > 1 else range(1210, 1218)
    total = Counter()
    for seed in seeds:
        ps, h, witnesses, counts = generate(seed, stress=seed % 2 == 1)
        bits, losses = verify(ps, h, witnesses)
        total.update(counts)
        print("seed", seed, "stress" if seed % 2 else "sparse", "modulus bits", bits, "clean I, II",
              counts["I"], counts["II"], "losses rounded to 8 places",
              *(f"{float(t):.8f}" for t in losses.values()))
    if len(seeds) > 1:
        require(all(total[k] for k in ("I", "II", "default veto",
                                        "other hit", "reused p")), total)
    print(dict(sorted(total.items())))
    print("PASS")


if __name__ == "__main__":
    main()
