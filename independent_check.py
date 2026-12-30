"""Independent finite tests for v2. Python 3.10+ and its standard library.

Run python -I -S independent_check.py from the repository root. No network, external data or writes.
Finite success cannot establish the asymptotic statements.
"""
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import gcd, lcm, log, factorial, prod
from pathlib import Path
from random import Random

EXPECTED = "E044942C339FEFB59D1BD146F236A0EEE614E1EAB7DF5C771765457440C80D6D"


def transform(coefs, n):
    """Given coefficients of indicator monomials, evaluate on every hit set."""
    r = list(coefs)
    for i in range(n):
        for j in range(len(r)):
            if (j >> i) & 1:
                r[j] += r[j ^ (1 << i)]
    return r


def divectors(ps):
    return [prod(p for j, p in enumerate(ps) if a & (1 << j))
            for a in range(1 << len(ps))]


def selberg():
    ps = [2, 3, 5, 7]
    divisors = divectors(ps)
    phi = {q: prod(p-1 for p in ps if q % p == 0) for q in divisors}
    mu = {q: (-1)**i.bit_count() for i, q in enumerate(divisors)}
    checks = 0
    for bits in range(1, 1 << len(divisors), 2):
        ds = [q for i, q in enumerate(divisors) if bits & (1 << i)]
        if any(q//p not in ds for q in ds for p in ps if q % p == 0):
            continue
        G = sum(Q(1, phi[r]) for r in ds)
        lm = {q: mu[q]*q/G * sum(Q(1, phi[r]) for r in ds if r % q == 0)
              for q in ds}
        assert lm[1] == 1 and all(abs(x) <= 1 for x in lm.values())
        assert sum(lm[q]*lm[r]/lcm(q,r) for q in ds for r in ds) == 1/G
        checks += 1
    print("Nonempty downsets of divisors of 210:", checks)


def rosser(ps=(2, 3, 5, 7, 11, 13, 17)):
    n = len(ps)
    mod = divectors(ps)
    z = ps[-1]
    lev = {z, z*z}
    # All products along a decreasing path entering a lower node.
    for i, p in enumerate(ps):
        for r in divectors(ps[i+1:]):
            lev.add(r*p**3)
    lev = sorted({d for x in lev for d in (x-1, x, x+1) if d >= z})
    checks = cuts = events = 0
    wrong = {}
    for inclusive in (False, True):
        size = n if inclusive else n-1
        L = sum(Q(1, p) for p in ps[:size])
        for D, upper in product(lev, (False, True)):
            c = [0]*len(mod)
            def walk(level, y, j, positive, mask):
                if not positive and level < y*y:
                    return
                assert level >= y and not c[mask]
                c[mask] = (-1)**mask.bit_count()
                for i in range(j):
                    walk(level//ps[i], ps[i], i, not positive, mask | (1 << i))
            walk(D, z, size, upper, 0)
            assert all(q <= D for q, h in zip(mod, c) if h)
            checks += 1
            targets = [int(x == 0) for x in range(1 << size)]
            for k in range(size+1):
                trunc = [h if i.bit_count() <= k else 0 for i,h in enumerate(c)]
                values = transform(trunc, n)[:1 << size]
                good = all((x >= y if upper else x <= y)
                           for x,y in zip(values,targets))
                if (k % 2 == (0 if upper else 1)) or k == size:
                    assert good, (D, upper, inclusive, k, values)
                    gap = abs(sum(Q(h-f, q) for h,f,q in zip(c,trunc,mod)))
                    assert gap <= sum(L**j/factorial(j) for j in range(k+1, size+1))
                    cuts += 1
                    events += len(values)
                elif not good and upper not in wrong and k > 0:
                    i = next(i for i, (x, y) in enumerate(zip(values,targets))
                             if (x < y if upper else x > y))
                    wrong[upper] = (D, inclusive, k, mod[i], values[i])
    assert len(wrong) == 2
    print("Rosser levels, systems, legal truncations, hit-set inequalities:",
          len(lev), checks, cuts, events)
    print("Wrong parity fails (D, inclusive endpoint, cut, product of hits, value):", wrong)


def contraction():
    # e < sum through 6 + a geometric majorant from 7! on.
    e = sum(Q(1, factorial(j)) for j in range(7)) + Q(8, 7*factorial(7))
    E = Q(272,100)
    assert e < E
    # Weighted exponential integral of the two chords and the constant tail.
    a,b,d = Q(103,100), Q(1,100), Q(1,256)
    upper0 = a*(E*E/3 + E/12 + Q(1,12))/3 + b*E/3
    upper = upper0 + d*(a*E/2+b)*E
    lower = (1+d/2)/a
    assert max(upper, lower) < Q(49,50)
    print("Contraction for delta=1/256 and kappa=49/50, rational upper bounds:",
          upper, lower, "(approximately", float(upper), float(lower), ")")


def brun():
    # Small deliberately shallow cuts make all overlap mechanisms nontrivial.
    groups, caps = [[2,3,5],[7,11,13],[17,19,23,29]], [2,2,2]
    ps = sum(groups, [])
    n = len(ps)
    qs = divectors(ps)
    masks = []
    pos = 0
    for g in groups:
        masks.append(((1<<len(g))-1)<<pos)
        pos += len(g)
    B = [0]*len(qs)
    C = [0]*len(qs)
    for i in range(len(qs)):
        excess = [(i&m).bit_count()-cap for m,cap in zip(masks,caps)]
        if max(excess) <= 0:
            B[i] = C[i] = (-1)**i.bit_count()
        for j,e in enumerate(excess):
            if e == 1 and all(f <= 0 for a,f in enumerate(excess) if a != j):
                assert C[i] == 0
                C[i] = (-1)**i.bit_count()
    lo = transform(C,n)
    hi = transform(B,n)
    assert all(l <= int(i==0) <= h for i,(l,h) in enumerate(zip(lo,hi)))
    for i, (l,h) in enumerate(zip(lo,hi)):
        b = []
        diff = []
        for mask in masks:
            a = (i&mask).bit_count()
            b.append(1-a+a*(a-1)//2)
            diff.append(a*(a-1)*(a-2)//6)
        assert h == prod(b) and h-l == sum(d*prod(b[:j]+b[j+1:]) for j,d in enumerate(diff))
    print("Brun hit sets, three groups with cuts 2,2,2:",len(qs))

def martingale():
    # For every assignment reconstruct Doob increments two ways, one by direct
    # averaging over the independent later primes, one from the displayed W.
    ps = [2,3,5,7]
    P = prod(ps)
    qs = divectors(ps)
    coefs = [((q*q+5*q+3*i)%9)-4 for i,q in enumerate(qs)]
    rhoP = sum(c*(P//q) for c,q in zip(coefs,qs))
    c = dict(zip(qs,coefs))
    comparisons = small = large = 0
    for N, step in product([1,4,7,9], [1,11]):
        ds = [13+i*step for i in range(N)]
        h = [N-i for i in range(N)]
        # Scale the sum by N, so the weights above are integers.
        values = [sum(a*sum(c[q] for q in qs if (x-d)%q == 0)
                      for a,d in zip(h,ds)) for x in range(P)]
        previous = [sum(h)*rhoP]*P  # integer multiples of P
        assert sum(values) == previous[0]
        for j,p in enumerate(ps):
            prev,now = prod(ps[:j]),prod(ps[:j+1])
            current = [now*sum(values[x%now::now]) for x in range(P)]
            rs = divectors(ps[:j])
            ss = divectors(ps[j+1:])
            b = {r:sum(c[r*p*s]*(P//p//s) for s in ss) for r in rs}
            for x in range(P):
                D = sum(a*(p*((x-d)%p==0)-1)*sum(b[r] for r in rs if (x-d)%r == 0)
                        for a,d in zip(h,ds))
                assert D == current[x]-previous[x]
                comparisons += 1
            for y in range(prev):
                errors = [current[x]-previous[x] for x in range(y,now,prev)]
                assert sum(errors)==0
                if p > N:
                    vals = [a*p*sum(b[r] for r in rs if (y-d)%r == 0)
                            for a,d in zip(h,ds)]
                    assert sum(a*a for a in errors) <= sum(a*a for a in vals)
                    for m in [2,4,6,12]:
                        assert sum(a**m for a in errors) <= (2**m)*sum(a**m for a in vals)
                    large += 1
                else:
                    for residue in range(p):
                        assert abs(sum(a*(p*((d-residue)%p==0)-1) for a,d in zip(h,ds))) <= N*p
                        small += 1
            previous = current
        assert previous == [P*x for x in values]
    print("Doob increments, small-prime discrepancy, large-prime conditional rows:",
          comparisons, small, large)


def transfer():
    # Every b is a shift of one period. Compare the worst shift to the full
    # period with exact integer arithmetic, even at X = D^m and for all w.
    H = 4
    ds = list(range(H,2*H))
    L = lcm(*ds)
    coefficients = {1:3,2:-2,3:1,5:4,6:-3,7:-2}
    P = lcm(*coefficients)
    assert P == 210
    def conditional(x,w):
        def term(q,c,d):
            a = prod(p for p in (2,3,5,7) if p <= w and q%p == 0)
            return c*(P//(q//a))*((x-d)%a==0)
        return sum((L//d)*sum(term(q,c,d) for q,c in coefficients.items()) for d in ds)
    full = [conditional(x,7) for x in range(P)]
    ratios = []
    for w in (1,2,3,5):
        R = prod(p for p in (2,3,5,7) if p<=w)
        ctr = [conditional(x,w) for x in range(P)]
        assert all(ctr[x]*(P//R)==sum(full[x%R::R]) for x in range(P))
        for m in (2,4,6,8):
            X = 7**m
            values = [(f-g)**m for f,g in zip(full,ctr)]
            total = sum(values)
            q,r = divmod(X,P)
            ext = values+values
            worst = max(q*total+sum(ext[i:i+r]) for i in range(P))
            ratio = Q(worst*P,total*X)
            assert 1 <= ratio <= 13  # 13 < 1+4*pi
            ratios.append(ratio)
    print("Transfer (all 210 phases, four cutoffs and four orders):",
          len(ratios)*P,"cases, worst ratio of moments",max(ratios),float(max(ratios)))


def optimum_pair(H, residues):
    # Integer MWIS on conflicts between distances. Isolates/components are
    # separated before branching, with exact integer weights L/d.
    top = 2*H-1
    L = lcm(*range(1,top+1))
    w = [L//d for d in range(1,top+1)]
    graph = [0]*top
    good = [True]*top
    high = [True]*top
    low = [True]*top
    v = log(H)
    z = H/v**2
    for p,r in residues.items():
        hits = list(range(r or p,top+1,p))
        mask = sum(1<<(d-1) for d in hits)
        for d in hits:
            graph[d-1] |= mask ^ (1<<(d-1))
            if p<=d:
                good[d-1] = False
            if p<=z:
                high[d-1] = False
            low[d-1] = False
    @lru_cache(None)
    def solve(A):
        if not A:
            return 0
        # Find a component and a vertex of highest degree in it.
        to_see = A & -A
        seen = to_see
        best_j = -1
        deg = -1
        while to_see:
            bit = to_see & -to_see
            to_see ^= bit
            j = bit.bit_length()-1
            adj = A&graph[j]
            if adj.bit_count()>deg:
                best_j,deg = j,adj.bit_count()
            to_see |= adj & ~seen
            seen |= adj
        if seen != A:
            return solve(seen)+solve(A^seen)
        if deg == 0:
            return w[best_j]
        rest = A ^ (1<<best_j)
        return max(solve(rest),w[best_j]+solve(rest & ~graph[best_j]))
    m0,m1 = solve((1<<(H-1))-1),solve((1<<top)-1)
    l0,l1 = [sum(weight for i,weight in enumerate(w[:a]) if good[i]) for a in (H-1,top)]
    lower = sum(w[i] for i in range(H-1,top) if low[i])
    upper = sum(w[i] for i in range(H-1,top) if high[i])
    # A stronger rational bound than the analytic slack in the paper.
    charges = len([p for p in residues if p<=z])*(L//H)
    assert m0>=l0 and m1>=l1
    assert lower <= l1-l0 <= m1-m0 <= upper+charges
    return (m1-m0>upper, m1>l1)


def sandwich():
    seed = Random(121002)
    for H in (4,8,32,64):
        ps = [q for q in range(2,2*H+1) if all(q%p for p in range(2,q))]
        if H<=8:
            assignments = ({p:x%p for p in ps} for x in range(prod(ps)))
        else:
            assignments = [{p:x%p for p in ps} for x in range(-2,2*H)]
            assignments += [{p:seed.randrange(p) for p in ps} for _ in range(180)]
        count = charges = distinct = 0
        for residues in assignments:
            active, unequal = optimum_pair(H,residues)
            count += 1
            charges += active
            distinct += unequal
        print("Sandwich H, systems, cases needing a charge, M>L:",H,count,charges,distinct)



def additional_controls():
    # A legitimate product-space polynomial, with an intentionally too short X.
    # H=8 and the full modulus 30030 uses exactly the primes up to 16.
    H, X = 8, 3
    P = 30030
    ds = list(range(H,2*H))
    L = lcm(*ds)
    wt = {d:L//d for d in ds}
    values = [(P*wt.get(j,0)-sum(wt.values()))**2 for j in range(P)]
    ratio = Q(P*sum(values[8:11]), X*sum(values))
    assert ratio > 17  # 17 > 1+4*pi. Take b_p=4 so n=4,5,6 hits d=8,9,10.
    print("Omitting the frequency threshold fails, second-moment ratio:",ratio,float(ratio))
    # Directly check the covariance estimate used in the alternative proof.
    ps = [2,3,5,7]
    P = prod(ps)
    qs = divectors(ps)
    checks = 0
    for N, step in product([1,4,8,15,37], [1,11]):
        ds = [13+i*step for i in range(N)]
        h = [N-i for i in range(N)]  # normalization N
        centered = {q:[P*sum(a for a,d in zip(h,ds) if (x-d)%q==0)
                         - (P//q)*sum(h) for x in range(P)] for q in qs}
        for q,r in product(qs,repeat=2):
            lhs = sum(x*y for x,y in zip(centered[q],centered[r]))
            g = gcd(q,r)
            s = sum(a*b for a,x in zip(h,ds) for b,y in zip(h,ds) if (x-y)%g==0)
            assert lhs*q*r == (g*s-sum(h)**2)*P**3
            assert 0 <= lhs*lcm(q,r) <= N**3*P**3
            checks += 1
    print("Covariance checks in the alternative proof:",checks)

if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Do not disable assertions")
    digest = sha256((Path(__file__).resolve().parent/"paper.tex").read_bytes().replace(b"\r\n",b"\n")).hexdigest().upper()
    if digest!=EXPECTED:
        raise ValueError("Different manuscript: "+digest)
    print("paper.tex SHA256",digest)
    for check in (contraction,selberg,rosser,brun,martingale,transfer,additional_controls,sandwich):
        check()
    print("All checks passed.")
