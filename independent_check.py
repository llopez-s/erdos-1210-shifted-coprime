"""Independent exact tests for paper.tex, 30 December 2026.

Requires only the Python standard library (3.10+).
From the repository root run python -I -S independent_check.py
No calls to the author's certificate or imports from outside the standard library.
The two inputs are read only to check their SHA-256 digests.
"""
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial as fac, gcd, lcm, prod
from pathlib import Path
from decimal import Decimal, localcontext


def insist(ok, message):
    if not ok:
        raise ArithmeticError(message)


def dec(v):
    with localcontext() as ctx:
        ctx.prec = 25
        return str(Decimal(v.numerator) / Decimal(v.denominator))


def fingerprint():
    for name, known in [
        ("paper.tex", "8A779DD9C1CC3074CE4D66A4CC6A81BF4DB03523E63CCC44B59451833DF0EC3E"),
        ("certificate.py", "0791A4C4948FDF9809C88EFE4729FBE2D0AE84D30CB459B679C3283830DF7FD8"),
    ]:
        source = Path(__file__).resolve().parent / name
        actual = sha256(source.read_bytes().replace(b"\r\n", b"\n")).hexdigest().upper()
        insist(known == actual, "input changed: " + name)
        print(name, actual)


def translated(poly, shift):
    """p(X+shift) for p specified in ascending powers."""
    dst = [Q(0)] * len(poly)
    for k, ak in enumerate(poly):
        for r in range(k + 1):
            dst[r] += ak * comb(k, r) * shift**(k-r)
    return dst


@lru_cache(None)
def scaled_product(base, bound, correction, xshift, large, large_outside):
    """Exponential generating factors. Arguments are immutable tuples."""
    out = [Q(1)]
    for p in (translated(base, xshift),) + (bound,)*(large-large_outside) + (correction,)*large_outside:
        tmp = [Q(0)] * (len(out) + len(p) - 1)
        for k, a in enumerate(out):
            for r, b in enumerate(p):
                tmp[k+r] += a * b * fac(r)
        out = tmp
    return tuple(out)


def integrate(j, start_x, width_x, fx, gt):
    """Exact integral over the rectangular box intersected with one half-space.

    Variables x = start_x + u, t_i = 1 + v_i. fx, gt are polynomials
    in u, v_i respectively. Remove the upper bounds by inclusion-exclusion.
    """
    total = Q(0)
    for x_outside in (0,1):
        for large_outside in range(j+1):
            shift = width_x * x_outside
            limit = Q(499,100) - start_x - j - shift - 3*large_outside
            if limit <= 0:
                continue
            data = scaled_product(tuple(fx), tuple(gt), tuple(translated(gt,3)), shift, j, large_outside)
            simplex = sum(a * limit**(k+1+j) / fac(k+1+j) for k,a in enumerate(data))
            total += (-1)**(x_outside+large_outside)*comb(j,large_outside)*simplex
    return total


def analytic_check():
    """No discretization: lower and upper polynomials for 1/t and 1-log x."""
    # For 1<=t<=4, g(t)=sum_{r=0}^N (1-t/4)^r/4 is nonnegative.
    # 0 <= 1/t-g(t) = (1-t/4)^(N+1)/t <= (3/4)^(N+1).
    # In v=t-1 expand (1-t/4)=(3-v)/4.
    N = 32
    g = [Q(0)]*(N+1)
    for r in range(N+1):
        for i in range(r+1):
            g[i] += Q((-1)**i * comb(r,i) * 3**(r-i), 4**(r+1))
    upper_g = g[:]
    upper_g[0] += Q(3,4)**(N+1)
    # For 0<=u<=1/2, f(1+u)=1+sum_{i>=1} (-u)^i/i,
    # between the partial sums ending at 11 (lower) and 12 (upper).
    f = [Q(1)] + [Q((-1)**i,i) for i in range(1,12)]
    upper_f = f + [Q(1,12)]
    bounds = []
    print("POLYNOMIAL SIMPLEX INTEGRALS (each includes 1/(4*j!))")
    for direction, fx, gt in (("lower",f,g), ("upper",upper_f,upper_g)):
        total = Q(0)
        for j in range(5):
            term = (integrate(j,0,1,[Q(1)],gt) + integrate(j,1,Q(1,2),fx,gt)) / (4*fac(j))
            print(direction,j,dec(term))
            total += term
            if j == 3:
                print(direction,"sum j<=3",dec(total))
                bounds.append(total)
            if j == 4:
                print(direction,"sum j<=4",dec(total))
                bounds.append(total)
    l3,l4,h3,h4 = bounds
    insist(l3 <= h3 and l4 <= h4 and l3 <= l4 and h3 <= h4, "inconsistent integral bounds")
    print("exact lower minus 501/500, j<=3", l3 - Q(501,500))
    insist(l3 > Q(501,500), "insufficient analytic margin")
    return l3,h3,l4,h4


def direct_grid():
    """Enumerate ordered sizes i<=j<=k, restoring permutations.
    No iterated convolution and no integer packing.
    """
    h = 400
    b = 10**12
    cap = 499*h//100
    cumulative = [0]
    for i in range(1,cap+1):
        loss = 0
        if i <= 3*h//2:
            for t in range(h,i):
                quotient,remainder = divmod(b,t)
                loss += quotient + (remainder != 0)
            mass = divmod(b-loss,h)[0]
        else:
            mass = 0
        cumulative.append(cumulative[-1]+mass)
    w = [0] + [b//i for i in range(1,4*h+1)]
    a0 = cumulative[cap]
    a1 = a2 = a3 = 0
    triples = 0
    for i in range(h+1,4*h+1):
        a1 += w[i] * cumulative[cap-i]
        for j in range(i,min(4*h,cap-i-1)+1):
            rest = cap-i-j
            common = w[i]*w[j]
            a2 += (1 if i==j else 2) * common * cumulative[rest]
            last = min(4*h,rest-1)
            if last >= j:
                triples += last-j+1
                first = (1 if i==j else 3)*w[j]*cumulative[rest-j]
                later = (3 if i==j else 6)*sum(w[k]*cumulative[rest-k] for k in range(j+1,last+1))
                a3 += common*(first+later)
    actual = a0,a1,a2,a3
    expected = (1391176903685,1902803316329905369020162,
                1346799148105587507136355130392834431,
                259502611464813100482972841619816537922725497171)
    insist(actual == expected,"integer table mismatch")
    print("DIRECT SORTED TRIPLES",triples)
    for j,value in enumerate(actual):
        print("A",j,value)
    lower = sum(Q(x,4*fac(j)*b**(j+1)) for j,x in enumerate(actual))
    print("grid bound",lower,dec(lower))
    print("grid surplus",lower-Q(501,500),dec(lower-Q(501,500)))
    insist(lower > Q(501,500),"insufficient grid margin")
    return lower


def exponents():
    sigma = Q(1,10**6)
    theta = Q(1,10**4)
    xi = Q(1,10**5)
    A = Q(499,200)
    exponent = (Q(1,8) - 18*sigma)*(1/A - 2*theta)
    slack = exponent - Q(1,20) - xi
    threshold = Q(1997,2000)-Q(500,501)
    insist(slack>0 and threshold>0 and Q(999,1000)>Q(1997,2000),"exponent or threshold")
    print("EXPONENT",exponent,dec(exponent),"slack",slack,dec(slack))
    print("threshold margin",threshold,dec(threshold))


def selberg():
    """All nonempty divisor-closed subsets of the divisors of 2*3*5*7."""
    primes = (2,3,5,7)
    weights = {}
    mu = {}
    for mask in product((False,True),repeat=len(primes)):
        s = tuple(p for p,flag in zip(primes,mask) if flag)
        d = prod(s)
        weights[d] = Q(1,prod(p-1 for p in s))
        mu[d] = (-1)**len(s)
    divisors = sorted(weights)
    n = 0
    for bits in range(1,2**len(divisors),2):
        subset = {d for i,d in enumerate(divisors) if bits & (1<<i)}
        if any(d//p not in subset for d in subset for p in primes if d%p==0):
            continue
        n += 1
        G = sum(weights[d] for d in subset)
        z = {q:mu[q]*q*sum(weights[r] for r in subset if r%q==0)/G for q in subset}
        insist(z[1]==1 and max(map(abs,z.values()))<=1,"Selberg coefficient")
        insist(sum(z[q]*z[r]/lcm(q,r) for q in subset for r in subset)==1/G,"Selberg mass")
        for d in subset:
            insist(sum(z[q]/q for q in subset if q%d==0)==mu[d]*weights[d]/G,"Selberg inversion")
    insist(n==167,"incomplete family")
    print("SELBERG verified families",n)


def cylinder_tests():
    """Enumerate all CRT phases for primes up through 16."""
    primes = (2,3,5,7,11,13)
    period = prod(primes)
    unit = lcm(*range(1,16))
    weights = [0]+[unit//d for d in range(1,16)]
    records = 0
    tight = 0
    for phase in range(period):
        masks = [0]
        M = [0]
        L = [0]
        best = {0:0}
        for d in range(1,16):
            hits = [i for i,p in enumerate(primes) if (phase-d)%p==0]
            key = sum(1<<i for i in hits)
            masks.append(key)
            L.append(L[-1]+(weights[d] if not hits or primes[hits[0]]>d else 0))
            old = best
            best = old.copy()
            for chosen,score in old.items():
                if not (chosen & key):
                    joined = chosen | key
                    best[joined] = max(best.get(joined,0),score+weights[d])
            M.append(max(best.values()))
            insist(M[-1]>=L[-1],"L>M")
        for H in (2,4,8):
            low = 0
            # Every possible cutoff z up to 2H, represented by pi(z).
            high = [0]*(1+sum(p<=2*H for p in primes))
            for d in range(H,2*H):
                low += weights[d] if masks[d] & ((1<<(len(high)-1))-1)==0 else 0
                for j in range(len(high)):
                    if masks[d] & ((1<<j)-1)==0:
                        high[j] += weights[d]
                up = min(s+j*(unit//H) for j,s in enumerate(high))
                for F in (M,L):
                    inc = F[d]-F[H-1]
                    insist(low<=inc<=up,"block sandwich")
                    tight += (inc==low)
                    records += 1
    print("CYLINDERS",period,"prefix and block checks",records,"equal lower bound",tight)


def brute_force_gcd():
    count = 0
    for n in range(2,20):
        u = lcm(*range(1,n))
        best = 0
        # Direct search over all subsets of the ORIGINAL integers.
        for mask in range(1<<(n-1)):
            chosen = [i for i in range(1,n) if mask & (1<<(i-1))]
            if all(gcd(a,b)==1 for i,a in enumerate(chosen) for b in chosen[:i]):
                best = max(best,sum(u//(n-a) for a in chosen))
            count += 1
        primes = tuple(p for p in range(2,n) if all(p%q for q in range(2,p)))
        scores = {frozenset():0}
        for d in range(1,n):
            key = frozenset(p for p in primes if n%p == d%p)
            for used,score in list(scores.items()):
                if key.isdisjoint(used):
                    tag = key | used
                    scores[tag] = max(scores.get(tag,0),score+u//d)
        insist(max(scores.values())==best,"original vs residue optimum")
    print("GCD vs residue maxima n=2..19, subsets",count)


def frequency():
    """Exact m=2,4 example with a period longer than both tested intervals."""
    H = 16
    small = 6
    support = (2,3,5,7,10,11,13,14,15,17)
    period = lcm(*support)
    unit = period*lcm(*range(H,2*H))
    residual = [0]*period
    for index,e in enumerate(support):
        a = gcd(e,small)
        b = e//a
        coeff = (-1)**index*(index+1)
        vals = [0]*e
        means = [0]*a
        for d in range(H,2*H):
            vals[d%e] += coeff*(unit//d)
            means[d%a] += coeff*(unit//(d*b))
        diff = [x-means[i%a] for i,x in enumerate(vals)]
        for n in range(period):
            residual[n] += diff[n%e]
    insist(all(sum(residual[r::small])==0 for r in range(small)),"conditional centering")
    for m in (2,4):
        X = max(support)**m
        insist(2*X<period,"trivial transfer test")
        model = sum(a**m for a in residual)
        actual = sum(a**m for a in residual[X+1:2*X+1])
        ratio = Q(actual*period,model*X)
        insist(ratio<13,"exceeds 13, stronger than required")
        print("FREQUENCY m",m,"X",X,"period",period,"moment ratio",dec(ratio))


def clipping():
    """H=8, w=4, D=3, K=2. The small-prime part uses 1 and 2, never 3."""
    primes = (5,7,11,13)
    H = 8
    unit = lcm(*range(8,16))
    rate = sum(Q(1,p) for p in primes)
    # e < 11/4, so D >= 2*e*rate.
    D = 3
    insist(2*Q(11,4)*rate < D,"illegal clipping level")
    J = (D+1)**2
    for parity in (0,1):
        wd = [(1+int(d%2==parity))*(unit//d) for d in range(8,16)]
        vals = {}
        uncut = clipped = 0
        for point in product(*(range(p) for p in primes)):
            orig = cut = 0
            for d,weight in enumerate(wd,start=8):
                r = sum(d%p == z for z,p in zip(point,primes))
                value = weight*(1+r+comb(r,2))
                orig += value
                if r<=D:
                    cut += value
            uncut += orig
            clipped += (orig!=cut)
            vals[point] = Q(cut)
        pred = 1+rate+sum(Q(1,p*q) for i,p in enumerate(primes) for q in primes[:i])
        insist(Q(uncut,len(vals))==sum(wd)*pred,"T0 incorrect")
        insist(0<clipped==8 and sum(vals.values())!=uncut,"clipping not exercised")
        worst = Q(0)
        parents = 0
        for i in reversed(range(len(primes))):
            p = primes[i]
            groups = {}
            Up = [sum(wd[d-8] for d in range(8,16) if d%p==r) for r in range(p)]
            for point,val in vals.items():
                groups.setdefault(point[:-1],[None]*p)[point[-1]] = val
            vals = {}
            for prefix,row in groups.items():
                mean = sum(row)/p
                vals[prefix] = mean
                var = sum((x-mean)**2 for x in row)/p
                bound = Q(8*J**2*sum(w*w for w in Up),p)
                insist(var<=bound,"variance bound")
                worst = max(worst,var/bound)
                parents += 1
                for r,x in enumerate(row):
                    for s in range(r):
                        insist(abs(x-row[s])<=2*J*(Up[r]+Up[s]),"sensitivity")
        print("CLIP parity",parity,"clipped",clipped,"of",prod(primes),
              "variance checks",parents,"largest variance/bound",dec(worst),
              "change in conditional mean",dec((Q(uncut,prod(primes))-vals[()])/unit))


def bonferroni():
    """Pointwise test of three-group product majorant/minorant."""
    count = 0
    for sizes in product(range(13),repeat=3):
        data = []
        for l,r in zip(sizes,(2,4,6)):
            exact = int(l==0)
            upper = sum((-1)**i * comb(l,i) for i in range(r+1))
            cost = comb(l,r+1)
            insist(0<=upper-exact<=cost,"single group")
            data.append((exact,upper,cost))
        actual = prod(x[0] for x in data)
        big = prod(x[1] for x in data)
        penalty = sum(x[2]*prod(y[1] for j,y in enumerate(data) if j!=i)
                      for i,x in enumerate(data))
        insist(big-penalty<=actual<=big,"group product")
        count += 1
    print("BONFERRONI group multiplicities",count)


if __name__ == "__main__":
    fingerprint()
    exponents()
    L3,U3,L4,U4 = analytic_check()
    grid = direct_grid()
    insist(grid<=U3,"grid lower bound exceeds analytic upper bound")
    selberg()
    bonferroni()
    frequency()
    clipping()
    brute_force_gcd()
    cylinder_tests()
    fingerprint()
    print("ALL TESTS PASSED")
