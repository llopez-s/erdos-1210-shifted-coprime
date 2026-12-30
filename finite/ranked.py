"""Reproduce the exact high values of the excess in Erdos problem 1210.

Uses Python 3.10+ and the standard library. Run without -O.
Input arguments: trace from scan to 10^6 and summary from scan to 10^9.
All decisions use integers. The decimal column is for display only.
"""
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path
import sys

LIMIT = 10**6
S = 2**59
U = 2**51
CUT = Fraction(9,10)
PEAK = Fraction(79238096535390154478342194618765038722392907207825438,
                81727606403062853596766096017766921944452742445065375)


def require(b, *args):
    if not b:
        raise ArithmeticError(args)


def potentials(edges, weights):
    incident = {}
    for i,edge in enumerate(edges):
        for p in edge:
            incident.setdefault(p,[]).append(i)
    residual = weights[:]
    total = sum(weights)
    price = {p:0 for p in incident}
    for _ in range(5):
        old = total
        for p in sorted(incident):
            ids = incident[p]
            hi = lo = 0
            for i in ids:
                v = residual[i]+price[p]
                if v>=hi:
                    lo,hi = hi,v
                elif v>lo:
                    lo = v
            # Second largest nonnegative residual before pricing p.
            diff = lo-price[p]
            if diff:
                price[p] = lo
                for i in ids:
                    residual[i] -= diff
        total = sum(price.values())+sum(max(0,t) for t in residual)
        require(total<=old)
        if total==old:
            break

    # Verify from scratch. Any nonnegative price vector gives a bound.
    require(all(v>=0 for v in price.values()))
    rebuilt = sum(price.values())
    for i,edge in enumerate(edges):
        rebuilt += max(0,weights[i]-sum(price[p] for p in edge))
    require(rebuilt==total)
    return total


def dual_trial(edges,gain,matched,value):
    owner = {p:e for e in matched for p in e}
    need = {p:0 for p in owner}
    links = []
    for e in edges:
        hit = tuple(p for p in e if p in owner)
        if not hit:
            return False
        if len(hit)==1:
            p = hit[0]
            need[p] = max(need[p],gain[e])
        else:
            links.append((gain[e],hit))
    if any(sum(need[p] for p in e)>gain[e] for e in matched):
        return False
    def check(price):
        return (all(x>=0 for x in price.values()) and sum(price.values())==value and
                all(sum(price.get(p,0) for p in e)>=gain[e] for e in edges))
    for mode in (0,-1):
        price = need.copy()
        for e in matched:
            price[e[mode]] += gain[e]-sum(price[p] for p in e)
        if check(price):
            return True
        for _ in range(10):
            for target,hit in links:
                if target<=sum(price[p] for p in hit):
                    continue
                for p in hit:
                    for q in owner[p]:
                        if q in hit:
                            continue
                        delta = min(price[q]-need[q],target-sum(price[t] for t in hit))
                        price[p] += delta
                        price[q] -= delta
            if check(price):
                return True
    return False


def certify(n, exact=False):
    support = [[] for _ in range(n)]
    for p in range(2,n):
        if not support[p]:
            for a in range(p,n,p):
                support[a].append(p)
    largest = {tuple(support[a]):a for a in range(2,n)}
    unit = lcm(*range(1,n)) if exact else U
    def w(a):
        return -(-unit//(n-a))
    singles = {e[0]:w(a) for e,a in largest.items() if len(e)==1}
    base = w(1)+sum(singles.values())
    reference = sum(unit//p for p in singles)
    gain = {e:w(a)-sum(singles[p] for p in e) for e,a in largest.items() if len(e)>1}
    edges = [e for e,v in gain.items() if v>0]
    upper = base-reference+potentials(edges,[gain[e] for e in edges])
    if not exact:
        if upper*CUT.denominator < unit*CUT.numerator:
            return None
        return certify(n,exact=True)

    # Certification only. If the upper bound is not sharp, fail loudly.
    used = set()
    chosen = [1]
    matched = []
    for e in sorted(edges,key=gain.__getitem__,reverse=True):
        if used.isdisjoint(e):
            chosen.append(largest[e])
            matched.append(e)
            used.update(e)
    chosen.extend(largest[(p,)] for p in singles if p not in used)
    require(all(0<a<n for a in chosen))
    require(all(gcd(a,b)==1 for a,b in combinations(chosen,2)))
    value = sum(w(a) for a in chosen)-reference
    require(value==upper or dual_trial(edges,gain,matched,value-base+reference),"unresolved",n,float(Fraction(upper-value,unit)))
    return Fraction(value,unit)


def summary(path):
    lines = Path(path).read_text(encoding="ascii").splitlines()
    require(lines[0] == f"certifier N 1000000000 scale {S} pieces 8 chunk 65536")
    require(lines[1] == "primes 50847534 flags 191")
    by_decade = {}
    for line in lines[2:]:
        if line.startswith("decade "):
            name, d, tag, n, field, u, approx, _ = line.split()
            d, n, u = map(int,(d,n,u))
            require(tag=="peak_n" and field=="numerator" and approx=="approx")
            require(d not in by_decade and 10**d <= n < 10**(d+1))
            require(7 <= n <= 10**9 and u > 0)
            by_decade[d] = n,u
    require(set(by_decade)==set(range(10)))
    u,n = max((u,n) for d,(n,u) in by_decade.items() if d>=6)
    require(Fraction(u,S) < CUT)
    print("upper numerator from 10^6 onwards",u,"at",n,"scale",S,flush=True)
    return by_decade


def candidates(trace, path):
    by_decade = summary(path)
    first, alarms = {},[]
    with open(trace,encoding="ascii") as f:
        for i in range(2,LIMIT+1):
            n,up,lo = map(int,next(f).split())
            require(i==n and S<=up<29*S and 0<=lo<29*S)
            if n<7:
                continue
            d = len(str(n))-1
            if n<LIMIT and (d not in first or up-lo>first[d][1]):
                first[d]=n,up-lo
            if (up-lo)*CUT.denominator >= S*CUT.numerator:
                alarms.append(n)
        require(not f.read().strip())
    require(first=={k:by_decade[k] for k in range(6)})
    print("chord alerts",len(alarms),"last",alarms[-1],flush=True)
    return alarms

def tighten(ids):
    # For old composites a, a prime <= sqrt(n) can pay their whole cost.
    # All primes are paid for individually. Raise prices on near composites
    # until each is also covered. Prices never decrease.
    tip = ids[-1]
    spf = [0]*tip
    for p in range(2,tip):
        if not spf[p]:
            for a in range(p,tip,p):
                if not spf[a]:
                    spf[a]=p
    ref = 0
    start = 2
    primes = []
    survivors = []
    for n in ids:
        for a in range(start,n):
            if spf[a]==a:
                primes.append(a)
                ref += U//a
        start = n
        r = isqrt(n)
        h = min(n-1,24*r)
        reserve = -(-U//(h+1))
        prices = {p:max(reserve if p<=r else 0,-(-U//(n-p))) for p in primes}
        for d in range(1,h+1):
            a = n-d
            smallest = spf[a]
            if a==1 or smallest==a:
                continue
            unpaid = -(-U//d)
            while a>1 and unpaid>0:
                q = spf[a]
                unpaid -= prices[q]
                while a%q==0:
                    a //= q
            if unpaid>0:
                prices[smallest] += unpaid
        top = -(-U//(n-1))+sum(prices.values())
        if (top-ref)*CUT.denominator >= U*CUT.numerator:
            survivors.append(n)
    print("price alerts",len(survivors),"last",survivors[-1],flush=True)
    return survivors


def audit(trace,path):
    ids = tighten(candidates(trace,path))
    early = {n:certify(n,True) for n in range(2,7)}
    require(early=={2:1,3:1,4:1,5:Fraction(11,12),6:1})
    found = []
    for n in ids:
        v = certify(n)
        if v is not None and v>=CUT:
            found.append((v,n))
    found.sort(reverse=True)
    require(found[:2]==[(PEAK,204),(Fraction(61,63),10)])
    require(all(v<Fraction(61,63) for v,n in found[2:]))
    print("leaders",len(found))
    for v,n in found:
        print(n,v,"approx",float(v))


if __name__=="__main__":
    audit(sys.argv[1],sys.argv[2])
