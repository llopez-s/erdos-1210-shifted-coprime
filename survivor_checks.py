"""Exact finite checks for the survivor-set construction.

Use Python 3.10+ without -O. These models test identities and finite
discrepancies. They do not give asymptotic sieve estimates.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, prod


def subsets(a):
    for j in range(len(a)+1):
        for v in combinations(a,j):
            yield frozenset(v)


def correction():
    # Keep moments only on a divisor-closed initial segment.
    primes = (5,7,11,13,17,19)
    size = {s:prod(s) for s in subsets(primes)}
    rho = {s:prod(F(1 if p in s else p-1,p) for p in primes) for s in size}
    assert sum(rho.values())==1
    initial = rho.copy()
    # Correlate all bits on the first cube without changing proper moments.
    mass = min(rho.values())/2
    for s in size:
        initial[s] += (-1)**len(s) * mass
    assert min(initial.values())>0
    before = after = negative = 0
    for H in (19,36,55,80,203,400,701,4500):
        keep = [r for r in size if size[r]<=H]
        # Model a small error, including truncation of the reserve.
        reserve = {d:(rho[d] if size[d]<=H**3 else F()) for d in size}
        reserve[frozenset()] += 1-sum(reserve.values())
        eps = F(1,1000)
        law = {d:(1-eps)*initial[d]+eps*reserve[d] for d in size}
        for d in keep[1:]:
            law[d] -= eps*mass
            law[frozenset()] += eps*mass
        delta = {r:F(1,size[r])-sum(law[d] for d in size if d>=r) for r in keep}
        assert delta[frozenset()]==0
        before+=sum(e!=0 for e in delta.values())
        corrected = law.copy()
        wrong = law.copy()
        for d in keep:
            corrected[d] += sum((-1)**len(r-d)*delta[r] for r in keep if r>=d)
            wrong[d] += delta[d]
        assert min(corrected.values())>=0
        for r in keep:
            assert sum(corrected[d] for d in size if d>=r)==F(1,size[r])
            after+=1
            negative += (sum(wrong[d] for d in size if d>=r)!=F(1,size[r]))
    assert before and negative
    print("Inversion:",before,"initial deficits,",after,"moments,",negative,"failures without inversion")


def truncations():
    tested = bad = 0
    for n in range(1,22):
        for s in range(n+1):
            for h in range(2,26,2):
                survive = n-s
                up = sum((-1)**j * comb(survive,j) for j in range(h+1))
                lo = up-comb(survive,h)
                assert lo<=int(survive==0)<=up
                bad += (lo<int(survive==0))
                tested+=1
    assert bad
    print("row truncations:",tested,"pairs,",bad,"failures when using the lower sign above")


def joint():
    # A finite model on an exact period. Fixed even shift, low primes 3,5,7,
    # high primes 11,13,17. Two distances can coincide mod 11, which we omit
    # until the last deletion. The other two high request bits in each row
    # are correlated. Tests of size at most 17 never inspect both at once.
    V = (41,47,55,63,69)
    low = (3,5,7)
    high = (11,13,17)
    assert {p for p in high if len({d%p for d in V})<len(V)}=={11}
    law = {1:F(1)-F(1,13)-F(1,17)+F(1,34),
           13:F(1,13)-F(1,34),17:F(1,17)-F(1,34),221:F(1,34)}
    assert sum(law.values())==1 and min(law.values())>0
    assert all(sum(p for d,p in law.items() if d%q==0)==F(1,q) for q in (13,17))
    assert law[221]!=F(1,221)
    masks = Counter(tuple(d for d in V if all((x-d)%p for p in low))
                    for x in range(prod(low)))
    entries = negative = signatures = 0
    reached = Counter()
    for S,count in masks.items():
        winners = Counter()
        marks = defaultdict(Counter)
        for bits in product(law, repeat=len(S)):
            prob = prod((law[d] for d in bits),start=F(1))
            who = tuple(next((i for i,t in enumerate(bits) if t%p==0),-1)
                        for p in (13,17))
            winners[who]+=prob
            for i,t in enumerate(bits):
                if t==1:
                    marks[who][S[i]]+=prob
        assert sum(winners.values())==1
        signatures+=len(winners)
        # Reconstruct the density against uniform x. No renormalization on S.
        averages = Counter()
        omitted = F(0)
        for x in range(13*17):
            who = tuple(next((i for i,d in enumerate(S) if (x-d)%p==0),-1)
                        for p in (13,17))
            nclasses = prod(1 if i!=-1 else p-len(S) for i,p in zip(who,(13,17)))
            pi = F(nclasses,13*17)
            averages[x] = winners[who]/pi
            omitted += winners[who]
            # Exercise the late deletion over all 11 classes. Distinct shifts
            # mapping to x can realize every class here by coprimality.
            for d,pr in marks[who].items():
                assert (x-d)%13 and (x-d)%17
                good = sum((y-d)%11!=0 for y in range(11))
                reached[d] += F(count,prod(low))*pr/nclasses*F(good,11)
        assert sum(averages.values())==221
        negative+=int(omitted!=221)
        for p in (13,17):
            for r in range(p):
                got = sum(averages[x] for x in range(r,221,p))/221
                j = next((i for i,d in enumerate(S) if d%p==r),None)
                expected = (F(p-1,p)**j/p if j is not None
                            else F(p-1,p)**len(S)/(p-len(S)))
                assert got==expected
                entries+=1
    assert negative and len(reached)==len(V)
    ideal = prod(F(p-1,p) for p in low)*law[1]*F(10,11)
    assert set(reached.values())=={ideal}
    print("joint law:",len(masks),"low sets,",signatures,"signatures,",entries,
          "classes,",negative,"failures omitting the density denominator")
    print("selection after collision deletion:",ideal,"at all",len(V),"positions")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    correction()
    truncations()
    joint()
