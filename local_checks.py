"""Exact finite checks of steps in local.tex, not an asymptotic argument.

Python 3.10+ and the standard library. Run without -O.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, lcm, prod


def masks(t,p,coins=True):
    # Enumerate independently drawn bits and extra requests before
    # applying the first-request rule. Index i requests residue i.
    law = [F(0)]*p
    for bits in product([0,1],repeat=t):
        pb = F((p-1)**(t-sum(bits)),p**t)
        for extra in product([0,1],repeat=t):
            pc = F(1)
            for i,b in enumerate(extra):
                rate = F(i,(p-1)*(p-i)) if coins else F(0)
                pc *= rate if b else 1-rate
            winners = [i for i in range(t) if bits[i] or extra[i]]
            if winners:
                law[winners[0]] += pb*pc
            else:
                for r in range(t,p):
                    law[r] += pb*pc/(p-t)
    assert sum(law)==1
    return law


def masks_test():
    correct = wrong = 0
    for p in (3,5,7,11,13,17):
        for t in range(min(p,6)):
            target = [F(1,p)]*p
            assert masks(t,p)==target
            correct += 1
            if t>=2:
                assert masks(t,p,False)!=target
                wrong += 1
    print("first-request laws",correct,"failures with extra coins omitted",wrong)


def lift_test():
    # One toy window. Primes 2,3 are fixed. At 5 and 7 each of two
    # active positions may win. The alternative is a free prime at which
    # both positions are forbidden. Check every lift by counting a period.
    n,b = 109,0
    active = (0,2)
    pr = (5,7)
    checked = 0
    for m in (1,2,3,4,5,6,7,8,9,10,12,15,20,25,27,30,35,42,45,49,60,63,70,
              75,98,105,125,140,175,210,225,245,315,350,525,700,1225):
        laws = [F(0)]*m
        for pattern in product((*active,None),repeat=2):
            fixed = {p:i for p,i in zip(pr,pattern) if i is not None}
            free = {p for p in pr if p not in fixed}
            pm = prod(F(p-len(active) if p in free else 1,p) for p in pr)
            Q = 6*prod(fixed)
            step = m//gcd(m,Q)
            lift = F(1,step)*prod(F(p,p-len(active)) for p in free if m%p==0)
            rows = Counter()
            for x in range(n%6,lcm(m,210),6):
                if any((x-b)%p!=i for p,i in fixed.items()):
                    continue
                if any((x-b)%p in active for p in free):
                    continue
                rows[(x-b)%m] += 1
            assert rows and F(1,len(rows))==lift
            for r,c in rows.items():
                assert F(c,sum(rows.values()))==lift
                laws[r] += pm*lift
                checked += 1
        g = gcd(m,6)
        assert all(v==(F(g,m) if (n-b-r)%g==0 else 0)
                   for r,v in enumerate(laws))
    print("allowed prime-power lift probabilities checked",checked)


def truncation_test():
    checked = 0
    for sizes in product(range(7),repeat=4):
        for orders in ((2,2,2,2),(4,2,4,2),(2,4,6,8)):
            upper,lower = [],[]
            for s,t in zip(sizes,orders):
                lo = sum((-1)**j*comb(s,j) for j in range(t))
                lower.append(lo)
                upper.append(lo+comb(s,t))
            left = prod(upper)-sum((upper[j]-lower[j])*
                   prod(upper[:j]+upper[j+1:]) for j in range(len(orders)))
            assert left <= int(not any(sizes)) <= prod(upper)
            checked += 1
    print("pointwise product truncations checked",checked)


def partitions_test():
    checked = 0
    for H in range(2,30):
        for k in range(1,H+1):
            origins = range(H+2-k,2*H+1)
            def window(b):
                return range(max(b,H+1),min(b+k,2*H+1))
            for s in range(k):
                chosen = [b for b in origins if b%k==s]
                assert [d for b in chosen for d in window(b)]==list(range(H+1,2*H+1))
                checked += 1
            counts = Counter(d for b in origins for d in window(b))
            assert all(counts[d]==k for d in range(H+1,2*H+1))
    print("offset partitions checked",checked)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    masks_test()
    lift_test()
    truncation_test()
    partitions_test()
