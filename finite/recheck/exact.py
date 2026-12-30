"""Exact maximum by branching over mixed items, no dual or greedy optimality assumptions."""
from pathlib import Path
from math import gcd,prod
from fractions import Fraction
from itertools import combinations
import re
if not __debug__:
    raise RuntimeError('run without -O')
here = Path(__file__).resolve().parent
pending=list(map(int,(here/'star_pending.txt').read_text().split()))
M=max(pending)
# Build distinct prime factors by trial division. There is no compression
# of mixed items, so a repeated support can occur many times.
primes=[]
factors=[(),()]
for a in range(2,M):
    b=a
    support=[]
    for p in primes:
        if p*p>b: break
        if b%p==0:
            support.append(p)
            while b%p==0: b//=p
    if b>1: support.append(b)
    if a==b: primes.append(a)
    factors.append(tuple(support))

def upper(items):
    seen=set()
    bound=0
    for g,a in items: # descending by g
        p=factors[a][0]
        if p not in seen:
            bound+=g
            seen.add(p)
    return bound

branches=0
steps=0
nonlocal_cases=[]
def solve(items):
    global branches,steps
    # Return an optimal tuple (gain, list of chosen mixed items).
    if not items: return 0,[]
    steps+=1
    g,a=items[0]
    rest=[]
    maxima={}
    for v,b in items[1:]:
        for p in factors[a]:
            if b%p==0:
                maxima.setdefault(p,v)
                break
        else: rest.append((v,b))
    # Any packing omitting a gives up at most sum(maxima) in order
    # to insert a, since all removed items meet a. When this does not
    # force inclusion, bound or explore the entire omission branch.
    value,chosen=solve(rest)
    value+=g
    chosen.append(a)
    if g<sum(maxima.values()): nonlocal_cases.append((a,len(items)))
    if g<sum(maxima.values()) and upper(items[1:])>value:
        branches+=1
        other=solve(items[1:])
        if other[0]>value: return other
    return value,chosen

def instance(n):
    single={}
    for a in range(2,n):
        if len(factors[a])==1:
            single[factors[a][0]]=a
    scale=prod(single.values())
    def w(a): return (scale-1)//(n-a)+1
    price={p:w(a) for p,a in single.items()}
    items=[]
    for a in range(2,n):
        if len(factors[a])<2: continue
        g=w(a)-sum(price[p] for p in factors[a])
        if g>0: items.append((g,a))
    items.sort(reverse=True)
    total,chosen=solve(items)
    net=w(1)+sum(price.values())+total-sum(scale//p for p in single)
    used={p for a in chosen for p in factors[a]}
    full=[1]+chosen+[a for p,a in single.items() if p not in used]
    assert all(1<=a<n for a in full)
    assert all(gcd(a,b)==1 for a,b in combinations(full,2))
    independent=sum(Fraction(1,n-a) for a in full)-sum(Fraction(1,p) for p in primes if p<n)
    assert independent==Fraction(net,scale)
    return independent

assert [instance(n) for n in range(2,7)]==[1,1,1,Fraction(11,12),1]
leaders=[]
for n in pending:
    value=instance(n)
    if 10*value>=9:
        leaders.append((value,n))
    else:
        print('Rejected',n,float(value),flush=True)

leaders.sort(reverse=True)
table=[(Fraction(row[1]),int(row[0])) for row in [line.split() for line in (here.parent/'ranked.txt').read_text().splitlines()[4:]]]
assert leaders==table
source=(here.parent/'finite.tex').read_text(encoding="utf-8")
block=source.split(r'\begin{array}{rrrrrrrrrr}',1)[1].split(r'\end{array}',1)[0]
assert list(map(int,re.findall('[0-9]+',block)))==sorted(n for _,n in leaders)
assert len(leaders)==53 and leaders[0][1]==204 and leaders[0][0]<1
assert leaders[0][0]>leaders[1][0]>leaders[2][0]
assert leaders[1]==(Fraction(61,63),10)
print("All exact rational values match, theorem list matches, leaders:",leaders[:2])
print("Total branching nodes",branches,"last index",max(n for v,n in leaders))


print("Mixed-item decisions",steps,"not immediately forced",len(nonlocal_cases))
