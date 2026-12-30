"""Independent finite tests for local.tex. Python 3.11+, standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, exp, gcd, isqrt, lcm, log, prod
import json


def powerset(items):
    return [s for k in range(len(items)+1) for s in combinations(items,k)]


def crt_and_transfer():
    # A complete reduced cycle, with prime powers shared by the test and the step.
    cycles = noncoprime = 0
    worst = F(0)
    for step in (1, 2, 6, 30, 210, 2310):
        for m in range(1,151):
            d = gcd(step,m)
            mod = m//d
            noncoprime += gcd(d,mod) > 1
            base = 1000003
            residues = Counter((base-step*i)%m for i in range(mod))
            assert all(residues[a] == int((base-a)%d == 0) for a in range(m))
            for shift in range(m):
                count = 0
                for i in range(m):
                    count += mod*((base-shift-i)%m == 0) - ((base-shift-i)%d == 0)
                    assert abs(count) < mod or count == 0
                    if abs(count)*worst.denominator > worst.numerator*mod:
                        worst=F(abs(count),mod)
                assert count == 0
            cycles += m
    return dict(cycles=cycles, noncoprime_splits=noncoprime, max_prefix_discrepancy=str(worst))


def mobius_parity(H=256, w=7, Y=1000000):
    # A literal parity sample on (Y,2Y] and a deliberately shortened reserve.
    # This tests the finite algebra. The cutoffs are not asymptotic constants.
    primes = (11,13,17,19,23,29)
    small = prod((2,3,5,7))
    assert primes[0] > w and prod(primes) > H**2
    atoms = {prod(s):(-1)**len(s) for s in powerset(primes)}
    down = [r for r in atoms if r <= H]
    # Completely multiplicative signs via prime-power toggles.
    sign = bytearray(2*Y+1)
    composite = bytearray(2*Y+1)
    for p in range(2,2*Y+1):
        if composite[p]: continue
        if p <= isqrt(2*Y):
            composite[p*p::p] = b'\x01' * ((2*Y-p*p)//p+1)
        power=p
        while power<=2*Y:
            for j in range(power,2*Y+1,power):
                sign[j] ^= 1
            power *= p
    cnt = Counter(gcd(j,prod(primes)) for j in range(Y+1,2*Y+1) if sign[j] and gcd(j,small)==1)
    size=sum(cnt.values())
    mu0={d:F(cnt[d],size) for d in atoms}
    rho={d:prod(F(1,p) if d%p == 0 else F(p-1,p) for p in primes) for d in atoms}
    assert sum(rho.values())==sum(mu0.values())==1
    reserve = rho.copy()
    for d in atoms:
        if d>H**2:
            reserve[1]+=reserve[d]
            reserve[d]=F(0)
    mix=F(1,5)
    nu={d:(1-mix)*mu0[d]+mix*reserve[d] for d in atoms}
    def moment(law,r):
        return sum(v for d,v in law.items() if d%r==0)
    delta={r:F(1,r)-moment(nu,r) for r in down}
    adjust={d:sum(atoms[r//d]*delta[r] for r in down if r%d==0) for d in down}
    corrected={d:nu[d]+adjust.get(d,0) for d in atoms}
    assert sum(adjust.values())==0 and sum(corrected.values())==1
    assert min(corrected.values())>=0
    assert all(abs(adjust[d])<=mix*reserve[d] for d in down)
    assert all(moment(corrected,r)==F(1,r) for r in down)
    assert max(d for d,v in corrected.items() if v)>H
    assert any(moment(corrected,r)!=F(1,r) for r in atoms if r>H)
    return dict(Y=Y, sample_size=size, atoms=len(atoms), exact_moments=len(down),
                maximum_relative_error_before=float(max(r*abs(delta[r]) for r in down)),
                maximum_relative_error_after=0, negative_atoms=0,
                max_correction_to_reserve=float(max(abs(adjust[d])/(mix*reserve[d]) for d in down)),
                max_support=max(d for d,v in corrected.items() if v),
                corrected_empty=float(corrected[1]), independent_empty=float(rho[1]))


def bonferroni():
    # Include conditioning that forces some exact sets to have probability 0.
    positions = (33,39,59,61,63)
    prime_sets = (3,5,7)
    checked=0
    for fixed in product(*[range(-1,p) for p in prime_sets]):
        choices=[range(p) if a<0 else [a] for p,a in zip(prime_sets,fixed)]
        counts=Counter(tuple(d for d in positions if all((d-a)%p for a,p in zip(assign,prime_sets)))
                       for assign in product(*choices))
        sub=powerset(positions)
        contain={u:sum(n for v,n in counts.items() if set(u)<=set(v)) for u in sub}
        moments=[sum(v for u,v in contain.items() if len(u)==j) for j in range(6)]
        assert all(moments[j]==sum(comb(len(v),j)*n for v,n in counts.items()) for j in range(6))
        for q in (1,2,3):
            width=absolute=0
            for s in sub:
                if len(s)>q: continue
                bounds=[]
                for h in (2*q-1,2*q):
                    part=[(-1)**(len(u)-len(s))*contain[u] for u in sub
                          if set(s)<=set(u) and len(u)-len(s)<=h]
                    bounds.append(sum(part))
                    absolute+=sum(abs(k) for k in part)
                assert bounds[0]<=counts[s]<=bounds[1]
                width+=bounds[1]-bounds[0]
                checked+=1
            assert width<=sum(2**j*moments[j] for j in range(2*q, min(6,3*q+1)))
            assert absolute<=2*sum(2**j*t for j,t in enumerate(moments))
    return dict(conditionings=prod(1+p for p in prime_sets), bounds_checked=checked)


def weighted_progression():
    # Finite analogue with two low primes, two simulated high primes, an
    # exceptional prime (13), and a forced sifting prime (17). Exact rationals.
    positions = (33,39,59)
    q=2
    low=(3,5)
    high=(7,11,17)
    assert all(len({d%p for d in positions})==3 for p in high)
    assert len({d%13 for d in positions})==2
    law={1:61, 7:9, 11:5, 77:2}
    assert sum(law.values())==77
    assert all(sum(v for d,v in law.items() if d%p==0)==77//p for p in high[:2])
    assert law[77]!=1 # A deliberately dependent pair beyond the test level.
    period=prod(low)*prod(high)*13
    n=8*period
    tests=(2,3,5,7,11,13,15,21,35,65,110,210,77)
    low_states={(a,b):tuple(d for d in positions if (a-d)%3 and (b-d)%5)
                for a in range(3) for b in range(5)}
    table={}
    for s in set(low_states.values()):
        if len(s)>q: continue
        for hits in product((*s,None),repeat=3):
            weight=F(0)
            marks=[F(0)]*3
            # For each random tuple of D's, list the winning rows. Off a
            # prescribed prime, no row may be hit in the progression.
            for omega in product(law,repeat=len(s)):
                winners=tuple(next((d for d,D in zip(s,omega) if D%p==0),None) for p in high)
                if winners!=hits: continue
                inv_pi=prod(F(p,1 if a is not None else p-len(s)) for p,a in zip(high,winners))
                delta=inv_pi*prod(F(law[d],77) for d in omega)
                weight+=delta
                for d,D in zip(s,omega):
                    if D==1: marks[positions.index(d)]+=delta
            table[s,hits]=(weight,*marks)
    den=lcm(*(x.denominator for values in table.values() for x in values))
    table={key:tuple(int(v*den) for v in values) for key, values in table.items()}
    counters={m:[0]*m for m in tests}
    rows=[0]*3
    mass=0
    lookup={(s,p):tuple(next((d for d in s if (d-a)%p==0),None) for a in range(p))
            for s in set(low_states.values()) for p in high}
    for x in range(n,n-2*period,-2):
        s=low_states[x%3,x%5]
        if len(s)>q: continue
        hits=tuple(lookup[s,p][x%p] for p in high)
        w,*marked=table[s,hits]
        mass+=w
        for m,ct in counters.items():
            ct[x%m]+=w
        for j,d in enumerate(positions):
            if marked[j] and (x-d)%13:
                assert gcd(x-d,2*period)==1
                rows[j]+=marked[j]
    retain=F(sum(len(s)<=q for s in low_states.values()),15)
    assert F(mass,period*den)==retain and 0<retain<1
    assert all(F(rows[j],mass)==sum(len(s)<=q and d in s for s in low_states.values())
               *F(1,15)*F(61,77)*F(12,13)/retain for j,d in enumerate(positions))

    def predicted(a,m):
        # Independent calculation from the product law of the specified bits.
        if a%gcd(m,2): return F(0)
        cond=[s for (r,t),s in low_states.items() if (m%3 or (r-a)%3==0)
                                                and (m%5 or (t-a)%5==0)]
        ans=F(0)
        for s in cond:
            if len(s)>q: continue
            ratio=F(1)
            for p in high[:2]:
                if m%p: continue
                which=next((i for i,d in enumerate(s) if (a-d)%p==0),None)
                ratio *= (F(p-1,p)**which if which is not None
                          else F(p-1,p)**len(s)*F(p,p-len(s)))
            ans+=ratio
        return ans/len(cond)*gcd(m,2)/m/retain
    errors={m:max(abs(F(v,mass)-predicted(a,m)) for a,v in enumerate(ct))
            for m,ct in counters.items()}
    assert max(errors[m] for m in tests if m!=77)==0
    assert errors[77]>0
    return dict(period=period,retained_mass=str(retain),
                valid_classes=sum(m for m in tests if m!=77),exact_errors=0,
                outside_level_discrepancy_mod_77=str(errors[77]),
                selected=[str(F(v,mass)) for v in rows])


def offset_budget():
    # Two dyadic blocks with different window lengths. Each offset uses
    # alternating groups. Exhaustive product of independent shift choices.
    blocks={4:3,8:2}
    shifts=(701,699,695,693,689)
    per_group=F(0)
    expected=F(0)
    loss=F(0)
    union_bound=F(0)
    collisions=trials=0
    groups={}
    for h,k in blocks.items():
        windows={b:tuple(d for d in range(h+1,2*h+1) if b<=d<b+k)
                 for b in range(h+2-k,2*h+1)}
        assert all(sum(d in part for part in windows.values())==k for d in range(h+1,2*h+1))
        for s in range(k):
            origins=[b for b in windows if b%k==s]
            partition=[tuple(d for b in origins[j::2] for d in windows[b]) for j in (0,1)]
            assert sorted(d for part in partition for d in part)==list(range(h+1,2*h+1))
            groups[h,s]=[u for u in partition if u]
            for part in groups[h,s]:
                per_group+=sum(F(1,k*d*len(shifts)) for d in part for x in shifts
                               if gcd(x-d,2*3*5*7*11)==1)
    for offsets in product(*(range(k) for k in blocks.values())):
        gs=[g for h,s in zip(blocks,offsets) for g in groups[h,s]]
        probability=F(1,prod(blocks.values())*len(shifts)**len(gs))
        for xs in product(shifts,repeat=len(gs)):
            trials+=1
            terms=sorted((d,x-d,i) for i,(g,x) in enumerate(zip(gs,xs)) for d in g
                         if gcd(x-d,2*3*5*7*11)==1)
            retained=[]
            for j,(d,t,i) in enumerate(terms):
                expected+=probability/d
                conflicts=[a for _,a,r in terms[:j] if gcd(a,t)>1]
                assert all(gcd(a,t)==1 for _,a,r in terms[:j] if r==i)
                union_bound+=len(conflicts)*probability/d
                if conflicts:
                    loss+=probability/d
                    collisions+=1
                else:
                    assert all(gcd(a,t)==1 for a in retained)
                    retained.append(t)
    assert expected==per_group and 0<loss<=union_bound
    return dict(trials=trials,deleted=collisions,partition_average=str(expected),
                expected_loss=str(loss),pair_bound=str(union_bound))


def constants():
    c=exp(-0.5772156649015328606065)
    crit=(2-c)/(1-c)
    assert abs(c+(2-c)/crit-1)<1e-14
    return dict(c=c, critical=crit, gain_at_beta_minus_1=1-c)


if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run without -O so the assertions are checked.")
    result={f.__name__:f() for f in (crt_and_transfer,mobius_parity,bonferroni,
                                    weighted_progression,offset_budget,constants)}
    print(json.dumps(result,indent=2,sort_keys=True))
