"""Independent finite tests for Three simultaneous gaps.

Run with Python 3.10+ without -O. No third-party modules or repository imports.
Integer/rational checks of finite identities only. Stress schedules use outcomes
in the support of the construction and do not estimate asymptotic constants.
"""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod
from random import Random


@cache
def primes(n):
    ok = bytearray(b'\1') * (n + 1)
    ok[:2] = b'\0\0'
    for p in range(2, isqrt(n) + 1):
        if ok[p]:
            ok[p*p::p] = bytes((n - p*p)//p + 1)
    return tuple(i for i in range(2, n+1) if ok[i])


@cache
def cutoff(d):
    # floor(d/(2 log d)), with log d bounded by a rational series.
    # log d = a log 2 + 2 atanh((d-2**a)/(d+2**a)), and z <= 1/3.
    a = d.bit_length()-1
    lo = hi = F(0)
    for mult,z in ((a,F(1,3)),(1,F(d-2**a,d+2**a))):
        partial = 2*mult*sum(z**i/i for i in range(1,33,2))
        lo += partial
        hi += partial + 2*mult*z**33/(33*(1-z*z))
    ans = d // (2*hi)
    assert ans == d // (2*lo)
    return ans


def gap(a, b, u_t):
    # a = M-L and b = T-L
    return min(a, b-a, max(u_t,0))


def brute_prefix(n, D, scale):
    # Edges use actual integer gcd. The maximum is computed directly on
    # the graph, independently of labels or factorization heuristics.
    adj = [0]*D
    for i,j in combinations(range(D),2):
        if gcd(n-i-1,n-j-1) > 1:
            adj[i] |= 1 << j
            adj[j] |= 1 << i

    @cache
    def best(mask):
        if not mask:
            return 0
        i = mask.bit_length()-1
        rest = mask - (1 << i)
        include = scale//(i+1) + best(rest & ~adj[i])
        return max(include,best(rest)) if rest & adj[i] else include

    out = [best((1<<d)-1) for d in range(1,D+1)]
    best.cache_clear()
    return out


def finite_models():
    checks = strict = positive_g = shifted_g = 0
    for D, representatives in [(16,range(30030,60060)), (64,range(2,66))]:
        ps = primes(D)
        scale = lcm(*range(1,D+1))
        w = [0]+[scale//d for d in range(1,D+1)]
        rhs = [sum(w[p] for p in ps if p<=d) for d in range(D+1)]
        max_a = [0]*(D+1)
        max_b = [0]*(D+1)
        for n in representatives:
            end = min(D,n-1)
            M = brute_prefix(n,end,scale)
            # Later labels are allowed now. Independently recompute the
            # original definition with only the primes through each cutoff.
            labels = [None] + [next((p for p in ps if (n-d)%p==0),None)
                               for d in range(1,end+1)]
            L = T = U = prevA = prevB = 0
            seen = set()
            for y in range(1,end+1):
                t = labels[y]
                if not t or t > y:
                    L += w[y]
                if not t or t not in seen:
                    T += w[y]
                seen.add(t)
                if y>=16 and (not t or t>cutoff(y)):
                    U += w[y]
                active = [p for p in ps if p<=y]
                groups = {p:[] for p in active}
                free = []
                for d in range(1,y+1):
                    for p in active:
                        if d%p == n%p:
                            groups[p].append(d)
                            break
                    else:
                        free.append(d)
                direct = sum(w[d] for d in free)
                direct += sum(w[min(ds)] for ds in groups.values() if ds)
                assert T == direct
                m = M[y-1]
                a,b = m-L,T-L
                assert prevA <= a <= b <= rhs[y] and prevB <= b
                prevA,prevB = a,b
                max_a[y] = max(max_a[y],a)
                max_b[y] = max(max_b[y],b)
                G = gap(a,b,U-T)
                assert G == max(0,min(m-L,T-m,U-T))
                assert 0 <= 2*G <= b
                strict += m<T
                positive_g += G>0
                # Negative control: restoring H_15 changes the statistic.
                # This exercises the min when positive at these small sizes.
                shifted_g += gap(a,b,U-T+sum(w[1:16]))>0
                checks += 1
            if end == n-1:
                assert T == w[n-1] + sum(w[labels.index(p)] for p in ps if p<n)
        if D == 16:
            assert max_a == max_b == rhs
            print("CRT systems:",len(representatives),"max A16 = max B16 =",F(rhs[D],scale))
    assert shifted_g>positive_g and strict
    print("Cuts, M<T, G>0, G>0 after artificial +H15:",checks,strict,positive_g,shifted_g)


@cache
def windows(W):
    block = [u for u in primes(2*W-1) if u>=W]
    P = [u for u in block if 100*u <= 105*W]
    Q = [u for u in block if 170*W <= 100*u <= 175*W]
    I = [d for d in range(W,2*W) if 120*W <= 100*d <= 130*W]
    return block,P,Q,I


def candidates(h,W):
    _,_,Q,I = windows(W)
    old = primes(W-1)
    return {q:[d for d in I if all((d-h[u])%u and (d+2*q-h[u])%u for u in old)]
            for q in Q}


def clean_raw(t, proposals, defaults):
    p,q,d = t
    others = [v for v in proposals if v != t]
    test1 = all((y-a)%u for y in (d,d+2*q) for u,a in defaults.items())
    test2 = all(p != r for r,s,f in others)
    test3 = all((y-f)%u for y in (d,d+2*q) for r,s,f in others for u in (r,s))
    return test1,test2,test3


def clean_count(proposals, defaults):
    # Independent use of the geometry of the chosen windows.
    cp = Counter(p for p,q,d in proposals)
    cd = Counter(d for p,q,d in proposals)
    ce = Counter(d+2*q for p,q,d in proposals)
    def good(y):
        return all(y%u != a for u,a in defaults.items())
    clean = []
    for t in proposals:
        p,q,d = t
        tests = good(d) and good(d+2*q), cp[p]==1, cd[d]==ce[d+2*q]==1
        assert tests == clean_raw(t, proposals, defaults)
        if all(tests):
            clean.append(t)
    return sorted(clean,key=lambda t:t[1])


def all_proposals():
    # Entire finite product space at W=512 for the zero past. Beta is
    # rational here. The exact conditional calculations also weight null draws.
    W = 512
    block,P,Q,I = windows(W)
    h = {u:0 for u in primes(W-1)}
    A = candidates(h,W)
    beta = F(1,2*max(map(len,A.values())))
    draw = {q:[(None,1-beta*len(A[q]))]+
            [((p,q,d),beta/len(P)) for p in P for d in A[q]] for q in Q}
    mass = F(0)
    denom,bad2,bad3 = Counter(),Counter(),Counter()
    schedules = discarded_hits = 0
    for sample in product(*(draw[q] for q in Q)):
        triples = [t for t,wt in sample if t is not None]
        probability = prod(wt for t,wt in sample)
        mass += probability
        schedules += 1
        clean_count(triples,{})
        for t in triples:
            denom[t] += probability
            _,u,v = clean_raw(t,triples,{})
            if not u:
                bad2[t] += probability
            if not v:
                bad3[t] += probability
            # A discarded proposal can matter: make just one partner fail
            # an assigned default that the target itself avoids.
            p,q,d = t
            if not v:
                for r,s,f in triples:
                    if s==q:
                        continue
                    if f==d or f+2*s==d+2*q:
                        other = f+2*s if f==d else f
                        if any(other%a not in (d%a,(d+2*q)%a) for a in block):
                            discarded_hits += 1
                            break
    assert mass == 1
    for (p,q,d),wt in denom.items():
        assert wt == beta/len(P)
        assert bad2[p,q,d]/wt <= sum(beta*len(A[s])/len(P) for s in Q if s!=q)
        assert bad3[p,q,d]/wt <= sum(
            beta*((d in A[s])+(d+2*q-2*s in A[s])) for s in Q if s!=q)
        ok = prod(1-F(len({d%u,(d+2*q)%u}),u) for u in block)
        assert 1-ok <= sum(F(2,u) for u in block)
    assert sum(bad2.values()) and sum(bad3.values()) and discarded_hits
    print("All draws: W, beta, schedules, total mass, conditioned triples, discarded interactions:",
          W,beta,schedules,mass,len(denom),discarded_hits)


def local_lines():
    # Translate h to zero, then try every residue of l and all nonzero
    # shifts a and c=2q. The u=2,3,5,7 cases are not used in the five-line test.
    tests = regular = 0
    for u in (11,13,17,19,23):
        for ell in range(u):
            for a in range(1,u):
                for c in range(u):
                    if c == 0: # q-incidence
                        shifts = [(0,0),(2,0),(ell,0),(ell,a)]
                        expected = 4 if ell in (0,2) else 5
                    else:      # p-incidence
                        shifts = [(0,0),(0,c),(ell,0),(ell,a)]
                        expected = 5 if ell else 1+len({0,c,a})
                    assert 1+len(set(shifts)) == expected
                    size = u+sum(len({(v+s*r)%u for s,v in shifts}) for r in range(1,u))
                    assert expected*u-expected*(expected-1)//2 <= size <= expected*u
                    tests += 1
                    regular += expected == 5
    print("Local line systems, five distinct, collisions:",tests,regular,tests-regular)


def cross_block(h,W,H):
    # Compare hit tests directly and via the five-line parametrizations.
    _,P,Q,I = windows(W)
    _,_,Q0,I0 = windows(H)
    A = candidates(h,W)
    old = primes(W-1)
    n_p = n_q = 0
    for q0 in Q0:
        X = {x for x in I0 if all((t-h[u])%u for t in (x,x+2*q0) for u in old)}
        for q in Q:
            for d in A[q]:
                for r in [q]+P:
                    direct = {(x,j) for x in X for j in (0,2) if (x+j*q0-d)%r==0}
                    reconstructed = set()
                    for ell in range(1,5*H//W+1):
                        for j in (0,2):
                            x = d+ell*r-j*q0
                            if x not in X:
                                continue
                            a = (2-2*j)*q0
                            assert all(r%u and all((v-h[u])%u for v in
                                       (d,d+2*q,d+ell*r,d+ell*r+a)) for u in old)
                            assert ell%2==0
                            if r==q:
                                n_q += 1
                                if ell==2:
                                    assert W>=H//4
                            else:
                                n_p += 1
                            reconstructed.add((x,j))
                    assert reconstructed == direct
    return n_p,n_q


def representative(ps,h):
    n = 0
    m = 1
    for p in ps:
        n += m*((h[p]-n)*pow(m,-1,p) % p)
        m *= p
    if n < 4*ps[-1]+20:
        n += m
    assert all(n%u==h[u] for u in ps)
    return n


def hit_losses(n,labels,t,W):
    # Optimize locally over both least-prime classes, permitting all later
    # substitutes. No interaction with the other classes is imposed here.
    p,q,d = t
    e = d+2*q
    P = [i for i in range(1,len(labels)) if labels[i]==p]
    Q = [i for i in range(1,len(labels)) if labels[i]==q]
    assert P[0] == d and Q[0] == e
    assert labels[d-p] == labels[d+q] == 2 and labels[d+p] == 2
    best = max(F(1,d),F(1,e))
    for a in P:
        for b in Q:
            if gcd(n-a,n-b)==1:
                best = max(best,F(1,a)+F(1,b))
    penalty = F(1,d)+F(1,e)-best
    assert penalty == F(1,e) > F(1,5*W)
    return int(len(P)+len(Q)>2)


def stress():
    # Deterministic stress schedules. The proposal and default choices
    # are in the support of the model, NOT draws with the original law.
    # Prefix 23 and small W exercise finite identities only.
    counts = Counter()
    seen_triplets = set()
    # Wider scale separation is needed to exercise actual q-hits.
    a,b = cross_block({u:0 for u in primes(511)},512,16384)
    counts["p-incidences"] += a
    counts["q-incidences"] += b
    for trial in range(18):
        rng = Random(23107+trial)
        h = {u:(0 if u<=23 or trial==0 else rng.randrange(u)) for u in primes(511)}
        tasks = []
        all_labels = set()
        for W in (512,1024,2048,4096):
            block,P,Q,I = windows(W)
            A = candidates(h,W)
            defaults = {u:rng.randrange(u) for u in block}
            proposed = [(rng.choice(P),q,rng.choice(A[q])) for q in Q
                        if A[q] and rng.randrange(5)]
            if trial<3 and W<4096:
                for H in (2*W,4*W,8*W):
                    if H>4096:
                        continue
                    a,b = cross_block(h,W,H)
                    counts["p-incidences"] += a
                    counts["q-incidences"] += b
            clean = clean_count(proposed,defaults)
            counts["proposals"] += len(proposed)
            counts["clean"] += len(clean)
            counts["defaults_failed"] += sum(not clean_raw(t,proposed,defaults)[0]
                                               for t in proposed)
            h.update(defaults)
            for i,(p,q,d) in enumerate(clean):
                assert p not in all_labels and q not in all_labels
                all_labels.update((p,q))
                h[q] = d%q
                if i%2:
                    h[p] = d%p
                tasks.append((W,(p,q,d),i%2))
        D = 8192
        ps = primes(D)
        n = representative(ps,h)
        assert n>4*D
        labels = [None]*(4*D+1)
        for u in reversed(ps):
            for d in range(h[u],len(labels),u):
                if d:
                    labels[d] = u
        used = set()
        for W,(p,q,d),mode in tasks:
            e = d+2*q
            assert d not in used and e not in used
            used.update((d,e))
            assert gcd(n-d,n-e)==q
            assert labels[e]==q and d<q and p<d<2*p
            # Verify P^- independently on the actual CRT representative.
            for x in (d,e):
                t = labels[x]
                assert (n-x)%t==0 and all((n-x)%v for v in ps if v<t)
                assert x>=16 and cutoff(x)<t
            if mode:
                counts["II"] += 1
                counts["II_with_later_hits"] += hit_losses(n,labels,(p,q,d),W)
            else:
                counts["I"] += 1
                assert labels[d]==q and labels.index(q)==d and F(1,e)>F(1,5*W)
            seen_triplets.add((p,q,d))
    assert counts["proposals"]>counts["clean"]==counts["I"]+counts["II"]
    assert all(counts[k] for k in ("I","II","II_with_later_hits","defaults_failed","p-incidences","q-incidences"))
    print("Finite schedules: 18, distinct clean triples:",len(seen_triplets))
    print("Counts:",sorted(counts.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    source = Path(__file__).with_name("gaps.tex").read_bytes().replace(b"\r\n", b"\n")
    assert sha256(source).hexdigest().upper() == "E847B489B88D4DE29F6CB71E6F68CAEDC2A4671091928B6873BE3761FFF6FA7B"
    finite_models()
    all_proposals()
    local_lines()
    stress()
    print("PASS")
