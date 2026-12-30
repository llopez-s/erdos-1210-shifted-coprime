"""Pruebas exactas de identidades finitas independientes de local_checks.py.

Python 3.10+ sin -O. No hay ficheros de entrada ni aleatoriedad.
Los modelos reducidos tienen umbrales de juguete. No estiman un O asintótico.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from math import gcd, lcm, prod, comb


def omega(a):
    # Omega con multiplicidad. También decide primalidad para a > 1.
    count = 0
    d = 2
    while d*d <= a:
        while a % d == 0:
            a //= d
            count += 1
        d += 1
    return count + int(a > 1)


def subsets(values):
    for j in range(len(values)+1):
        yield from combinations(values, j)


def masks_and_lifts():
    # Clases activas NO consecutivas; el origen no es cero.
    b, n, Y = 37, 100004, 50000
    positions = tuple(i for i in range(3) if gcd(n-b-i, 6) == 1)
    assert positions == (0, 2)
    primes = (5, 7, 11)
    # La ley real es uniforme sobre los supervivientes de paridad impar.
    counts = Counter()
    for ell in range(Y+1, 2*Y+1):
        if gcd(ell, 6) != 1:
            continue
        w = omega(ell)
        if w % 2:
            counts[tuple(p for p in primes if ell % p == 0), w == 1] += 1
    law = {x:F(v, sum(counts.values())) for x,v in counts.items()}
    prime_rate = sum(q for (_,prime),q in law.items() if prime)
    assert 0 < prime_rate < 1

    def div_prob(r):
        return sum(q for (s,_),q in law.items() if prod(s) % r == 0)

    deviation = max(abs(prod(ps)*div_prob(prod(ps))-1) for ps in subsets(primes))
    assert 0 < deviation < 1
    tests = 0
    for state in product((0,1,2),repeat=len(primes)):
        yes = prod(p for p,c in zip(primes,state) if c == 1)
        no = tuple(p for p,c in zip(primes,state) if c == 2)
        direct = sum(q for (s,_),q in law.items()
                     if prod(s)%yes == 0 and gcd(prod(s),prod(no)) == 1)
        ie = sum((-1)**len(xs)*div_prob(yes*prod(xs)) for xs in subsets(no))
        ref = F(1,yes)*prod(1-F(1,p) for p in no)
        bound = deviation*prod(F(p+1,p-1) for p in no)
        assert direct == ie and abs(direct/ref-1) <= bound
        tests += 1

    def patterns(dist, coins=True):
        # Solo la segunda fila lanza monedas de probabilidad positiva.
        outcome = Counter()
        marks = [F(0),F(0)]
        for ((u,pu),wu),((v,pv),wv) in product(dist.items(), repeat=2):
            for extra in subsets(primes):
                weight = wu*wv
                for p in primes:
                    rate = F(1,(p-1)**2) if coins else F(0)
                    weight *= (rate if p in extra else 1-rate)
                state = tuple(0 if p in u else 2 if p in v or p in extra
                              else None for p in primes)
                outcome[state] += weight
                for j,marked in enumerate((pu, pv and not extra)):
                    if marked and weight:
                        assert positions[j] not in state
                        marks[j] += weight
        assert sum(outcome.values()) == 1
        return outcome, marks

    independent = {(s,False):prod(F(1,p) if p in s else 1-F(1,p)
                                    for p in primes) for s in subsets(primes)}
    ideal,_ = patterns(independent)
    wrong,_ = patterns(independent,False)
    actual, marked = patterns(law)
    assert ideal != wrong and ideal != actual
    assert marked == [prime_rate, prime_rate*prod(1-F(1,(p-1)**2) for p in primes)]
    tol = (1+deviation*prod(F(p+1,p-1) for p in primes))**2 - 1
    for s,weight in ideal.items():
        assert weight == prod(F(1 if i is not None else p-2,p)
                              for p,i in zip(primes,s))
        assert abs(actual[s]/weight-1) <= tol
    print("Paridad", sum(counts.values()), "supervivientes con Omega impar,",
          tests, "condiciones de divisibilidad,",len(ideal),"patrones de petición")
    print("Desviación relativa máxima de divisibilidad", deviation,
          "y tasa exacta de primalidad",prime_rate)

    # Clasificar un período de x por el vector de ganadores, sin imponer
    # primero los factores teóricos de elevación a potencias.
    grid = lcm(6,*primes)
    moduli = [m for m in range(1,386) if grid**9 % m == 0]
    checked = 0
    mutation = 0
    for m in moduli:
        rows = defaultdict(Counter)
        for x in range(n%6,lcm(grid,m),6):
            state = tuple((x-b)%p if (x-b)%p in positions else None for p in primes)
            rows[state][(x-b)%m] += 1
        assert rows.keys() == ideal.keys()
        measured, model = Counter(), Counter()
        for state, hist in rows.items():
            Q = 6*prod(p for p,i in zip(primes,state) if i is not None)
            free = tuple(p for p,i in zip(primes,state) if i is None and m%p == 0)
            correction = prod(F(p,p-2) for p in free)
            prediction = F(gcd(m,Q),m)*correction
            radical = gcd(m,grid)
            base = F(gcd(radical,Q),radical)*correction
            assert prediction == base*F(radical,m)
            total = sum(hist.values())
            for r in range(m):
                compatible = (n-b-r)%gcd(m,6) == 0 and all(
                    (r%p not in positions if i is None else r%p == i)
                    for p,i in zip(primes,state) if m%p == 0)
                prob = F(hist[r],total)
                assert prob == (prediction if compatible else 0)
                mutation += int(compatible and prob != base)
                checked += 1
                measured[r] += actual[state]*prob
                model[r] += ideal[state]*prob
        for r in range(m):
            g = gcd(m,6)
            assert model[r] == (F(g,m) if (n-b-r)%g == 0 else 0)
            assert abs(measured[r]-model[r]) <= tol*model[r]
    assert mutation
    print("Elevaciones",len(moduli),"módulos,",checked,"clases condicionales,",
          mutation,"discrepancias al omitir rad(m)/m")


def variation():
    checked = 0
    power = 0
    # Trabajamos con m2 veces la discrepancia para usar enteros.
    for H,k,n in ((8,1,85),(16,7,789),(32,13,9357),(64,49,10010)):
        for P in (2,6,30,210):
            for m in range(1,H+1):
                m1 = gcd(P,m)
                m2 = m//m1
                for a in range(m):
                    prefix = val = norm = TV = 0
                    last = None
                    for b in range(H+2-k,2*H+1):
                        error = m2*int((n-b-a)%m == 0)-int((n-b-a)%m1 == 0)
                        prefix += error
                        assert abs(prefix) < m2 or (m2 == 1 and not prefix)
                        # Ensayar un coeficiente firmado dependiente de n y b.
                        w = (1 if error>0 else -1)*(1+(n*b+a)%9)
                        norm = max(norm,abs(w))
                        if last is not None:
                            TV += abs(w-last)
                        last = w
                        val += w*error
                    assert abs(val) <= (m2-1)*(norm+TV)
                    checked += 1
                    power += int(gcd(m1,m2)>1)
    print("Variación",checked,"pruebas, incluidas",power,"con (m1,m2)>1")


def conflict_budget():
    # Las distancias se reparten entre dos bloques de longitudes distintas.
    # Esta prueba aísla el lema de presupuesto sin imponer la forma de W.
    blocks = ((4,3,5),(8,4,7))
    n_values = (149,153,173)
    scenarios = collisions = simultaneous = overlap = cross = 0
    distinct = coincident = nontrivial = 0
    for n in n_values:
        shifts = (n,n-12,n-18)
        windows = {}
        weights = {}
        allowed = {}
        def charge(d,x):
            # Precio no lineal de un par de primos y un precio alto.
            return F(1,3)*int((x-d)%11 == 0) + F(1,7)*int((x-d)%91 == 0)
        B = F(1,3)+F(1,7)
        for H,k,z in blocks:
            for b in range(H+2-k,2*H+1):
                key = (H,b)
                G = tuple(d for d in range(H+1,2*H+1) if b<=d<b+k)
                windows[key] = (k,G)
                for x in shifts:
                    allowed[key,x] = tuple(d for d in G
                                           if all((x-d)%t for t in range(2,z+1)))
                    weights[key,x] = max(sum((F(1,d)-charge(d,x) for d in S), F(0))
                                         for S in subsets(G)
                                         if all(gcd(x-i,x-j)==1
                                                for i,j in combinations(S,2)))/k
        expected_W = sum(weights.values())/len(shifts)
        expected_pre = sum(F(1,k*d*len(shifts)) for key,(k,G) in windows.items()
                           for x in shifts for d in allowed[key,x])
        left = pre = post = loss = 0
        for offsets in product(*(range(k) for _,k,_ in blocks)):
            starts = dict(zip([H for H,_,_ in blocks], offsets))
            chosen = [key for key,(k,_) in windows.items() if key[1]%k == starts[key[0]]]
            assert [d for key in chosen for d in windows[key][1]] == list(range(5,17))
            probability = F(1,prod(k for _,k,_ in blocks)*len(shifts)**len(chosen))
            for assignment in product(shifts,repeat=len(chosen)):
                scenarios += 1
                chosen_terms = [(d,x,key[0]) for key,x in zip(chosen,assignment)
                                for d in allowed[key,x]]
                seen = []
                retained = []
                union = F(0)
                bad = 0
                for d,x,H in chosen_terms:
                    hits = [(e,y,h) for e,y,h in seen if gcd(x-d,y-e)>1]
                    if hits:
                        union += F(len(hits),d)
                        bad += 1
                        distinct += int(any(y-e != x-d for e,y,h in hits))
                        coincident += int(any(y-e == x-d for e,y,h in hits))
                        nontrivial += int(any((y-e) != (x-d) and h != H for e,y,h in hits))
                        cross += int(any(h != H for e,y,h in hits))
                        overlap += int(any(h == H for e,y,h in hits))
                        assert all(gcd(x-d,y-e)>(5 if H==4 else 7) for e,y,h in hits)
                    else:
                        retained.append((d,x))
                    seen.append((d,x,H))
                assert all(gcd(x-d,y-e) == 1 for (d,x),(e,y) in combinations(retained,2))
                collisions += int(bad > 0)
                simultaneous += int(bad > 1)
                costs = sum(charge(d,x) for d,x in retained)
                w = sum(windows[key][0]*weights[key,x] for key,x in zip(chosen,assignment))
                before = sum(F(1,d) for d,_,_ in chosen_terms)
                after = sum(F(1,d) for d,x in retained)
                assert costs <= B and w+costs >= after and before-after <= union
                left += probability*w
                pre += probability*before
                post += probability*after
                loss += probability*union
        assert left == expected_W and pre == expected_pre
        assert left+B >= post >= pre-loss
    assert cross and overlap and simultaneous and distinct and coincident and nontrivial
    print("Presupuesto",scenarios,"escenarios,",collisions,"con bajas,",
          simultaneous,"con varias bajas,",cross,"bajas entre bloques y",
          overlap,"con conflicto en el mismo bloque")
    print("Bajas por valores repetidos",coincident,"y por valores distintos",distinct,
          "de las cuales entre bloques",nontrivial,"(categorías no disjuntas)")


def sieve_bands():
    # Dos bandas con truncación par en orden 2. Cada banda puede tener
    # múltiples fallos y los polinomios inferiores pueden ser negativos.
    bands = ((2,3,5),(7,11,13))
    forbidden = {p:{(3*j+1)%p for j in range(min(3,p//2))} for p in sum(bands,())}
    def moment(ps,t,in_model):
        if in_model:
            return sum((-1)**len(S)*prod(F(len(forbidden[p]),p) for p in S)
                       for S in subsets(ps) if len(S)<=t)
        return sum(prod(len(forbidden[p]) for p in S)
                   for S in subsets(ps) if len(S)<=t)
    a,b = bands
    A,B = (moment(ps,2,True) for ps in bands)
    da,db = (moment(ps,1,True) for ps in bands)
    high = A*B
    low = high-(A-da)*B-(B-db)*A
    truth = prod(1-F(len(rs),p) for p,rs in forbidden.items())
    assert low <= truth <= high
    X,Y = (moment(ps,2,False) for ps in bands)
    dx,dy = (moment(ps,1,False) for ps in bands)
    errhigh = X*Y
    errlow = X*Y+(X-dx)*Y+(Y-dy)*X
    checked = false_lower = 0
    for start,step in product((-43,0,71),(1,-1,17,19,23)):
        lo_total = hi_total = total = 0
        for j in range(601):
            x = start+step*j
            i,h = [sum(x%p in forbidden[p] for p in ps) for ps in bands]
            I,J = 1-i+comb(i,2),1-h+comb(h,2)
            lo = I*J-comb(i,2)*J-comb(h,2)*I
            hi = I*J
            passes = int(i+h==0)
            assert lo <= passes <= hi
            lo_total += lo
            hi_total += hi
            total += passes
            false_lower += int((1-i)*(1-h)>passes)
            assert (j+1)*low-errlow <= lo_total <= total <= hi_total <= (j+1)*high+errhigh
            checked += 1
    assert false_lower > 0
    print("Criba",checked,"prefijos,",false_lower,
          "fallos puntuales del producto ingenuo de minorantes")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Ejecutar sin -O")
    masks_and_lifts()
    variation()
    conflict_budget()
    sieve_bands()
