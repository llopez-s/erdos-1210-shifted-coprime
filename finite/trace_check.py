"""Check scan.cpp against a direct least-factor computation (stdlib)."""
from math import isqrt
from random import Random
from sys import argv
from array import array

S = 1<<59


def factor_table(n):
    f = array('I', range(n+1))
    for p in range(2, isqrt(n)+1):
        if f[p] == p:
            for a in range(p*p,n+1,p):
                f[a] = min(f[a],p)
    return f


def knots(d):
    w = 1 << max(0, d.bit_length()-4)
    return d//w*w,w


def ordinate(x):
    w = knots(x)[1]
    return -(-S//(x*w))*w


def majorant(d):
    x,w = knots(d)
    f,r = divmod((x+w-d)*ordinate(x)+(d-x)*ordinate(x+w),w)
    assert r == 0 and f*d >= S
    return f


def check_trace(path, N):
    table = factor_table(N)
    weight = [0]+[majorant(i) for i in range(1,N+1)]
    rng = Random(1210)
    samples = set(range(2,min(N,1800)+1))
    samples.update(rng.randint(2,N) for _ in range(96))
    samples.update(v+j for e in range(3,N.bit_length()+1)
                   for v in (1<<e,(1<<e)-1)
                   for j in range(-4,5) if 2 <= v+j <= N)
    samples.update(range(max(N-12,2),N+1))
    last = {}
    base = 0
    with open(path,encoding='ascii') as f:
        for n in range(2,N+1):
            a = n-1
            last[table[a]] = a
            if a>1 and table[a]==a:
                base += S//a
            t,high,low = map(int,next(f).split())
            assert (t,low)==(n,base)
            assert S<=high<29*S
            if n in samples:
                direct = sum(weight[n-b] for b in last.values())
                assert high==direct,(n,high,direct)
        assert not f.read().strip()
    print('all baselines and',len(samples),'direct upper bounds matched through',N)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run without -O')
    check_trace(argv[1],int(argv[2]))
