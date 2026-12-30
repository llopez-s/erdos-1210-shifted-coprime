"""Cross-check a completed sweep. Run with Python 3.10+ and no dependencies.

This checks the transcript and a separate prime count. To regenerate the
complete list (including the absence of other alerts) run the C++ program.
"""
import sys
from pathlib import Path
from hashlib import sha256
from math import isqrt


def require(b, *args):
    if not b:
        raise ArithmeticError(args)


def pi(n):
    # Sieve on quotient values. Before processing p, g[v] counts the primes
    # already processed and the integers 2..v with no smaller prime divisor.
    m = isqrt(n)
    vlist = [n//i for i in range(1,n//(m+1)+1)]+list(range(m,0,-1))
    g = {v:v-1 for v in vlist}
    for p in range(2,m+1):
        if g[p]==g[p-1]:
            continue
        base = g[p-1]
        sq = p*p
        for v in vlist:
            if v<sq:
                break
            g[v] -= g[v//p]-base
    return g[n]


def check_alarms(path, expected_digest, s, cutoff, nmax):
    data = Path(path).read_bytes().replace(b"\r\n",b"\n")
    require(sha256(data).hexdigest()==expected_digest, "alert digest",path)
    last = 6
    rows = []
    for line in data.splitlines():
        n,u,v = map(int,line.split())
        require(last<n<=nmax and 0<v<u<100*s and u-v>=cutoff,n)
        rows.append((n,u-v))
        last = n
    return rows

def audit(log,alerts):
    nmax = 10**9
    s = 2**59
    cutoff = s//10000*9694
    digest = "513857137db6763e0212aeed8270f4a04f97fd97a29314c26cabd212e7dfc6d1"
    rows = check_alarms(alerts,digest,s,cutoff,nmax)
    lines = Path(log).read_text(encoding="ascii").splitlines()
    require(lines[0]==f"certifier N {nmax} scale {s} pieces 8 chunk 65536")
    k = pi(nmax)
    require(k==50847534 and len(rows)==191 and rows[-1][0]==5930)
    require(lines[1]==f"primes {k} flags {len(rows)}")
    for d in range(10):
        row = lines[2+d].split()
        require(row[0:3]==["decade",str(d),"peak_n"] and row[4]=="numerator")
        n,h = int(row[3]),int(row[5])
        require(7<=n<=nmax and 10**d<=n<10**(d+1))
        subset = [(v,-i) for i,v in rows if 10**d<=i<10**(d+1)]
        if subset:
            require(max(subset)==(h,-n),d)
        else:
            require(h<cutoff,d)
        if d>=6:
            require(h*10<9*s)
    print("Cross-check passed.",k,"primes and",len(rows),"alerts.")


if __name__=="__main__":
    audit(sys.argv[1],sys.argv[2])
