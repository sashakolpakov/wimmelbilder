"""Exhaust the divisor windows of protocol.txt, with exact integer disk tests."""
import itertools
import json
import math
import sys
from pathlib import Path
from sympy import primerange, sqrt_mod


def combine(a, m, b, n):
    return a + m * ((b-a) * pow(m, -1, n) % n)


def points(N, index, residue, cutoff):
    # The lattice a == residue*b mod index has basis (index,0),(residue,1).
    def dot(u, v):
        return u[0]*v[0] + N*u[1]*v[1]
    u, v = (index, 0), (residue, 1)
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        length, cross = dot(u, u), dot(u, v)
        step = (2*cross + length) // (2*length)
        if step == 0:
            break
        v = (v[0]-step*u[0], v[1]-step*u[1])
    determinant = N * index**2
    assert length*dot(v, v)-cross**2 == determinant
    radius = index * cutoff**2
    bound = math.isqrt(radius*length // determinant)
    tested = 0
    accepted = []
    # Negation accounts for j<0. For j=0 only the primitive vector u matters.
    for j in range(bound+1):
        half = math.isqrt(radius*length - j*j*determinant)
        candidates = range(-((half+j*cross)//length), (half-j*cross)//length+1) if j else (1,)
        for i in candidates:
            if math.gcd(i,j) != 1:
                continue
            a, b = i*u[0]+j*v[0], i*u[1]+j*v[1]
            norm = a*a+N*b*b
            if norm > radius:
                continue
            tested += 1
            assert (a-residue*b)%index == 0 and norm%index == 0
            d = math.isqrt(norm//index)
            if d*d*index == norm and math.gcd(a,b) == 1:
                accepted.append((abs(a),abs(b),d))
    return tested, accepted


def run(panel):
    N = panel["N"]
    cutoff = math.isqrt(math.isqrt(N))
    primes = list(itertools.islice((int(p) for p in primerange(3, N)
                                    if pow(-N % int(p),(int(p)-1)//2,int(p)) == 1), 2))
    moduli = {m for m in range(1,64,2) if math.gcd(m,N)==1}
    for p in primes:
        m = p
        while m <= math.isqrt(N):
            moduli.add(m)
            m *= p
    windows = {m: [int(r) for r in sqrt_mod(-N,m*m,all_roots=True)] if m>1 else [0]
               for m in sorted(moduli)}
    rows = []
    tests = disk_count = 0
    for rect in panel["rectangles"]:
        low, high = rect["lower"], rect["upper"]
        channels = [(name, [a,b], a%N) for name,a,b in zip(("left","center","right"),low,high)]
        channels.append(("crossed",[low[0],low[2],high[0],high[2]],low[0]*high[2]%N))
        for name, factors, h in channels:
            C = math.prod(factors)
            assert (C-h*h)%N == 0 and len(set(factors)) == len(factors)
            roots = [0]
            prod = 1
            for p in factors:
                assert p%4 == 3
                r = pow(-N%p,(p+1)//4,p)
                assert r*r%p == -N%p
                roots = [combine(t,prod,v,p) for t in roots for v in (r,-r)]
                prod *= p
            records = {}
            for m, small in windows.items():
                assert math.gcd(C,m) == 1
                for r,s in itertools.product(roots,small):
                    index = C*m*m
                    z = combine(r,C,s,m*m)
                    assert (z*z+N)%index == 0
                    tested, found = points(N,index,z,2*cutoff)
                    tests += tested
                    disk_count += 1
                    for a,b,delta in found:
                        den = m*delta
                        if math.gcd(den,N) != 1:
                            raise ArithmeticError("nonunit witness denominator")
                        assert a*a+N*b*b == C*den*den
                        root = a*pow(den,-1,N)%N
                        assert (root*root-C)%N == 0
                        gcds = [math.gcd(root-h,N),math.gcd(root+h,N)]
                        key = (m,a,b,delta)
                        records[key] = dict(m=m,a=a,b=b,residual=delta,d=den,root=root,h=h,
                                            gcds=gcds,mixed=any(1<g<N for g in gcds))
            rows.append(dict(center=low[1],v=rect["v"],channel=name,records=list(records.values())))
    def score(mult, data):
        active = [(row, w) for row in rows for w in row["records"] if w["residual"]<=mult*cutoff
                  and (not data or w["m"]==1)]
        def tally(mixed):
            accepted = [(row,w) for row,w in active if not mixed or w["mixed"]]
            return {"rectangles":len({(r["center"],r["v"]) for r,w in accepted}),
                    "points":len({(r["center"],r["v"],r["channel"],w["a"],w["b"],w["d"]) for r,w in accepted})}
        return {"nonempty":tally(False),"mixed":tally(True)}
    return dict(N=N,cutoff=cutoff,rectangles=len(panel["rectangles"]),small_split_primes=primes,
                orientation_counts={m:len(r) for m,r in windows.items()},disks=disk_count,
                tested_primitive_directions_up_to_sign=tests,
                scores={str(k):{"base":score(k,True),"all":score(k,False)} for k in (1,2)},rows=rows)


if __name__ == "__main__":
    print(json.dumps([run(p) for p in json.loads(Path(sys.argv[1]).read_text())],indent=2))
