"""One public conductor choice per decimal input, two frozen scalar windows."""

import hashlib
import json
from collections import Counter
from functools import cache
from math import gcd, isqrt, prod
from pathlib import Path
from time import perf_counter

from flint import fmpz, fmpz_poly


HERE = Path(__file__).resolve().parent
PANELS = {'historical': HERE.parents[1]/'cubic-reproducibility-audit/known-rsa/N.tsv',
          'size_matched': HERE/'elliptic-large-balanced.tsv',
          'challenges': HERE/'user-rsa-28-decimals.tsv'}
CASES = (146951924363,13839949801,3515621)
PRIMES = [l for l in range(11,2049) if all(l%i for i in range(2,isqrt(l)+1))]
MENU = sorted((abs((l-1)//s-8),-l,s) for l in PRIMES for s in range(2,17)
              if (l-1)%s==0 and 3<=(l-1)//s<=39)
OFFSETS = range(-4096,4097)
BLOCK = 64


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def arm(n):
    for _, negative_prime, s in MENU:
        ell = -negative_prime
        if pow(n,s,ell)==1:
            return ell,s
    return None


@cache
def tables(ell,s):
    group = [v for v in range(1,ell) if pow(v,s,ell)==1]
    assert len(group)==s
    counts = [1]+[0]*(ell-1)
    powers, coeffs = [0],[1]
    for j in range(1,(ell-1)//s+1):
        counts = [sum(counts[(k-g)%ell] for g in group) for k in range(ell)]
        v, rem = divmod(ell*counts[0]-s**j,s)
        assert rem==0
        powers.append(v)
        c, rem = divmod(-sum(coeffs[i]*powers[j-i] for i in range(j)),j)
        assert rem==0
        coeffs.append(c)
    f = fmpz_poly(coeffs[::-1])
    phi = fmpz_poly([1]*ell)
    orbit = fmpz_poly([int(v in group) for v in range(ell)])
    assert phi.resultant(orbit-2)==f(2)**s
    low = [f(x) for x in OFFSETS]
    candidates = [(a if a>=2 else a+ell)+i*ell for a in group for i in range(1024)]
    return f, group, low, [prod(low[i:i+BLOCK]) for i in range(0,len(low),BLOCK)], candidates, prod(map(fmpz,candidates))


def centered(n, f):
    first = isqrt(n)+OFFSETS.start
    col = [int(f(first+j)%n) for j in range(f.degree()+1)]
    diag = []
    while col:
        diag.append(col[0])
        col = [(v-u)%n for u,v in zip(col,col[1:])]
    vals = []
    for _ in OFFSETS:
        vals.append(diag[0])
        for j in range(len(diag)-1):
            t = diag[j]+diag[j+1]
            diag[j] = t-n if t>=n else t
    assert vals[-1] == int(f(isqrt(n)+OFFSETS.stop-1)%n)
    return vals


def whole_gcd(n,ell,group,x):
    phi = [1]*ell
    orbit = [int(i in group) for i in range(max(group)+1)]
    orbit[0] = -x%n
    a,b = phi,orbit
    while b:
        g = gcd(b[-1],n)
        if g>1:
            return g,None
        inv = pow(b[-1],-1,n)
        while len(a)>=len(b):
            shift,mult = len(a)-len(b),a[-1]*inv % n
            for i,c in enumerate(b):
                a[shift+i] = (a[shift+i]-mult*c)%n
            while a and not a[-1]:
                a.pop()
        a,b = b,a
    inv = pow(a[-1],-1,n)
    return None,[v*inv%n for v in a]


def solve(n):
    selected = arm(n)
    out={'arm':selected,'window_hits':{},'whole_zeros':0,'certificates':0,
         'methods':{},'witnesses':{},'proper_divisors':[],'comparator_divisors':[]}
    if selected is None:
        return out
    ell,s = selected
    f,group,low,low_batches,cands,comparison = tables(ell,s)
    def verify(d):
        assert 1<d<n and n%d==0 and d*(n//d)==n
        return str(d)
    progress = []
    if gcd(int(comparison%n),n)!=1:
        progress = sorted({d for v in cands if 1<(d:=gcd(n,v))<n})
    divisors = set()
    def hit(method,d,x):
        verify(d)
        divisors.add(d)
        out['methods'][method]=out['methods'].get(method,0)+1
        out['witnesses'].setdefault(method,{'x':x,'d':str(d)})
    for name,center in [('zero',0),('sqrt',isqrt(n))]:
        values = low if name=='zero' else centered(n,f)
        batches = low_batches if name=='zero' else (prod(map(fmpz,values[i:i+BLOCK])) for i in range(0,len(values),BLOCK))
        direct,whole=0,0
        for b,product in enumerate(batches):
            if gcd(int(product%n),n)==1:
                continue
            for pos in range(b*BLOCK,min((b+1)*BLOCK,len(values))):
                x,d = center+OFFSETS[pos],gcd(int(values[pos]%n),n)
                if 1<d<n:
                    hit('period_value',d,x); direct+=1
                if d!=n:
                    continue
                whole+=1
                out['whole_zeros']+=1
                pivot,block=whole_gcd(n,ell,group,x)
                if pivot:
                    hit('polynomial_pivot',pivot,x)
                elif len(block)-1==s:
                    out['certificates']+=1
                    out['witnesses'].setdefault('block',{'x':x,'coefficients':block})
                    for divisor in progress:
                        hit('certified_progression',divisor,x)
        out['window_hits'][name]=[direct,whole]
    out['proper_divisors']=[verify(d) for d in sorted(divisors)]
    out['comparator_divisors']=[verify(d) for d in progress]
    return out


def main():
    prot=HERE/'adaptive-period-arm-acquisition-protocol.md'
    assert sha(prot)=='072e0295d7e090fcf45cb267b4fb05bd55c9d79e3bf715d8e8bdc862eb4a81bd'
    groups={'period_source':[(str(i+1),n) for i,n in enumerate(CASES)]}
    for key,p in PANELS.items():
        groups[key]=[(tag,int(v)) for tag,v in (line.split() for line in p.read_text().splitlines() if line.strip())]
        assert len(groups[key])==28
    receipt={'protocol_sha256':sha(prot),'solver_sha256':sha(Path(__file__)),
             'input_sha256':{k:sha(p) for k,p in PANELS.items()},'panels':{}}
    for key,items in groups.items():
        start=perf_counter()
        rows={tag:solve(n) for tag,n in items}
        outcomes=list(rows.values())
        score={'population':len(outcomes),'selected':sum(bool(r['arm']) for r in outcomes),
               'proper_splits':sum(bool(r['proper_divisors']) for r in outcomes),
               'direct_gcd_inputs':sum('period_value' in r['methods'] for r in outcomes),
               'whole_zero_inputs':sum(bool(r['whole_zeros']) for r in outcomes),
               'certified_inputs':sum(bool(r['certificates']) for r in outcomes),
               'progression_only_inputs':sum(set(r['methods'])=={'certified_progression'} for r in outcomes),
               'comparator_splits':sum(bool(r['comparator_divisors']) for r in outcomes),
               'arm_histogram':dict(Counter(str(r['arm']) for r in outcomes)),
               'seconds':round(perf_counter()-start,3)}
        print(key,score,flush=True)
        receipt['panels'][key]={'score':score,'rows':rows}
    out=HERE/'adaptive-period-arm-acquisition.json'
    tmp=out.with_suffix('.json.tmp'); tmp.write_text(json.dumps(receipt,separators=(',',':'))+'\n'); tmp.replace(out)


if __name__=='__main__':
    main()
