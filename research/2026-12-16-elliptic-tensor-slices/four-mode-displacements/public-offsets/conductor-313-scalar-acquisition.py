"""Reproduce the frozen two-window scalar acquisition with modulus-only solver calls."""

import hashlib
import json
from math import gcd, isqrt, prod
from pathlib import Path
from time import perf_counter

from flint import fmpz, fmpz_poly


HERE = Path(__file__).resolve().parent
PROTOCOL = HERE / 'conductor-313-scalar-acquisition-protocol.md'
CONTROLS = (146951924363, 13839949801, 3515621)
PANELS = {'historical': HERE.parents[1]/'cubic-reproducibility-audit/known-rsa/N.tsv',
          'size_matched': HERE/'elliptic-large-balanced.tsv',
          'challenges': HERE/'user-rsa-28-decimals.tsv'}
G = sorted(pow(5,i,313) for i in range(8))
LIMIT = 4096
WIDTH = 2*LIMIT+1


def hashfile(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def period_polynomial():
    counts = [1]+[0]*312
    powers = [0]
    monic = [1]
    for j in range(1,40):
        new = [0]*313
        for g in G:
            for k in range(313):
                new[(k+g)%313] += counts[k]
        counts = new
        power, rem = divmod(313*counts[0]-sum(counts),8)
        assert rem == 0
        powers.append(power)
        coeff, rem = divmod(-sum(monic[i]*powers[j-i] for i in range(j)),j)
        assert rem == 0
        monic.append(coeff)
    poly = fmpz_poly(monic[::-1])
    orbit = fmpz_poly([int(j in G) for j in range(313)])
    assert fmpz_poly([1]*313).resultant(orbit-2) == poly(2)**8
    return poly


def euclidean_block(n, x):
    a = [1]*313
    b = [int(j in G) for j in range(max(G)+1)]
    b[0] = -x % n
    while b:
        pivot = gcd(b[-1], n)
        if pivot != 1:
            return None, pivot
        inv = pow(b[-1], -1, n)
        while len(a) >= len(b):
            shift = len(a)-len(b)
            mult = a[-1]*inv % n
            for j, v in enumerate(b):
                a[shift+j] = (a[shift+j]-mult*v) % n
            while a and a[-1] == 0:
                a.pop()
        a, b = b, a
    inv = pow(a[-1], -1, n)
    return [v*inv % n for v in a], None


def progression_candidates():
    return [start+313*j for residue in G for start in [residue if residue>=2 else residue+313]
            for j in range(1024)]


POLY = period_polynomial()
SMALL = [POLY(j) for j in range(-LIMIT,LIMIT+1)]
PART = 64
SMALL_BATCHES = [prod(SMALL[i:i+PART]) for i in range(0,WIDTH,PART)]
CANDIDATES = progression_candidates()
PROGRESSION_PRODUCT = prod(map(fmpz,CANDIDATES))


def progression(n):
    if gcd(int(PROGRESSION_PRODUCT % n), n) == 1:
        return []
    return sorted({g for t in CANDIDATES if 1 < (g := gcd(t,n)) < n})


def solve(n):
    out = {'block_feasible_mod_313': pow(n,8,313)==1, 'gcd_hits': {}, 'whole_zeros': 0,
           'blocks': 0, 'witnesses': {}, 'windows': {}}
    divisors = set()
    def split(kind, divisor, x):
        assert 1 < divisor < n and n%divisor == 0 and divisor*(n//divisor) == n
        divisors.add(divisor)
        out['gcd_hits'][kind] = out['gcd_hits'].get(kind,0)+1
        out['witnesses'].setdefault(kind,{'x':x,'divisor':str(divisor)})

    for name,center in [('zero',0),('sqrt',isqrt(n))]:
        whole = direct = 0
        start = center-LIMIT
        if name == 'zero':
            vals, batches = SMALL, SMALL_BATCHES
        else:
            # Translate first, then generate consecutive values by exact forward differences.
            col = [int(POLY(start+i) % n) for i in range(POLY.degree()+1)]
            diag = []
            while col:
                diag.append(col[0]); col = [(v-u)%n for u,v in zip(col,col[1:])]
            vals = []
            for _ in range(WIDTH):
                vals.append(diag[0])
                for j in range(len(diag)-1):
                    y = diag[j]+diag[j+1]
                    diag[j] = y-n if y>=n else y
            assert vals[-1]==int(POLY(start+WIDTH-1)%n)
            batches = (prod(map(fmpz,vals[i:i+PART])) for i in range(0,WIDTH,PART))
        for index, batch in enumerate(batches):
            if gcd(int(batch % n),n)==1:
                continue
            begin=index*PART
            for pos in range(begin,min(WIDTH,begin+PART)):
                d=gcd(int(vals[pos] % n), n)
                if d == 1:
                    continue
                x=start+pos
                if d < n:
                    direct+=1; split('period_value',d,x)
                    continue
                whole+=1; out['whole_zeros']+=1
                block,pivot=euclidean_block(n,x)
                if pivot:
                    split('polynomial_pivot',pivot,x)
                elif len(block)==9:
                    assert out['block_feasible_mod_313']
                    out['blocks']+=1
                    out['witnesses'].setdefault('block', {'x':x,'coefficients':block})
                    for f in progression(n):
                        split('certified_progression',f,x)
        out['windows'][name]={'whole_zeros':whole,'proper_gcds':direct}
    out['proper_divisors']=[str(f) for f in sorted(divisors)]
    out['comparator_divisors']=[str(f) for f in progression(n)]
    return out


def main():
    assert hashfile(PROTOCOL)=='589a9528c513e042217d970af56ca81aa93fecf3c43d38235cbf706af9618b85'
    assert G==[1,5,25,125,188,288,308,312] and POLY.degree()==39
    pupils={'period_source':[(str(i+1),n) for i,n in enumerate(CONTROLS)]}
    for key,path in PANELS.items():
        pupils[key]=[(tag,int(decimal)) for tag,decimal in
                     (line.split() for line in path.read_text().splitlines() if line.strip())]
        assert len(pupils[key])==28
    receipt={'protocol_sha256':hashfile(PROTOCOL),'solver_sha256':hashfile(Path(__file__)),
             'integer_resultant_spotcheck':'Res(Phi313,sum X^g - 2) == F(2)^8',
             'input_sha256':{k:hashfile(p) for k,p in PANELS.items()},
             'coefficients_low_first':[int(v) for v in POLY], 'panels':{}}
    for key,rows in pupils.items():
        tick=perf_counter()
        records={tag:solve(n) for tag,n in rows}
        summary={'population':len(rows), 'verified_splits':sum(bool(r['proper_divisors']) for r in records.values()),
                 'whole_zero_inputs':sum(bool(r['whole_zeros']) for r in records.values()),
                 'block_inputs':sum(bool(r['blocks']) for r in records.values()),
                 'block_feasible_inputs':sum(r['block_feasible_mod_313'] for r in records.values()),
                 'progression_comparator_splits':sum(bool(r['comparator_divisors']) for r in records.values()),
                 'seconds':round(perf_counter()-tick,3)}
        print(key,summary,flush=True)
        receipt['panels'][key]={'score':summary,'rows':records}
    path=HERE/'conductor-313-scalar-acquisition.json'
    temp=path.with_suffix('.json.tmp'); temp.write_text(json.dumps(receipt,separators=(',',':'))+'\n'); temp.replace(path)


if __name__=='__main__':
    main()
