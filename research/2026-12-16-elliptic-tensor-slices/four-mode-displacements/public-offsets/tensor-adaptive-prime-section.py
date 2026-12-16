"""Pick one prime-degree section from N and evaluate its nested random minors on controls."""
import json
from hashlib import sha256
from math import factorial, gcd
from pathlib import Path
from random import Random
from runpy import run_path
from time import process_time

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ENGINE = run_path(str(HERE/'tensor-four-cyclotomic.py'))
MENU = (5,7,11,13,17,19,23,29,31,37,41,43)


def choose(n):
    for d in MENU:
        if n % d == 0:
            return d, d
        if pow(n%d,(d-1)//2,d) == d-1:
            # Bad reduction for the quadratic padding and the rational elliptics.
            return d, gcd(n,6*d*(2**d-1)*((3**d-1)//2))
    return None, 1


def compressed(engine, entries, genus, seed):
    n = engine.n
    rng = Random(seed)
    def mixer():
        return fmpz_mat(genus,genus,[rng.randrange(n) for _ in range(genus**2)])
    left, right = mixer(), mixer()
    parts = []
    for component in zip(*entries):
        lifted = left*fmpz_mat(genus,genus,component)*right
        parts.append([[int(lifted[i,j])%n for j in range(genus)] for i in range(genus)])
    values = []
    for k in range(1,genus+1):
        if len(parts) == 1:
            coeff = int(fmpz_mat([r[:k] for r in parts[0][:k]]).det())
            values.append(gcd(n,coeff))
            continue
        # Evaluate the exact determinant polynomial at sqrt(D) using a
        # forward-difference expansion. Its degree is at most k.
        evals = [int(fmpz_mat([[parts[0][i][j]+t*parts[1][i][j] for j in range(k)]
                              for i in range(k)]).det())%n for t in range(k+1)]
        result, binomial = engine.elem(), engine.elem(1)
        for j in range(k+1):
            result = engine.plus(result,engine.scale(binomial,evals[0]))
            if j < k:
                binomial = engine.scale(engine.mult(binomial,[-j,1]), pow(j+1,-1,n))
                evals = [(b-a)%n for a,b in zip(evals,evals[1:])]
        values.append(gcd(n,*result))
    return values


def solve(name,n,d,guard):
    tick = process_time()
    out = dict(name=name,n=str(n),degree=d,guard=guard,charts=[])
    if d is None or guard != 1:
        out['cpu'] = process_time()-tick
        return out
    genus=(d-1)//2
    assert gcd(factorial(genus),n)==1
    for j,(D,c0,c1) in enumerate(ENGINE['arcs'](n)):
        ring = ENGINE['Algebra'](n,D,False,bool(c1))
        values = ring.solve([ring.elem(1)]+[ring.elem() for _ in range(d-1)]+[ring.elem(-1)],
                            genus,c0,c1)
        nested = compressed(ring,values,genus,f'prime-section-compression/v1/{n}/{j}/{d}')
        direct = [gcd(n,*v) for v in values] if j==0 else []
        out['charts'].append(dict(parameters=[D,c0,c1], nested_minors=nested,
                                   individual_zero_chart=direct))
    out['factors']=sorted({v for row in out['charts'] for v in row['nested_minors']+
                           row['individual_zero_chart'] if 1<v<n and n%v==0})
    out['cpu']=process_time()-tick
    return out


def run():
    records = [json.loads(line) for line in
               (HERE/'tensor-three-cyclotomic-large.jsonl').read_text().splitlines()]
    hi = []
    for r in records:
        d,guard=choose(int(r['n']))
        hi.append(dict(n=r['n'],panel=r['panel'],name=r['name'],degree=d,guard=guard,
                       public_rank_opposition=(d is not None and guard==1),
                       coefficient_evaluated=False))
    (HERE/'tensor-adaptive-prime-section-size.json').write_text(json.dumps(hi,indent=1)+'\n')
    controls=(HERE/'tensor-five-seven-ordinary.tsv').read_bytes()
    assert sha256(controls).hexdigest()=='c1f613e4295c2ad6aa90278b0addfbd80fb64713ad14213510a6e447229409ac'
    with (HERE/'tensor-adaptive-prime-section-small.jsonl').open('w') as output:
        for line in controls.decode().splitlines():
            name,nn=line.split()
            n=int(nn)
            row=solve(name,n,*choose(n))
            print(json.dumps(row,separators=(',',':')),file=output,flush=True)
            print(name,row['degree'],row['guard'],row.get('factors'),round(row['cpu'],3),flush=True)


if __name__=='__main__':
    run()
