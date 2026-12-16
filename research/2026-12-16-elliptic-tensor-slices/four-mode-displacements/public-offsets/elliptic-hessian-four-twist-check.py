"""Check distinct rational twists and all regular winners' necessary local cube classes."""
from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path
import csv,json,math
from flint import fmpz
here=Path(__file__).resolve().parent
draw=run_path(str(here/'elliptic-hessian-orbit.py'))['draw']

def models(n):
    return [(draw(n,s,'y')**2-draw(n,s,'x')**3)%n for s in range(4)]

def main():
    with (here/'elliptic-hessian-four-inputs.tsv').open() as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    rows += [dict(id=label,n=n,cohort='matched large balanced') for label,n in (l.split() for l in (here/'elliptic-large-balanced.tsv').read_text().splitlines())]
    checked=Counter()
    for row in rows:
        for b,c in combinations(models(int(row['n'])),2):
            g=math.gcd(b,c)
            assert g and not all(fmpz(x).root(6)**6==x for x in [b//g,c//g])
            checked[row['cohort']]+=1
    hits=Counter()
    for line in (here/'elliptic-hessian-four-other.jsonl').read_text().splitlines():
        row=json.loads(line);b=models(int(row['n']))
        for key,s in row['layers'].items():
            v=s['masks']['15']
            if v is None:continue
            g=int(v['divisor'])
            for rp,e in fmpz(g).factor():
                r=int(rp);ratio=b[0]*b[1]*pow(b[2]*b[3],-1,r)%r
                assert pow(ratio,(r-1)//math.gcd(r-1,3),r)==1
                hits[str(r%3)]+=1
    out=dict(rational_twist_pairs=dict(checked),full_gcd_prime_witness_mod3=dict(hits))
    (here/'elliptic-hessian-four-twist-check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()
