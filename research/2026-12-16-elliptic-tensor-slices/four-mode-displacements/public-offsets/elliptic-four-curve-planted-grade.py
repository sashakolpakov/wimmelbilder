"""Check native degree-five certificate, control powers and all proper divisors."""
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
import subprocess,json,runpy
here=Path(__file__).resolve().parent
m=runpy.run_path(str(here/'elliptic-four-curve.py'))
keys={key:tuple(map(int,v)) for key,*v in (s.split() for s in (here/'elliptic-four-curve-planted-key.tsv').read_text().splitlines())}


def coefficients(ds,p):
    return [tuple(Fraction(x).numerator*pow(Fraction(x).denominator,-1,p)%p for x in m['MODELS'][str(d)]['coefficients']) for d in ds]


def fixed_menu_certificate():
    # Reduction nonzero proves rational nonvanishing for each registered value.
    R=2**127-1
    cases=0
    for k in (1,2,3):
        for ds in combinations(m['MENU'],k):
            mm=coefficients(ds,R)
            v=[1]+[0]*(3**k-1)
            for exponent in range(1,13):
                v=[(x+y)%R for x,y in zip(v,m['translation'](v,mm,R))]
                if exponent>=5:
                    probes=m['scores'](v,k,R)
                    assert all(probes.values());cases+=len(probes)
                    if k==3 and exponent==5:
                        assert probes['cayley']==-1080000*(3+2*sum(c[0] for c in mm))%R
    # Fixed prime-class certificate for infinitely many smaller base primes.
    field=101; values={}
    for ds in combinations(m['MENU'],4):
        mm=coefficients(ds,field)
        for a,b in mm:
            assert (4*a**3+27*b*b)%field
        v=[1]+[0]*80
        for _ in range(23):v=[(x+y)%field for x,y in zip(v,m['translation'](v,mm,field))]
        row=m['scores'](v,4,field)
        assert all(row.values())
        values[' '.join(map(str,ds))]=row
    return dict(prime=str(R),nonzero_values=cases,auxiliary_prime=field,prime_class=23,
                prime_class_period=field**6-1,quartets=values)


def grade():
    out=[]
    for row in map(json.loads,(here/'elliptic-four-curve-planted.jsonl').read_text().splitlines()):
        p,q,t=keys[row['id']];n=int(row['n'])
        assert p*q==n and q==t*(p**6-1)+5*pow(p,-1,p**6-1)%(p**6-1)
        checks=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}));\n',text=True,capture_output=True,check=True)
        assert checks.stdout.strip()=='1 1'
        assert n%(p**6-1)==5
        total=0;matched=[]
        for indices,node in row['values'].items():
            mm=coefficients([row['family'][int(i)] for i in indices],p)
            v=[1]+[0]*(3**len(mm)-1)
            for exponent in range(1,13):
                v=[(x+y)%p for x,y in zip(v,m['translation'](v,mm,p))]
                if exponent<5:continue
                for key,score in m['scores'](v,len(mm),p).items():
                    values={offset:int(g) for offset,g in node.get(key,[])}
                    g=values.get(exponent-5,1)
                    assert (score==0)==(g%p==0) and n%g==0
                    total+=1
                    if 1<g<n:matched.append([indices,key,exponent-5,str(g)])
        assert all(len(ix)==4 for ix,*_ in matched)
        scalar=gcd(pow(2,n-5,n)-1,n)
        assert scalar==p
        out.append(dict(id=row['id'],n=str(n),bits=n.bit_length(),p=str(p),q=str(q),
                        primality='PARI isprime(p)=isprime(q)=1',public_scalar_gcd=str(scalar),
                        native_score_checks=total,hits=matched))
    assert len(out)==3
    return dict(certificate=fixed_menu_certificate(),controls=out)


if __name__=='__main__':
    data=grade();(here/'elliptic-four-curve-planted-grade.json').write_text(json.dumps(data,indent=1)+'\n')
    print(data['certificate'],[(r['bits'],len(r['hits'])) for r in data['controls']])
