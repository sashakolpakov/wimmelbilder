"""Prove the upper replay's integer polynomials have no root by reduction to small fields."""
import hashlib
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent
def small_root_obstruction(coeffs):
    common=math.gcd(*coeffs)
    coeffs=[x//common for x in coeffs]
    for p in range(2,998):
        if any(p%a==0 for a in range(2,math.isqrt(p)+1)): continue
        reduced=[c%p for c in coeffs]
        def evaluate(t):
            value=0
            for c in reversed(reduced): value=(value*t+c)%p
            return value
        if all(evaluate(t)!=0 for t in range(p)): return p
    return None


def check():
    path=HERE/'ordinary-critical-moving-square-upper-matched-hard.jsonl'
    freeze=json.loads((HERE/'ordinary-critical-moving-square-upper-freeze.json').read_bytes())
    for filename,expected in freeze['sha256'].items():
        source = HERE / filename
        if filename == "cm-five-million-crossing-manifest.json" and not source.exists():
            source = HERE.parents[3] / "local-research/benchmarks/20261216-vertical-cross-sections/public-offsets" / filename
        assert hashlib.sha256(source.read_bytes()).hexdigest() == expected
    rows=[json.loads(line) for line in path.read_bytes().splitlines()]
    assert [r['n'] for r in rows]==[e[2] for e in freeze['rows']]
    observations=[]
    for r in rows:
        n,d,t=map(int,[r['n'],r['D'],r['T']]);top=math.isqrt(n)
        low,high=top+1,2*(top+(top*top!=n))
        assert [low,high]==[int(r['low']),int(r['high'])]
        assert t**5<=n<(t+1)**5
        assert all(int(g)==1 for g in r['setup_gcds'].values())
        for name,s in r['sections'].items():
            xp,xq=int(r['x_MP']),int(r['x_MQ'])
            expected=(xp+xq if name=='sum' else xp-xq)%n
            assert int(s['section_lift'])==expected
            x0=int(s['x0']);assert x0==expected%d
            windows=[]
            for k in range(-3, high//d+5):
                for sign in (1,-1):
                    ab=[k*d+sign*x0,k*d+sign*(x0+t)]
                    L,R=max(low,min(ab)),min(high,max(ab))
                    if L<=R: windows.append((sign,k,L,R))
            saved=[(w['sign'],w['k'],int(w['left']),int(w['right'])) for w in s['windows']]
            assert sorted(windows)==sorted(saved)
            for w in s['windows']:
                L,R=int(w['left']),int(w['right'])
                a=[int(c) for c in w['basis_combination']]
                coef=[0]*7
                for j,b in enumerate(a):
                    m=min(j,3);shift=j-m
                    for i in range(m+1):
                        coef[i+shift]+= b*n**(3-m)*math.comb(m,i)*L**(m-i)
                norm=sum(abs(c)*t**i for i,c in enumerate(coef))
                assert 0<norm==int(w['norm_l1'])<(top//2)**3 and R-L<=t
                prime=small_root_obstruction(coef)
                assert prime is not None, 'no modular proof below 998'
                assert w['integer_roots']==w['candidates']==w['factors']==[]
                observations.append(dict(input=n.bit_length(),section=name,k=w['k'],sign=w['sign'],prime=prime))
    print(json.dumps(dict(input_count=len(rows),window_count=len(observations),max_excluding_prime=max(o['prime'] for o in observations),
                         exclusions=observations,receipt_sha256=hashlib.sha256(path.read_bytes()).hexdigest()),separators=(',',':')))

if __name__=='__main__': check()
