"""Blind subset-by-subset conjugate tests on the 2 by 3 by 5 elliptic tensor."""
from fractions import Fraction
from functools import lru_cache
from math import gcd,lcm
from pathlib import Path
import argparse
import json
import time
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
@lru_cache(maxsize=None)
def parts(x):
    f=Fraction(x)
    return f.numerator,f.denominator

MODELS=json.loads((HERE/'elliptic-thirty-models.json').read_text())
for m in MODELS:
    rationals=[s for f in list(m['center_words'].values())+m['shifts'] for s in f]
    m['denominators']=lcm(*(parts(s)[1] for s in rationals))
    m['modulus']=list(map(int,m['modulus']))


def inspect(mod,delta,n):
    coeffs=[int(v) for v in delta.coeffs()]
    content=gcd(n,*coeffs)
    if content>1:
        return ('identical' if content==n else 'content',str(content))
    A,B=mod,delta
    while B:
        lead=int(B.leading_coefficient())
        g=gcd(lead,n)
        if g>1:
            assert g<n and n%g==0
            return 'pivot',str(g)
        if B.degree()==0:
            return 'unit','1'
        A,B=B,A%(B*pow(lead,-1,n))
    return 'shared-degree',str(A.degree())


def one(name,n,broad=False):
    start=time.process_time()
    ctx=fmpz_mod_poly_ctx(n)
    rows=[]
    @lru_cache(maxsize=None)
    def invert(d):
        return pow(d,-1,n)
    def poly(xs):
        co=[parts(s) for s in xs]
        return ctx([(num*invert(den))%n for num,den in co])
    for model in MODELS:
        subset=''.join(str(i) for i in model['ids'])
        integer=model['modulus']
        ring=ctx(integer)
        shifts=None
        for c,word in model['center_words'].items():
            # Original C+alpha must be a unit on each fiber. Other translates share the same norm.
            norm=0
            for v in reversed(integer):
                norm=norm*(-int(c))+v
            guard=gcd(n,abs(norm)*int(model['discriminant'])*model['denominators']*2*7*11)
            rec={'subset':subset,'dimension':model['dimension'],'center':int(c),'guard':str(guard)}
            if guard==1:
                if shifts is None:
                    shifts=[poly(f) for f in model['shifts']]
                w=poly(word)
                endpoint=w.pow_mod(n,ring)
                rec['tests']=[inspect(ring,endpoint-w.compose_mod(g,ring),n) for g in shifts]
                if broad and len(subset)==3:
                    rec['broad']=inspect(ring,w.pow_mod(n**30-1,ring)-1,n)
            rows.append(rec)
    return {'id':name,'n':str(n),'rows':rows,'scalar':([str(gcd(pow(2,e,n)-1,n)) for e in (n-1,n+1,n**30-1)] if broad else []),'cpu_s':round(time.process_time()-start,6)}


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('input',type=Path)
    ap.add_argument('receipt',type=Path)
    ap.add_argument('--broad',action='store_true')
    args=ap.parse_args()
    with args.receipt.open('x') as out:
        for line in args.input.read_text().splitlines():
            label,val=line.split()
            out.write(json.dumps(one(label,int(val),args.broad))+'\n')
            out.flush()
