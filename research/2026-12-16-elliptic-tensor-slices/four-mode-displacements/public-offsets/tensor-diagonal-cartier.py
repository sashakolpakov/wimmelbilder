"""Literal square-root coefficients over Z/N and a written quadratic algebra."""
import json
from hashlib import sha256
from math import comb,gcd
from pathlib import Path
from runpy import run_path
from time import process_time
from flint import fmpz_mod_poly_ctx

HERE=Path(__file__).resolve().parent
BASE=run_path(str(HERE/'bielliptic-prescribed-row.py'))
MODELS={'plus':[1,0,-2,-3,-2], 'minus':[1,-4,6,-5,2],
        'diagonal':[1,0,0,0,0,0,-1],'quartic':[1,0,0,0,4]}


def coeffs(n,d,c,q,g):
    ring=fmpz_mod_poly_ctx(n)
    inv2=pow(2,-1,n)
    def prod(x,y):
        return ((x[0]*y[0]+d*x[1]*y[1])%n,(x[0]*y[1]+x[1]*y[0])%n)
    def plus(x,y):
        return ((x[0]+y[0])%n,(x[1]+y[1])%n)
    def scale(x,a):
        return (x[0]*a%n,x[1]*a%n)
    width=2*g+2
    powers=[(1,0)]
    for _ in range(width):
        powers.append(prod(powers[-1],scale(c,-1)))
    shifted=[(0,0)]*(width+1)
    for j,value in enumerate(q):
        for k in range(width-j+1):
            shifted[k+j]=plus(shifted[k+j],scale(powers[k],value*comb(width-j,k)))
    a,b=[ring([t[i] for t in shifted]) for i in (0,1)]
    L=g*n
    if not b:
        re=a.inverse_sqrt_trunc(L)
        im=ring([])
    else:
        re,im=ring([1]),ring([])
        h=1
        while h<L:
            h=min(2*h,L)
            sq=re.mul_low(re,h)+d*im.mul_low(im,h)
            cross=2*re.mul_low(im,h)
            u=3-a.mul_low(sq,h)-d*b.mul_low(cross,h)
            v=-a.mul_low(cross,h)-b.mul_low(sq,h)
            re,im=(re.mul_low(u,h)+d*im.mul_low(v,h))*inv2,(re.mul_low(v,h)+im.mul_low(u,h))*inv2
    t=[(int(re[i*n-j]),int(im[i*n-j])) for i in range(1,g+1) for j in range(1,g+1)]
    det=t[0] if g==1 else plus(prod(t[0],t[3]),scale(prod(t[1],t[2]),-1))
    return dict(matrix=t,det=det,gcd=gcd(n,*det))


def run(n,models):
    arcs=[(0,0,0),(0,1,0)]+[tuple(BASE['uniform'](n,f'formal/arcs/{i}/{s}') for s in ('D','c0','c1')) for i in range(2)]
    rows=[]
    for d,c0,c1 in arcs:
        row=dict(D=d,c0=c0,c1=c1)
        for m in models:
            ticks=process_time()
            row[m]=coeffs(n,d,(c0,c1),MODELS[m],2 if m=='diagonal' else 1)
            row[m]['cpu']=process_time()-ticks
        rows.append(row)
    return rows


if __name__=='__main__':
    protocol=sha256((HERE/'tensor-diagonal-cartier-protocol.md').read_bytes()).hexdigest()
    for source,models,out in [('tensor-diagonal-cartier-small.tsv',MODELS,'tensor-diagonal-cartier-small.jsonl'),
                    ('cm-formal-section-small.tsv',['quartic'],'cm-formal-differential-small.jsonl')]:
        with (HERE/out).open('w') as fp:
            for line in (HERE/source).read_text().splitlines():
                name,nn=line.split(); n=int(nn)
                print(json.dumps(dict(n=n,name=name,arcs=run(n,models),protocol_sha256=protocol),
                                 separators=(',',':')),file=fp,flush=True)
