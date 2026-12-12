"""Enumerate all primitive all-sheet points for the fixed negative-sign fixture."""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path


def certificate_points(C,N,v,K):
    def product(a,b):return a[0]*b[0]+N*a[1]*b[1]
    low,high=(C,0),(v,1)
    while True:
        if product(low,low)>product(high,high):low,high=high,low
        k=round(Fraction(product(low,high),product(low,low)))
        if not k:break
        high=tuple(a-k*b for a,b in zip(high,low))
    aa=product(low,low); ab=product(low,high); bb=product(high,high)
    discriminant=aa*bb-ab*ab
    assert discriminant==N*C*C and 2*abs(ab)<=aa<=bb
    limit=C*K*K
    jmax=math.isqrt(limit*aa//discriminant)
    candidates=[]
    for j in range(-jmax,jmax+1):
        # When j=0, retain only globally primitive possibilities.
        if j==0:
            krange=(-1,1)
        else:
            # (aa*m+ab*j)^2 <= aa*limit - j^2*discriminant.
            side=math.isqrt(aa*limit-j*j*discriminant)
            krange=range(-((side+ab*j)//aa),(side-ab*j)//aa+1)
        for k in krange:
            a,b=tuple(k*x+j*y for x,y in zip(low,high))
            n=a*a+N*b*b
            if n>limit or math.gcd(a,b)!=1:continue
            assert n%C==0 and (a-v*b)%C==0
            d=math.isqrt(n//C)
            if n!=C*d*d:continue
            assert d>0 and math.gcd(b,C)==1
            candidates.append([a,b,d])
    return candidates


def main(path):
    rows=json.loads(Path(path).read_bytes())['channels']
    d0=math.isqrt(math.isqrt(4087))
    output={}
    for D in [d0,2*d0]:
        results={}
        for name,row in rows.items():
            C,N,h=row['C'],row['N'],row['reference_native_root']
            points={}
            for o in row['by_orientation']:
                for a,b,d in certificate_points(C,N,o['helper_root'],D):
                    assert (a,b,d) not in points
                    native=(a*pow(d,-1,N))%N
                    assert native*native%N==C%N
                    points[a,b,d]=(native,math.gcd(native-h,N),math.gcd(native+h,N))
            results[name]=dict(total=len(points),
               proper_split_points=sum(any(1<g<N for g in pair[1:]) for pair in points.values()),
               native_roots=sorted({p[0] for p in points.values()}),
               points=[list(x)+list(p) for x,p in sorted(points.items())])
        output[D]=results
    return output
if __name__=='__main__':
    print(json.dumps(main(sys.argv[1]),indent=2))
