"""Certify divisor windows over a moving square pencil from each input decimal."""
import json
import math
import sys
from pathlib import Path
from runpy import run_path
from time import monotonic, process_time
from flint import fmpz, fmpz_mat, fmpz_poly

HERE = Path(__file__).resolve().parent
SLOPES = run_path(str(HERE / 'ordinary-critical-cross-slice-slopes.py'))
GROUP = SLOPES['CURVES']['GEOMETRY']
CLOCK = SLOPES['CURVES']['CLOCK']


def windows(offset, period, tmax, low, high):
    for sign, lo, hi in [(1,offset,offset+tmax),(-1,-offset-tmax,-offset)]:
        kmin = -((hi-low)//period)
        kmax = (high-lo)//period
        for k in range(kmin,kmax+1):
            yield sign,k,max(low,lo+k*period),min(high,hi+k*period)


def window(n, left, right, low, radius):
    # At a divisor p=left+x, every row has integer evaluation divisible by p^3.
    x = fmpz_poly([0,1])
    f = x + left
    polys = [fmpz_poly([n**3]), n**2*f, n*f**2, f**3, x*f**3, x**2*f**3, x**3*f**3]
    scale = [radius**i for i in range(7)]
    basis = fmpz_mat([[int(poly[j])*scale[j] for j in range(7)] for poly in polys])
    short, transform = basis.lll(transform=True)
    combination = [int(transform[0,k]) for k in range(7)]
    reduced = sum((polys[k]*c for k,c in enumerate(combination)),fmpz_poly([0]))
    assert reduced and all(int(reduced[j])*scale[j] == int(short[0,j]) for j in range(7))
    norm = sum(abs(int(short[0,j])) for j in range(7))
    assert right-left<=radius and norm < low**3
    roots = sorted({int(r) for r,_ in reduced.roots()})
    tested = [left+r for r in roots if 0<=r<=right-left]
    hits = [p for p in tested if 1<p<n and n%p==0]
    assert all((n//p)*p==n for p in hits)
    return dict(left=str(left),right=str(right),basis_combination=list(map(str,combination)),
                norm_l1=str(norm),integer_roots=list(map(str,roots)),
                candidates=list(map(str,tested)),factors=list(map(str,hits)))


def solve(n):
    top=math.isqrt(n)
    low=top//2
    tmax=int(fmpz(n).root(5))
    assert tmax**5<=n<(tmax+1)**5
    d=SLOPES['CORE']['certified_arm'](n)
    r=dict(n=str(n),D=str(d),T=str(tmax),low=str(low),high=str(top),
           basis_dimension=7,guard_gcds={},sections={},factors=[])
    def guard(name,value):
        g=math.gcd(n,value)
        r['guard_gcds'][name]=str(g)
        if 1<g<n:
            assert n%g==0
            r['factors'].append(str(g))
        return g
    if guard('curve',68)!=1 or guard('D',d)!=1: return r
    mod=fmpz(n)
    curve=(fmpz(0),fmpz(-1156),fmpz(0))
    coords=[]
    try:
        for a,b in [(-16,120),(-2,48)]:
            pt=GROUP['scale']((fmpz(a%n),fmpz(b)),CLOCK,curve,mod)
            if pt is None:
                r['identity']=a
                return r
            X,Y=map(int,pt)
            assert (Y*Y-X*(X*X-1156))%n==0
            coords.append(X%n)
    except GROUP['Guard'] as error:
        assert 1<guard('point_denominator',int(error.args[0]))<n
        return r
    xp,xq=coords
    r.update(x_MP=str(xp),x_MQ=str(xq))
    for name,lift in [('sum',(xp+xq)%n),('difference',(xp-xq)%n)]:
        guard(name,lift)
        x0=lift%d
        sec=dict(section_lift=str(lift),x0=str(x0),windows=[])
        for sign,k,left,right in windows(x0,d,tmax,low,top):
            w=window(n,left,right,low,tmax)
            w.update(sign=sign,k=k)
            for p in map(int,w['factors']):
                t=(sign*p-x0)%d
                assert 0<=t<=tmax and (p*p-(x0+t)**2)%d==0
                r['factors'].append(str(p))
            sec['windows'].append(w)
        r['sections'][name]=sec
    r['factors']=sorted(set(r['factors']))
    return r

if __name__=='__main__':
    for line in sys.stdin:
        cpu=process_time(); wall=monotonic()
        row=solve(int(line))
        row.update(cpu_s=process_time()-cpu,wall_s=monotonic()-wall)
        print(json.dumps(row,separators=(',',':')),flush=True)
