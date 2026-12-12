"""Independent exact ridge-product and coefficient-independent matrix controls."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import prod
import json

from exact import G,ONE,ZERO,I


def inner(x,y): return sum((a.conj()*b for a,b in zip(x,y)),start=ZERO)
def matvec(A,x): return [sum((a*b for a,b in zip(row,x)),start=ZERO) for row in A]
def quadratic(A,x): return inner(x,matvec(A,x)).real()
def gram(weights,rows):
    k=len(rows[0])
    return [[sum((w*v[i]*v[j].conj() for w,v in zip(weights,rows)),start=ZERO)
             for j in range(k)] for i in range(k)]
def determinant(A):
    k=len(A); result=ZERO
    for p in permutations(range(k)):
        inv=sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))
        result+=(-1)**inv*prod((A[i][p[i]] for i in range(k)),start=ONE)
    return result
def minor(A,ids): return determinant([[A[i][j] for j in ids] for i in ids]).real()
def inverse(A):
    k=len(A)
    M=[row[:]+[ONE if i==j else ZERO for j in range(k)] for i,row in enumerate(A)]
    for i in range(k):
        p=next(j for j in range(i,k) if M[j][i].abs2())
        M[i],M[p]=M[p],M[i]
        M[i]=[v/M[i][i] for v in M[i]]
        for j in range(k):
            if j!=i:
                c=M[j][i]
                M[j]=[v-c*w for v,w in zip(M[j],M[i])]
    return [row[k:] for row in M]
def dyadic_le(x):
    v=F(1)
    while v>x:v/=2
    return v
def regularize(G0,delta):
    return [[v+(delta if i==j else 0) for j,v in enumerate(row)] for i,row in enumerate(G0)]


def bank(name,wx,xx,wy,yy,stats):
    assert sum(wx)==sum(wy)==1
    assert all(inner(y,y).real()<=1 for y in yy)
    k=len(xx[0]);G0=gram(wx,xx)
    Z=sum(wx[i]*wy[j]*inner(x,y).abs2() for i,x in enumerate(xx) for j,y in enumerate(yy))
    if not Z:
        stats["null_banks"]+=1
        return {"Z":"0","null":True}
    delta=dyadic_le(Z)
    M=regularize(G0,delta)
    inv=inverse(M)
    lev=[quadratic(inv,x) for x in xx]
    norm=[quadratic(M,y) for y in yy]
    EL=sum(w*l for w,l in zip(wx,lev))
    EM=sum(w*l for w,l in zip(wy,norm))
    assert EL<=k and EM<=2*Z
    cells={}
    for i,j in product(range(len(xx)),range(len(yy))):
        gain=inner(xx[i],yy[j]).abs2()
        cap=lev[i]*norm[j]
        assert gain<=cap
        prop=wx[i]*wy[j]*cap/(EL*EM)
        true=wx[i]*wy[j]*gain/Z
        coin=gain/cap if cap else 0
        assert 0<=coin<=1
        assert prop*coin==true*Z/(EL*EM)
        cells[i,j]=(prop,true)
        stats["ridge_cells"]+=1
        if not cap: stats["zero_product_cells"]+=1
    assert sum(t[0] for t in cells.values())==sum(t[1] for t in cells.values())==1
    assert Z/(EL*EM)>=F(1,2*k)
    # At n=77 use public row indices to grade a literal scalar gcd on the pair.
    from math import gcd
    event={ij for ij in cells if 1<gcd(77,pow(2,1+ij[0]+2*ij[1],77)-1)<77}
    events=[{ij} for ij in cells]+[event,set(cells)-event]
    for E in events:
        assert sum(cells[t][1] for t in E)<=2*k*sum(cells[t][0] for t in E)
    stats["event_checks"]+=len(events)
    trace=sum(G0[i][i].real() for i in range(k))
    rank=0
    for h in range(1,k+1):
        e=sum(minor(G0,J) for J in combinations(range(k),h))
        if e:
            rank=h;last=e
    spectral_floor=last/trace**(rank-1)
    global_delta=dyadic_le(spectral_floor)
    regular=regularize(G0,global_delta)
    ell=[quadratic(inverse(regular),x) for x in xx]
    mean_ell=sum(w*l for w,l in zip(wx,ell))
    assert mean_ell<=rank
    for mask in range(1<<len(xx)):
        weights=[w if mask&(1<<i) else F(0) for i,w in enumerate(wx)]
        marked=gram(weights,xx)
        marked_ell=sum(w*l for w,l in zip(weights,ell))
        diff=[[2*marked_ell*G0[i][j]-marked[i][j] for j in range(k)] for i in range(k)]
        assert all(diff[i][j]==diff[j][i].conj() for i in range(k) for j in range(k))
        for h in range(1,k+1):
            for J in combinations(range(k),h):
                assert minor(diff,J)>=0;stats["psd_principal_minors"]+=1
        stats["all_coefficient_events"]+=1
    return {"Z":str(Z),"rank":rank,"dimension":k,"delta":str(delta),
            "pass":str(Z/(EL*EM)),"all_coefficient_delta":str(global_delta)}


def main():
    eps=F(1,2**24)
    cases={
        "constant":([F(1) ],[[ONE]],[F(8,9),F(1,9)],[[ONE],[ONE]]),
        "singular":([F(1,4),F(1,4),F(1,2)],[[ONE/2,I/2],[I/2,-ONE/2],[ZERO,ZERO]],
                    [F(1,3)]*3,[[ONE/2,I/2],[ONE/2,-I/2],[ZERO,ZERO]]),
        "near_singular":([F(3,7),F(2,7),F(2,7)],[[ONE/2,ONE/2],[ONE/2,ONE/2+eps],[I/2,I/2]],
                         [F(1,101),F(100,101)],[[ONE/2,-ONE/2],[I/2,-I/2]]),
        "complex":([F(1,4)]*4,[[ONE/2,I/4,ZERO],[I/2,ONE/3,ONE/4],[ZERO,ONE/2,I/3],[ONE/3,ZERO,-I/4]],
                   [F(1,2),F(1,3),F(1,6)],[[ONE/3,-I/2,ONE/3],[I/4,ZERO,ONE/2],[ONE/3,I/5,-I/2]]),
        "null":([F(1)],[[ONE,ZERO]],[F(1)],[[ZERO,I]])}
    stats=Counter()
    answers={key:bank(key,*data,stats) for key,data in cases.items()}
    print(json.dumps({"banks":answers,"totals":dict(stats)},indent=2,sort_keys=True))


if __name__=="__main__":main()
