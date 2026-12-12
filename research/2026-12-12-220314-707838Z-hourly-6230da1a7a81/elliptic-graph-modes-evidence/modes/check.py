"""Known-field forward checks for elliptic Schur and full tensor coincidences."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, isqrt
import json

from flint import fmpz_mat


class Quadratic:
    def __init__(self,r):
        self.r=r
        self.size=r*r
        self.nu=next(a for a in range(2,r) if pow(a,(r-1)//2,r)==r-1)
        self.squares=Counter(self.mul(a,a) for a in range(self.size))

    def add(self,a,b):
        r=self.r
        return (a%r+b%r)%r+r*((a//r+b//r)%r)

    def mul(self,a,b):
        r=self.r
        x,y=a%r,a//r
        u,v=b%r,b//r
        return (x*u+self.nu*y*v)%r+r*((x*v+y*u)%r)

    def conj(self,a):
        return a%self.r+self.r*(-(a//self.r)%self.r)

    def power(self,x,k):
        v=1
        while k:
            if k&1:
                v=self.mul(v,x)
            x=self.mul(x,x)
            k//=2
        return v

    def j(self,a,b):
        ac=self.mul(4%self.r,self.power(a,3))
        disc=self.add(ac,self.mul(27%self.r,self.mul(b,b)))
        if not disc:
            return None
        return self.mul(1728%self.r,self.mul(ac,self.power(disc,self.size-2)))

    def trace(self,a,b):
        points=1
        for x in range(self.size):
            y2=self.add(self.mul(x,self.add(self.mul(x,x),a)),b)
            points+=self.squares[y2]
        return self.size+1-points


def base_trace(a,b,r):
    counts=Counter(y*y%r for y in range(r))
    return r-sum(counts[(x*x*x+a*x+b)%r] for x in range(r))


def fixtures(r):
    field=Quadratic(r)
    inert=None
    for a in (1,1+r):
        for u in range(r):
            b=u+r
            j=field.j(a,b)
            if j is None or j<r:
                continue
            tr=field.trace(a,b)
            if tr%r:
                mate=(field.conj(a),field.conj(b))
                tr2=field.trace(*mate)
                assert tr2==tr and field.j(*mate)==field.conj(j) and field.conj(j)!=j
                inert=dict(models=[[a,b],list(mate)],j=[j,field.conj(j)],T=[tr,tr2])
                break
        if inert:
            break
    pool=[]
    for a in range(r):
        for b in range(r):
            j=field.j(a,b)
            if j is None:
                continue
            trace=base_trace(a,b,r)
            if not trace%r:
                continue
            ext=field.trace(a,b)
            assert ext==trace*trace-2*r
            pool.append(([a,b],j,trace,ext,trace*trace-4*r))
    split=None
    for c,d in combinations(pool,2):
        prod=c[4]*d[4]
        if isqrt(prod)**2!=prod:
            split=dict(models=[c[0],d[0]],j=[c[1],d[1]],t=[c[2],d[2]],T=[c[3],d[3]],discriminants=[c[4],d[4]])
            break
    return dict(r=r,nonsquare=field.nu,encoding="x+r*y",conjugate=inert,distinct_fields=split)


@lru_cache(None)
def symmetric(T,Q,a):
    mat=fmpz_mat(a+1,a+1)
    for j in range(a+1):
        for v in range(j+1):
            mat[a-v,j]=comb(j,v)*(-Q)**v*T**(j-v)
    return mat


def tensor_by_companion(mat,T,Q):
    d=mat.nrows()
    out=fmpz_mat(2*d,2*d)
    for i in range(d):
        for j in range(d):
            v=mat[i,j]
            if v:
                out[2*i,2*j+1]=-Q*v
                out[2*i+1,2*j]=v
                out[2*i+1,2*j+1]=T*v
    return out


def intertwiner(a,b):
    n,m=a.nrows(),b.nrows()
    mat=fmpz_mat(n*m,n*m)
    for i in range(m):
        for j in range(n):
            row=i*n+j
            for l in range(m):
                mat[row,l*n+j]+=b[i,l]
            for l in range(n):
                mat[row,i*n+l]-=a[l,j]
    return n*m-mat.rank()


def weighted_common(cp1,cp2):
    l=cp1.factor_squarefree()[1]
    r=cp2.factor_squarefree()[1]
    return sum(int(f.gcd(g).degree())*u*v for f,u in l for g,v in r)


def grade(curve,kind,Q,stats):
    same=(kind=="conjugate")
    tr1,tr2=curve["T"]
    tens1=tens2=fmpz_mat([[1]])
    by_k={}
    for k in range(1,8):
        tens1=tensor_by_companion(tens1,tr1,Q)
        tens2=tensor_by_companion(tens2,tr2,Q)
        actual=weighted_common(tens1.charpoly(),tens2.charpoly())
        expected=comb(2*k,k) if same else (comb(k,k//2)**2 if k%2==0 else 0)
        assert actual==expected
        stats["full Kronecker characteristic-polynomial comparisons"]+=1
        idx=range(k%2,k+1,2)
        panel={}
        for a in idx:
            for b in idx:
                sa=symmetric(tr1,Q,a)
                sb=symmetric(tr2,Q,b)
                ca=sa*(Q**((k-a)//2))
                cb=sb*(Q**((k-b)//2))
                acp,bcp=ca.charpoly(),cb.charpoly()
                assert acp.gcd(acp.derivative()).degree()==0
                assert bcp.gcd(bcp.derivative()).degree()==0
                common=acp.gcd(bcp).degree()
                assert common==(min(a,b)+1 if same else int(k%2==0))
                stats["Schur characteristic-polynomial comparisons"]+=1
                if a!=b:
                    assert sa.charpoly().gcd(sb.charpoly()).degree()==0
                    stats["unequal bare weight no-coincidence controls"]+=1
                if k<=3:
                    assert intertwiner(ca,cb)==common
                    stats["direct intertwining-nullspace checks"]+=1
                panel[(a,b)]=Fraction(common,(a+1)*(b+1))
        by_k[k]=panel
    return by_k


def main():
    stats=Counter()
    cases=[]
    maxima={}
    for r in (5,7,11,13):
        case=fixtures(r)
        cases.append(case)
        panels={}
        for kind in ("conjugate","distinct_fields"):
            row=case[kind]
            stats[kind+" fixtures" if row else kind+" fixture misses"]+=1
            if row:
                panels[kind]=grade(row,kind,r*r,stats)
        if len(panels)<2:
            continue
        for k in range(1,8):
            left=panels["conjugate"][k]
            right=panels["distinct_fields"][k]
            excess={ab:v-right[ab] for ab,v in left.items()}
            largest=max(excess.values())
            assert largest==(Fraction(1,2) if k%2 else Fraction(2,9))
            attaining=[ab for ab,v in excess.items() if v==largest]
            assert attaining==([(1,1)] if k%2 else [(2,2)])
            maxima[k]=dict(maximum=str(largest),attained=attaining)
            stats["graded maxima for full Schur menu"]+=1
    print(json.dumps(dict(stats=stats,cases=cases,maxima=maxima),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
