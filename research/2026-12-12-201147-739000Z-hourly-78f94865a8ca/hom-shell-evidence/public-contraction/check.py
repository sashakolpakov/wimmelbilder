"""Known-prime forward grading against the factor-blind symmetric routine."""
from collections import Counter
from functools import lru_cache
from math import gcd
import json
from random import Random

from hecke import PRIME_LEVELS, contract, load_prime_tables

def direct(table,n,D,a,b):
    # Independent multiplication in (Z/n)[w]/(w²-D).
    def mul(x,y):
        v,s=x
        w,t=y
        return ((v*w+D*s*t)%n,(v*t+w*s)%n)
    degree=max(i for i,j in table)
    xs,ys=[(1,0)],[(1,0)]
    for _ in range(degree):
        xs.append(mul(xs[-1],(a,b)))
        ys.append(mul(ys[-1],(a,-b)))
    u=v=0
    for (i,j),c in table.items():
        for h,k in (((i,j),) if i==j else ((i,j),(j,i))):
            e,f=mul(xs[h],ys[k])
            u=(u+c*e)%n
            v=(v+c*f)%n
    assert v==0
    return u

def literal_base(table,r,x,y):
    return sum(c*(pow(x,i,r)*pow(y,j,r)+(0 if i==j else pow(x,j,r)*pow(y,i,r)))
               for (i,j),c in table.items())%r

@lru_cache(None)
def field_type(r,j):
    if j==0:
        A,B=0,1
    elif j==1728%r:
        A,B=-1,0
    else:
        k=j*pow((j-1728)%r,-1,r)%r
        A,B=-3*k,-2*k
    count=1+sum(1 for x in range(r) for y in range(r) if (y*y-x**3-A*x-B)%r==0)
    trace=r+1-count
    if trace==0:
        return "supersingular"
    rad=4*r-trace*trace
    k=2
    while k*k<=rad:
        while rad%(k*k)==0:
            rad//=k*k
        k+=1
    return f'ordinary Q(sqrt(-{rad}))'

def run():
    tables=load_prime_tables()
    for r,terms in tables.items():
        full={}
        for (i,j),v in terms.items():
            if v%r:
                full[i,j]=full[j,i]=v%r
        expected={(r+1,0):1,(0,r+1):1,(r,r):r-1,(1,1):r-1}
        assert full==expected
    rng=Random(20261212)
    fixtures=[(5,19,1),(7,31,1),(11,37,1),(13,43,1),(17,29,1),(41,53,1),(5,19,2)]
    rows=[]
    totals=Counter()
    example={}
    for p,q,exponent in fixtures:
        n=p**exponent*q
        bins={bound:Counter() for bound in (2,5,13)}
        for _ in range(100):
            while True:
                D=rng.randrange(1,n)
                if gcd(D,n)==1:break
            a,b=rng.randrange(n),rng.randrange(n)
            values={r:direct(terms,n,D,a,b) for r,terms in tables.items()}
            local={}
            for r in (p,q):
                vals={l:direct(terms,r,D%r,a%r,b%r) for l,terms in tables.items()}
                assert vals=={l:v%r for l,v in values.items()}
                root=next((s for s in range(r) if s*s%r==D%r),None)
                if root is None:
                    totals['inert local sites']+=1
                    if r in tables:
                        assert vals[r]==0
                        totals['native-level Kronecker zeros in inert fields']+=1
                    local[r]=(vals,False)
                else:
                    x,y=(a+b*root)%r,(a-b*root)%r
                    different=field_type(r,x)!=field_type(r,y)
                    for l,terms in tables.items():
                        assert vals[l]==literal_base(terms,r,x,y)
                    if different:
                        assert all(vals.values())
                    totals['split local sites']+=1
                    totals['split certified geometrically nonisogenous']+=int(different)
                    totals['split endomorphism fields inconclusive']+=int(not different)
                    local[r]=(vals,different)
            for bound,counts in bins.items():
                ans=contract(n,D,a,b,bound,tables)
                want=1
                for l in tables:
                    if l<=bound: want=want*values[l]%n
                assert dict(ans['levels'])=={l:v for l,v in values.items() if l<=bound}
                assert (ans['scalar'],ans['gcd'])==(want,gcd(want,n))
                for r,(vals,_) in local.items():
                    assert (ans['gcd']%r==0)==any(v==0 for l,v in vals.items() if l<=bound)
                kind='unit' if ans['gcd']==1 else ('whole' if ans['gcd']==n else 'proper')
                counts[kind]+=1
                if kind=='proper' and min(p,q)>bound and 'below both native primes' not in example:
                    example['below both native primes']={'n':n,'D':D,'a':a,'b':b,'bound':bound,'gcd':ans['gcd']}
                totals['composite comparisons']+=1
        rows.append({'n':n,'native grading':[p,q],'p exponent':exponent,
                     'bounds':{k:{'outcomes':dict(v),'trial through bound finds divisor':k>=min(p,q)}
                               for k,v in bins.items()}})
    return {'prime tables':list(tables),'site draws':700,'counts':dict(totals),
            'fixtures':rows,'first prespecified-condition example':example}

if __name__=='__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
