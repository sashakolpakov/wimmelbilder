from fractions import Fraction as F
from math import gcd, factorial, comb
import json

def fac(n):
    out=[]; p=2
    while p*p<=n:
        if n%p==0:
            e=0
            while n%p==0: n//=p; e+=1
            out.append((p,e))
        p+=1
    if n>1: out.append((n,1))
    return out

def leg(a,p):
    a%=p
    return 0 if not a else (1 if pow(a,(p-1)//2,p)==1 else -1)

def jac(a,n):
    r=1
    for p,e in fac(n): r*=leg(a,p)**e
    return r

def fs(x): return str(x)

out={'autocorrelation':[], 'difference':[], 'ratio':[]}
for n in (9,15,25,35,45):
    factors=fac(n); units=[x for x in range(n) if gcd(x,n)==1]
    cor=[sum(jac(x,n)*jac(x+d,n) for x in range(n)) for d in range(n)]
    for d in range(n):
        z=1
        for p,e in factors:
            z*=p**(e-1)*((p-1) if d%p==0 else (-1 if e%2 else p-2))
        assert z==cor[d] and z
    checks=0
    for D in range(n):
        for a in units:
            for b in units:
                rhs=F(1)
                for p,e in factors:
                    r=F(1-p) if e%2 else F(p-1,p-2)
                    rhs*=r**(int((D+a)%p==0)-int((D+b)%p==0))
                assert F(cor[(D+a)%n],cor[(D+b)%n])==rhs
                checks+=1
    out['autocorrelation'].append({'n':n,'ratios':checks,'values':sorted(set(cor))})

for p in (3,5,7,11,13):
    def law(h,eps):
        theta=F(1,1+(p-1)*2**(h-1))
        return [theta if x==0 else (2*(1-theta)/(p-1) if leg(x,p)==eps else F(0)) for x in range(p)]
    def dif(a,b): return [sum(a[x]*b[(x-d)%p] for x in range(p)) for d in range(p)]
    maximum=F(0); witness=None; checks=0
    for eps in (-1,1):
        a=law(1,eps); dist=dif(a,a)
        assert dist[0]==F(2*p-1,p*p)
        assert all(x==F(p-1,p*p) for x in dist[1:])
        for h1 in range(1,9):
            for h2 in range(1,9):
                dist=dif(law(h1,eps),law(h2,eps))
                tv=sum(abs(x-F(1,p)) for x in dist)/2
                assert tv<=F(3,p)
                if tv>maximum: maximum=tv; witness=[h1,h2,eps]
                checks+=1
    out['difference'].append({'p':p,'cases':checks,'maximum_TV':fs(maximum),'witness':witness})

binary=0
for T in range(1,11):
    for w in (F(0),F(1,7),F(1,3),F(1,2),F(4,5),F(1)):
        for h in range(T+1):
            prior=F(factorial(h)*factorial(T-h),factorial(T+1))
            true=w**h*(1-w)**(T-h)
            assert true<= (T+1)*prior
            binary+=1
ternary=0
for T in range(1,9):
    for ws in ((F(1),F(0),F(0)),(F(1,3),)*3,(F(1,2),F(1,3),F(1,6)),(F(0),F(2,5),F(3,5))):
        for a in range(T+1):
            for b in range(T-a+1):
                c=T-a-b
                prior=F(2*factorial(a)*factorial(b)*factorial(c),factorial(T+2))
                true=ws[0]**a*ws[1]**b*ws[2]**c
                assert true<=comb(T+2,2)*prior
                ternary+=1
out['Polya']={'binary_counts':binary,'ternary_counts':ternary}

for p in (5,7):
    total=event=orderone=orderonezero=0
    byorder={}
    for U in range(1,p):
        d=1
        while pow(U,d,p)!=1: d+=1
        byorder.setdefault(d,[0,0])
        t1=U; t2=U*U%p
        for a in range(p):
            for b in range(p):
                z1=(t1*t1+a*t1+b)%p; z2=(t2*t2+a*t2+b)%p
                vs1=[v for v in range(1,p) if z1==0 or z1*v*v%p==1]
                vs2=[v for v in range(1,p) if z2==0 or z2*v*v%p==1]
                weight=(p-1)**(int(z1!=0)+int(z2!=0))
                for v1 in vs1:
                    for v2 in vs2:
                        hit=(v1*v1-v2*v2)%p==0
                        total+=weight; event+=weight*hit
                        orderone+=weight*(d==1)
                        orderonezero+=weight*(d==1 and z1==0)
                        byorder[d][0]+=weight; byorder[d][1]+=weight*hit
    alpha=F(orderone,total); theta=F(1,1+2*(p-1)); baseline=F(2,p-1)
    predicted=baseline+(1-baseline)*alpha*(1-theta)
    assert F(orderonezero,orderone)==theta
    assert F(event,total)==predicted
    for d,(tot,ev) in byorder.items():
        if d>1: assert F(ev,tot)==baseline
    out['ratio'].append({'p':p,'alpha':fs(alpha),'theta':fs(theta),'event_probability':fs(F(event,total)),
       'by_order':{str(d):fs(F(ev,tot)) for d,(tot,ev) in sorted(byorder.items())}})
print(json.dumps(out,indent=2,sort_keys=True))
