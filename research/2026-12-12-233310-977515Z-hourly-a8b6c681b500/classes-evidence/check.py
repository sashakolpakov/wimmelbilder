from collections import Counter
from itertools import product
from math import comb, gcd, isqrt
from random import Random
from flint import fmpq as Q, fmpq_mat, arb, ctx
from cross_lists import factor_or_clear, inspect, Clearance
import json

ONE=(Q(1),Q(0)); ZERO=(Q(0),Q(0)); I=(Q(0),Q(1))
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1])
def scale(a,q):return (a[0]*q,a[1]*q)
def conj(a):return (a[0],-a[1])
def norm(a):return a[0]**2+a[1]**2
def power(a,x):
    if x<0:
        assert norm(a)==1
        return power(conj(a),-x)
    r=ONE
    while x:
        if x%2:r=mul(r,a)
        a=mul(a,a); x//=2
    return r
def near(t):return (Q(t*t-1,t*t+1),Q(2*t,t*t+1))
def total(vals):
    acc=ZERO
    for v in vals:acc=add(acc,v)
    return acc
def values(pairs,m):
    phases=[ONE]*len(pairs)
    out=[]
    for _ in range(m+1):
        out.append(norm(total(mul(c,z) for (u,c),z in zip(pairs,phases))))
        phases=[mul(z,u) for (u,c),z in zip(pairs,phases)]
    return out
def binmass(m,rho):
    return [Q(comb(m,x))*rho**x*(1-rho)**(m-x) for x in range(m+1)]
def confluent(z,center,order):
    return [(power(z,i),scale(power(z,-center*i),(-1)**i*comb(order,i)))
            for i in range(order+1)]
def ceilq(q):
    return -int((-q).floor())
def asnumber(x):return float(x)
def complete():
    ctx.prec=128
    banks=[('one',[(ONE,ONE)]),('zero',[(ONE,ONE),(ONE,(-1,0))]),
           ('duplicate',[(I,(3,-2)),(I,(-2,1))]),
           ('residue4',[(power(I,j),power(I,-j)) for j in range(4)]),
           ('close',[(ONE,ONE),(near(2**33),(-1,0))]),
           ('triple',confluent(near(2**33),12,2)),
           ('quartic_space',confluent(near(2**33),25,3)),
           ('mixed',[(ONE,(2,-3)),(I,(-4,1)),(near(2),(-2,3))])]
    count=Counter()
    peak={}
    for m,rho in [(16,Q(1,2)),(32,Q(1,16)),(48,Q(7,8))]:
        mu=m*rho
        var=mu*(1-rho)
        base=binmass(m,rho)
        for name,b in banks:
            w=[a*v for a,v in zip(base,values(b,m))]
            Z=sum(w)
            if not Z:
                count['empty_laws']+=1
                continue
            count['positive_laws']+=1
            ranks={u for u,c in b}
            k=len(ranks)
            for D in range(1,16):
                residue=[sum(w[a::D])/Z for a in range(D)]
                assert sum(residue)==1
                # Eliminate the square root in the class bound by squaring only a positive excess.
                excess=max(residue)/(512*k*k)-Q(1,D)
                assert excess<=0 or var*excess**2<=1
                count['exact_class_masses']+=D
                ratio=float(max(residue))/(1/D+1/float(var)**.5)
                peak[name]=max(peak.get(name,0),float(ratio))
            for R in range(4*k,m+1):
                hi=sum(w[i] for i in range(m+1) if i>=mu+R)/Z
                lo=sum(w[i] for i in range(m+1) if i<=mu-R)/Z
                gamma=(-arb(R*R)/(8*k*(arb(var)+R))).exp()
                bound=((1+gamma.sqrt())**k-1)**2
                assert arb(max(hi,lo))<=bound
                count['tail_comparisons']+=2
                if bound<1 and max(hi,lo)>0:
                    count['nonempty_nontrivial_tail_comparisons']+=1
    return dict(counts=dict(count),max_residue_ratio={a:round(b,7) for a,b in peak.items()})

def leverage():
    out=[]
    for n in [4,9,17,33]:
        for ph in [[ONE,I],[ONE,near(2**33)],[ONE,near(2**33),power(near(2**33),2)],
                   [ONE,I,near(2),(-Q(1),Q(0))]]:
            s=len(ph)
            sequences=[[power(u,j) for j in range(n)] for u in ph]
            gram=[[total(mul(conj(x),y) for x,y in zip(a,b)) for b in sequences] for a in sequences]
            # Realification sends B+iC to [[B,-C],[C,B]]. The endpoint evaluation row is real.
            real=[[gram[i%s][j%s][0] if i//s==j//s else ((1 if i>=s else -1)*gram[i%s][j%s][1])
                   for j in range(2*s)] for i in range(2*s)]
            rhs=fmpq_mat([[int(j<s)] for j in range(2*s)])
            lev=(rhs.transpose()*fmpq_mat(real).solve(rhs))[0,0]
            assert 0<lev<=1 and lev<=Q(16*s*s,n)
            poly=fmpq_mat([[j**i for i in range(s)] for j in range(n)])
            one=fmpq_mat([[int(i==0)] for i in range(s)])
            poly_lev=(one.transpose()*(poly.transpose()*poly).solve(one))[0,0]
            if ph[1]==near(2**33):
                assert abs(lev-poly_lev)<Q(1,2**48)
            out.append([n,s,round(float(lev),9),round(float(poly_lev),9)])
    return out

def conditional():
    # f=1−i^(x+2y); also use f=1−(−1)^x, which vanishes for entire x-even slices.
    wx,wy=binmass(16,Q(1,4)),binmass(12,Q(2,3))
    counts=Counter()
    for phase_y in [0,2]:
        table=[[a*b*norm(add(ONE,scale(power(I,(2 if phase_y==0 else 1)*x+phase_y*y),-1)))
                for y,b in enumerate(wy)] for x,a in enumerate(wx)]
        Z=sum(map(sum,table))
        for tab in [table,list(zip(*table))]:
            for row in tab:
                z=sum(row)
                if not z:counts['zero_conditionals']+=1;continue
                for D in [2,3,5,7]:
                    assert sum(sum(row[a::D])/z for a in range(D))==1
                    counts['positive_conditionals_and_moduli']+=1
        for D in [2,3,5,7]:
            for a in range(D):
                prob=sum(table[x][y] for x,y in product(range(len(wx)),range(len(wy)))
                         if (x+5*y)%D==a)/Z
                assert 0<=prob<=1
                counts['joint_classes']+=1
    return dict(counts)

def arithmetic():
    tests=[
      ('broad_clear',1000000007,1000000009,1,16384,True),
      ('broad_hit',5,7,1,16384,True),
      ('short_clear',1000000007,1000000009,1000,17,False),
      ('short_hit',7,11,3,11,False)]
    out=[]
    for number,(name,p,q,start,H,broad) in enumerate(tests):
        n=p*q
        width=isqrt(H)+(isqrt(H)**2!=H)
        blocks,rest=divmod(H,width)
        panels=[]
        if blocks:
            panels.append(([(start+i,0) for i in range(width)],[(-width*j,0) for j in range(blocks)]))
        if rest:
            panels.append(([(start+blocks*width+i,0) for i in range(rest)],[(0,0)]))
        rng=Random(121226+number)
        counts=Counter(); ans=None
        for a,b in panels:
            res=factor_or_clear(n,1,a,b,rng,counts)
            if isinstance(res,Clearance):
                assert inspect(n,1,a,b,res) is None
            else:
                assert 1<res<n and n%res==0
                ans=res; break
        hit=any((x and any(x%(r-1)==0 for r in (p,q))) for x in range(start,start+H))
        assert (ans is not None) if hit else (ans is None)
        out.append(dict(name=name,n=n,interval_length=H,start=start,factor=ans,true_lattice_hit=hit,
                        counts=dict(counts),largest_list=max(max(len(a),len(b)) for a,b in panels)))
    return out

if __name__=='__main__':
    print(json.dumps(dict(populations=complete(),endpoint_leverages=leverage(),
                          multi_switch=conditional(),intervals=arithmetic()),indent=2,sort_keys=True))
