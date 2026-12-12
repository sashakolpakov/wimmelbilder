"""Independent exact finite gauges; only the reported RMS uses floating point."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd,isqrt,sin,pi,sqrt
import json


def factors(n):
    out=[];d=3
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=2
    if n>1:out.append(n)
    return out


def convolve(a,b,mod=None):
    out=Counter()
    for x,c in a.items():
        for y,d in b.items():out[(x+y)%mod if mod else x+y]+=c*d
    return out


def jackson():
    results=[];quadruples=0
    for n in (9,15,25,27,35,45,77,125,221,10403):
        p=min(factors(n));D=max(1,isqrt(n)//2)
        tri={h:D-abs(h) for h in range(1-D,D)}
        c=convolve(tri,tri);c0=(2*D**3+D)//3
        assert c[0]==c0 and sum(c.values())==D**4
        assert max(map(abs,c))==2*(D-1)<n//p
        assert all(c.get(h,0)==0 for h in range(n//p,n,n//p))
        # The cyclic DFT coefficient at nonzero multiples n/p vanishes.
        cyclic=Counter()
        for h,v in c.items():cyclic[h%n]+=v
        assert all(cyclic[h]==0 for h in range(n//p,n,n//p))
        if D<=7:
            direct=Counter(a-b+c1-d for a,b,c1,d in product(range(D),repeat=4))
            assert direct==c;quadruples+=D**4
        Z=n*c0
        weights=[D**4 if j==0 else (sin(pi*D*j/n)/sin(pi*j/n))**4
                 for j in range(-(n//2),n//2+1)]
        assert abs(sum(weights)-Z)<=1e-10*Z
        moment=sum(j*j*w for j,w in zip(range(-(n//2),n//2+1),weights))/Z
        R=min(n//2,n//(2*D));assert R>=1
        upper=F(2*D**4*R*(R+1)*(2*R+1),6)
        if R<n//2:upper+=F(n**4,8*R)
        upper/=Z
        assert moment<=float(upper)*(1+1e-12) and upper<=32*n
        results.append(dict(n=n,p_reference=p,D=D,normalizer=Z,support=2*(D-1),
             exact_haar_mod_p=True,rms_numeric=round(sqrt(moment),9),
             squared_rms_upper=str(upper),upper_over_n=str(upper/n)))
    return dict(cases=results,independent_quadruples=quadruples)


def sparse():
    cases=admissible=nonunit_uniform=nonunit_biased=0;witness=None
    for n in (35,77,143):
        for k in (1,2,3):
            for aa in product((1,2,3,4,6),repeat=k):
                c={0:1}
                for a in aa:c=convolve(c,{0:2,a:1,-a:1},n)
                unit=all(h==0 or gcd(h,n)==1 for h in c)
                native={p:all(c.get(h,0)==0 for h in range(n//p,n,n//p))
                        for p in factors(n)}
                uniform=all(native.values())
                if unit:assert uniform;admissible+=1
                elif uniform:nonunit_uniform+=1
                else:nonunit_biased+=1
                if n==35 and aa==(1,6):
                    assert not native[5]
                    witness=dict(n=n,frequencies=aa,coefficient_at_7=c[7],
                                 normalizing_coefficient=c[0],native_uniform=native)
                cases+=1
    return dict(cases=cases,unit_support=admissible,nonunit_but_uniform=nonunit_uniform,
                nonunit_biased=nonunit_biased,failing_witness=witness)


def table(p):
    c=[-1]*p;c[0]=0
    for x in range(1,p):c[x*x%p]=1
    return c


def raw_law(p,k):
    c=table(p);cnt=Counter(tuple(c[(x-i)%p] for i in range(k)) for x in range(p))
    return {v:F(cnt[v],p) for v in product((-1,0,1),repeat=k)}


def euler(x,p):
    x%=p
    return 0 if x==0 else (1 if pow(x,(p-1)//2,p)==1 else -1)


def raw_reference(p,k):
    cnt=Counter(tuple(euler(x-i,p) for i in range(k)) for x in range(p))
    return {v:F(cnt[v],p) for v in product((-1,0,1),repeat=k)}


def gate(k,j):return min(F(1),F(2*k*(1<<k),1<<(j//2)))


class LargerPrime:
    """Only n,k enter; a field law is evaluated after the gated trial search."""
    def __init__(self,n,k):
        self.n=n;self.k=k;self.D=1<<((n.bit_length()-1)//2)
        self.pre=gate(k,isqrt(n).bit_length()-1);self.cache={};self.builds=0
        self.uniform={v:F(int(0 not in v),1<<k) for v in product((-1,0,1),repeat=k)}

    def branch(self,ticket):
        U=F(ticket,self.D)
        if U>self.pre:return self.uniform,dict(searched=False,residual=False,divisions=0)
        p=None;count=0
        for d in range(3,isqrt(self.n)+1,2):
            count+=1
            if self.n%d==0:p=d;break
        assert p is not None
        q=self.n//p;g=gate(self.k,q.bit_length()-1)
        if U>g:return self.uniform,dict(searched=True,residual=False,divisions=count,p=p,q=q)
        if q not in self.cache:
            self.cache[q]=raw_law(q,self.k);self.builds+=1
        law={v:(a-(1-g)*self.uniform[v])/g for v,a in self.cache[q].items()}
        assert min(law.values())>=0 and sum(law.values())==1
        return law,dict(searched=True,residual=True,divisions=count,p=p,q=q)


def larger_prime():
    reports=[];tickets=searches=residuals=skipped_searches=0
    for n,p,q in ((15,3,5),(77,7,11),(221,13,17),(257*521,257,521),(257*65537,257,65537)):
        assert n==p*q and factors(n)==[p,q]
        for k in (2,3):
            m=LargerPrime(n,k);ref=raw_reference(q,k)
            total={v:F() for v in ref};ss=rr=divisions=0
            for ticket in range(1,m.D+1):
                before=m.builds;law,meta=m.branch(ticket)
                assert meta['searched']==(F(ticket,m.D)<=m.pre)
                assert meta['residual']==(F(ticket,m.D)<=gate(k,q.bit_length()-1))
                if meta['searched']:assert meta['p']==p and meta['q']==q
                if not meta['residual']:assert before==m.builds
                for v,a in law.items():total[v]+=a/m.D
                ss+=meta['searched'];rr+=meta['residual'];divisions+=meta['divisions']
            assert total==ref and m.builds==1
            reports.append(dict(n=n,k=k,tickets=m.D,searched=ss,residual=rr,
                search_probability=str(F(ss,m.D)),residual_probability=str(F(rr,m.D)),
                discovered_then_fair=ss-rr,trial_divisions=divisions,exact_match=True))
            tickets+=m.D;searches+=ss;residuals+=rr;skipped_searches+=m.D-ss
    return dict(cases=reports,tickets=tickets,searched=searches,residual=residuals,
                no_search=skipped_searches)


def emit(pword,qword,mass,out):
    raw=tuple(a*b for a,b in zip(pword,qword));zero=[i for i,x in enumerate(raw) if x==0]
    for coins in product((-1,1),repeat=len(zero)):
        word=list(raw)
        for i,c in zip(zero,coins):word[i]=c
        out[pword,tuple(word)]+=mass/(1<<len(zero))


def crt_joint():
    reports=[];sites=0
    for n,p,q in ((15,3,5),(77,7,11),(221,13,17)):
        for k in (2,3):
            a=raw_law(p,k);b=raw_law(q,k);pred=defaultdict(F);direct=defaultdict(F)
            for u,pu in a.items():
                for v,pv in b.items():
                    if pu*pv:emit(u,v,pu*pv,pred)
            for X in range(n):
                u=tuple(euler(X-i,p) for i in range(k));v=tuple(euler(X-i,q) for i in range(k))
                emit(u,v,F(1,n),direct);sites+=1
            assert dict(pred)==dict(direct) and sum(pred.values())==1
            reports.append(dict(n=n,k=k,positive_joint_outputs=len(pred),exact_match=True))
    return dict(cases=reports,physical_sites=sites)


if __name__=='__main__':
    print(json.dumps(dict(jackson=jackson(),sparse=sparse(),larger_prime=larger_prime(),crt=crt_joint()),
                     indent=2,sort_keys=True))
