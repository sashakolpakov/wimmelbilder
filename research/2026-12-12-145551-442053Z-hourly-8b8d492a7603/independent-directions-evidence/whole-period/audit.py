"""Finite angular box controls. Small direct enumerations replace the cited lattice backend."""
from bisect import bisect_left, bisect_right
from collections import Counter
from fractions import Fraction as Q
from itertools import accumulate, product
from math import gcd, lcm, prod
from random import Random
import json


def lower_bin(v):
    return 1 if v == 0 else 1 << (abs(v).bit_length()-1)


def center(v, n):
    return (v + n//2) % n - n//2


def guard(n, directions):
    """Cyclic convolution of integral dyadic weights, finite backend."""
    h = lower_bin(n//2)
    prior = [1] + [0]*(n-1)
    for a in directions:
        weights = Counter()
        for v in range(-(n//2), n//2+1):
            weights[(a*v)%n] += h//lower_bin(v)
        out = [0]*n
        for i,w in enumerate(prior):
            if w:
                for j,t in weights.items():
                    out[(i+j)%n] += w*t
        prior = out
    total = sum(prior[i]*n*(h//lower_bin(center(i,n))) for i in range(1,n))
    return Q(total, h**(1+len(directions)))


def direct_guards(n, aa):
    R = range(-(n//2), n//2+1)
    fine = Q(0)
    boxes = Counter()
    for rr in product(R,repeat=len(aa)):
        s = center(sum(a*b for a,b in zip(aa,rr)),n)
        if not s: continue
        fine += Q(n,abs(s)*prod(max(1,abs(r)) for r in rr))
        bins = tuple(((-1 if r<0 else 1)*lower_bin(r)) if r else 0 for r in (*rr,s))
        boxes[bins]+=1
    major = sum(Q(count*n, prod(max(1,abs(b)) for b in label)) for label,count in boxes.items())
    return fine,major,len(boxes)


def codes(n, aa, base):
    offsets = [1+2*i for i in range(len(aa))]
    boundaries = [(j*n+1)//base for j in range(1,base)]
    seq = []
    for y in range(n):
        label=0
        for a,o in zip(aa,offsets):
            label=label*base+bisect_right(boundaries,(a*y+o)%n)
        seq.append(label)
    return seq,base**len(aa)


def discrepancies(n, aa, base, D):
    seq,m=codes(n,aa,base)
    population=[seq.count(i) for i in range(m)]
    cdfs=list(accumulate(population))
    cases=0; largest=0
    for start in range(n):
        counts=[0]*m
        for length in range(n+1):
            prefix=0
            for i in range(m):
                atom=abs(n*counts[i]-length*population[i])
                prefix+=counts[i]
                cum=abs(n*prefix-length*cdfs[i])
                assert atom<=n*D and cum<=n*len(aa)*D
                largest=max(largest,atom,cum)
                cases+=2
            if length<n: counts[seq[(start+length)%n]]+=1
    return cases,Q(largest,n)


def finite_max_cdf(n, seq, m):
    """Exact uniform discrepancy, found by a numerical pass over the period."""
    maxd=0
    for label in range(m-1):
        norm=sum(v<=label for v in seq)
        partial=[0]
        for v in seq:partial.append(partial[-1]+n*(v<=label)-norm)
        maxd=max(maxd,max(partial)-min(partial))
    return Q(maxd,n)


class Ticket:
    def __init__(self,bits,seed):
        self.r=Random(seed);self.b=bits;self.v=self.r.getrandbits(bits)
    def bounds(self):
        return Q(self.v,1<<self.b),Q(self.v+1,1<<self.b)
    def below(self,p):
        while True:
            lo,hi=self.bounds()
            if hi<=p: return True
            if lo>=p: return False
            self.b+=1;self.v=2*self.v+self.r.getrandbits(1)


def thresholds(seq,m):
    weights=[0]*m
    for z in seq:weights[z]+=1
    return [Q(s,len(seq)) for s in accumulate(weights)][:-1]


def choose(cdf,ticket):
    for i,z in enumerate(cdf):
        if ticket.below(z): return i
    return len(cdf)


def sample(n,t,seq,m,E,seed):
    ticket=Ticket(3*n.bit_length()+8,seed)
    cdf=thresholds(seq,m)
    lo,hi=ticket.bounds()
    distance=min(max(lo-v,v-hi,Q(0)) for v in cdf)
    radius=0 if not E else n if not distance else min(n,E//distance+1)
    if not E: return choose(cdf,ticket),'baseline',0
    probes=0;d=e=None
    for x in range(t,max(0,t-radius-1),-1):
        probes+=1
        if n%x==0:
            d=x;break
    if d is not None:
        for x in range(t+1,min(n,t+radius)+1):
            probes+=1
            if n%x==0:
                e=x;break
    if d is None or e is None:
        return choose(cdf,ticket),'baseline',probes
    return choose(thresholds(seq[d:e],m),ticket),'local',probes


def mean_guard(n,k):
    directions=product(range(n),repeat=k)
    avg=sum(guard(n,aa) for aa in directions)/n**k
    expected=Q(0)
    for rr in product(range(-(n//2),n//2+1),repeat=k):
        g=gcd(n,*rr)
        mean=Q(sum(Q(n,lower_bin(center(s,n))) for s in range(g,n,g)),n//g)
        expected+=mean/prod(lower_bin(v) for v in rr)
    H=sum(Q(1,i) for i in range(1,n+1))
    bound=4*H*(1+4*H)**k
    assert avg==expected and avg<=bound
    return {'direction_tuples':n**k,'exact_mean':str(avg),'harmonic_upper':str(bound)}


def guarded_samples():
    rng=Random(202612121440)
    stats={}
    for n in (35,77,105,143,221):
        refs=[x for x in range(1,n+1) if n%x==0]
        st=Counter()
        for k in (2,3):
            for mode in ('independent','opposite','zero','duplicate'):
                for repeat in range(2):
                    aa=tuple(rng.randrange(n) for _ in range(k))
                    if mode=='opposite':aa=tuple(aa[0] if i%2==0 else -aa[0]%n for i in range(k))
                    if mode=='zero':aa=(0,)*k
                    if mode=='duplicate':aa=(aa[0],)*k
                    for base in (2,3):
                        seq,m=codes(n,aa,base)
                        E=guard(n,aa)*k
                        tight=finite_max_cdf(n,seq,m)
                        assert tight<=E
                        for _ in range(16):
                            t=rng.randrange(1,n)
                            i=bisect_right(refs,t);d,e=refs[i-1:i+1]
                            seed=rng.getrandbits(128)
                            ref=choose(thresholds(seq[d:e],m),Ticket(3*n.bit_length()+8,seed))
                            for name,cert in [('dyadic',E),('finite_tight',tight)]:
                                observed,branch,probes=sample(n,t,seq,m,cert,seed)
                                assert observed==ref
                                st[name+'_'+branch]+=1
                                if cert>0 and branch=='baseline':st[name+'_nonzero_baseline']+=1
                                st[name+'_probes']+=probes
        stats[n]=st
    return stats


if __name__=='__main__':
    finite=Counter()
    for n in (9,15,21):
        for dirs in [(1,4),(2,2),(0,3),(n-1,1),(1,4,7),(2,2,2),(0,3,6),(n-1,1,2)]:
            fine,major,count=direct_guards(n,dirs)
            assert fine<=major==guard(n,dirs)
            finite['directions']+=1
            finite['occupied_signed_boxes']+=count
            finite['brute_frequency_tuples']+=n**len(dirs)
            for base in (2,3):
                cases,_=discrepancies(n,dirs,base,major)
                finite['discrepancy_inequalities']+=cases
    result={'finite':finite,'mean':{k:mean_guard(9,k) for k in (2,3)},'samples':guarded_samples()}
    print(json.dumps(result,indent=2,sort_keys=True))
