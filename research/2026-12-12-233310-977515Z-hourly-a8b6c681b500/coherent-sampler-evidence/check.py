"""Finite exact checks of prefix/suffix Gram arithmetic and retained proposals."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb,prod
import json

from exact import G,ONE,ZERO,I,geometric,interval_sum


def binom(m,r,k):
    return comb(m,k)*r**k*(1-r)**(m-k)


def sublevel_interval(weights,mode,threshold):
    if weights[mode]<threshold: return None
    lo,hi=0,mode
    while lo<hi:
        mid=(lo+hi)//2
        if weights[mid]>=threshold: hi=mid
        else: lo=mid+1
    start=lo
    lo,hi=mode,len(weights)-1
    while lo<hi:
        mid=(lo+hi+1)//2
        if weights[mid]>=threshold: lo=mid
        else: hi=mid-1
    return start,lo


class Panel:
    def __init__(self,degrees,probabilities,nodes,coefficients):
        self.ms,self.ps,self.zs,self.cs=degrees,probabilities,nodes,coefficients
        assert all(z.abs2()==1 for row in nodes for z in row)
        self.fs=[[binom(m,p,k) for k in range(m+1)] for m,p in zip(degrees,probabilities)]
        self.axes=len(degrees)
        self.words=list(product(*(range(m+1) for m in degrees)))
        self.intens={}
        for w in self.words:
            self.intens[w]=sum((c*prod((self.zs[j][i]**x for j,x in enumerate(w)),start=ONE)
                                for i,c in enumerate(self.cs)),start=ZERO).abs2()
        assert max(self.intens.values())<=1

    @lru_cache(maxsize=None)
    def literal(self,prefix):
        j=len(prefix)
        return sum(self.intens[w]*prod(self.fs[k][w[k]] for k in range(j,self.axes))
                   for w in self.words if w[:j]==prefix)

    @lru_cache(maxsize=None)
    def kernel(self,prefix):
        axis=len(prefix)
        active=[c*prod((self.zs[j][i]**x for j,x in enumerate(prefix)),start=ONE)
                for i,c in enumerate(self.cs)]
        coeff={}
        for i,x in enumerate(active):
            for j,y in enumerate(active):
                suffix=ONE
                for k in range(axis+1,self.axes):
                    p=self.ps[k]
                    u=self.zs[k][i]*self.zs[k][j].conj()
                    suffix*= (1-p+p*u)**self.ms[k]
                z=self.zs[axis][i]*self.zs[axis][j].conj()
                coeff[z]=coeff.get(z,ZERO)+x*y.conj()*suffix
        return coeff

    def inspect(self,prefix,fuzzy,stats):
        j=len(prefix)
        t=self.literal(prefix)
        if t==0:
            stats["zero_prefixes"]+=1
            return None
        m,p,w=self.ms[j],self.ps[j],self.fs[j]
        g=[self.literal(prefix+(x,)) for x in range(m+1)]
        coeff=self.kernel(prefix)
        @lru_cache(maxsize=None)
        def Gsum(lo,hi):
            return sum((c*interval_sum(z,lo,hi) for z,c in coeff.items()),start=ZERO).real()
        assert all(Gsum(k,k)==v for k,v in enumerate(g))
        assert t==sum(x*y for x,y in zip(w,g))
        # Obtain the conditional normalizer without listing the binomial axis.
        gram_t=sum((c*((1-p)+p*z)**m for z,c in coeff.items()),start=ZERO).real()
        assert gram_t==t
        H=1
        while F(1,2**(H-1))>t/(m+1):H+=1
        floor=F(1,2**(H-1))
        stats["maximum_height"]=max(stats["maximum_height"],H)
        mode=min(m,((m+1)*p).__floor__())
        intervals=[]
        for h in range(H+1):
            threshold=F(1,2**(h+int(fuzzy)))
            iv=sublevel_interval(w,mode,threshold)
            group=[i for i,prob in enumerate(w) if prob>=threshold]
            assert group==([] if iv is None else list(range(iv[0],iv[1]+1)))
            if iv is not None: intervals.append((*iv, F(2,2**h)))
        s=[floor+sum(weight for low,hi,weight in intervals if low<=k<=hi) for k in range(m+1)]
        assert all(prob<=cap<=floor+(8 if fuzzy else 4)*prob for prob,cap in zip(w,s))
        @lru_cache(maxsize=None)
        def prefix_mass(last):
            return floor*Gsum(0,last)+sum(weight*Gsum(low,min(hi,last))
                                         for low,hi,weight in intervals if low<=last)
        sums=[prefix_mass(k) for k in range(m+1)]
        total=sums[-1]
        assert total<=((9 if fuzzy else 5)*t)
        def unrank(threshold):
            lo,hi=0,m
            while lo<hi:
                mid=(lo+hi)//2
                if prefix_mass(mid)>threshold:hi=mid
                else:lo=mid+1
            return lo
        accepted=[]
        before=F(0)
        for k,cut in enumerate(sums):
            assert cut-before==s[k]*g[k]
            if cut>before:
                assert unrank(before)==unrank((before+cut)/2)==k
                stats["positive_cdf_atoms"]+=1
            accepted.append((cut-before)/total*w[k]/s[k])
            before=cut
            stats["prefix_cutoffs"]+=1
        accept=sum(accepted)
        assert accept==t/total
        target=[x*y/t for x,y in zip(w,g)]
        assert [a/accept for a in accepted]==target
        stats["positive_prefixes"]+=1
        return target


def main():
    z=(G(24)+I)/(G(24)-I)
    near=(G(129)+I)/(G(129)-I)
    cases={
        "parity":Panel([7,5],[F(1,8),F(3,4)],[[ONE,ONE,-ONE,-ONE],[ONE,I,ONE,I]],
                       [ONE/4,ONE/4,-ONE/4,-ONE/4]),
        "nearby":Panel([6,4],[F(1,7),F(3,4)],[[ONE,z,z**2],[ONE,-I,-ONE]],[ONE/4,-ONE/2,ONE/4]),
        "double_difference":Panel([9],[F(1,101)],[[ONE,near,near**2]],[ONE/4,-ONE/2,ONE/4]),
        "three_axes":Panel([4,3,2],[F(1,2),F(1),F(0)],
                           [[ONE,ONE,-ONE,ONE],[I,I,ONE,-I],[ONE,-ONE,I,ONE]],
                           [ONE/4,-ONE/4,ONE/4,-I/4]),
        "empty":Panel([2],[F(1,3)],[[I,I]],[ONE/2,-ONE/2]),
        "fixed":Panel([0],[F(1,3)],[[I,-ONE]],[ONE/4,ONE/4])}
    all_stats=Counter()
    out={}
    for name,panel in cases.items():
        t=panel.literal(())
        out[name]={"base_sites":len(panel.words),"total_mass":str(t)}
        for fuzzy in (False,True):
            stats=Counter()
            conditionals={}
            for j in range(panel.axes):
                for prefix in product(*(range(m+1) for m in panel.ms[:j])):
                    conditionals[prefix]=panel.inspect(prefix,fuzzy,stats)
            if t:
                for w in panel.words:
                    composed=F(1)
                    for j,k in enumerate(w):
                        cf=conditionals[w[:j]]
                        if cf is None: composed=F(0);break
                        composed*=cf[k]
                    assert composed==panel.intens[w]*prod(panel.fs[j][k] for j,k in enumerate(w))/t
                    stats["joint_words"]+=1
            for k,v in stats.items():
                if k=="maximum_height":all_stats[k]=max(all_stats[k],v)
                else:all_stats[k]+=v
    end=2**103+271
    assert end.bit_length()==104
    for z in [ONE,I,-ONE,-I]:
        for lo,hi in [(0,end),(end-17,end),(end,end-1)]:
            n=max(0,hi-lo+1)
            expected=G(F(n)) if z==ONE else (z**(lo%4))*sum((z**j for j in range(n%4)),start=ZERO)
            assert interval_sum(z,lo,hi)==expected
    print(json.dumps({"panels":out,"totals":dict(all_stats),"binary_geometric_intervals":12},sort_keys=True,indent=2))


if __name__=="__main__":main()
