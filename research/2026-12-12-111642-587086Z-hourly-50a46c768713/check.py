"""Exact finite references for the partition readings, standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod
import json


def bases(n):
    return tuple(p for p in range(2,n+1) if n%p==0 and all(p%a for a in range(2,int(p**0.5)+1)))


def powerset(seq):
    for k in range(len(seq)+1):
        yield from combinations(seq,k)


def char(g,p):
    return 1 if pow(g,(p-1)//2,p)==1 else -1


def run():
    out=Counter()
    for n in (15,45,63,75,105,385):
        ps=bases(n)
        us=[i for i in range(1,n) if gcd(i,n)==1]
        cs=Counter(tuple(p for p in ps if (u-1)%p==0) for u in us)
        assert F(sum(w*sum(key) for key,w in cs.items()),len(us))==sum(F(p,p-1) for p in ps)
        assert F(sum(w*2**len(key) for key,w in cs.items()),len(us))==prod(F(p,p-1) for p in ps)
        panels=[(u,) for u in us]+list(product(us[:5],repeat=2))
        for tags in panels:
            native=tuple(qs for qs in powerset(ps) if all(prod(char(g,p) for p in qs)==1 for g in tags))
            ref=sum(1/F(prod(qs)) for qs in native)
            words=list(product((0,1),repeat=len(tags)))
            char_under={p:[prod(char(g,p)**e for g,e in zip(tags,word)) for word in words] for p in ps}
            hist=Counter()
            for collision,nrows in cs.items():
                value=sum(prod(1+F(p-1,p)*char_under[p][j] for p in collision) for j in range(len(words)))/F(len(words))
                hist[value]+=nrows
            mean=sum(w*k for k,w in hist.items())/len(us)
            assert mean==ref
            out['panels']+=1
            out['parent_panel_pairs']+=len(us)
            if len(native)!=2 or len(native[1])==len(ps):
                continue
            J=native[1]
            D=prod(J)
            V=prod(p-1 for p in J)
            c=F(V,D)
            h=32*(2*n).bit_length()
            def demand(k):
                return sum(w*z**k for z,w in hist.items())/len(us)
            zh,zh1=demand(h),demand(h+1)
            assert (zh1-1)/(zh-1)==1+c+c/((1+c)**h-1)
            for a,b in product((F(-1,4),F(1,4)),repeat=2):
                approx=(zh1-1+b)/(zh-1+a)-1
                found=approx.limit_denominator(n)
                assert found==c and 1<found.denominator<n and n%found.denominator==0
                out['perturbed_ratio_decodes']+=1
            assert n*(mean-1)==n//D and 1<n//D<n
            out['proper_rank_panels']+=1
        out['moduli']+=1
    return dict(sorted(out.items()))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
