"""Direct exact finite checks for the two algorithms; prints JSON."""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, isqrt, lcm
import json


def ceildiv(a,b):
    return -(-a//b)


def divisors(x):
    return sorted({v for i in range(1,isqrt(x)+1) if x%i==0 for v in (i,x//i)})


def independent_pairs(t,w):
    if w%2==0 or isqrt(w)**2==w:
        return set()
    out=set()
    for i in range(isqrt(w)+1,t+1):
        gap=i*i-w
        k=isqrt(gap)
        if k and k*k==gap:
            out.add((i-k,i+k))
    return out


def table(t,w0,width,n,mod,c,physical,stats):
    mod2=lcm(2,mod)
    if gcd(n,mod2)!=1:
        stats['incompatible_boxes']+=1
        return
    target=next(a for a in range(mod2) if a%2 and (a-c)%mod==0)
    root=isqrt(t*t-w0)
    ds=range(max(1,ceildiv(t-root,n)),(t+root)//n+1)
    f=ceildiv(4*width,mod2*isqrt(w0))+2
    ref={w:{pair for pair in pairs if any(v%n==0 for v in pair)}
         for w,pairs in physical.items() if w%n==0 and w%mod2==target}
    ref={w:pairs for w,pairs in ref.items() if pairs}
    legal=defaultdict(list)
    count_start=0
    direct_ok=True
    tight_start=0
    for a in ds:
        d=n*a
        if gcd(d,mod2)!=1:
            continue
        l=ceildiv(w0,d)
        r=min((w0+width)//d,2*t-d)
        first=l+(target*pow(d,-1,mod2)-l)%mod2
        es=range(first,r+1,mod2)
        assert len(es)<=f
        valid=[b for b in es if isqrt(d*b)**2!=d*b]
        stats['proposed_squares']+=len(es)-len(valid)
        if len(es)==1 and not valid:
            stats['singleton_squares']+=1
        if len(es)>1 and mod2>=2*isqrt(max(1,first)):
            direct_ok=False
        if valid:
            count_start+=len(es)
        if len(es)>1 or valid:
            tight_start+=len(es)
        for b in valid:
            legal[d*b].append((a,b))
    if direct_ok:
        assert tight_start==count_start
        stats['adjacent_gap_guard_boxes']+=1
    assert set(legal)==set(ref)
    for w,reps in legal.items():
        m=w//n
        rep2=sorted((a,m//a) for a in divisors(m) if a in ds and n*a+m//a<=2*t)
        assert rep2==sorted(reps)
        unord={tuple(sorted((n*a,b))) for a,b in reps}
        assert unord==ref[w]
        if len(unord)<len(reps):
            stats['both_orientation_pairs']+=1
        if len(unord)>1:
            stats['multiple_pure_pairs']+=1
        for den in (len(ds)*f,count_start):
            flat=sum((Fraction(1,den*len(reps)) for _ in reps),Fraction())
            assert flat==Fraction(1,den)
            assert sum(flat/len(unord) for _ in unord)==flat
            stats['normalizer_checks']+=1
    stats['compatible_boxes']+=1
    stats['empty']+=not bool(ref)
    stats['pure_populations_summed']+=len(ref)


def demonstration():
    primes=[]
    j=100001
    while len(primes)<7:
        if all(j%k for k in range(2,isqrt(j)+1)):
            primes.append(j)
        j+=2
    out=Counter()
    for p,q in combinations_with_replacement(primes,2):
        n=p*q
        t=n//2
        w0=99*t*t//100
        width=t*t//200
        h=t*t-w0
        center=255*t//256
        d=p*(center//p-(center//p-pow(p,-1,4))%4)
        e=q*(center//q-(center//q-3*pow(q,-1,4))%4)
        assert 1<=width<=h and 64*h<=w0
        assert w0<=d*e<=w0+width and d+e<=2*t and (d*e)%4==3
        assert t+isqrt(h)<n and (d*e)%n==0
        assert 1<gcd(n,d)<n and 1<gcd(n,e)<n
        out['boxes']+=1
        out['native_prime_powers']+=p==q
    return dict(out)


def main():
    stats=Counter()
    for t in (128,257,513):
        h=t*t//80
        w0=t*t-h
        for width in (max(1,h//4),h):
            ref={w:independent_pairs(t,w) for w in range(w0,w0+width+1)}
            for n in (1,3,5,9,15,35,77,t|1):
                for mod,c in ((1,0),(4,1),(4,3),(5,1),(7,3)):
                    table(t,w0,width,n,mod,c,ref,stats)
    print(json.dumps(dict(small=stats,split_only=demonstration()),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
