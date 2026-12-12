from bisect import bisect_right
from collections import Counter
from itertools import product
from math import gcd,isqrt
from random import Random
import json

from circuit import comb,draw,jacobi


def all_profiles(n,p,m,t,k):
    q=n//p
    s=(p-1)//2
    width=(2*m+t*isqrt(n)-1)//(t*isqrt(n))
    step=q*t
    size=step*width
    full=size-size%m
    cuts=(max(1,m//3),2*m//3)
    r=[(j+2)%t for j in range(k)]
    center=3
    source=Counter()
    inverse=Counter()
    for i,z in product(range(s-1),range(s)):
        w=i-z
        for ll in product(range(width),repeat=k):
            first=center+sum(r)+t*sum(ll)
            sharp=q*(first-2*w)%m
            sg=bisect_right(cuts,sharp)
            for e in product(range(n*t),repeat=k):
                observed=(sharp+sum(e))%m
                use=any(step*b+(j%step)<full for b,j in zip(ll,e))
                source[use,observed,sg]+=1
        for shifts in product(range(p),repeat=k):
            offset=q*(center+sum(r)-2*w)+step*sum(shifts)
            for flags in product((False,True),repeat=k):
                windows=[range(0,full) if yes else range(full,size) for yes in flags]
                if not any(flags):
                    for cc in product(*windows):
                        obs=(offset+sum(cc))%m
                        sharp=(obs-step*sum(shifts)-sum(c%step for c in cc))%m
                        inverse[False,obs,bisect_right(cuts,sharp)]+=1
                    continue
                pivot=flags.index(True)
                windows[pivot]=(0,)
                for cc in product(*windows):
                    for obs in range(m):
                        residue=(obs-offset-sum(cc))%m
                        for winding in range(full//m):
                            add=residue+winding*m
                            sharp=(obs-step*sum(shifts)-sum(c%step for c in cc)-add%step)%m
                            inverse[True,obs,bisect_right(cuts,sharp)]+=1
    assert inverse==source
    sums=[sum(v for (good,u,j),v in source.items() if good and u==x) for x in range(m)]
    assert len(set(sums))==1
    total=sum(source.values())
    res=sum(v for (good,x,j),v in source.items() if not good)
    assert res*size**k==total*(size-full)**k
    return total,len(source),m


def prime_after(x):
    t=x+1
    while t<2 or any(t%d==0 for d in range(2,isqrt(t)+1)):
        t+=1
    return t


def main():
    stats=Counter()
    for c in [(25,5,7,1,1),(35,5,11,1,2),(49,7,11,1,1),(25,5,49,7,1),(25,5,49,7,2)]:
        states,entries,uniform=all_profiles(*c)
        stats['exact_prior_tuples']+=states
        stats['joint_branch_output_cells']+=entries
        stats['uniform_complete_outputs']+=uniform
    rng=Random(202612126)
    for n,p,m,t,k in [(25,5,7,1,1),(35,5,11,1,2),(49,7,11,1,1),(25,5,49,7,1)]:
        for j in range(100):
            r,u,b,status=draw(n,m,t,k,3,(m//3,2*m//3),rng=rng)
            assert 0<=r<t and 0<=u<m and 0<=b<=2
            stats['small_'+status]+=1
    n=662567649291894123593736562778652219327064249535459777947332706732860013
    t=2**127-1
    m=t*(2**521-1)
    def stop(n):
        raise RuntimeError('large fixture reached explicit native search')
    for j in range(32):
        r,u,b,status=draw(n,m,t,256,m//3,(m//4,m//2,3*m//4),rng=rng,least_factor=stop)
        assert status=='clear' and bisect_right((m//4,m//2,3*m//4),u)==b
        stats['large_no_factor_calls']+=1
    for n,p in [(25,5),(35,5),(49,7),(77,7),(125,5),(175,5),(245,5),(385,5)]:
        q=n//p
        s=(p-1)//2
        for T in (4*n+1,9):
            m=prime_after(128*n*T)
            radius=m//(16*n*T)
            for j in range(T):
                target=(q*j)%T
                assert gcd(j,T)==gcd(target,T)
                if T==4*n+1:
                    assert jacobi(j,T)==jacobi(target,T)
                    stats['jacobi_zero' if jacobi(j,T)==0 else 'jacobi_signed']+=1
                for a in (-radius,-1,0,1,radius):
                    A=(m*j//T+a)%m
                    for w in range(1-s,s-1):
                        B=q*(A-2*w)%m
                        label=(2*T*B+m)//(2*m)%T
                        assert label==target
                        stats['comb_native_offset_checks']+=1
            for i in range(20):
                a,g,sign,label=comb(n,T,radius,rng=rng,jacobi_sign=(T==4*n+1))
                assert -radius<=a<=radius and gcd(label,T)==g
                if sign is not None:
                    assert sign==jacobi(label,T)
                stats['comb_draws']+=1
    print(json.dumps(dict(sorted(stats.items())),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
