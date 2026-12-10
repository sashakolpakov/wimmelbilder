"""Compare independent smoothness stripping with a shared modular product tree."""
import argparse
import json
import math
import time
from .large_prime_qs import sieve


def prime_records(x,base,stats):
    exponents=[]
    for p in base:
        count=0
        while True:
            stats['record_remainder_tests']+=1
            if x%p:break
            x//=p;count+=1
        exponents.append(count)
    if x!=1:raise AssertionError('record requested for nonsmooth number')
    return exponents


def trial(values,B):
    start=time.perf_counter();flags=sieve(B);base=[p for p in range(2,B+1) if flags[p]]
    stats={'method':'independent_trial','B':B,'values':len(values),'base_size':len(base),
           'remainder_tests':0,'record_remainder_tests':0}
    rough=[];records=[]
    for value in values:
        if value<1:raise ValueError('values must be positive')
        rem=value;exps=[]
        for p in base:
            count=0
            while True:
                stats['remainder_tests']+=1
                if rem%p:break
                rem//=p;count+=1
            exps.append(count)
        rough.append(rem);records.append(exps if rem==1 else None)
    stats['smooth']=sum(x==1 for x in rough)
    stats['seconds_including_setup']=time.perf_counter()-start
    return rough,records,stats


def tree(values,B):
    start=time.perf_counter();flags=sieve(B);base=[p for p in range(2,B+1) if flags[p]]
    if not values or any(x<1 for x in values):raise ValueError('nonempty positive values required')
    primorial=math.prod(base)
    stats={'method':'modular_product_tree','B':B,'values':len(values),'base_size':len(base),
           'primorial_bits':primorial.bit_length(),'tree_multiplications':0,'tree_gcd_calls':0,
           'strip_gcd_calls':0,'strip_divisions':0,'record_remainder_tests':0,'pruned_leaves':0}
    # Every node stores a product modulo the common primorial and its interval.
    def build(lo,hi):
        if hi-lo==1:return (lo,hi,values[lo]%primorial,None,None)
        mid=(lo+hi)//2;left=build(lo,mid);right=build(mid,hi)
        stats['tree_multiplications']+=1
        return (lo,hi,left[2]*right[2]%primorial,left,right)
    root=build(0,len(values))
    rough=[None]*len(values)
    def descend(node,available):
        lo,hi,product,left,right=node
        g=math.gcd(product,available);stats['tree_gcd_calls']+=1
        if g==1:
            rough[lo:hi]=values[lo:hi]
            stats['pruned_leaves']+=hi-lo
            return
        if hi-lo>1:
            descend(left,g);descend(right,g);return
        rem=values[lo]
        while True:
            h=math.gcd(rem,g);stats['strip_gcd_calls']+=1
            if h==1:break
            rem//=h;stats['strip_divisions']+=1
        rough[lo]=rem
    descend(root,primorial)
    records=[prime_records(v,base,stats) if r==1 else None for v,r in zip(values,rough)]
    stats['smooth']=sum(x==1 for x in rough)
    stats['seconds_including_setup']=time.perf_counter()-start
    return rough,records,stats


def compare(n,B=31,count=2000):
    if n<9 or n%2==0 or count<1 or count>100000:raise ValueError('invalid N or count')
    root=math.isqrt(n)
    if root*root==n:raise ValueError('perfect square input')
    start=time.perf_counter()
    values=[x*x-n for x in range(root+1,root+1+count)]
    generation_seconds=time.perf_counter()-start
    r1,e1,a=trial(values,B);r2,e2,b=tree(values,B)
    if r1!=r2 or e1!=e2:raise AssertionError('batch and independent outputs differ')
    return {'N':n,'candidate_generation':'x^2-N for consecutive x > sqrt(N)',
            'generated_values':count,'candidate_generation_seconds':generation_seconds,
            'independent':a,'batch_tree':b,'outputs_exactly_equal':True,
            'note':'same detection and exact smooth records; add shared generation time to either method'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=1009*1901)
    ap.add_argument('--B',type=int,default=31)
    ap.add_argument('--count',type=int,default=2000)
    args=ap.parse_args()
    try:print(json.dumps(compare(args.n,args.B,args.count),indent=2))
    except ValueError as exc:ap.error(str(exc))


if __name__=='__main__':main()
