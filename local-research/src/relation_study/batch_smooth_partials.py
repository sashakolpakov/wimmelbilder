"""Equal-output batch screening including verified one-large-prime records."""
import argparse
import json
import math
import time
from .large_prime_qs import sieve
from .batch_smooth import trial,tree,prime_records


def screen(values,B,L,method):
    if L<B or L>1000000:raise ValueError('require B <= L <= 1000000')
    start=time.perf_counter()
    if method=='trial':rough,smooth_records,stats=trial(values,B)
    elif method=='tree':rough,smooth_records,stats=tree(values,B)
    else:raise ValueError('method must be trial or tree')
    flags=sieve(L);base=[p for p in range(2,B+1) if flags[p]]
    output=[];lookups=record_tests=0
    for value,rem,record in zip(values,rough,smooth_records):
        if rem==1:
            output.append((1,tuple(record)))
        elif B<rem<=L:
            lookups+=1
            if flags[rem]:
                extra={'record_remainder_tests':0}
                exps=prime_records(value//rem,base,extra)
                record_tests+=extra['record_remainder_tests']
                if rem*math.prod(p**e for p,e in zip(base,exps))!=value:
                    raise AssertionError('partial factor record does not reconstruct')
                output.append((rem,tuple(exps)))
            else:output.append(None)
        else:output.append(None)
    full=sum(x is not None and x[0]==1 for x in output)
    partial=sum(x is not None and x[0]>1 for x in output)
    return output,{'method':method,'values':len(values),'B':B,'L':L,
                   'smooth':full,'single_large_partials':partial,
                   'rejected':len(values)-full-partial,'large_prime_lookups':lookups,
                   'partial_record_remainder_tests':record_tests,
                   'core':stats,'total_seconds_including_all_setup':time.perf_counter()-start}


def compare(n,B=97,L=1000,count=2000):
    if n<9 or n%2==0 or count<1 or count>100000:raise ValueError('invalid input')
    root=math.isqrt(n)
    if root*root==n:raise ValueError('perfect square input')
    started=time.perf_counter()
    values=[x*x-n for x in range(root+1,root+1+count)]
    generation=time.perf_counter()-started
    a,aa=screen(values,B,L,'trial');b,bb=screen(values,B,L,'tree')
    if a!=b:raise AssertionError('outputs differ')
    return {'N':n,'candidate_generation_seconds':generation,'trial':aa,'tree':bb,
            'outputs_exactly_equal':True,
            'scope':'same full-smooth and verified single-large-prime records, not algebraic ideal labels'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=1009*1901)
    ap.add_argument('--B',type=int,default=97)
    ap.add_argument('--L',type=int,default=1000)
    ap.add_argument('--count',type=int,default=2000)
    args=ap.parse_args()
    try:print(json.dumps(compare(args.n,args.B,args.L,args.count),indent=2))
    except ValueError as exc:ap.error(str(exc))


if __name__=='__main__':main()
