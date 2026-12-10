"""Toy quadratic-sieve relation harvesting with optional one-large-prime pairing.

Every relation and recovered factor is checked. This is not the repository's
number-field source and provides no asymptotic complexity guarantee.
"""
import argparse
import json
import math
import time


def sieve(limit):
    if limit<2 or limit>1000000:raise ValueError('sieve limit must be 2..1000000')
    table=bytearray(b'\x01')*(limit+1);table[:2]=b'\x00\x00'
    for p in range(2,math.isqrt(limit)+1):
        if table[p]:table[p*p::p]=b'\x00'*(((limit-p*p)//p)+1)
    return table


def analyze(n,B=31,L=1000,candidates=5000):
    if n<9 or n%2==0 or B<2 or L<B or candidates<1 or candidates>1000000:
        raise ValueError('odd N >=9, 2 <= B <= L and 1..1000000 candidates required')
    started=time.perf_counter()
    prime_flags=sieve(L);base=[p for p in range(2,B+1) if prime_flags[p]]
    root=math.isqrt(n)
    if root*root==n:raise ValueError('N must not be a perfect square')
    start=root+1
    partial={};relations=[];pivots={}
    stats={'N':n,'B':B,'L':L,'candidates_budget':candidates,'candidates_tested':0,
           'base_size':len(base),'small_prime_remainder_tests':0,'large_prime_table_lookups':0,
           'direct_gcd_calls':0,'direct_factor_hits':0,'full_smooth':0,'single_large_partials':0,
           'paired_relations':0,'unmatched_partials':0,'rejected':0,
           'relation_rank':0,'dependencies':0,'dependency_gcd_calls':0,
           'verified_dependencies':0,'factor_from_dependency':None,'factor_from_direct_gcd':None,
           'square_congruence_checks':0}

    def insert(relation):
        index=len(relations);relations.append(relation)
        vec=0
        for i,e in enumerate(relation['exponents']):
            if e%2:vec |= 1<<i
        subset=1<<index
        while vec:
            pivot=vec.bit_length()-1
            if pivot not in pivots:
                pivots[pivot]=(vec,subset);return
            row,mask=pivots[pivot];vec ^=row;subset ^=mask
        stats['dependencies']+=1
        X=1;Y=1;exps=[0]*len(base)
        for i,rel in enumerate(relations):
            if subset>>i&1:
                X=X*rel['x']%n
                Y=Y*rel['large_square_factor']%n
                for j,e in enumerate(rel['exponents']):exps[j]+=e
        if any(e%2 for e in exps):raise AssertionError('not a parity dependency')
        for p,e in zip(base,exps):Y=Y*pow(p,e//2,n)%n
        stats['square_congruence_checks']+=1
        if (X*X-Y*Y)%n:raise AssertionError('square congruence failed')
        stats['verified_dependencies']+=1
        for value in (X-Y,X+Y):
            g=math.gcd(value,n);stats['dependency_gcd_calls']+=1
            if 1<g<n and stats['factor_from_dependency'] is None:stats['factor_from_dependency']=g

    for x in range(start,start+candidates):
        stats['candidates_tested']+=1
        gx=math.gcd(x,n);stats['direct_gcd_calls']+=1
        if 1<gx<n:
            stats['direct_factor_hits']+=1
            if stats['factor_from_direct_gcd'] is None:stats['factor_from_direct_gcd']=gx
        q=x*x-n
        remaining=q;exps=[]
        for p in base:
            e=0
            while True:
                stats['small_prime_remainder_tests']+=1
                if remaining%p:break
                remaining//=p;e+=1
            exps.append(e)
        if remaining==1:
            stats['full_smooth']+=1
            insert({'x':x%n,'exponents':exps,'large_square_factor':1})
        elif B<remaining<=L:
            stats['large_prime_table_lookups']+=1
            if prime_flags[remaining]:
                stats['single_large_partials']+=1
                if remaining in partial:
                    old=partial.pop(remaining)
                    stats['paired_relations']+=1
                    insert({'x':(old['x']*(x%n))%n,
                            'exponents':[a+b for a,b in zip(old['exponents'],exps)],
                            'large_square_factor':remaining})
                else:partial[remaining]={'x':x%n,'exponents':exps}
            else:stats['rejected']+=1
        else:stats['rejected']+=1
    stats['unmatched_partials']=len(partial)
    stats['relation_rank']=len(pivots)
    stats['relation_count']=len(relations)
    stats['seconds_including_sieve_and_all_trials']=time.perf_counter()-started
    return stats


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--n',type=int,default=1009*1901)
    ap.add_argument('--B',type=int,default=31)
    ap.add_argument('--L',type=int,default=1000)
    ap.add_argument('--candidates',type=int,default=5000)
    args=ap.parse_args()
    try:
        print(json.dumps({'smooth_only':analyze(args.n,args.B,args.B,args.candidates),
                          'one_large_prime':analyze(args.n,args.B,args.L,args.candidates)},indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
