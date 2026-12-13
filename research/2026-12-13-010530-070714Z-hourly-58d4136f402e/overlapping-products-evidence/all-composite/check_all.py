#!/usr/bin/env python3
from fractions import Fraction as F
from hashlib import sha256
from random import Random
import json
from sampler_all import Interval,PublicProfile,FullSearch,FullTerminal,sample_all


def frac(x):return [x.numerator,x.denominator]


def main():
    fixtures=[(9,{3:2}),(25,{5:2}),(45,{3:2,5:1}),(75,{3:1,5:2}),
              (105,{3:1,5:1,7:1}),(225,{3:2,5:2}),
              (7*101**2,{7:1,101:2}),(3*101*103,{3:1,101:1,103:1}),
              (3*257*263,{3:1,257:1,263:1})]
    rng=Random(202612131140);cache={};cases=[];trace=[]
    totals={'native_sites':0,'cutoff_sites':0,'incomplete_stages':0,'draws':0,
            'clear':0,'direct':0,'residual':0,'zero':0,'clear_after_small_factor':0}
    for n,factors in fixtures:
        for ii,jj in [((0,1,2),(1,1,2)),((0,1,5),(2,2,4))]:
            I,J=Interval(n,*ii),Interval(n,*jj);profile=PublicProfile(n,I,J)
            reference=FullTerminal(profile,factors);assert reference.total>0
            # Direct enumeration of residue rows, independent of row_count.
            rows=[]
            for interval in [I,J]:
                physical=[x for x in range(n) if interval.has(x)]
                counts={p:[sum(x%p==a for x in physical) for a in range(p)] for p in factors}
                rows.append([n*int(interval.has(x))-sum(p*counts[p][x%p] for p in factors)
                             +(len(factors)-1)*interval.length for x in range(n)])
            assert reference.weights==[(f*g)**2 for f,g in zip(*rows)]
            totals['native_sites']+=n
            search=FullSearch(n);R=2
            while R<4*profile.k0:R*=2
            previous=None;stages=[]
            while not search.through(R):
                missing=[p for p in factors if p not in search.factors]
                assert len(missing)>=2 and min(missing)>R
                assert F(sum(factors),n)<=F(2,R)
                den=R*R*(R+2*profile.k0)**2*profile.btotal
                lsum=0;now=[]
                for x in range(n):
                    a,b=I.s_num(x),J.s_num(x);raw=rows[0][x]*rows[1][x]
                    assert abs(raw-a*b)*R*R<=2*R*n*(abs(a)+abs(b))+4*n*n
                    num,_=profile.lower_parts(x,R)
                    assert num*reference.total<=reference.weights[x]*den
                    if previous is not None:
                        u,v=previous[x];assert u*den<=num*v
                    now.append((num,den));lsum+=num;totals['cutoff_sites']+=1
                assert reference.total*R*R<=profile.btotal*(R+2*profile.k0)**2
                rho=1-F(lsum,den);assert 0<=rho<=min(1,F(28,R)/profile.c)
                stages.append({'R':R,'known_primes':sorted(search.factors),
                               'unresolved':search.remaining,'rho':frac(rho)})
                totals['incomplete_stages']+=1;previous=now;R*=2
            assert search.factors==factors
            draws=16 if n<=225 else 64
            counts={b:0 for b in ['clear','direct','residual','zero']}
            maxima={k:0 for k in ['trial','q_attempts','residual_attempts','ticket_bits']}
            for _ in range(draws):
                out=sample_all(n,I,J,rng,cache)
                assert out['x'] is not None
                assert reference.weights[out['x']]>0 and out['sign']==reference.signs[out['x']]
                counts[out['branch']]+=1;totals[out['branch']]+=1;totals['draws']+=1
                if out['branch']=='clear' and out['known_primes']:
                    totals['clear_after_small_factor']+=1
                for key in maxima:maxima[key]=max(maxima[key],out[key])
                trace.append([n,ii,jj,out])
            cases.append({'n':n,'reference_factors':factors,'I':ii,'J':jj,'c':frac(profile.c),
                          'stages':stages,'completion':search.reason,'draws':counts,'maxima':maxima})
    print(json.dumps({'protocol':'registered all-composite supplement','totals':totals,'cases':cases,
                      'draw_digest':sha256(json.dumps(trace,sort_keys=True).encode()).hexdigest(),
                      'scope':'Prime-base projection at repeated powers; <2^64 primality and enumerative finite terminal.'},
                     sort_keys=True,indent=2))


if __name__=='__main__':main()
