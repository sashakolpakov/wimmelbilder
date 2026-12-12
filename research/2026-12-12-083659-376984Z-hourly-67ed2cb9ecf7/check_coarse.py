"""Exact binomial/residue census for the declared two-address posterior."""
from collections import Counter
from fractions import Fraction as F
from math import comb,gcd
import json

def factors(n):
    out=[];d=2
    while d*d<=n:
        if n%d==0:
            e=0
            while n%d==0:n//=d;e+=1
            out.append((d,e))
        d+=1
    if n>1:out.append((n,1))
    return out

def state(z,fs):
    odd=[p for p,e in fs if e%2]
    if any(z%p==0 for p in odd):return 1
    sign=1
    for p in odd:sign*=1 if pow(z%p,(p-1)//2,p)==1 else -1
    return 2 if sign==1 else 0

def event_numerator(k,a):
    return sum(comb(k,j)*a**j*(4-a)**(k-j) for j in range((5*k+7)//8,7*k//8+1))

def case(n):
    fs=factors(n);k=256*n.bit_length();states=[state(z,fs) for z in range(n)]
    counts=Counter(states);weights=[event_numerator(k,a) for a in range(5)]
    total=good=success=0;by_parameter=Counter()
    for z0 in range(n):
        for z1 in range(n):
            a=states[z0]+states[z1];w=weights[a]
            total+=w;by_parameter[a]+=1
            if a==3:good+=w
            if any(1<gcd(z,n)<n for z in (z0,z1)):success+=w
    out={'n':n,'k':k,'status_counts':dict(counts),'residue_pairs':n*n,
         'parameter_pair_counts':dict(by_parameter),'event_probability':str(F(total,n*n*4**k))}
    if all(e%2==0 for p,e in fs):
        assert n==9 and total==0 and counts=={2:n}
        out['posterior']='undefined: square input has zero event probability'
        return out
    assert total>0 and F(good,total)>F(99,100) and F(success,total)>F(2,3)
    assert counts[1]>=3
    out.update({'posterior_good_status':str(F(good,total)),
                'proper_gcd_probability':str(F(success,total)),
                'posterior_good_floor_millionths':good*10**6//total,
                'proper_gcd_floor_millionths':success*10**6//total,
                'zero_probability_given_wild':str(F(1,counts[1]))})
    if n==45:
        assert states[3]==0 and states[9]==2 and states[5]==1
        out['even_exponent_zero_controls']={'z3':states[3],'z9':states[9],'z5':states[5]}
    return out

if __name__=='__main__':print(json.dumps({'cases':[case(n) for n in (9,45,77,125)]},sort_keys=True,indent=2))
