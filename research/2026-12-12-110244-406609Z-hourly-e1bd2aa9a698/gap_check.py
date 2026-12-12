"""Study the additional critical upper-row coin in Q(sqrt n)."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
import json
from check import theta, add, scale, complement


def nonnegative(x,n):
    a,b=x
    if a>=0 and b>=0:
        return True
    if a<0 and b<0:
        return False
    return a*a>=b*b*n if a>=0 else b*b*n>=a*a


def main():
    counts=dict(native_pairs=0,exact_branch_coins=0,fermat_exits=0,window_covers=0,uncapped_gates=0)
    primes=[p for p in range(3,200,2) if all(p%d for d in range(2,isqrt(p)+1))]
    for small,large in combinations(primes,2):
        n=small*large
        P=isqrt(n)
        D=large-small
        max_bound=P//2
        if D>max_bound:
            continue
        counts["native_pairs"]+=1
        scan=P+1
        while isqrt(scan*scan-n)**2!=scan*scan-n:
            scan+=1
        assert scan-isqrt(scan*scan-n)==small
        counts["fermat_exits"]+=1
        for d in sorted({D,min(D+1,max_bound),max_bound}):
            gate=min(Q(1),Q(5*d,P))
            c0=Q(1,2),Q(1,n)
            lo=P-d
            found=[]
            for j in range(lo.bit_length()-1,P.bit_length()):
                step=2**(j*j//n.bit_length())
                for a in range(max(lo,2**j),min(P+1,2**(j+1)),step):
                    found.extend(x for x in range(a,min(a+step,P+1,2**(j+1))) if n%x==0)
            assert small in found
            counts["window_covers"]+=1
            for q in (small,large):
                target=theta(q,n)
                residual=scale(1/gate,add(target,scale(gate-1,c0)))
                assert nonnegative(residual,n) and nonnegative(complement(residual),n)
                assert add(scale(1-gate,c0),scale(gate,residual))==target
                counts["exact_branch_coins"]+=1
                counts["uncapped_gates"]+=int(gate<1)
    return counts


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
