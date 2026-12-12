from math import gcd, isqrt, prod
from random import Random
import json
from ranked_pad import DivisorRank, make_primes


def ilog3(x):
    lo, hi = 0, x.bit_length()+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if 3**mid <= x:
            lo = mid
        else:
            hi = mid
    return lo


def first(size, predicate):
    lo, hi = 0, size
    while lo < hi:
        mid = (lo+hi)//2
        if predicate(mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def calc(k, rng):
    ps, _ = make_primes(k, rng)
    B = 3**(8*k+10)
    M = B**k * prod(ps)
    n = 7*5**(2*M.bit_length())
    assert n >= M**4
    S = ilog3(n)+2
    if S % 2 == 0:
        S += 1
    rank = DivisorRank(ps, S)
    v = n*rank.value
    denom = 4**(k-1)
    J = isqrt(v*(denom+1)//denom)
    H = isqrt(J**2-v)
    U, V = J-H, J+H

    def factors(mask):
        return prod(p for i,p in enumerate(ps) if mask & (1<<(k-1-i)))

    def listed(lo, hi):
        hits = []
        checked = 0
        for layer in range(max(0, ilog3(lo)-2), ilog3(hi)+1):
            s = 3**layer
            low = first(2**k, lambda u: s*factors(u) >= lo*B**u.bit_count())
            high = first(2**k, lambda u: s*factors(u) > hi*B**u.bit_count())
            for mask in range(low, high):
                checked += 1
                a = layer-(8*k+10)*mask.bit_count()
                if 0 <= a <= rank.exponent:
                    z = 3**a*factors(mask)
                    assert lo <= z <= hi and rank.value % z == 0
                    hits.append(z)
        assert len(set(hits)) == len(hits) == rank.rank(hi)-rank.rank(lo-1)
        return hits, checked

    plain, n1 = listed(U,V)
    rev, n2 = listed((v+V-1)//V, v//U)
    holes = set(plain) | {v//d for d in rev}
    assert all(gcd(d, n) in (1,n) for d in holes)
    p, q = 5, n//5
    odd = 2*first((S+1)//2, lambda j: 3**(2*j+2)*p >= q)+1
    assert odd <= S and 1 <= 3*q//(p*3**odd) and q <= 3*p*3**odd
    def ratio_num(mask):
        return B**(k-mask.bit_count())*factors(mask)
    cut = first(2**k, lambda mask: ratio_num(mask)**2 * p * 3**odd >= q*M)
    witness = [p * 3**((S+odd)//2) * ratio_num(u) for u in (cut-1, cut) if 0<=u<2**k]
    assert any(U<=d<=V and d not in holes and gcd(d,n)==5 and v%d==0 for d in witness)
    return dict(k=k,n_bits=n.bit_length(),v_bits=v.bit_length(),total=rank.total,
                masks_tested=n1+n2,direct=len(plain),reciprocal=len(rev),holes=len(holes))


if __name__ == "__main__":
    rng = Random(901355)
    print(json.dumps([calc(k,rng) for k in (3,5,8,12,20)], indent=2, sort_keys=True))
