"""Exact registered structural controls; no cutoff-reading solver is supplied."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
from random import Random
import json

from flint import fmpz

A = 9867
BASE = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
D0 = prod(BASE)
SMALL_BOUND = (1000*A)**6


def ceildiv(a, b):
    return -(-a//b)


def iroot(a, k):
    lo, hi = 0, 1 << ceildiv(a.bit_length(), k)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**k <= a:
            lo = mid
        else:
            hi = mid
    return hi if hi**k <= a else lo


def prime(n):
    return bool(fmpz(n).is_prime())


def next_prime(n):
    if n <= 2:
        return 2
    n |= 1
    while not prime(n):
        n += 2
    return n


def divisors(factors):
    out = [1]
    for p, e in sorted(factors.items()):
        before = list(out)
        pe = 1
        for _ in range(e):
            pe *= p
            out.extend(x*pe for x in before)
    return out


def check_mesh(ps):
    D = prod(ps)
    assert len(ps) == len(set(ps)) and all(prime(p) for p in ps)
    ds = sorted(divisors(dict.fromkeys(ps, 1)))
    assert len(ds) == 2**len(ps) and len(set(ds)) == len(ds)
    cover = [d for d in ds if A <= d <= D//A]
    assert D % A == 0 and cover[0] == A and cover[-1] == D//A
    ratios = [Fraction(v,u) for u,v in zip(cover,cover[1:])]
    assert all(25*v <= 26*u for u,v in zip(cover,cover[1:]))
    return ds, len(cover), max(ratios)


def bounds(n, D):
    cap = iroot(n*n, 3)
    ru, rc = D//(2*A*A), cap//D
    R = min(ru, rc)
    return cap, ru, rc, R


def select_prime(n, D, ps, rng, scripted=None):
    cap, ru, rc, R = bounds(n,D)
    assert R >= 2
    lo = ceildiv(R, 2)
    tape = iter(scripted) if scripted is not None else None
    rejected = {'composite':0, 'duplicate':0}
    while True:
        x = next(tape) if tape is not None else rng.randrange(lo, R+1)
        assert lo <= x <= R
        if not prime(x):
            rejected['composite'] += 1
            continue
        if x in ps:
            rejected['duplicate'] += 1
            continue
        hit = gcd(x,n)
        return x, hit if hit > 1 else None, rejected, (cap,ru,rc,R)


def generate(n, seed):
    if n < SMALL_BOUND:
        return {'small_input':True}
    rng = Random(seed)
    ps = list(BASE)
    D = D0
    for p in ps:
        if n % p == 0:
            return {'factor':p, 'stage':'base'}
    ds, count, ratio = check_mesh(ps)
    rows = []
    checks = count-1
    while D*D < A*A*n:
        r, factor, reject, bb = select_prime(n,D,ps,rng)
        if factor is not None:
            assert 1 < factor < n and n % factor == 0
            return {'factor':factor,'stage':'dynamic','rows':rows}
        old = D
        cap,ru,rc,R = bb
        D *= r
        ps.append(r)
        assert r*A*A <= old and D <= cap
        ds, count, ratio = check_mesh(ps)
        checks += count-1
        capped = rc < ru
        if capped:
            assert 27*D**3 >= n*n
            assert D*D >= A*A*n
        else:
            assert 5*A*A*D >= old*old
        rows.append({'D_before':str(old),'prime':str(r),'D_after':str(D),
                     'R_uncapped':str(ru),'R_cap':str(rc),'capped':capped,
                     'rejected':reject,'divisor_count':len(ds),
                     'central_count':count,
                     'max_adjacent_ratio':str(ratio)})
    assert D*D >= A*A*n and D <= iroot(n*n,3)
    assert 2**len(rows) <= n.bit_length()
    t = n//2
    W, B = 99*t*t//100, t*t//200
    lo, hi = ceildiv(W,n*D), (W+B)//(n*D)
    assert lo <= hi
    rejected = {'composite':0,'duplicate':0}
    while True:
        ell = rng.randrange(lo,hi+1)
        if not prime(ell):
            rejected['composite'] += 1
            continue
        if ell in ps:
            rejected['duplicate'] += 1
            continue
        hit = gcd(ell,n)
        if hit > 1:
            assert hit < n
            return {'factor':hit,'stage':'ell','rows':rows}
        break
    k = D*ell
    w = n*k
    assert W <= w <= W+B
    assert gcd(k,n)==1 and ell not in ps
    assert isqrt(w)**2 != w and w % 2 == 1
    return {'n':n,'D':D,'ps':ps,'D_divisors':ds,'ell':ell,'k':k,
            'w':w,'t':t,'W':W,'B':B,'rows':rows,'mesh_checks':checks,
            'ell_rejected':rejected,'ell_range':(lo,hi)}


def earliest_from_factors(w, ff):
    ds = divisors(ff)
    best = None
    pair = None
    counted = 0
    for d in ds:
        if d*d >= w:
            continue
        e = w//d
        assert d*e == w and (d+e)%2==0
        J = (d+e)//2
        counted += 1
        if best is None or J < best:
            best, pair = J, (d,e)
    return best,pair,counted,ds


def nearest_integer(q):
    return (2*q.numerator+q.denominator)//(2*q.denominator)


def check_full(label, nf, seed):
    n = prod(p**e for p,e in nf.items())
    assert n >= SMALL_BOUND and all(prime(p) and p>10**5 for p in nf)
    got = generate(n,seed)
    if 'factor' in got:
        return {'label':label,'n':str(n),'native_bits':n.bit_length(),
                'proper_exit':str(got['factor']),'stage':got['stage']}
    D,ps,ell,k,w,t = (got[x] for x in ('D','ps','ell','k','w','t'))
    kf = dict.fromkeys(ps+[ell],1)
    assert prod(kf) == k and len(kf)==len(ps)+1
    wf = dict(nf)
    wf.update(kf)
    assert prod(p**e for p,e in wf.items())==w
    squarefree_native = all(e==1 for e in nf.values())
    assert all(e==1 for e in wf.values()) == squarefree_native
    J,pair,counted,wd = earliest_from_factors(w,wf)
    assert J <= t and J*J < 2*w
    gap = isqrt(J*J-w)
    assert gap*gap == J*J-w and pair==(J-gap,J+gap)
    factor = gcd(pair[0],n)
    assert 1 < factor < n
    # Independent product decomposition, using only the supplied two factor lists.
    kd = divisors(kf)
    nd = divisors(nf)
    mini = None
    representations = 0
    for u in kd:
        for v in nd:
            d = u*v
            if d*d < w:
                z = (d+w//d)//2
                mini = z if mini is None else min(mini,z)
                representations += 1
    assert mini == J and representations == counted
    p = min(nf)
    # x=p sqrt(k/n), and 25/26 <= b/x <= 1.
    witness = [b for b in got['D_divisors']
               if b*b*n <= p*p*k and 26**2*b*b*n >= 25**2*p*p*k]
    assert witness
    b = max(witness)
    d,e = (n//p)*b, p*(k//b)
    assert d*e==w and (d+e)//2 <= t and 1<gcd(d,n)<n
    # This uses the known oracle value only to test coarse receiver arithmetic.
    r = next_prime(100*(t+1)**2+1)
    while gcd(r,w)>1:
        r = next_prime(r+2)
    s = next_prime(r+2)
    while gcd(s,w)>1:
        s = next_prime(s+2)
    assert s-r <= r//(100*(t+1)) and r>2*t
    assert r*s > 2*s*t  # forces distinct primes to opposite operands at the minimum
    padded = min(min(r*d+s*(w//d),s*d+r*(w//d))//2
                 for d in wd if d*d<w)
    assert r*J <= padded <= s*J
    roundings=[]
    for sign in (-1,1):
        reading = Fraction(padded)+sign*Fraction(r,8)
        decoded = nearest_integer(reading/r)
        assert decoded==J
        z = isqrt(decoded*decoded-w)
        assert z*z==decoded*decoded-w
        hit = gcd(decoded-z,n)
        assert 1<hit<n and n%hit==0
        roundings.append(str(hit))
    return {'label':label,'n':str(n),'native_bits':n.bit_length(),
            'native_factorization':{str(p):e for p,e in sorted(nf.items())},
            'small_bound_passed':True,'squarefree_native':squarefree_native,
            'D':str(D),'D_bits':D.bit_length(),'dynamic_additions':len(got['rows']),
            'D_divisor_count':len(got['D_divisors']),'k_divisor_count':len(kd),
            'mesh_gap_checks':got['mesh_checks'],'steps':got['rows'],
            'ell':str(ell),'ell_range':list(map(str,got['ell_range'])),
            'ell_rejected':got['ell_rejected'],'w_bits':w.bit_length(),
            'known_factor_pairs_examined':counted,'J':str(J),
            'proper_gcd':str(factor),'proof_witness_b':str(b),
            'coarse_auxiliary_prime_bits':[r.bit_length(),s.bit_length()],
            'coarse_rounding_gcds':roundings}


def rejection_controls():
    r1=next_prime(ceildiv(D0//(2*A*A),2))
    assert r1<=D0//(2*A*A) and r1 not in BASE
    D1=D0*r1
    target=D1*r1
    n=isqrt(target**3)
    if n*n<target**3:n+=1
    n|=1
    while gcd(n,D1)>1:n+=2
    cap,ru,rc,R=bounds(n,D1)
    assert rc==r1 and rc<ru and D1*D1<A*A*n
    lo=ceildiv(R,2)
    composite=lo if lo%2==0 else lo+1
    assert composite<=R and not prime(composite)
    fresh=next_prime(lo)
    while fresh in BASE+(r1,) or gcd(fresh,n)>1:fresh=next_prime(fresh+2)
    assert fresh<=R
    out,hit,reject,_=select_prime(n,D1,list(BASE)+( [r1]),Random(1),
                                  [r1,composite,fresh])
    assert out==fresh and hit is None
    assert reject=={'composite':1,'duplicate':1}
    # Known prime in the second uncapped interval: detect, do not append.
    ru=D1//(2*A*A)
    native=next_prime(ceildiv(ru,2))
    q=next_prime((1<<256)+101)
    n2=native*q
    assert bounds(n2,D1)[3]==ru and native<=ru
    before=list(BASE)+[r1]
    out,hit,reject2,_=select_prime(n2,D1,before,Random(1),[native])
    assert hit==native and 1<hit<n2 and before==list(BASE)+[r1]
    return {'first_dynamic_prime':str(r1),'duplicate_native':str(n),
            'duplicate_R':str(R),'duplicate_rejections':reject,
            'fresh_after_rejections':str(fresh),'forced_proper_gcd':str(hit),
            'forced_gcd_input_bits':n2.bit_length(),
            'small_input_fallback':generate(101*103,0)=={'small_input':True}}


def main():
    assert D0==3710369067405
    base,covered,ratio=check_mesh(list(BASE))
    pp=lambda b,c:next_prime((1<<b)+c)
    specs=[('balanced_80',{pp(80,101):1,pp(80,10001):1}),
           ('unbalanced_96_128',{pp(96,101):1,pp(128,10001):1}),
           ('balanced_128',{pp(128,101):1,pp(128,10001):1}),
           ('unbalanced_192_256',{pp(192,101):1,pp(256,10001):1}),
           ('prime_cube_64',{pp(64,101):3}),
           ('square_times_prime_64_96',{pp(64,101):2,pp(96,10001):1}),
           ('two_prime_squares_64_80',{pp(64,101):2,pp(80,10001):2})]
    result={'protocol_sha256':sha256(Path('protocol.md').read_bytes()).hexdigest(),
            'base':{'D':str(D0),'A':A,'divisors':len(base),'central_divisors':covered,
                    'max_adjacent_ratio':str(ratio)},
            'rejection_controls':rejection_controls(),
            'fixtures':[check_full(name,f,2026121200+i) for i,(name,f) in enumerate(specs)]}
    full=[x for x in result['fixtures'] if 'proper_exit' not in x]
    steps=[y for x in full for y in x['steps']]
    assert full and any(y['capped'] for y in steps) and any(not y['capped'] for y in steps)
    result['summary']={'fixtures':len(specs),'full_fronts':len(full),
                       'proper_exits':len(specs)-len(full),
                       'capped_steps':sum(y['capped'] for y in steps),
                       'uncapped_steps':sum(not y['capped'] for y in steps),
                       'mesh_gap_checks':covered-1+sum(x['mesh_gap_checks'] for x in full),
                       'known_factor_pairs_examined':sum(x['known_factor_pairs_examined'] for x in full),
                       'coarse_rounding_cases':2*len(full)}
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=='__main__':main()
