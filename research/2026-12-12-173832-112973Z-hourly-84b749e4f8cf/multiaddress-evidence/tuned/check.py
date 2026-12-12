from collections import Counter
from fractions import Fraction as F
from math import gcd
from random import Random
import json
from flint import acb, arb, ctx, fmpq, fmpz

SMALL=[(25,5),(35,5),(49,7),(77,7),(125,5),(143,11),(385,5)]

def prime_after(x):
    x+=1
    if x%2==0: x+=1
    while not fmpz(x).is_prime(): x+=2
    return x

def circle(k,c):
    sn,cs=arb.sin_cos_pi_fmpq(fmpq(2*(k%c),c))
    return acb(cs,sn)

def triangle(p,C,step):
    s=(p-1)//2; step%=C
    if step==0: return acb(1)
    den=1-circle(step,C)
    return ((1-circle((s-1)*step,C))/((s-1)*den))*((1-circle(s*step,C))/(s*den)).conjugate()

def nearest_t(C,j): return (C+(1<<(j-1)))//(1<<j)

def parameters(n,p):
    q=n//p; C=prime_after(n**3); b=(-C*pow(2,-1,n))%n; k=(C+2*b)//n
    assert gcd(b,n)==1 and 0<b<n and 0<k<C and k*n==C+2*b
    return q,C,b,k

def phase_index(C,p,b,k,t,W):
    r=2*pow(k,-1,C)*t%C
    return b*pow(p,-1,C)*(r-2*W)%C

def hard_zero(C,p,b,k,t,W,lo,j):
    phase=F(phase_index(C,p,b,k,t,W),C)
    delta=(phase-F(lo,1<<j)+F(1,2))%1-F(1,2)
    return -F(1,4)<=delta<F(1,4)

def jitter(rng,p):
    s=(p-1)//2
    return rng.randrange(s-1)-rng.randrange(s)

def hard_decode(n,p,C,b,k,rng,shared=None,repeats=1):
    lo=1
    for j in range(2,n.bit_length()+1):
        t=nearest_t(C,j)
        zeros=sum(hard_zero(C,p,b,k,t,shared if shared is not None else jitter(rng,p),lo,j) for _ in range(repeats))
        if zeros<=repeats//2: lo+=1<<(j-1)
    return lo

def bernoulli(rng, probability):
    bits=64; z=rng.getrandbits(bits)
    while True:
        ctx.prec=max(ctx.prec,bits+160)
        prob=probability()
        low=arb(fmpq(z,1<<bits)); high=arb(fmpq(z+1,1<<bits))
        if high<prob: return 1
        if low>prob: return 0
        z=2*z+rng.getrandbits(1); bits+=1

def soft_decode(n,p,C,b,k,rng,repeats=512):
    lo=1; cache={}
    for j in range(2,n.bit_length()+1):
        t=nearest_t(C,j); means=[]
        for sine in (False,True):
            total=0
            for _ in range(repeats):
                W=jitter(rng,p); key=(t,W,sine)
                def probability():
                    # Cached values are used at the initial precision; rare deeper comparisons recompute.
                    if key not in cache or ctx.prec>512:
                        value=circle(phase_index(C,p,b,k,t,W),C)
                        cache[key]=(1+(value.imag if sine else value.real))/2
                    return cache[key]
                total+=2*bernoulli(rng,probability)-1
            means.append(F(total,repeats))
        direction=circle(lo,1<<j)
        projection=arb(fmpq(means[0].numerator,means[0].denominator))*direction.real+arb(fmpq(means[1].numerator,means[1].denominator))*direction.imag
        if projection<0: lo+=1<<(j-1)
        elif not projection>0: return None
    return lo

ctx.prec=512
small=[]; endpoint_failures=[]; exponent_checks=0; characteristic_checks=0; hard_probability_checks=0
for n,p in SMALL:
    q,C,b,k=parameters(n,p); s=(p-1)//2; lam=F(C+2*b,C)
    weights=Counter(I-J for I in range(s-1) for J in range(s)); total=s*(s-1)
    central=sum(count for W,count in weights.items() if abs(W)<=s//2)
    assert 4*central>3*total
    guard=F(q,2*C)+lam*(s//2)/p
    assert guard<F(1,4)
    phi=triangle(p,C,-k*q)
    assert abs(phi)>4/(arb.pi()**2)
    rotated=phi/circle(C+2*b,2*p*C)
    assert rotated.imag.contains(0) and rotated.real>0
    ts=sorted({0,1,2,3,C//4,C//2}|{nearest_t(C,j) for j in range(2,n.bit_length()+1)})
    for t in ts:
        direct=acb(0)
        for W,count in weights.items():
            idx=phase_index(C,p,b,k,t,W)
            assert (idx-q*t+k*q*W)%C==0
            direct+=count*circle(idx,C); exponent_checks+=1
        direct/=total
        analytic=circle(q*t,C)*phi
        assert (direct-analytic).real.contains(0) and (direct-analytic).imag.contains(0)
        characteristic_checks+=1
    minimum=F(1)
    for j in range(2,n.bit_length()+1):
        lo=q% (1<<(j-1)); truth=(q>>(j-1))&1; t=nearest_t(C,j)
        good=0
        for W,count in weights.items():
            okay=(not hard_zero(C,p,b,k,t,W,lo,j))==bool(truth)
            if okay: good+=count
            elif len(endpoint_failures)<8:
                endpoint_failures.append(dict(n=n,p=p,C=C,j=j,W=W,true_bit=truth))
            if abs(W)<=s//2: assert okay
        probability=F(good,total); assert probability>F(3,4)
        minimum=min(minimum,probability); hard_probability_checks+=1
    trials=[]
    for seed in [17,29,43]:
        soft=soft_decode(n,p,C,b,k,Random(seed))
        W=jitter(Random(seed),p)
        shared=hard_decode(n,p,C,b,k,Random(seed),shared=W)
        independent=hard_decode(n,p,C,b,k,Random(seed),repeats=65)
        trials.append(dict(seed=seed,soft_recovered=soft,soft_success=soft==q,shared_W=W,
                           shared_central=abs(W)<=s//2,shared_recovered=shared,shared_success=shared==q,
                           fresh_majority_recovered=independent,fresh_majority_success=independent==q))
    small.append(dict(n=n,p=p,C=C,b=b,k=k,central_mass=str(F(central,total)),
                      worst_correct_prefix_hard_success=str(minimum),central_guard=str(guard),trials=trials))

p=664613997892457936451903530140184963
q=996920996838686904677855295210326351
n=p*q
q,C,b,k=parameters(n,p); s=(p-1)//2; ctx.prec=4*C.bit_length()+256
phi=triangle(p,C,-k*q)
assert abs(phi)>4/(arb.pi()**2)
rotated=phi/circle(C+2*b,2*p*C)
assert rotated.imag.contains(0) and rotated.real>0
guard=F(q,2*C)+F(C+2*b,C)*(s//2)/p
assert guard<F(1,4)
lo=1; certified_steps=0
for j in range(2,n.bit_length()+1):
    t=nearest_t(C,j); mu=circle(q*t,C)*phi
    projection=(mu*circle(-lo,1<<j)).real
    if projection<0: lo+=1<<(j-1)
    else: assert projection>0
    assert lo==q%(1<<j)
    certified_steps+=1
assert lo==q
large_trials=[]
for seed in range(1000,1016):
    W=jitter(Random(seed),p)
    recovered=hard_decode(n,p,C,b,k,Random(seed),shared=W)
    central=abs(W)<=s//2
    if central: assert recovered==q
    large_trials.append(dict(seed=seed,W=str(W),central=central,success=recovered==q,recovered=str(recovered)))
fresh=hard_decode(n,p,C,b,k,Random(20261212),repeats=129)
large=dict(native_bits=n.bit_length(),C=str(C),pad_bits=C.bit_length(),b=str(b),k=str(k),
           k_bits=k.bit_length(),characteristic_amplitude_lower_bound='4/pi^2',
           phase_certified=True,central_guard=str(guard),certified_soft_steps=certified_steps,
           certified_soft_recovered=str(lo),shared_paths=large_trials,
           fresh_majority_recovered=str(fresh),fresh_majority_success=fresh==q)
assert endpoint_failures
print(json.dumps(dict(scope='Known-prime forward grading and receiver tests; no unfactored supplier',
      exact_exponent_checks=exponent_checks,certified_characteristic_checks=characteristic_checks,
      hard_probability_checks=hard_probability_checks,small=small,
      deterministic_hard_counterexamples=endpoint_failures,large=large),indent=2,sort_keys=True))
