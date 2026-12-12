"""Independent physical Dirichlet-kernel, normalized Fourier, and rare-atom checks."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from math import gcd, isqrt, prod
from pathlib import Path
import json
import numpy as np


@lru_cache(None)
def factors(n):
    out = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            count = 0
            while n % p == 0:
                n //= p
                count += 1
            out.append((p, count))
        p = 3 if p == 2 else p+2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def phi_ratio(n):
    return prod((F(p-1,p) for p,e in factors(n)), start=F(1))


def symbol(a, x):
    a %= x
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if x % 8 in (3,5):
                sign = -sign
        if x % 4 == a % 4 == 3:
            sign = -sign
        a, x = x % a, a
    return sign if x == 1 else 0


def prime_pool(Q):
    return [p for p in range(Q+1,2*Q) if factors(p) == ((p,1),)]


def progression(N, J, s, alpha):
    modulus = 8 if alpha is None else 8*N
    first = (1 if alpha is None else alpha) * pow(s, -1, modulus) % modulus
    length = J*N if alpha is None else J
    return first, modulus, length


def baseline(y):
    return sum((phi_ratio(a) for a in range(1,isqrt(y)+1,2)),F(0))


def complete_native(N, alpha, y):
    total = F(0)
    for x in range(1,y+1,2):
        val = F(1)
        for prime, exponent in factors(x):
            if N % prime == 0:
                val *= symbol(alpha,prime)**(exponent % 2)
            elif exponent%2:
                val = 0
            else:
                val *= F(prime-1,prime)
        total += val
    return total


def exact_law(N,J,alpha):
    Q=8*N
    X=isqrt(N)
    primes=prime_pool(Q)
    sums=[0]*(X+1)
    square_count=multiple_count=total=0
    dc1=dc2=F(0)
    marginal=[]
    for s in primes:
        start,step,length=progression(N,J,s,alpha)
        marginal.append(length)
        total+=length
        zero = (-start * pow(step,-1,s))%s
        multiple_count += (length-1-zero)//s+1 if zero<length else 0
        max_k=isqrt((J*Q)//s)
        for k in range(1,max_k+1,2):
            R=s*k*k
            if R%step!=start:
                continue
            assert R==start+step*((R-start)//step) and 0< R<=J*Q
            square_count += 1
            dc=phi_ratio(s*k)/2
            dc1 += dc
            dc2 += dc*dc
        for x in range(1,X+1,2):
            # The step need not be a unit at native primes; x periods always suffice.
            cyc=[symbol(s*(start+step*j),x) for j in range(x)]
            stop,rem=divmod(length,x)
            sums[x] += stop*sum(cyc)+sum(cyc[:rem])
    assert len(set(marginal))==1 and total==len(primes)*marginal[0]
    return {"sums":[F(sum(sums[:y+1]),total) for y in range(1,X+1)],
            "pairs":total, "primes":len(primes),"per_prime":marginal[0],
            "square_count":square_count, "multiple_count":multiple_count,
            "dc_mean":dc1/total, "dc_second_at_X":X*X*dc2/total}


@lru_cache(None)
def local_symbol(p):
    table=np.full(p,-1,dtype=np.int8)
    table[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    table[0]=0
    return table


def spectral_draw(H, X, Ds):
    assert H%8==1
    ff=factors(H)
    P=2*prod(p for p,e in ff)
    xx=np.arange(P,dtype=np.int64)
    w=(xx%2).astype(np.int8)
    for p,e in ff:
        w *= local_symbol(p)[xx%p] if e%2 else (xx%p!=0)
    wh=np.fft.rfft(w)/P
    expected_dc=phi_ratio(isqrt(H))/2 if isqrt(H)**2==H else F(0)
    maxerr=abs(wh[0]-float(expected_dc))
    full=np.cumsum([symbol(H,x) if x%2 else 0 for x in range(1,X+1)])
    assert np.array_equal(full,np.cumsum(w[1:X+1]))
    low=[];high=[]
    for den in Ds:
        K=P//den
        assert K>=1
        k=np.arange(1,K+1,dtype=np.int64)
        li=np.cumsum([np.real(np.sum(wh[k]*np.exp(2j*np.pi*((k*x)%P)/P))) for x in range(1,X+1)])
        # Real symmetric off-DC kernel on the physical circle; computed without FFT.
        count=P-2*K-1
        dist=np.minimum(xx,P-xx)
        ker=np.empty(P,dtype=float)
        ker[0]=count/P
        dd=dist[1:]
        ker[1:]=((1-2*(dd%2))*np.sin(np.pi*((count*dd)%(2*P))/P)
                 /(P*np.sin(np.pi*dd/P)))
        hi=np.cumsum([np.dot(w,np.roll(ker,x)) for x in range(1,X+1)])
        err=max(abs(full-2*li-hi-float(expected_dc)*np.arange(1,X+1)))
        maxerr=max(maxerr,err)
        low.append(li);high.append(hi)
    return np.array(low),np.array(high),float(maxerr)


def spectral_fixture(N,J,alphas,Ds):
    Q=8*N; X=isqrt(N);primes=prime_pool(Q)
    out={}; data={}; errors=[]; signs=Counter()
    for alpha in alphas:
        law=exact_law(N,J,alpha)
        L,H=np.zeros((len(Ds),X)),np.zeros((len(Ds),X))
        sq=0; raw=[0]*X;maxerr=0
        for s in primes:
            start,step,length=progression(N,J,s,alpha)
            for j in range(length):
                numerator=s*(start+step*j)
                if isqrt(numerator)**2==numerator:
                    sq+=1
                for y in range(1,X+1):
                    raw[y-1]+=sum(symbol(numerator,k) for k in range(1,y+1,2))
                lo,hi,err=spectral_draw(numerator,X,Ds)
                signs["positive"]+=int(np.sum(lo>1e-10))
                signs["negative"]+=int(np.sum(lo< -1e-10))
                signs["within_1e-10_of_zero"]+=int(np.sum(abs(lo)<=1e-10))
                L+=lo;H+=hi;maxerr=max(maxerr,err)
        pairs=law["pairs"]
        assert sq==law["square_count"] and [F(v,pairs) for v in raw]==law["sums"]
        L/=pairs;H/=pairs
        dc=float(law["dc_mean"])*np.arange(1,X+1)
        data[alpha]=(L,H,dc)
        ideal=[baseline(y) if alpha is None else complete_native(N,alpha,y) for y in range(1,X+1)]
        errors.append(maxerr)
        assert maxerr<1e-8
        record={"pairs":pairs, "primes":law["primes"],"per_prime":law["per_prime"],
                "square_count":sq,"multiple_count":law["multiple_count"],
                "physical_mean":list(map(str,law["sums"])), "ideal_mean":list(map(str,ideal)),
                "dc_mean":str(law["dc_mean"]),"dc_second_at_X":str(law["dc_second_at_X"]),
                "max_draw_reconstruction_error":maxerr,"low_means_by_D":{str(d):l.tolist() for d,l in zip(Ds,L)}}
        assert law["dc_second_at_X"]<=F(X*X,4)*(F(1,Q)+F(1,J))
        if alpha is None:
            estimates=(np.array([float(baseline(y)) for y in range(1,X+1)])-dc-H)/2
            bias=np.array([float((b-a)/2) for b,a in zip(ideal,law["sums"])])
            assert np.max(abs(estimates-L-bias))<1e-8
            record["max_free_reconstruction_error"]=float(np.max(abs(estimates-L)))
            assert max(abs(x) for x in bias)<=X*(X+1)/(2*J*N)
        out[str(alpha) if alpha is not None else "free"]=record
    pair_errors={}
    for i in range(0,len([a for a in alphas if a is not None]),2):
        a,ap=[v for v in alphas if v is not None][i:i+2]
        assert ap%N==(4*a)%N
        l0,h0,c0=data[a];l1,h1,c1=data[ap]
        est=-((h0-h1)+(c0-c1))/2
        phys0=exact_law(N,J,a)["sums"];phys1=exact_law(N,J,ap)["sums"]
        bias=np.array([float((v-u)/2) for u,v in zip(phys0,phys1)])
        assert np.max(abs(est-(l0-l1)-bias))<1e-8
        assert np.max(abs(bias))<=X*(X+1)/J
        pair_errors[f"{a}-{ap}"]={"signed_differences_by_D":{str(d):l.tolist() for d,l in zip(Ds,l0-l1)},
            "max_reconstruction_error":float(np.max(abs(est-(l0-l1)))),
            "exact_physical_bias_over_two":list(map(str,[(v-u)/2 for u,v in zip(phys0,phys1)]))}
    return {"N":N,"J":J,"sources":out,"paired":pair_errors,"per_draw_low_signs":dict(signs),
            "max_per_draw_error":max(errors)}


def theorem_scale(N):
    Q=8*N; X=isqrt(N); eps=F(1,16);J=int(64*N/eps)
    ap=next(a for a in range(1,Q,8) if a%N==4%N)
    laws={a:exact_law(N,J,a) for a in (None,1,ap)}
    p=min(s for s,_ in factors(N))
    correct=[v-baseline(y) for y,v in enumerate(laws[1]["sums"],1)]
    assert all((c>F(1,2))==(y>=p) for y,c in enumerate(correct,1))
    results={}
    for a,law in laws.items():
        assert law["dc_second_at_X"]<=F(X*X,4)*(F(1,Q)+F(1,J))
        results["free" if a is None else str(a)]={k:str(v) if isinstance(v,F) else v for k,v in law.items() if k!="sums"}
    free=max(abs(baseline(y)-v)/2 for y,v in enumerate(laws[None]["sums"],1))
    pair=max(abs(v-u)/2 for v,u in zip(laws[1]["sums"],laws[ap]["sums"]))
    assert free<=F(X*(X+1),2*J*N) and pair<=F(X*(X+1),J)
    # Free supplier: baseline, DC, high each eps/4. Paired supplier: four term estimates at eps/4.
    ef=free+3*eps/8;ep=pair+eps/2
    assert ef<eps and ep<eps
    return {"N":N,"J":J,"epsilon":"1/16","mean_controls":results,
            "true_free_bias":str(free),"true_pair_bias":str(pair),
            "guaranteed_free_error_with_declared_term_allowances":str(ef),
            "guaranteed_pair_error_with_declared_term_allowances":str(ep),
            "corrected_identity_prefix":list(map(str,correct))}


def main():
    result={"protocol_sha256":sha256(Path(__file__).with_name("protocol.md").read_bytes()).hexdigest(),
            "spectral":[spectral_fixture(9,4,[None,1,49,17,41],[4,7,11,17]),
                        spectral_fixture(25,2,[1,129],[4,11])],
            "theorem_scale":[theorem_scale(25),theorem_scale(77)]}
    print(json.dumps(result,indent=2,sort_keys=True))


if __name__=="__main__":
    main()
