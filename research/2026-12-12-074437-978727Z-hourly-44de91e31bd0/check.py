"""Compare signed Gram approximations with direct transforms and explicit Fejer harmonics."""
import itertools
import json
from fractions import Fraction
from math import ceil, gcd, log, pi, prod
import numpy as np

pairs = [(11, 19), (13, 17)]
primes = pairs[0] + pairs[1]
P = 2 * prod(primes)
T, G, cutoff, r = 10, 32, 1, 3
bands = [(0, P), (0, 1), (1357, 19201), (P-73, P+409), (191, 191)]
shifts = [0, -7, P//2-13, prod(primes)-9, 2**141+1937, -(2**127+303), -2*prod(primes)+9]
signs = list(itertools.product((-1, 1), repeat=2))
subsets = list(itertools.product((0,1), repeat=2))
index = np.arange(P)
rho = [prod(Fraction(p-1,p) for p in pair) for pair in pairs]
total = prod(1+v for v in rho)
energy = float(total / (2*4**2))


def legendre(n,p):
    a = pow(n % p, (p-1)//2, p)
    return -1 if a == p-1 else a


def phase(num, den):
    return np.exp(2j*pi*((num % den)/den))


rows=[]
for pair in pairs:
    arr=np.ones(P)
    for p in pair:
        arr *= np.array([legendre(i,p) for i in range(p)])[index%p]
    rows.append(arr)
values={s:(index%2)/4*(1+s[0]*rows[0])*(1+s[1]*rows[1]) for s in signs}
spectra={s:np.fft.fft(v)/P for s,v in values.items()}


def active(subset):
    return [p for flag,pair in zip(subset,pairs) if flag for p in pair]


def char(subset,n):
    if n%2:
        return 0.
    return prod(1 if n%p==0 else -1/(p-1) for p in active(subset))


def geom(a, stop, d, m, h):
    n=max(0,ceil(Fraction(stop-a,d)))
    if n==0:
        return 0.
    step=h*d%m
    if step==0:
        val=n
    else:
        val=np.expm1(2j*pi*((n*step)%m)/m)/np.expm1(2j*pi*step/m)
    return phase(h*a,m)*val


def exact_sub(subset,lo,hi,h):
    ps=active(subset);m=prod(ps);phi=prod(p-1 for p in ps)
    acc=0j
    for parity in (0,1):
        a=ceil(Fraction(lo*m,P)-Fraction(parity*m,2))
        b=ceil(Fraction(hi*m,P)-Fraction(parity*m,2))
        for j in range(len(ps)+1):
            for tup in itertools.combinations(ps,j):
                d=prod(tup)
                acc+=(-1)**(j+((h*parity)%2))*geom(ceil(Fraction(a,d))*d,b,d,m,h)
    return acc/(2*phi)


def fejer_coef(lo,hi,j):
    if j==0:
        return (hi-lo)/P
    return (1-abs(j)/G)*(phase(-j*lo,P)-phase(-j*hi,P))/(2j*pi*j)


def candidates(h):
    out=set()
    for tup in itertools.combinations(primes,r):
        m=prod(tup)
        j=-h % m
        j+=ceil(Fraction(1-G-j,m))*m
        if j<G:
            out.add(j)
    assert out=={j for j in range(1-G,G) if sum((h+j)%p==0 for p in primes)>=r}
    return out


def gram(s1,s2,lo,hi,h,spec=spectra):
    k=np.arange(lo,hi)%P
    return sum(spec[s1][k]*np.conj(spec[s2][k])*phase((int(h)%P)*k,P))/energy


def row_weight(i,eta,nu):
    return rho[i]*eta[i]*nu[i]


def weight(subset,eta,nu):
    return float(prod(row_weight(i,eta,nu) for i,f in enumerate(subset) if f)/total)


def all_high(n,eta,nu):
    full=prod(1+float(row_weight(i,eta,nu))*prod(1 if n%p==0 else -1/(p-1) for p in ps)
              for i,ps in enumerate(pairs))/float(total) if n%2==0 else 0.
    small=sum(weight(s,eta,nu)*char(s,n) for s in subsets if sum(s)<=cutoff)
    return full-small


big=(1,1);eta=(1,1)
seen={};counts={'gram':0,'high_conditional':0,'affine':0}
lists={str(h):sorted(candidates(h)) for h in shifts}
assert any(h+j==0 for h in shifts for j in candidates(h))
assert any(h+j<0 for h in shifts for j in candidates(h))
assert any(any((h+j)%2==0 and abs(char(big,h+j))>0 for j in set(range(1-G,G))-candidates(h)) for h in shifts)
for h in shifts:
    J=candidates(h)
    for lo,hi in bands:
        coeff={j:fejer_coef(lo,hi,j) for j in range(1-G,G)}
        full=sum(v*char(big,h+j) for j,v in coeff.items())
        kept=sum(coeff[j]*char(big,h+j) for j in J)
        truth_hi=exact_sub(big,lo,hi,h)
        smooth_bound=(.5+log(G))/G+2*(4/(T-1)**2)**2
        tail_bound=sum(abs(v) for v in coeff.values())*(T-1)**(-(2*sum(big)-r+1))
        for name,v in [('smoothing',abs(full-truth_hi)),('omission',abs(kept-full)),
                       ('smoothing_bound',smooth_bound),('omission_bound',tail_bound)]:
            seen[name]=max(seen.get(name,0),float(v))
        assert abs(full-truth_hi)<=smooth_bound+1e-11
        assert abs(kept-full)<=tail_bound+1e-11
        counts['high_conditional']+=1
        for nu in signs:
            exact=sum(weight(s,eta,nu)*exact_sub(s,lo,hi,h) for s in subsets)
            small=sum(weight(s,eta,nu)*exact_sub(s,lo,hi,h) for s in subsets if sum(s)<=cutoff)
            approx=small+sum(coeff[j]*all_high(h+j,eta,nu) for j in J)
            truth=gram(eta,nu,lo,hi,h)
            err=abs(approx-truth);budget=abs(weight(big,eta,nu))*(smooth_bound+tail_bound)
            assert abs(exact-truth)<1e-10 and err<budget+1e-10
            for name,v in [('FFT_vs_exact',abs(exact-truth)),('FFT_vs_approx',err),
                           ('largest_total_budget',budget),('error_divided_by_budget',err/budget)]:
                seen[name]=max(seen.get(name,0),float(v))
            counts['gram']+=1

eta=(1,1);nu=(-1,1)
for a,b,c,d in [(3,7,5,-12),(-1,2**101+11,37,-2**89+7),(1,0,1,0)]:
    assert gcd(a*c,P)==1
    left=tuple(e*prod(legendre(a,p) for p in ps) for e,ps in zip(eta,pairs))
    right=tuple(e*prod(legendre(c,p) for p in ps) for e,ps in zip(nu,pairs))
    h=(pow(a,-1,P)*b-pow(c,-1,P)*d)%P
    A=np.fft.fft(values[eta][((a%P)*index+b%P)%P])/P
    B=np.fft.fft(values[nu][((c%P)*index+d%P)%P])/P
    for lo,hi in bands:
        k=np.arange(lo,hi)%P
        truth=sum(A[k]*np.conj(B[k]))/energy
        err=abs(gram(left,right,lo,hi,h)-truth)
        assert err<1e-10
        seen['affine_identity']=max(seen.get('affine_identity',0),float(err))
        counts['affine']+=1
print(json.dumps(dict(period=P, counts=counts, maxima=seen, resonance_lists=lists),
                 sort_keys=True,indent=2))
