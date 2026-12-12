"""Registered Fejer frequency-band controls, with call-specific errors."""
from collections import Counter
from fractions import Fraction
from math import gcd
import json, random
from flint import acb, arb, ctx, fmpz
from fejer import exact_envelope, kernel, draw

ctx.prec = 192
TOL = arb(2)**-120
NOISE = arb(1)/200
TAU = arb(1)/10


def units(n):
    return [acb(arb(2*t)/n).exp_pi_i() for t in range(n)]


def dft(values, phases):
    n = len(values)
    return [sum((x*phases[-i*h % n] for i, x in enumerate(values)), acb(0))/n
            for h in range(n)]


def triangle(n, length, h):
    s = min(h % n, -h % n)
    return arb(max(0,length-s))/length


def kernels(stats):
    for n in (15,35,45,77,105):
        phases = units(n)
        for length in range(1,(n+3)//4+1):
            K = [kernel(n,length,t) for t in range(n)]
            vals = dft(K,phases)
            cells, weights, den = exact_envelope(n,length)
            for h, v in enumerate(vals):
                assert abs(v-triangle(n,length,h)) < TOL
                stats["literal_triangle_coefficients"] += 1
            for (lo,hi,bound), w in zip(cells,weights):
                b = arb(bound.numerator)/bound.denominator
                for t in range(lo,hi+1):
                    assert K[t] <= b+TOL
                    proposal = Fraction(w,sum(weights)*(hi-lo+1))
                    expected_per_try = arb(proposal.numerator)/proposal.denominator*K[t]/b
                    assert abs(expected_per_try-K[t]*den/sum(weights)) < TOL
                    stats["envelope_site_identities"] += 1


def native_reference(n, phases):
    root = [t for t in range(n) if t*t % n == 1]
    values = [abs(sum((phases[t*x % n] for t in root),acb(0))).max(arb(1)).log()
              for x in range(n)]
    values[0] = arb(0)
    return values


def parts(a,b):
    if b-a == 1:
        return [(a,b)]
    mid = (a+b)//2
    return [(a,mid),(mid,b)]


def band(n,a,b,phases,values,spectrum,stats):
    c = (a+b-1)//2
    length = b-a
    assert 2*length < n
    weights = [kernel(n,length,t)/n for t in range(n)]
    coeff = [weights[t]*phases[c*t % n] for t in range(n)]
    energy = sum((abs(v)**2*triangle(n,length,h-c)**2
                  for h,v in enumerate(spectrum)),arb(0))
    odds = [arb(0),arb(0)]
    true = arb(0)
    for x in range(n):
        exact = sum((coef*values[(x-t)%n] for t,coef in enumerate(coeff)),acb(0))
        # The two adversaries get band, x and t, and may deliberately disagree on repeated sites.
        step = sum((coef*(1 if (3*x+5*t+a+length)%11 < 6 else -1)
                    for t,coef in enumerate(coeff)),acb(0))*NOISE
        true += abs(exact)**2/n
        odds[0] += abs(exact + step)**2/n
        odds[1] += abs(exact - step)**2/n
    assert abs(true - energy) < TOL
    rms = [o.sqrt() for o in odds]
    assert all(abs(r-true.sqrt())<=NOISE+TOL for r in rms)
    stats['adversarial_rms_estimates'] += 2
    return rms


def tree(n,profile,table,phases,spectrum,stats):
    live = sum((parts(*i) for i in parts(0,n)),[])
    leaves = []
    peak = 0
    while live:
        byres = [0]*n
        for a,b in live:
            c=(a+b-1)//2
            for h in range(n):
                byres[h] += int(min((h-c)%n,(c-h)%n)<b-a)
        peak = max(peak,max(byres))
        assert peak <= 6
        nxt=[]
        for a,b in live:
            value=band(n,a,b,phases,table,spectrum,stats)[profile]
            threshold=TAU*3/8
            assert value>threshold or value<threshold
            if value>threshold:
                if b==a+1:
                    leaves.append(a)
                else:
                    nxt.extend(parts(a,b))
        live=nxt
    heavy=[i for i,v in enumerate(spectrum) if abs(v)>=TAU]
    assert set(heavy)<=set(leaves)
    primes=[int(r)**e for r,e in fmpz(n).factor()]
    native=[(2*pow(n//d,-1,d)*(n//d))%n for d in primes]
    assert any(abs(spectrum[i]) >= TAU for i in native)
    found=sorted({gcd(i,n) for i in leaves if 1<gcd(i,n)<n})
    assert found
    return dict(n=n,adversary=profile,max_overlap=peak,leaves=len(leaves),
                heavy=len(heavy),factors=found,native_above_threshold=sum(abs(spectrum[h])>=TAU for h in native))


def guards():
    def guarded(n,x,known):
        g=gcd(n,x)
        return ('zero',0) if g==n else ('factor',g) if g>1 else ('reading',known[x%n])
    records=[]
    for n in (35,45,77,105):
        known=native_reference(n,units(n))
        counts=Counter()
        for x in range(n):
            kind,value=guarded(n,x,known)
            if kind=='factor':
                assert 1<value<n and n%value==0
            counts[kind]+=1
        records.append(dict(n=n,**counts))
    return records


def draws():
    rng=random.Random(202612122347)
    rows=[]
    for n, length in [(n,l) for n in (15,77,1001) for l in (1,2,n//4)]+[((1<<127)-1,l) for l in (1,1<<31,1<<63)]:
        envelope=exact_envelope(n,length)
        sample=[draw(n,length,envelope,rng) for i in range(32)]
        assert all(0 <= t < n and a>0 for t,a in sample)
        rows.append(dict(n=n,L=length,draws=32,proposals=sum(a for _,a in sample),
                         zero_sites=sum(t==0 for t,_ in sample),sum_mod_n=sum(t for t,_ in sample)%n))
    return rows


def sharp():
    rows=[]
    for n in (63,255,1023):
        width=2*(n//12)+1
        norms=[]
        for j in range(n):
            if j:
                d=(arb(width*j)/n).sin_pi()/(arb(j)/n).sin_pi()
            else:
                d=arb(width)
            norms.append(abs(d))
        amp=sum(norms,arb(0))/n
        assert amp>arb(1)
        rows.append(dict(n=n,width=width,sharp_amplification_floor_million=int((amp*10**6).floor().unique_fmpz()),
                         fejer_amplification=1))
    return rows


if __name__=='__main__':
    stats=Counter()
    kernels(stats)
    trees=[]
    for n in (35,45,77,105):
        phases=units(n)
        vals=native_reference(n,phases)
        spectrum=dft(vals,phases)
        for j in (0,1):
            trees.append(tree(n,j,vals,phases,spectrum,stats))
    out=dict(counts=stats,trees=trees,query_guards=guards(),draws=draws(),sharp=sharp())
    print(json.dumps(out,indent=2,sort_keys=True))
