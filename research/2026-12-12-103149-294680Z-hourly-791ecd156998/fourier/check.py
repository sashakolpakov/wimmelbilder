"""Verify conditional sampling, addressed scores, and signed Fourier identities."""
import cmath
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import gcd, tau


def center(n, p, q, a, b):
    return (a + p * ((b-a) * pow(p,-1,q) % q)) % n


def score(n, z, t, a, b):
    gt, ga, gb = (gcd(w,n) for w in (t,z-a,z-b))
    proper = next((d for d in (gt,ga,gb) if 1 < d < n), None)
    if proper:
        p,q = sorted((proper,n//proper))
        return (int(gt%p!=0)+int(ga%p==0)) * (int(gt%q!=0)+int(gb%q==0))
    return (int(gt==1)+int(ga==n)) * (int(gt==1)+int(gb==n))


def check(p,q):
    n = p*q
    axis = list(product((0,1),repeat=2))
    roots = [cmath.exp(1j*tau*i/n) for i in range(n)]
    bands = [list(range(n)), list(range(4)), [n-2,n-1,0,1], [2]]
    record = dict(n=n, conditional_histograms=0, pointwise_score_tests=0,
                  addressed_band_tests=0, contrast_tests=0)
    values = {}
    for a,b in axis:
        c = center(n,p,q,a,b)
        counts = Counter()
        for x in range(n):
            raw = Counter((c+x*y)%n for y in range(n))
            g = gcd(x,n)
            if g==1:
                expected = {z:1 for z in range(n)}
            elif g==n:
                expected = {c:n}
            else:
                residue = a if g==p else b
                expected = {z:g for z in range(residue%g,n,g)}
            assert raw==expected
            counts.update(raw)
            record['conditional_histograms'] += 1
        densities = [Fraction(sum(score(n,z,t,a,b) for t in range(n)), n) for z in range(n)]
        assert all(densities[z]==Fraction(counts[z],n) for z in range(n))
        record['pointwise_score_tests'] += n
        for j,band in enumerate(bands):
            for anchor in (0,1,n-2):
                m = len(band)
                def distance(z):
                    u=(z-anchor)%n
                    return min(u,n-u)
                def weight(z):
                    d=distance(z)
                    return m if d==0 else min(m,Fraction(n,1<<(d.bit_length()-1)))
                normalization = sum(weight(z) for z in range(n))/n
                kernels = [sum(roots[(k*(z-anchor))%n] for k in band) for z in range(n)]
                assert all(abs(kernels[z])<=float(weight(z))+1e-10 for z in range(n))
                proposal_mean=sum(float(weight(z)/(n*normalization)) *
                                  float(normalization*densities[z]/weight(z)) * kernels[z]
                                  for z in range(n))
                physical=sum(float(Fraction(counts[z],n*n))*kernels[z] for z in range(n))
                formula=sum(gcd(k,n)/n*roots[(k*(c-anchor))%n] for k in band)
                assert abs(physical-formula)<1e-9 and abs(physical-proposal_mean)<1e-9
                values[a,b,j,anchor]=formula
                record['addressed_band_tests']+=1
    for j,band in enumerate(bands):
        for anchor in (0,1,n-2):
            computed=predicted=0j
            for a,b in axis:
                sign=(-1)**(a+b)
                c=center(n,p,q,a,b)
                computed += sign*values[a,b,j,anchor]
                predicted += sign*sum(roots[(k*(c-anchor))%n] for k in band)/n
            assert abs(computed-predicted)<1e-9
            record['contrast_tests']+=1
    return record


if __name__=='__main__':
    print(json.dumps([check(p,q) for p,q in ((3,5),(5,7),(7,11))],sort_keys=True,indent=2))
