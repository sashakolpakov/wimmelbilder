#!/usr/bin/env python3
"""Finite signed spatial sampler; full FFT is an explicit oracle-labelled audit."""
import argparse
import json
import math
import random
import time
import numpy as np
from quadratic_residue_correlation import jacobi
from distributed_gcd_sampling import prime


def sample(n,d,rng):
    if n<3 or jacobi(d,n)!=-1:
        raise ValueError('N must be odd and Jacobi(d,N)=-1')
    if rng.randrange(2):
        x=rng.randrange(n)
        b=rng.randrange(2)
        return (pow(x,2,n)*(d if b else 1))%n,2
    return rng.randrange(n),-2


def audit(p,q,d,samples=20000,seed=42):
    if not prime(p) or not prime(q) or p==q or p==2 or q==2:
        raise ValueError('distinct odd primes required')
    n=p*q
    if n>100000 or samples<1 or jacobi(d,n)!=-1:
        raise ValueError('require N <=100000, positive samples and Jacobi(d,N)=-1')
    d%=n
    # p and q are known only in this finite validation; determine named prime.
    named=p if pow(d,(p-1)//2,p)==1 else q
    other=n//named
    started=time.perf_counter()
    r=np.arange(n,dtype=np.int64)
    sq=(r*r)%n
    positives=np.bincount(sq,minlength=n)+np.bincount((sq*d)%n,minlength=n)
    positive_probability=positives/(2*n)
    signed_law=positive_probability-1/n
    spectrum=np.fft.fft(signed_law)
    nonzero=np.flatnonzero(np.abs(spectrum)>1e-8)
    expected_bins=np.arange(other,n,other)
    error=float(np.max(np.abs(np.abs(spectrum[expected_bins])-1/math.sqrt(named))))
    rng=random.Random(seed)
    estimate=0j
    direct_factor_hits=0
    for _ in range(samples):
        x,w=sample(n,d,rng)
        estimate+=w*complex(math.cos(-2*math.pi*other*x/n),math.sin(-2*math.pi*other*x/n))
        g=math.gcd(x,n)
        direct_factor_hits+=1<g<n
    estimate/=samples
    exact=spectrum[other]
    return {'N':n,'d':d,'named_prime_oracle':named,'other_prime_oracle':other,
            'samples':samples,'nonzero_bin_count':len(nonzero),
            'oracle_expected_nonzero_bin_count':named-1,
            'observed_support_matches_oracle':bool(np.array_equal(nonzero,expected_bins)),
            'max_peak_magnitude_error':error,'oracle_chosen_bin':other,
            'fft_at_oracle_bin':[float(exact.real),float(exact.imag)],
            'monte_carlo_at_oracle_bin':[estimate.real,estimate.imag],
            'direct_gcd_factor_hits':direct_factor_hits,
            'seconds_including_full_fft_and_all_sampling':time.perf_counter()-started,
            'warning':'full N-point FFT and oracle-selected frequency are evaluation only'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p',type=int,default=11)
    ap.add_argument('--q',type=int,default=13)
    ap.add_argument('--d',type=int,default=5)
    ap.add_argument('--samples',type=int,default=20000)
    ap.add_argument('--seed',type=int,default=42)
    args=ap.parse_args()
    try:
        print(json.dumps(audit(args.p,args.q,args.d,args.samples,args.seed),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__':main()
