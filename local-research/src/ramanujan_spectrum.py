#!/usr/bin/env python3
"""Exact small semiprime Ramanujan spectrum versus numerical FFT."""
import argparse
import json
import math
import time
import numpy as np
from distributed_gcd_sampling import prime


def oracle_value(p,q,k):
    if k % p==0 and k % q==0: return (p-1)*(q-1)
    if k % p==0: return -(p-1)
    if k % q==0: return -(q-1)
    return 1


def analyze(p,q,top=10):
    if not prime(p) or not prime(q) or p==q or p==2 or q==2:
        raise ValueError('distinct odd primes required')
    n=p*q
    if n>100000 or top<1:
        raise ValueError('N <= 100000 and top >= 1 required')
    start=time.perf_counter()
    signal=(np.gcd(np.arange(n,dtype=np.int64),n)==1).astype(np.float64)
    values=np.fft.fft(signal)
    elapsed=time.perf_counter()-start
    # Oracle comparison is evaluation only, not public-input peak finding.
    expected=np.array([oracle_value(p,q,k) for k in range(n)],dtype=np.float64)
    error=float(np.max(np.abs(values-expected)))
    # Sort by magnitude, deterministic ties by bin index.
    indices=np.arange(1,n)
    indices=indices[np.argsort(-np.abs(values[1:]),kind='stable')]
    peaks=[]
    for k in indices[:top]:
        g=math.gcd(int(k),n)
        peaks.append({'bin':int(k),'fft_real':float(values[k].real),
                      'fft_imag':float(values[k].imag),'gcd_bin_N':g,
                      'factor':g if 1<g<n else None})
    return {'N':n,'samples':n,'elapsed_signal_fft_seconds':elapsed,
            'max_absolute_fft_error_against_factor_oracle':error,
            'top_nonzero_peaks':peaks,
            'warning':'full FFT needs N input points; oracle checks know factors'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--p',type=int,default=101)
    ap.add_argument('--q',type=int,default=113)
    ap.add_argument('--top',type=int,default=10)
    args=ap.parse_args()
    try:
        print(json.dumps(analyze(args.p,args.q,args.top),indent=2))
    except ValueError as exc:
        ap.error(str(exc))


if __name__=='__main__': main()
