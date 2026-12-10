"""Deterministic small-integer helpers for exploratory experiments."""
import math
import numpy as np


def prime_table(limit):
    if limit < 1:
        return np.zeros(max(limit+1, 0),dtype=bool)
    arr=np.ones(limit+1,dtype=bool); arr[:2]=False
    for p in range(2,math.isqrt(limit)+1):
        if arr[p]:arr[p*p::p]=False
    return arr


def window_primes(start,stop):
    if start<2 or stop<=start:raise ValueError('invalid range')
    arr=np.ones(stop-start,dtype=bool)
    for p in np.flatnonzero(prime_table(math.isqrt(stop-1))):
        first=max(int(p)*int(p),((start+int(p)-1)//int(p))*int(p))
        if first<stop:arr[first-start::int(p)]=False
    return np.flatnonzero(arr)+start


def empirical_p(observed,null,two_sided=False):
    null=np.asarray(null)
    if two_sided: observed=abs(observed); null=np.abs(null)
    return (1+int(np.sum(null>=observed)))/(len(null)+1)


def write_json(result,path):
    import json
    from pathlib import Path
    Path(path).parent.mkdir(parents=True,exist_ok=True)
    Path(path).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
