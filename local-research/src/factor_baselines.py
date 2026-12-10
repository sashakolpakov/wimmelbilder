#!/usr/bin/env python3
"""Bounded reproducible randomized baselines for experimental comparison."""
import math
import random
import time


def random_gcd(n,seed,max_samples):
    if n<4 or max_samples<1:
        raise ValueError('N >= 4 and positive cap required')
    rng=random.Random(seed)
    t=time.perf_counter()
    for i in range(1,max_samples+1):
        x=rng.randrange(1,n)
        g=math.gcd(x,n)
        if 1<g<n:
            return {'factor':g,'samples':i,'gcd_calls':i,'seconds':time.perf_counter()-t,'exit':'factor'}
    return {'factor':None,'samples':max_samples,'gcd_calls':max_samples,'seconds':time.perf_counter()-t,'exit':'cap'}


def rho_floyd(n,seed,max_steps,max_restarts=32):
    if n<4 or max_steps<1 or max_restarts<1:
        raise ValueError('N >= 4 and positive caps required')
    t=time.perf_counter()
    if n%2==0:
        return {'factor':2,'steps':0,'gcd_calls':0,'modular_multiplications':0,'restarts':0,'exit':'factor','seconds':time.perf_counter()-t}
    rng=random.Random(seed)
    steps=gcd_calls=mult=0
    for restart in range(max_restarts):
        x=rng.randrange(1,n); y=x; c=rng.randrange(1,n)
        while steps<max_steps:
            x=(x*x+c)%n
            y=(y*y+c)%n
            y=(y*y+c)%n
            steps+=1; mult+=3; gcd_calls+=1
            g=math.gcd(abs(x-y),n)
            if 1<g<n:
                return {'factor':g,'steps':steps,'gcd_calls':gcd_calls,'modular_multiplications':mult,
                        'restarts':restart,'exit':'factor','seconds':time.perf_counter()-t}
            if g==n: break
        if steps>=max_steps: break
    return {'factor':None,'steps':steps,'gcd_calls':gcd_calls,'modular_multiplications':mult,
            'restarts':restart+1,'exit':'cap','seconds':time.perf_counter()-t}
