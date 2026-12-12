#!/usr/bin/env python3
"""List primitive a^2-kappa*N*b^2=C*d^2, 1<=d<=D, from supplied roots.

Caller promises odd squarefree C coprime to odd nonsquare N. No native
factorization or native square root is used. For kappa=1, B is the explicit
coordinate bit-height: |a|,|b|<=2**B. Work is polynomial in numerical B.
"""
import argparse
from fractions import Fraction as F
from math import gcd, isqrt
import json


class CandidateLimit(RuntimeError):
    pass


def floor_sqrt(x):
    """Floor square root of a nonnegative rational, without floats."""
    return isqrt(x.numerator // x.denominator)


def dot(u, v, metric):
    aa, ab, bb = metric
    return aa*u[0]*v[0] + ab*(u[0]*v[1]+u[1]*v[0]) + bb*u[1]*v[1]


def gauss_basis(basis, metric):
    u, w = map(tuple, basis)
    while True:
        if dot(w,w,metric) < dot(u,u,metric):
            u,w = w,u
        mu = dot(u,w,metric) / dot(u,u,metric)
        nearest = round(mu)  # exact Fraction rounding; either nearest tie is valid
        if nearest == 0:
            return u,w
        w = tuple(w[i]-nearest*u[i] for i in range(2))


def primitive_disk(basis, metric, radius2, stats, max_candidates=None):
    """Enumerate only O(1+area/covolume) tests, skipping central multiples."""
    u,w = gauss_basis(basis, metric)
    l2 = dot(u,u,metric)
    mu = dot(u,w,metric)/l2
    h2 = dot(w,w,metric)-mu*mu*l2
    assert h2 > 0
    jmax = floor_sqrt(F(radius2)/h2)
    for j in range(-jmax,jmax+1):
        if j == 0:
            indices = (-1,1) if l2 <= radius2 else ()
        else:
            rem = F(radius2)-j*j*h2
            shift = j*mu
            a,b = shift.numerator,shift.denominator
            k = floor_sqrt(rem*b*b/l2)
            lo,hi = -((k+a)//b),(k-a)//b
            indices = range(lo,hi+1)
        for i in indices:
            stats['candidate_tests'] += 1
            if max_candidates is not None and stats['candidate_tests'] > max_candidates:
                raise CandidateLimit('candidate limit exceeded; no complete list returned')
            p = (i*u[0]+j*w[0],i*u[1]+j*w[1])
            assert dot(p,p,metric) <= radius2
            if gcd(*p) == 1:
                yield p


def list_points(N, C, kappa, roots, D, B=None, max_candidates=None):
    """Return a JSON-compatible complete list and deterministic test counts."""
    if N <= 1 or N%2 == 0 or isqrt(N)**2 == N:
        raise ValueError('N must be odd, >1, and nonsquare')
    if C < 1 or C%2 == 0 or gcd(N,C) != 1 or D < 1:
        raise ValueError('C must be odd and coprime to N; D>=1')
    if kappa not in (-1,1):
        raise ValueError('kappa must be -1 or 1')
    if kappa == 1 and (B is None or B < 0):
        raise ValueError('real case requires a nonnegative integer B')
    roots = sorted(set(v%C for v in roots))
    if any((v*v-kappa*N)%C for v in roots):
        raise ValueError('an auxiliary root fails its congruence')
    stats = {'candidate_tests':0,'metric_disks':0,'accepted_before_dedup':0}
    points = set()
    if kappa == -1:
        metrics = [((F(1),F(0),F(N)),F(C*D*D))]
    else:
        # Larger exact embedding lies between 1 and 2**B*(1+sqrt(N)).
        # J is a safely oversized final dyadic level, with explicit bit cost.
        J = B+(2*N-1).bit_length()+2
        precision = B+J+5
        s = F(isqrt(N << (2*precision)),1 << precision)
        metrics = []
        for sign in (-1,1):
            for j in range(J+1):
                width_u = F(1 << (j+2))
                width_w = F(2*C*D*D,1 << j)
                ru,rw = 1/(width_u*width_u),1/(width_w*width_w)
                metrics.append(((ru+rw,sign*s*(ru-rw),s*s*(ru+rw)),F(2)))
    for v in roots:
        basis = ((C,0),(v,1))
        for metric,radius2 in metrics:
            stats['metric_disks'] += 1
            for a,b in primitive_disk(basis,metric,radius2,stats,max_candidates):
                if kappa == 1 and (abs(a)>1<<B or abs(b)>1<<B):
                    continue
                value = a*a-kappa*N*b*b
                if value <= 0 or value%C:
                    continue
                q = value//C
                d = isqrt(q)
                if d*d == q and 1 <= d <= D:
                    assert gcd(gcd(a,b),d) == 1 and (a-v*b)%C == 0
                    stats['accepted_before_dedup'] += 1
                    points.add((a,b,d))
    return {'parameters':{'N':N,'C':C,'kappa':kappa,'roots':roots,'D':D,'B':B},
            'complete':True,'coverage':'all native sheets for the supplied auxiliary roots',
            'points':[list(p) for p in sorted(points)],'stats':stats}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('N',type=int); ap.add_argument('C',type=int)
    ap.add_argument('--kappa',type=int,choices=(-1,1),required=True)
    ap.add_argument('--D',type=int,required=True)
    ap.add_argument('--B',type=int)
    ap.add_argument('--v',type=int,action='append',default=[],help='repeat for supplied roots')
    ap.add_argument('--roots',default='',help='comma-separated additional auxiliary roots')
    ap.add_argument('--max-candidates',type=int)
    args=ap.parse_args()
    roots=args.v+[int(x) for x in args.roots.split(',') if x]
    if args.C==1 and not roots:
        roots=[0]
    elif not roots:
        ap.error('supply at least one --v or --roots value for C>1')
    print(json.dumps(list_points(args.N,args.C,args.kappa,roots,args.D,args.B,
                                args.max_candidates),indent=2))

if __name__=='__main__':
    main()
