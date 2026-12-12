"""Exhaust the norm-slice rotation for every allowed site and field sign triple."""
from itertools import product
import json


def check(p):
    ns = next(r for r in range(1,p) if pow(r,(p-1)//2,p) != 1)
    conics = solutions = rotations = max_bad = 0
    for v in range(2,p-1):
        t = (1, v, v*v % p)
        a = (t[2]-t[1])*pow(t[0]-t[1],-1,p) % p
        b = (t[2]-t[0])*pow(t[1]-t[0],-1,p) % p
        c = (t[2]-t[0])*(t[2]-t[1]) % p
        for lam in product((1,ns), repeat=3):
            A,B,C = -a*lam[0] % p,-b*lam[1] % p,lam[2]
            z = next(z for z in range(1,p) if (c-C*z*z) % p)
            D = B * pow(A,-1,p) % p
            starts = [(x,y) for x,y in product(range(p),repeat=2)
                      if (A*x*x+B*y*y+C*z*z-c)%p == 0]
            assert starts
            conics += 1
            for x,y in starts:
                bad = 0
                solutions += 1
                for w in range(p):
                    den = (1+D*w*w) % p
                    if den == 0:
                        bad += 1
                        continue
                    inv = pow(den,-1,p)
                    X = ((1-D*w*w)*x-2*D*w*y)*inv % p
                    Y = (2*w*x+(1-D*w*w)*y)*inv % p
                    assert (A*X*X+B*Y*Y+C*z*z-c)%p == 0
                    if X*Y % p == 0:
                        bad += 1
                        continue
                    rotations += 1
                    vals = [(s*u*u) % p for s,u in zip(lam,(X,Y,z))]
                    linear = ((vals[1]-vals[0])*pow(t[1]-t[0],-1,p)-t[1]-t[0])%p
                    constant = (vals[0]-t[0]**2-linear*t[0])%p
                    assert vals == [(s*s+linear*s+constant)%p for s in t]
                max_bad = max(max_bad,bad)
                assert bad <= 6 and bad < p
    return {'prime':p,'conics':conics,'starting_solutions':solutions,
            'verified_unit_rotations':rotations,'maximum_bad_parameters':max_bad}


print(json.dumps([check(13),check(17)],indent=2,sort_keys=True))
