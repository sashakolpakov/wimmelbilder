"""Exact transcript comparison and independent floating amplitude checks."""
import cmath
import json
import math
N,P,Q,S=35,5,7,2


def divide(a,b):
    r=list(a)
    out=[0]*(len(a)-len(b)+1)
    while len(r)>=len(b):
        i=len(r)-len(b)
        out[i]=r[-1]
        for j,c in enumerate(b):
            r[i+j]-=out[i]*c
        r.pop()
    return out,r


x=[-1]+[0]*(N-1)+[1]
for phi in ([-1,1],[1]*P,[1]*Q):
    x,r=divide(x,phi)
    assert not any(r)
PHI=x
E=[cmath.exp(2j*math.pi*j/N) for j in range(N)]


def policy(cross):
    different=energy=0
    largest=0.0
    for z in range(N):
        d=2 if z%2==0 else 5+cross
        c=[E[z*j%N]/math.sqrt(3*N) for j in range(3)]
        sums=[0.0]*(2+d)
        for w in range(N):
            a=[0]*N
            for f in range(N):
                factor=(N//Q)*int(f%P==S)-1
                for i in range(-2,3):
                    for j in range(1-d,d):
                        a[(i*(z-f)+j*(w-f))%N]+=factor*(3-abs(i))*(d-abs(j))
            different+=any(divide(a,PHI)[1])
            for target in range(2+d):
                coefficient=sum(c[target-j]*E[w*j%N] for j in range(d)
                                if 0<=target-j<len(c))/math.sqrt(N*d)
                sums[target]+=abs(coefficient)**2
        for target,s in enumerate(sums):
            expect=sum(abs(c[target-j])**2 for j in range(d) if 0<=target-j<len(c))/d
            largest=max(largest,abs(s-expect))
            energy+=1
    assert (different>0) == bool(cross)
    return {'crossing':bool(cross),'transcripts':N*N,'unequal':different,
            'energy_checks':energy,'energy_pass':largest<1e-14,
            'maximum_energy_discrepancy':float(format(largest,'.3g'))}


def phase():
    worst=0.0
    for d in (2,5,7):
        for f in range(N):
            measured=sum(E[z]*abs(sum(E[j*(z-f)%N] for j in range(d)))**2/(N*d)
                         for z in range(N))
            worst=max(worst,abs(measured-E[f]*(1-1/d)))
    assert worst<1e-13
    return {'checks':105,'maximum_discrepancy':float(format(worst,'.3g'))}


print(json.dumps({'policies':[policy(0),policy(1)],'phase':phase()},indent=2,sort_keys=True))
