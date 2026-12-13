from fractions import Fraction as F
from math import gcd
from collections import Counter
import json

COMPONENTS=((11,13),(13,17),(19,23),(121,13),(11,169),(121,169),(1331,169))
POLYS=((0,1),(-2,1),(2,1),(-4,0,1),(0,-4,0,1),(1,-2,1),(0,-1,0,1))
NAMES=("unit_h","proper_h","zero_h","any_proper","xor_first_two",
       "zero_quadratic_and_proper_h","ordered_formula","proper_fraction")


def coefficients(square):
    c={(0,0):F(1)}
    for u in (-2,2):
        c[u,0]=c[0,u]=F(1,6)
        for v in (-2,2): c[u,v]=F(1,20)
    if not square:return c
    result={}
    for (u,v),a in c.items():
        for (j,s),b in c.items():result[u+j,v+s]=result.get((u+j,v+s),F(0))+a*b
    return result


def evaluate(poly,h,n):
    value=0
    for c in reversed(poly):value=(value*h+c)%n
    return value


def status(value,n):
    g=gcd(value,n)
    return "unit" if g==1 else "zero" if g==n else "proper"


def mask(name,states):
    if name=="unit_h":return F(states[0]=="unit")
    if name=="proper_h":return F(states[0]=="proper")
    if name=="zero_h":return F(states[0]=="zero")
    if name=="any_proper":return F("proper" in states)
    if name=="xor_first_two":return F((states[0]=="proper")!=(states[1]=="proper"))
    if name=="zero_quadratic_and_proper_h":return F(states[3]=="zero" and states[0]=="proper")
    if name=="ordered_formula":return F((states[0]=="proper" and states[3]=="unit") or states[2]=="zero")
    if name=="proper_fraction":return F(states.count("proper"),len(states))
    raise ValueError(name)


def public_masks(n,c,polys,names):
    indices=sorted({u for uv in c for u in uv})
    for t in range(2,2*max(map(abs,indices))+1):
        g=gcd(n,t)
        if 1<g<n:return {"factor":g}
    states={}
    for u in indices:
        row=[]
        for poly in polys:
            value=evaluate(poly,u,n)
            g=gcd(value,n)
            if 1<g<n:return {"factor":g}
            row.append("zero" if g==n else "unit")
        states[u]=row
    energies={name:F(0) for name in names}
    mixed={}
    for (u,v),b in c.items():
        inferred=[x if x==y else "proper" for x,y in zip(states[u],states[v])]
        mixed[u,v]=inferred
        for name in names:energies[name]+=mask(name,inferred)*b*b
    return {"energies":energies,"mixed":mixed}


def blind_threshold(n,C,oracle):
    lo,hi=1,n-1
    calls=0
    while lo<hi:
        t=(lo+hi)//2
        calls+=1
        if oracle(t)>C/2:hi=t
        else:lo=t+1
    assert 1<lo<n and n%lo==0
    return lo,calls


def rat(x):return [x.numerator,x.denominator]


def main():
    counts=Counter()
    reports=[]
    for d,e in COMPONENTS:
        n=d*e
        def crt(u,v):return (u+d*((v-u)*pow(d,-1,e)%e))%n
        for square in (False,True):
            c=coefficients(square)
            actual=public_masks(n,c,POLYS,NAMES)
            assert "factor" not in actual
            expected={name:F(0) for name in NAMES}
            strata={d:F(0),e:F(0)}
            for uv,b in c.items():
                h=crt(*uv)
                literal=[status(evaluate(poly,h,n),n) for poly in POLYS]
                assert actual["mixed"][uv]==literal
                counts["mixed_status_entries"]+=len(POLYS)
                for name in NAMES:expected[name]+=mask(name,literal)*b*b
                divisor=gcd(h,n)
                if 1<divisor<n:
                    assert divisor in strata
                    strata[divisor]+=b*b
            assert actual["energies"]==expected
            counts["exact_mask_energies"]+=len(NAMES)
            C=sum((b*b for (u,v),b in c.items() if u and v==0),F(0))
            assert strata[d]==strata[e]==C and expected["proper_h"]==2*C
            delta=F(1,10**8)
            assert C>4*delta
            targets=range(1,n) if n<=1000 else sorted({1,n-1,d-1,d,d+1,e-1,e,e+1})
            for t in targets:
                true=sum((mass for divisor,mass in strata.items() if divisor<=t),F(0))
                assert true==C*((d<=t)+(e<=t))
                for noise in (-delta,F(0),delta):
                    assert (true+noise>C/2)==(min(d,e)<=t)
                    counts["threshold_classifications"]+=1
            def oracle(t):
                true=sum((mass for divisor,mass in strata.items() if divisor<=t),F(0))
                return true+(delta if t.bit_count()%2 else -delta)
            found,calls=blind_threshold(n,C,oracle)
            assert found==min(d,e)
            counts["blind_verified_thresholds"]+=1
            early=public_masks(n,c,((11,),),("zero_h",))
            if "factor" in early:
                assert 1<early["factor"]<n and n%early["factor"]==0
                counts["constant_polynomial_factor_exits"]+=1
            else:
                assert gcd(11,n)==1
                counts["constant_polynomial_unit_controls"]+=1
            reports.append({"n":n,"reference_components":[d,e],"power":2 if square else 1,
                            "mask_energies":{k:rat(v) for k,v in expected.items()},
                            "component_stratum_energy":rat(C),"recovered_threshold":found,
                            "binary_calls":calls,"constant_11_factor":early.get("factor")})
    print(json.dumps({"scope":"exact algebraic masks; size oracle only simulated from references",
                      "counts":dict(counts),"fixtures":reports},indent=2,sort_keys=True))


if __name__=="__main__":main()
