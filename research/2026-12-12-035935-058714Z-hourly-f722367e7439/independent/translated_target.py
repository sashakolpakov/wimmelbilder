"""Retrospective joint shift comparison: one Haar target per modulus, shared within its panel."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import gcd, isqrt
from pathlib import Path
import json
import sys


def summary(joint,ob):
    n=sum(joint.values())
    r0,h0=ob
    results={}
    for label,col,value in (("rectangles",0,r0),("signed_triples",1,h0)):
        counts=Counter()
        for k,v in joint.items():counts[k[col]]+=v
        mean=Fraction(sum(k*v for k,v in counts.items()),n)
        ge=Fraction(sum(v for k,v in counts.items() if k>=value),n)
        variance=Fraction(sum(k*k*v for k,v in counts.items()),n)-mean*mean
        results[label]={"observed":value,"mean":str(mean),"variance":str(variance),
                        "p_ge":str(ge),"p_ge_decimal":float(ge),
                        "histogram":dict(sorted(counts.items()))}
    return results


def panel(rows,n):
    p=next(i for i in range(2,isqrt(n)+1) if n%i==0)
    q=n//p
    assert p!=q and all(all(k%d!=0 for d in range(2,isqrt(k)+1)) for k in (p,q))
    allp=set();allq=set(); hist=[];direct=[]
    for row in rows:
        if row["cohort"]!="all-unit":continue
        g=row["per_channel_g_values"]
        d=[(i-j-h)%n for i,j,h in product(*g)]
        local=(Counter(a%p for a in d),Counter(a%q for a in d),Counter((a%p,a%q) for a in d))
        assert all(x==gcd(a,n) for x,a in zip(row["signed_gcds"],d,strict=True))
        allp.update(local[0]);allq.update(local[1]);hist.append(local);direct.append(d)
    xs=[(v,1) for v in sorted(allp)]+([(-1,p-len(allp))] if len(allp)<p else [])
    ys=[(v,1) for v in sorted(allq)]+([(-1,q-len(allq))] if len(allq)<q else [])
    def scores(ip,iq):
        s=[a[ip]+b[iq]-2*c[ip,iq] for a,b,c in hist]
        assert min(s,default=0)>=0
        return sum(v>0 for v in s),sum(s)
    joint=Counter()
    for (a,ma),(b,mb) in product(xs,ys):
        joint[scores(a,b)]+=ma*mb
    assert sum(joint.values())==n
    obs=scores(0,0)
    for t in (0,1,2,n//2,n-1,p,q):
        h=[sum(1<gcd(v-t,n)<n for v in vec) for vec in direct]
        assert scores(t%p,t%q)==(sum(j>0 for j in h),sum(h))
    assert sum(k[1]*v for k,v in joint.items())==len(hist)*64*(p+q-2)
    return {"N":n,"factor_pair":[p,q],"eligible_rectangles":len(hist),
            "CRT_pairs_evaluated":len(xs)*len(ys),"summaries":summary(joint,obs),
            "joint":[[r,h,c] for (r,h),c in sorted(joint.items())]}, joint,obs


def run(inputfile):
    buf=inputfile.read_bytes();h=sha256(buf).hexdigest()
    assert h=="86456c67a7b5122b146e5b2666d00f5e262fadea112431c323aaa62fb0786d2c"
    final=Counter({(0,0):1});total_r=0;total_h=0;panels=[]
    for p in json.loads(buf)["panels"]:
        data,current,obs=panel(p["rectangles"],p["N"]);panels.append(data)
        total_r+=obs[0];total_h+=obs[1]
        combined=Counter()
        for (r1,h1),mass1 in final.items():
            for (r2,h2),mass2 in current.items():
                combined[r1+r2,h1+h2]+=mass1*mass2
        final=combined
    return {"scope":"retrospective; one independent uniform target per modulus, shared by every rectangle and sign pattern in that modulus",
            "input_sha256":h,"panels":panels,"combined_denominator":sum(final.values()),
            "combined":summary(final,(total_r,total_h)),
            "combined_joint":[[r,h,c] for (r,h),c in sorted(final.items())]}

if __name__=="__main__":
    print(json.dumps(run(Path(sys.argv[1])),indent=2))
