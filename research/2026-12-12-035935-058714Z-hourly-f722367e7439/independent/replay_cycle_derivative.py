"""Independent replay of the published point records without rerunning a conic solver."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd,isqrt
from pathlib import Path
import sys

PROTOCOL='268d655acd044408566de5b7c65f9affcb06cb3fa47e71816060d3cbba7d0525'
CENSUS='3a67de54c85af7eefcf15f8a39bf6fe50ada2026e9d910b46deb074f77abdc43'
SIGNS=[(1,1),(1,-1),(-1,1),(-1,-1)]
def status(n,g):
    return "unit" if g==1 else "full" if g==n else "proper"

def replay(src,protocol):
    buf=src.read_bytes()
    assert sha256(buf).hexdigest()==CENSUS and sha256(protocol.read_bytes()).hexdigest()==PROTOCOL
    out=[]
    for p in json.loads(buf)["panels"]:
        n=p["N"];rows=[];counts=Counter();canonical=Counter();signed=Counter()
        for r in p["six_prime_rectangles"]:
            if "channels" not in r: continue
            low=r["primes"][:3];high=r["primes"][3:]
            kappa=r["colors"][0];assert kappa in (-1,1) and r["colors"]==[kappa]*6
            ratios=(Fraction(high[0],low[0]),Fraction(high[2],low[2]),Fraction(low[2]*high[0],low[0]*high[2]))
            assert ratios[0]/ratios[1]==ratios[2]
            oriented=[]
            for channel,ratio in zip(r["channels"],ratios,strict=True):
                a,neg_b,sgn=channel["diagonal"]
                b=-neg_b;x,y,z=channel["point"]
                assert a*x*x-b*y*y+sgn*z*z==0
                if b>a:
                    a,b=b,a;x,y=y,x;sgn=-sgn
                assert a>b and Fraction(a,b)==ratio and -sgn==kappa and a*x*x-b*y*y==kappa*z*z
                quot,rem=divmod(a-b,n)
                k=isqrt(quot);assert k>0 and rem==0 and k*k==quot
                oriented.append((a,b,x,y,z,k))
            ks=[v[-1] for v in oriented]
            assert ks==[12*r["v"],12*r["v"],144*r["s"]*r["v"]]
            coordg=[gcd(n,a) for _,_,x,y,z,_ in oriented for a in [x,y,z]]
            item={"b":r["b"],"s":r["s"],"v":r["v"],"coordinate_gcds":coordg}
            counts["all_rectangles"]+=1
            if any(g!=1 for g in coordg):
                counts["nonunit_rectangles"]+=1
                counts["nonunit_with_direct_proper_gcd"]+=any(1<g<n for g in coordg)
                item["cohort"]="nonunit"
            else:
                counts["full_unit_rectangles"]+=1;item["cohort"]="all-unit"
                gv=[[k*(sy*y-sx*x)*pow(z,-1,n)%n for sx,sy in SIGNS] for _,_,x,y,z,k in oriented]
                gs=[gcd(n,i-j-h) for i,j,h in product(*gv)]
                assert len(gs)==64
                item["canonical_gcd"]=gs[0]
                item["signed_gcds"]=gs
                item["per_channel_g_values"]=gv
                canonical[status(n,gs[0])]+=1
                local=Counter(status(n,g) for g in gs)
                signed.update(local)
                counts["rectangles_with_proper_signed_gcd"]+=int(local["proper"]>0)
                counts["rectangles_with_full_signed_gcd"]+=int(local["full"]>0)
            rows.append(item)
        out.append({"N":n,"counts":dict(counts),"canonical_gcd_counts":{k:canonical[k] for k in ("unit","proper","full")},
                    "signed_gcd_counts":{k:signed[k] for k in ("unit","proper","full")},"rectangles":rows})
    result={"source_sha256":CENSUS,"protocol_sha256":PROTOCOL,"high_first_swaps":[False,False,True],
            "sign_pair_multipliers_xy":SIGNS,"panels":out}
    print(json.dumps(result,indent=1))

if __name__=="__main__":
    replay(Path(sys.argv[1]),Path(sys.argv[2]))
