"""Independently repeat the frozen all-sheet holdout with exact PARI/GP arithmetic.

Call python3 verify.py N1 N2 ... to perform the candidate searches followed by
a batch of qfminim norm listings. All console output is a machine-readable
evidence stream; its compressed candidate statuses retain every attempted test.
"""
import base64
import hashlib
import json
import math
import subprocess
import sys
import zlib
from collections import Counter

STATUS_LEGEND = ["composite_0", "composite_1", "composite_2",
                 "nonnegative_color_0", "nonnegative_color_1", "nonnegative_color_2", "eligible"]

SCAN_GP = r"""
primeat(n)=if(ispseudoprime(n),isprime(n),0);
status(n,b)={my(P=[b-72,b,b+72]);for(i=1,3,if(!primeat(P[i]),return(i-1)));for(i=1,3,if(kronecker(n,P[i])!=-1,return(2+i)));return(6);};
getrows(n,base,upper,cap,target)={my(z=vector(cap),hits=List(),s,b,used);for(i=1,cap,b=if(upper,base+144*n*i^2,base+24*(i-1));s=status(n,b);z[i]=48+s;used=i;if(s==6,listput(hits,if(upper,i,b));if(#hits==target,break)));print(if(upper,"UH","LH")," ",base," ",Vec(hits));print(if(upper,"US","LS")," ",base," ",Strchr(z[1..used]));Vec(hits);};
panel(n)={my(start=2^24*n,hits);start+=lift(Mod(11-start,24));print("N ",n);hits=getrows(n,start,0,250000,8);for(i=1,#hits,getrows(n,hits[i],1,4096,2));};
"""

NORM_GP = r"""
default(realprecision,256);
default(parisizemax,1000000000);
listone(n,P,cap,idx)={my(c=prod(i=1,#P,P[i]),roots=vector(#P,i,sqrt(Mod(-n,P[i]))),v,B,G,T,M,W,X,F,a,b,d,w,seen=Set([]));for(k=0,2^#P-1,v=lift(chinese(vector(#P,i,if(bittest(k,i-1),roots[i],-roots[i]))));B=[c,v;0,1];G=B~*matdiagonal([1,n])*B;T=qflllgram(G);if(abs(matdet(T))!=1,error("nonunimodular reduction"));M=B*T;W=M~*matdiagonal([1,n])*M;X=qfminim(W,c*cap^2,,2);if(2*matsize(X[3])[2]!=X[1],error("incomplete enumeration"));print("R ",idx," ",v," ",X[1]);for(j=1,matsize(X[3])[2],w=M*X[3][,j];a=w[1];b=w[2];if(gcd(a,b)!=1,next);F=a^2+n*b^2;if((F%c)!=0||(a-v*b)%c!=0,error("lattice incidence"));if(issquare(F/c,&d),if(d<=0||d>cap,error("bad denominator"));print("P ",idx," ",v," ",a," ",b," ",d);print("P ",idx," ",v," ",-a," ",-b," ",d))));};
"""


def run_gp(src):
    child = subprocess.run(["gp", "-fq", "-s", "128000000"], input=src, text=True, capture_output=True, check=True)
    if any(line.strip() and "Warning: new maximum stack size" not in line for line in child.stderr.splitlines()):
        raise RuntimeError(child.stderr)
    return child.stdout.splitlines()


def encode(raw):
    return {"attempts": len(raw), "status_counts": dict(sorted(Counter(map(int,raw)).items())),
            "sha256_ascii_digits": hashlib.sha256(raw.encode("ascii")).hexdigest(),
            "zlib_base64_ascii_digits": base64.b64encode(zlib.compress(raw.encode("ascii"),9)).decode("ascii")}


def search(moduli):
    lines = run_gp(SCAN_GP + "\n".join(f"panel({n});" for n in moduli) + "\n")
    panels = {}
    for line in lines:
        tag, _, rest = line.partition(" ")
        if tag == "N":
            n = int(rest)
            panels[n] = {"N": n, "lower_hits": [], "upper": {}}
            continue
        first, vals = rest.split(" ",1)
        b, out = int(first), panels[n]
        if tag == "LH":
            out["lower_start"] = b
            out["lower_hits"] = json.loads(vals)
        elif tag == "LS":
            out["lower_trace"] = encode(vals)
        elif tag == "UH":
            out["upper"][b] = {"v_hits": json.loads(vals)}
        elif tag == "US":
            out["upper"][b]["trace"] = encode(vals)
        else:
            raise AssertionError(line)
    for n, panel in panels.items():
        assert panel["lower_start"] == (2**24*n) + (11-2**24*n)%24
        for out,tgt,cap,key in [(panel,8,250000,"lower_hits")]+[(s,2,4096,"v_hits") for s in panel["upper"].values()]:
            trace=out["lower_trace"] if key=="lower_hits" else out["trace"]
            assert len(out[key])==trace["status_counts"].get(6,0)
            assert len(out[key])==tgt or trace["attempts"]==cap
    return panels


def solve(panels):
    jobs = []
    for n, panel in panels.items():
        cap = math.isqrt(math.isqrt(n))
        for b in panel["lower_hits"]:
            for k in panel["upper"][b]["v_hits"]:
                low=[b-72,b,b+72]; high=[p+144*n*k*k for p in low]
                for j, P in enumerate([[low[t],high[t]] for t in range(3)]+[[low[0],low[2],high[0],high[2]]]):
                    ref = low[j]%n if j<3 else low[0]*high[2]%n
                    assert len(set(P))==len(P) and math.gcd(n,math.prod(P))==1 and (ref**2-math.prod(P))%n==0
                    jobs.append(dict(N=n,lower_center=b,v=k,channel=["left","center","right","crossed"][j],
                                     D0=cap,primes=P,C=math.prod(P),native_reference=ref,roots={},points=[]))
    commands=[f'listone({job["N"]},{job["primes"]},{2*job["D0"]},{i});' for i,job in enumerate(jobs)]
    lines=run_gp(NORM_GP+"\n".join(commands)+"\n")
    for line in lines:
        tag,idx,root,*tail=line.split()
        job=jobs[int(idx)];root=int(root);tail=list(map(int,tail))
        if tag=="R":
            assert (root*root+job["N"])%job["C"]==0 and root not in job["roots"]
            job["roots"][root]=tail[0]
        elif tag=="P":
            a,b,d=tail;n=job["N"];h=job["native_reference"]
            assert math.gcd(a,b)==1 and a*a+n*b*b==job["C"]*d*d
            assert (a-root*b)%job["C"]==0 and 0<d<=2*job["D0"]
            g=math.gcd(d,n)
            w=(a*pow(d,-1,n))%n if g==1 else None
            job["points"].append([a,b,d,root,g,w,math.gcd(w-h,n) if g==1 else None,
                                  math.gcd(w+h,n) if g==1 else None])
        else:
            raise AssertionError(line)
    for job in jobs:
        assert len(job["roots"])==2**len(job["primes"])
        job["points"].sort()
        assert len({tuple(x[:3]) for x in job["points"]})==len(job["points"])
    return jobs


def main(moduli):
    assert len(moduli)==len(set(moduli)) and all(isinstance(n,int) and n>1 and n%2==1 for n in moduli)
    panels=search(moduli)
    jobs=solve(panels)
    return {"protocol_sha256":"2df226383ff0e547bf922b74d36ff78a3ff444bd0cd3fb02658df514d5db8538",
            "point_columns":["a","b","d","helper_root","gcd(d,N)","native_root","gcd(native-h,N)","gcd(native+h,N)"],
            "status_legend":STATUS_LEGEND,"panels":list(panels.values()),"channels":jobs}
if __name__=="__main__":
    print(json.dumps(main(list(map(int,sys.argv[1:]))),indent=2))
