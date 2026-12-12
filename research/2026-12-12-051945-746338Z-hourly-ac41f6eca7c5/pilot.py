"""Study implementation. Takes a list of public moduli. Never imports the fixture generator."""
import argparse, ast, json, math, random, subprocess
from functools import reduce
from hashlib import sha256
from pathlib import Path
from sympy import divisor_count, gcd, jacobi_symbol, nextprime, sqrt_mod

ALLOWED = {1:(3,5,7),3:(1,3,5),5:(1,3,7),7:(1,3,5)}
E = reduce(math.lcm, range(1,1001))
while E % 2 == 0:
    E //= 2

def helper(n):
    ell, count = 3, 0
    direct=[]
    while True:
        ell=int(nextprime(ell))
        count+=1
        d=math.gcd(n,ell)
        if 1<d<n:
            direct.append(d)
        if d==1 and ell%8 in ALLOWED[n%8] and jacobi_symbol(ell,n)==-1:
            return ell, count, direct

def sample_form(D,rng):
    A=math.isqrt(abs(D)//3)
    m=(A-1).bit_length()
    Y=1<<m
    trials=0
    while True:
        trials+=1
        i=rng.randrange(m+1)
        u=rng.randrange(1<<i,2<<i)
        v=rng.randrange(1,(Y>>i)+1)
        a=u*v
        if a>A:
            continue
        tau=int(divisor_count(a))
        bs={((int(b)+a-1)%(2*a))-(a-1) for b in sqrt_mod(D,4*a,all_roots=True)}
        forms=[]
        for b in sorted(bs):
            c=(b*b-D)//(4*a)
            if c>=a and (c>a or b>=0) and math.gcd(a,math.gcd(abs(b),c))==1:
                forms.append([a,b,c])
        assert len(forms)<=tau
        ticket=rng.randrange(tau)
        if ticket<len(forms):
            return forms[ticket],trials

def pari_checks(D,forms):
    b=2*abs(D).bit_length()+8
    gp=[f"ex={E};pw=2^{b};"]
    gp.append("check(f)={my(h=qfbred(qfbpow(f,pw)),v,t,e=0);v=qfbred(qfbpow(h,ex));if(Vec(v)[1]!=1,return([0,Vec(h),Vec(v),0,[]]));v=qfbred(qfbpow(f,ex));t=v;while(Vec(v)[1]!=1,t=v;v=qfbred(qfbcomp(v,v));e++);return([1,Vec(h),Vec(v),e,Vec(t)]);}")
    gp.extend(f"print(check(Qfb({a},{bb},{c})))" for a,bb,c in forms)
    raw=subprocess.run(["gp","-q","-f"], input="\n".join(gp)+"\n",capture_output=True,text=True,check=True)
    if raw.stderr.strip():
        raise RuntimeError(raw.stderr)
    results=[ast.literal_eval(s) for s in raw.stdout.splitlines() if s.strip()]
    assert len(forms)==len(results)
    return results

def cut(n,form):
    a,b,c=form
    if a==1:
        return []
    assert b==0 or abs(b)==a or a==c
    if b==0:
        sides=[a,c]
    elif abs(b)==a:
        sides=[a,4*c-a]
    else:
        sides=[2*a-b,2*a+b]
    return sorted({g for side in sides if 1<(g:=math.gcd(side,n))<n})

def arm(n,label):
    if label=="prime":
        ell,probes,direct=helper(n)
        D=-ell*n
        if D%4!=1:
            D*=4
    else:
        ell,probes,direct,D=2,0,[],-8*n
    seed=int.from_bytes(sha256(f"odd-key-prime-twist-dec12-v1|haar|{label}|{n}".encode()).digest())
    rng=random.Random(seed)
    samples=[sample_form(D,rng) for _ in range(12)]
    forms=[f for f,_ in samples]
    checked=pari_checks(D,forms)
    records=[]
    for (f,t),(success,h,final,e,terminal) in zip(samples,checked):
        factors=cut(n,terminal) if success else []
        records.append(dict(form=f,proposals=t,key=h,identity_test=final,relation=success,terminal=terminal,e=e,factors=factors))
    return dict(N=n,arm=label,D=D,helper=ell,helper_probes=probes,preprocessing=direct,draws=records)

if __name__=="__main__":
    pa=argparse.ArgumentParser()
    pa.add_argument("fixtures")
    pa.add_argument("output")
    args=pa.parse_args()
    ns=json.loads(Path(args.fixtures).read_text())
    runs=[]
    for n in ns:
        for label in ("prime","control"):
            result=arm(n,label)
            runs.append(result)
            print(n,label,result["helper"], sum(x["relation"] for x in result["draws"]),sum(bool(x["factors"]) for x in result["draws"]),flush=True)
    Path(args.output).write_text(json.dumps(runs,indent=2)+"\n")
