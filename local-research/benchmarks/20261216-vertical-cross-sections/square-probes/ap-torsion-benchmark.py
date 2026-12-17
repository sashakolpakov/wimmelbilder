"""Replay the frozen matched torsion/Lucas stage-one protocol on decimal moduli."""
import argparse
from collections import Counter
from functools import cache
from hashlib import sha256, shake_256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RSA = HERE.parent / "public-offsets/user-rsa-28-decimals.tsv"
CSAIL = ROOT / "cubic-reproducibility-audit/known-rsa/csail2019-status.json"
DATA = HERE / "ap-torsion-stage1-results.jsonl"
SEED = "ap-torsion-stage1-v1"


def odd_lcm(bound):
    primes = []
    for p in range(3, bound + 1, 2):
        if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        t = p
        while t*p <= bound:
            t *= p
        primes.append(t)
    return prod(primes)


def prime(n):
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        v = pow(a % n,d,n)
        if v in (1,n-1):
            continue
        for _ in range(s-1):
            v = v*v % n
            if v == n-1:
                break
        else:
            return False
    return True


def factor_seed(name, role, expo, exclude):
    for counter in range(10**7):
        raw = shake_256(f"{SEED}/{name}/{role}/{counter}".encode()).digest(6)
        p = int.from_bytes(raw, "big") | (1<<47) | 1
        if name.startswith("smooth") and (p%8 != 3 or expo % ((p+1)//4)):
            continue
        if p != exclude and prime(p):
            return p
    raise ValueError("control generation exhausted")


def inputs(expo):
    assert sha256(RSA.read_bytes()).hexdigest() == "a06827471b05a414542162855a16d21643173a3cbf3862dff3d6af6869596489"
    data = [(f"rsa/{i}",int(n),[]) for i,n in (line.split() for line in RSA.read_text().splitlines())]
    csail = json.loads(CSAIL.read_text())
    decimal = csail["factordb"]["factors"][0][0]
    assert sha256(decimal.encode()).hexdigest() == "3a8b859ddeed2995d8bb74ae51cb37260f66675b74e765e8879a224655029d23"
    data.append(("csail2019",int(decimal),[]))
    for cohort in "AB":
        for kind,size in (("smooth",3),("ordinary",16)):
            for index in range(size):
                name = f"{kind}/{cohort}/{index}"
                p = factor_seed(name,"p",expo,None)
                q = factor_seed(name,"q",expo,p)
                data.append((name,p*q,[p,q]))
    assert len(data)==67
    return data


def origin(name, n, start):
    bits = n.bit_length()
    for counter in range(10000):
        stream = shake_256(f"{SEED}/{name}/start/{start}/{counter}".encode())
        candidate = int.from_bytes(stream.digest((bits+7)//8),"big") & ((1<<bits)-1)
        if candidate<n:
            return candidate
    raise ValueError("origin generation exhausted")


@cache
def order_multiple(r):
    if r % 4 == 3:
        return r+1
    # At j=1728 the four possible traces are ±2a and ±2b for r=a²+b².
    # The independent affine check below directly certifies the multiple on P.
    nonresidue = next(z for z in range(2,r) if pow(z,(r-1)//2,r)==r-1)
    root = pow(nonresidue,(r-1)//4,r)
    s,t = r,min(root,r-root)
    while t*t > r:
        s,t = t,s%t
    a,b = t,isqrt(r-t*t)
    assert a*a+b*b == r
    return ((r+1)**2-4*a*a)*((r+1)**2-4*b*b)


def local_endpoint(x, r, expo):
    twist = (x**3-x) % r
    if twist == 0:
        return "ineligible"
    def add(P, Q):
        if P is None or Q is None:
            return Q if P is None else P
        z,y = P
        w,v = Q
        if z==w and (y+v)%r==0:
            return None
        if z==w:
            slope = (3*z*z-twist**2)*pow(2*y,-1,r) % r
        else:
            slope = (v-y)*pow(w-z,-1,r) % r
        new_z = (slope**2-z-w)%r
        return new_z, (slope*(z-new_z)-y)%r
    P = ((twist*x)%r, twist**2%r)
    def multiple(k):
        acc = None
        for bit in bin(k)[2:]:
            acc = add(acc,acc)
            if bit=="1":
                acc = add(acc,P)
        return acc
    M = order_multiple(r)
    assert multiple(M) is None
    acc = multiple(expo%M)
    if acc is None:
        return "O"
    z,y = acc
    return {0:"T0",twist:"T+",(-twist)%r:"T-"}[z] if not y else "other"


def grade(row, primes, expo):
    n = int(row["n"])
    for method in ("ap","lucas"):
        for d in row[method]:
            assert d>0 and n%d==0
    for r in primes:
        x = int(row["x"]) % r
        discr = (x*x-4) % r
        if not discr:
            trace = x  # The exponent is odd.
        else:
            order = r-1 if pow(discr,(r-1)//2,r)==1 else r+1
            a,b = 1,0
            for bit in bin(expo%order)[2:]:
                a,b = (a*a-b*b)%r,(2*a*b+x*b*b)%r
                if bit=="1":
                    a,b = (-b)%r,(a+x*b)%r
            trace=(2*a+x*b)%r
        assert [trace==2,trace==r-2] == [d%r==0 for d in row["lucas"][2:]]
    if primes:
        labels = []
        for r in primes:
            label = local_endpoint(int(row["x"])%r,r,expo)
            labels.append(label)
            if label == "ineligible":
                continue
            expected = [label==s for s in ("O","T0","T+","T-")]
            assert expected == [g%r==0 for g in row["ap"][3:]]
            if row["bound"]==8192 and row["name"].startswith("smooth"):
                assert any(expected)
        if row["name"].startswith("smooth"):
            return labels
    return []


def summary(rows):
    for bound in (1024,8192):
        for group in ("rsa","csail2019","smooth/A","smooth/B","ordinary/A","ordinary/B"):
            items = [r for r in rows if r["bound"]==bound and r["name"].startswith(group)]
            print(bound,group,len(items),end=" ")
            for method in ("ap","lucas"):
                used=[r for r in items if any(1<g<int(r["n"]) for g in r[method])]
                print(len({r["name"] for r in used}),len(used),round(sum(r[method+"_seconds"] for r in items),3),end=" ")
            if group.startswith("smooth"):
                pairs=Counter(tuple(r["local_classes"]) for r in items)
                print("different",sum(v for k,v in pairs.items() if k[0]!=k[1]),end=" ")
            print()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    exponents={b:odd_lcm(b) for b in (1024,8192)}
    began=perf_counter()
    cases=inputs(exponents[8192])
    print("generation_seconds",perf_counter()-began,flush=True)
    if args.verify:
        rows=[json.loads(line) for line in DATA.read_text().splitlines()]
        expected={(name,b,i) for name,_,_ in cases for b in exponents for i in range(6)}
        assert len(rows)==len(expected) and {(r["name"],r["bound"],r["start"]) for r in rows}==expected
        lookup={name:(n,primes) for name,n,primes in cases}
        for r in rows:
            name,b,i=r["name"],r["bound"],r["start"]
            n,primes=lookup[name]
            assert n==int(r["n"]) and int(r["x"])==origin(name,n,i)
            assert grade(r,primes,exponents[b])==r["local_classes"]
    else:
        rows=[]
        with TemporaryDirectory() as tmp:
            binary=Path(tmp)/"stage1"
            subprocess.run(["clang","-O3","-I/opt/homebrew/opt/gmp/include",
                            "-L/opt/homebrew/opt/gmp/lib",str(HERE/"ap-torsion-stage1.c"),
                            "-lgmp","-o",str(binary)],check=True)
            with DATA.open("w") as output:
                for name,n,primes in cases:
                    for b,e in exponents.items():
                        for i in range(6):
                            x=origin(name,n,i)
                            p=subprocess.run([str(binary)],input=f"{n:x} {x:x} {e:x}\n",text=True,
                                             capture_output=True,check=True,timeout=90)
                            fields=p.stdout.split()
                            assert len(fields)==13
                            row={"name":name,"n":str(n),"bound":b,"exponent_bits":e.bit_length(),
                                 "start":i,"x":str(x),"ap":[int(s,16) for s in fields[:7]],
                                 "lucas":[int(s,16) for s in fields[7:11]],
                                 "ap_seconds":float(fields[11]),"lucas_seconds":float(fields[12])}
                            row["local_classes"]=grade(row,primes,e)
                            output.write(json.dumps(row,separators=(",",":"))+"\n")
                            rows.append(row)
                    output.flush()
                    print("complete",name,flush=True)
    summary(rows)


if __name__=="__main__":
    main()
