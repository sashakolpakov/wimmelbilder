"""Independent native order grade and isolated integer-only control comparator."""
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
from flint import fmpz

ROOT=Path(__file__).resolve().parent
NAME="cm-five-cross-resultant"
data=json.loads((ROOT/(NAME+".json")).read_text())
p,q,n=map(int,(data["p"],data["q"],data["n"]))
k,c,d=data["k"],data["c"],data["d"]
assert p*q==n and n%p==n%q==0
profile=data["child_profile"]
comparator=ROOT/(NAME+"-comparator.py")
with tempfile.TemporaryDirectory(prefix="cross-integer-only-") as tmp:
    program=Path(tmp)/"integer.py"
    shutil.copyfile(comparator,program)
    command=["/usr/bin/sandbox-exec","-p",profile,sys.executable,"-IB",str(program),str(n)]
    child=subprocess.run(command,check=True,cwd=tmp,env={"PATH":"/usr/bin:/bin","LC_ALL":"C"},
                         text=True,capture_output=True)
baseline=json.loads(child.stdout)
assert all((int(hit["p"]),hit["k"],hit["c"],hit["d"])==(p,k,c,d) for hit in baseline["hits"].values())
assert set(baseline["hits"])=={"raw","divided"}
h=int(fmpz(5).sqrtmod(p))
E=lcm(*range(1,257))
assert E%k==0 and (E//k)%k
native=[]
for t in (h,p-h):
    w,wp=(10+6*t)%p,(10-6*t)%p
    x0,y0=int(fmpz(w).sqrtmod(p)),int(fmpz(wp).sqrtmod(p))
    for x in (x0,p-x0):
        for y in (y0,p-y0):
            uc=(c+x)*pow(c-x,-1,p)%p
            ud=(d+y)*pow(d-y,-1,p)%p
            ratio=uc*pow(ud,-1,p)%p
            native.append(dict(h=str(t),x=str(x),y=str(y),ratio=str(ratio),
                               exact_order_k=ratio!=1 and pow(ratio,k,p)==1,
                               survives_without_k=pow(ratio,E//k,p)==1,
                               equal_at_E=pow(ratio,E,p)==1))
assert sum(x["exact_order_k"] for x in native)==2
assert sum(x["survives_without_k"] for x in native)==0
assert sum(x["equal_at_E"] for x in native)==2
impl=runpy.run_path(str(comparator))
table={(j,b):impl["trace"](b,j) for j in (1,k) for b in (c,d)}
raw=impl["value"](k,c,d,table)
one=impl["value"](1,c,d,table)
assert abs(raw//one)==int(data["norm_content"])**2*int(data["primitive_norm"])
assert gcd(n,one)==1 and gcd(n,raw)==p
report=dict(n=str(n),k=k,c=c,d=d,first_norm=str(one),raw_integer_norm=str(raw),
            raw_gcd=str(gcd(raw,n)),divided_norm_gcd=str(gcd(raw//one,n)),native=native,
            comparator_sha256=sha256(comparator.read_bytes()).hexdigest(),baseline=baseline)
(ROOT/(NAME+"-grade.json")).write_text(json.dumps(report,indent=2)+"\n")
print(baseline)
