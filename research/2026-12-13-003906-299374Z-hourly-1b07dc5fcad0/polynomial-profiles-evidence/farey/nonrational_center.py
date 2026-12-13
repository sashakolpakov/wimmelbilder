from math import isqrt
from check import direct_bound,grade
from farey import search
import json
n=(2**61-1)*(2**89-1)
z=(isqrt(5*n*n)-n)//2
out=[]
for H in (121,255,1023):
    for m in (1,4,16,64):
        D=m*isqrt(n//H)
        factor,stats=search(n,H,z,D)
        outcome=grade(n,H,z,D,factor,direct_bound(n,H,z))
        out.append(dict(H=H,m=m,outcome=outcome,stats=stats))
print(json.dumps(dict(n=n,z=z,cases=out),indent=2,sort_keys=True))
