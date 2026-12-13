import json
import numpy as np
from collections import Counter
from check import density,screen,collision_probability

n=1009*1013
f,nu=density(n)
j=np.arange(n)
out=[]
for u,v,H in ((1,2,128),(2,1,256)):
    stats=Counter()
    assert screen(n,1,u,v,H,H,stats) is None
    i=(u*j%n)*7//n
    k=(v*j%n)*4//n
    joint=np.abs(np.bincount(i*4+k,weights=f-nu)).sum()/2
    adaptive=np.abs(np.bincount(i*2+(k<=i%4),weights=f-nu)).sum()/2
    bound=5.5*(collision_probability(n,H,7)+collision_probability(n,H,4))
    assert adaptive<=joint+1e-8 and joint<=bound+1e-8 and bound<1
    out.append(dict(n=n,H=H,strides=[u,v],joint_tv=round(joint,10),adaptive_tv=round(adaptive,10),bound=round(bound,10),stats=dict(stats)))
print(json.dumps(out,indent=2,sort_keys=True))
