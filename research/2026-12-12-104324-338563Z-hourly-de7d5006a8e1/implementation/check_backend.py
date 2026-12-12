from fractions import Fraction as F
import hashlib
import json
import random
import flint
import fejer_aligned_sampler as a
from check import ScriptedBits, tag_for

digest=hashlib.sha256()
noise=joint=unbalanced=0
for n in (9,15,35,77):
    for D in (2,min(3,n),n-1):
        for j in range(8):
            seed=20261212+10000*n+100*D+j
            rational=a.fejer_noise(n,D,rng=random.Random(seed),backend="rational")
            ball=a.fejer_noise(n,D,rng=random.Random(seed),backend="flint")
            assert rational==ball
            digest.update(str((n,D,j,rational)).encode())
            noise+=1
for h in (1,3):
    for D in (2,5):
        for j in range(16):
            seed=20261212+100*h+10*D+j
            rational=a.sample(35,2,h,D,rng=random.Random(seed),backend="rational")
            ball=a.sample(35,2,h,D,rng=random.Random(seed),backend="flint")
            assert rational==ball
            digest.update(repr(rational).encode())
            joint+=1
lo,hi=a.fejer_bounds(15,3,1,64)
envelope=F(1,5)
below=max(0,int(lo/envelope*65536)-2)
above=min(65535,int(hi/envelope*65536)+2)
assert a._lazy_accept(15,3,1,envelope,ScriptedBits([below]),"flint")
assert not a._lazy_accept(15,3,1,envelope,ScriptedBits([above]),"flint")
stats={}
for p,q in ((3,101),(101,3)):
    for h in (1,3):
        for j in range(16):
            value=a.sample(p*q,tag_for(p,q),h,q,rng=random.Random(20261212+1000*p+100*h+j),stats=stats)
            assert all(0<=z<p*q for z in value.values+value.reports)
            digest.update(repr(value).encode())
            unbalanced+=1
print(json.dumps(dict(flint_version=flint.__version__,backend_noise_pairs=noise,
                     backend_joint_pairs=joint,scripted_comparisons=2,
                     unbalanced_draws=unbalanced,unbalanced_work_events=stats,
                     digest=digest.hexdigest()),indent=2,sort_keys=True))
