"""Finite exact checks of protected label collision and circle-height transfer."""
from math import gcd
from pathlib import Path
import json,hashlib
N=143;D=3
units=[t for t in range(1,N) if gcd(t,N)==1]
squares=sorted({t*t%N for t in units})
root_map={}
for c in squares:
    fs=[f for f in units if D*f*f%N==c]
    assert len(fs)==4
    root_map[c]=min(fs) # literal finite scan, not an efficient unknown-root supplier
labels=[(t*pow(root_map[t*t%N],-1,N))%N for t in units]
roots=sorted(set(labels))
assert all(u*u%N==D for u in labels)
frequencies={u:labels.count(u) for u in roots}
hits=0;example=None
for i,t in enumerate(units):
    for j,s in enumerate(units):
        g=gcd(labels[i]-labels[j],N)
        hits+=1<g<N
        if 1<g<N and example is None:
            example={'t1':t,'t2':s,'c1':t*t%N,'c2':s*s%N,
                     'f1':root_map[t*t%N],'f2':root_map[s*s%N],
                     'root_D_1':labels[i],'root_D_2':labels[j],'gcd':g}
assert hits*2==len(units)**2

def dot(u,v):return u[0]*v[0]+u[1]*v[1]
def short_vector(r,N):
    v=(N,0);w=(r,1)
    while True:
        if dot(w,w)<dot(v,v):v,w=w,v
        q=(2*dot(v,w)+dot(v,v))//(2*dot(v,v))
        if q==0:return v
        w=(w[0]-q*v[0],w[1]-q*v[1])

r=17;den=(1+r*r)%N
x=(1-r*r)*pow(den,-1,N)%N;y=2*r*pow(den,-1,N)%N
assert gcd(x*y*(1+x),N)==1 and (x*x+y*y)%N==1
assert y*pow(1+x,-1,N)%N==r
u,v=short_vector(r,N)
assert (u-r*v)%N==0 and gcd(u,v)==1
raw=(v*v-u*u,2*u*v,u*u+v*v);g=gcd(*raw)
point=tuple(z//g for z in raw)
assert point[0]**2+point[1]**2==point[2]**2
assert gcd(point[2],N)==1
assert point[0]*pow(point[2],-1,N)%N==x
assert point[1]*pow(point[2],-1,N)%N==y
assert 3*(u*u+v*v)**2<=4*N*N
small_images=sorted({d*f*f%N for d in (1,3) for f in range(1,4) if gcd(d*f,N)==1})
result={'N':N,'D':D,'unit_count':len(units),'square_count':len(squares),
 'D_root_frequencies':frequencies,'ordered_private_pairs':len(units)**2,'proper_gcd_pairs':hits,
 'first_collision_example':example,
 'small_multiplier_bank':{'D':[1,3],'positive_f_bound':3,'distinct_public_square_images':small_images,'count':len(small_images)},
 'circle':{'parameter_residue':r,'native_point':[x,y],'short_vector':[u,v],
 'primitive_rational_circle_point':point,'ordinary_height':max(map(abs,point)),
 'preserves_both_native_coordinates':True},
 'scope':'The root-map construction uses a literal full finite search. It verifies the collision identity and exactly one-half probability, not an efficient supplier. The circle lift uses only its already supplied public native point and preserves its orientation.'}
out=Path('/tmp/small-radicand-public-square-input-check-20261212.json');out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
print(len(out.read_bytes()),hashlib.sha256(out.read_bytes()).hexdigest())
