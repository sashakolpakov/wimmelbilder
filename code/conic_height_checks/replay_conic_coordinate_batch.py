"""Exact fixed conic catalogue and complete n=1 slice check. No hidden-factor input."""
from pathlib import Path
from math import gcd, isqrt, prod
from itertools import combinations
import hashlib, json

N=4087
A=82568562535001
B=82568901527129
H=29797885831992
F=((7400238,59369966,130234611),(-7112456,-62079822,-123854195),
   (18569593450570,-9737420116206,-365861061505936))
DPRIMES=(2,8956243,8957539,9217811,9219107)
D=prod(DPRIMES)
INPUT=Path(__file__).with_name('replay_six_prime_conic_4087.json')

def evalq(f,j):
    a,b,c=f
    return (a*j+b)*j+c

def cross(v,w):
    return (v[1]*w[2]-v[2]*w[1],v[2]*w[0]-v[0]*w[2],v[0]*w[1]-v[1]*w[0])

def det3(M):
    return sum(x*y for x,y in zip(M[0],cross(M[1],M[2])))

assert abs(det3(F))==4*A*B
assert D==2*A*B
assert gcd(D,N)==1
assert gcd(*(v for f,g in combinations(F,2) for v in cross(f,g)))==2

def roots_common(p):
    if p==2:
        return [j for j in range(p) if all(evalq(f,j)%p==0 for f in F)]
    # A cross product gives the unique common Veronese direction.
    for f,g in combinations(F,2):
        u,v,w=cross(f,g)
        if any(t%p for t in (u,v,w)):
            if w%p:
                j=v*pow(w,-1,p)%p
                assert all(evalq(q,j)%p==0 for q in F)
                return [j]
            assert v%p==0 and u%p
            return []
    raise AssertionError('no unique common direction')

# None denotes an infinite endpoint.
def intersect(left,right):
    out=[]
    for a,b in left:
        for c,d in right:
            lo=c if a is None else a if c is None else max(a,c)
            hi=d if b is None else b if d is None else min(b,d)
            if lo is None or hi is None or lo<=hi:
                out.append((lo,hi))
    return out

def complement(intervals):
    assert len(intervals)<=1
    if not intervals:return [(None,None)]
    lo,hi=intervals[0]
    out=[]
    if lo is not None:out.append((None,lo-1))
    if hi is not None:out.append((hi+1,None))
    return out

def ceildiv(a,b):return -((-a)//b)

def quadratic_nonpositive(a,b,c):
    if a>0:
        disc=b*b-4*a*c
        if disc<0:return []
        s=isqrt(disc)
        lo=ceildiv(-s-b,2*a)
        hi=(s-b)//(2*a)
        return [(lo,hi)] if lo<=hi else []
    if a<0:
        return complement(quadratic_nonpositive(-a,-b,1-c))
    if b>0:return [(None,(-c)//b)]
    if b<0:return [(ceildiv(c,-b),None)]
    return [(None,None)] if c<=0 else []

def height_intervals(d):
    ints=[(None,None)]
    for a,b,c in F:
        ints=intersect(ints,quadratic_nonpositive(a,b,c-d*H))
        ints=intersect(ints,quadratic_nonpositive(-a,-b,-c-d*H))
    assert all(lo is not None and hi is not None for lo,hi in ints)
    return ints

def normalized(j):
    raw=tuple(evalq(f,j) for f in F)
    g=gcd(*raw)
    p=tuple(v//g for v in raw)
    if next(v for v in p if v)!=abs(next(v for v in p if v)):
        p=tuple(-v for v in p)
    assert gcd(*p)==1 and A*p[0]*p[0]-B*p[1]*p[1]==p[2]*p[2]
    assert all(gcd(v,N)==gcd(w,N) for v,w in zip(raw,p))
    return p,g

lanes=[(1,0)]
roots={p:roots_common(p) for p in DPRIMES}
for p in DPRIMES:
    old=list(lanes)
    for d,r in old:
        for s in roots[p]:
            k=(s-r)*pow(d,-1,p)%p
            lanes.append((d*p,r+d*k))
assert len({(d,r) for d,r in lanes})==len(lanes)
records=[]
points_by_j={}
for d,r in lanes:
    for lo,hi in height_intervals(d):
        first=r+ceildiv(lo-r,d)*d
        count=max(0,(hi-first)//d+1)
        if not count:continue
        assert count<100000 # fixed finite audit, not a general product implementation
        rec={'d':d,'residue':r,'integer_interval':[lo,hi],'first':first,'count':count,
             'coordinate_products_mod_N':[],'coordinate_product_gcds':[]}
        for coordinate in range(3):
            v=1
            for k in range(count):v=v*evalq(F[coordinate],first+d*k)%N
            rec['coordinate_products_mod_N'].append(v)
            rec['coordinate_product_gcds'].append(gcd(v,N))
        for k in range(count):
            j=first+d*k
            point,content=normalized(j)
            assert max(map(abs,point))<=H and content%d==0
            points_by_j[j]={'j':j,'point':point,'content':content,
                            'coordinate_gcds':[gcd(v,N) for v in point]}
        records.append(rec)

# Independent catalogue validation, without claiming this re-proves completeness.
raw_input=INPUT.read_bytes()
catalogue=json.loads(raw_input)['positive_absolute_triples_by_height']
for point in catalogue:
    x,y,z=point
    assert min(point)>0 and gcd(*point)==1 and max(point)<=H
    assert A*x*x-B*y*y==z*z
coordinate_products=[prod(point[i] for point in catalogue)%N for i in range(3)]
cat_rows=[{'point':p,'coordinate_gcds':[gcd(v,N) for v in p]} for p in catalogue]

# A predeclared short unfiltered primitive slice, to audit fusion and isolation.
# The batch is a fixed six-degree polynomial product; it is not the physical height box.
short=[]
for j in range(32):
    point,content=normalized(j)
    short.append({'j':j,'point':point,'height':max(map(abs,point)),
                  'coordinate_gcds':[gcd(v,N) for v in point]})
short_products=[prod(evalq(F[i],j) for j in range(32))%N for i in range(3)]

# Explicit product tree: a full-modulus root may hide proper factors in its children.
def tree_hits(values):
    leaves=[v%N for v in values]
    def walk(lo,hi):
        z=prod(leaves[lo:hi])%N
        g=gcd(z,N)
        if g==1:return []
        if hi-lo==1:return [{'index':lo,'gcd':g}]
        mid=(lo+hi)//2
        return walk(lo,mid)+walk(mid,hi)
    return walk(0,len(leaves)) if leaves else []

result={'N':N,'A':A,'B':B,'H':H,'forms':F,'smith_largest':D,'smith_prime_factors':DPRIMES,
 'determinant':det3(F),'native_unit_content':gcd(D,N)==1,
 'source_catalogue':{'path':INPUT.name,'sha256':hashlib.sha256(raw_input).hexdigest()},
 'catalogue_count':len(catalogue),'catalogue_rows':cat_rows,
 'catalogue_coordinate_products_mod_N':coordinate_products,
 'catalogue_coordinate_product_gcds':[gcd(v,N) for v in coordinate_products],
 'catalogue_coordinate_tree_hits':[tree_hits([p[i] for p in catalogue]) for i in range(3)],
 'complete_n1_slice':{'lanes':len(lanes),'nonempty_interval_progressions':records,
 'unique_parameter_count':len(points_by_j),'points':[points_by_j[j] for j in sorted(points_by_j)]},
 'unfiltered_j0_to31':{'rows':short,'coordinate_products_mod_N':short_products,
 'coordinate_product_gcds':[gcd(v,N) for v in short_products],
 'coordinate_tree_hits':[tree_hits([evalq(F[i],j) for j in range(32)]) for i in range(3)]},
 'scope':'Known conic coefficients and supplied Smith factorization; no factor of N supplied to the checks. Catalogue membership verified, source completeness not reproved; n=1 slice is complete by congruence strata and exact quadratic intervals. No asymptotic hit-rate inference.'}
out=Path(__file__).with_name('replay_conic_coordinate_batch.json')
out.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'catalogue_count':len(catalogue),'catalogue_gcds':result['catalogue_coordinate_product_gcds'],
 'slice_count':len(points_by_j),'slice_points':result['complete_n1_slice']['points'],
 'short_gcds':result['unfiltered_j0_to31']['coordinate_product_gcds'],
 'short_hits':result['unfiltered_j0_to31']['coordinate_tree_hits']},indent=2))
print(str(out),len(out.read_bytes()),hashlib.sha256(out.read_bytes()).hexdigest())
