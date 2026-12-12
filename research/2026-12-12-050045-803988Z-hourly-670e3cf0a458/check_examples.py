"""Exact checks for two class obstructions and one positive canonical example."""
import json
import math
from sympy import factorint, isprime

def rank2(rows):
    basis={}
    for row in rows:
        while row:
            j=row.bit_length()-1
            if j not in basis:basis[j]=row;break
            row^=basis[j]
    return len(basis)

records=[]
for N,p,q,s,u,t in [(1457,31,47,1,27,28),(1927,41,47,2,27,13)]:
    assert N==p*q and isprime(p) and isprime(q)
    assert pow(2,(q-1)//2,q)==pow(3,(q-1)//2,q)==1
    assert pow(p,(q-1)//2,q)==q-1
    assert (t*t+s*N)%u==0 and ((t*t+s*N)//u)%3!=0
    radius=math.isqrt(N*(u-s)-1)
    lower=-((radius+t)//(6*u));upper=(radius-t)//(6*u)
    rows=[]
    for z in range(lower,upper+1):
        x=t+6*u*z;v=(x*x+s*N)//u
        assert 0<v<N and math.gcd(6*N,v)==1 and math.gcd(x,N)==1
        factors={int(a):int(b) for a,b in factorint(u*v).items()}
        rows.append(dict(z=z,x=x,v=v,factors_of_uv=factors))
    atoms=sorted({a for row in rows for a in row['factors_of_uv']})
    vectors=[sum((row['factors_of_uv'].get(a,0)%2)<<j for j,a in enumerate(atoms)) for row in rows]
    relations=[]
    for mask in range(1,1<<len(rows)):
        parity=0
        for j,v in enumerate(vectors):
            if mask>>j&1:parity^=v
        if parity==0:relations.append(mask)
    assert rank2(vectors)==len(rows) and not relations
    records.append(dict(N=N,s=s,u=u,t=t,all_integer_z_with_v_less_than_N=[lower,upper],
                        rows=rows,parity_rank=rank2(vectors),nonempty_binary_square_relations=relations))
N=77
assert (20*20+N)==9*53
assert (46*46+N*3*3)==53*53
root=46*pow(53,-1,N)%N
assert root==43
positive=dict(N=N,s=1,u=9,t=20,v=53,generator=[46,-3],root=root,
              gcds=[math.gcd(root-1,N),math.gcd(root+1,N)])
print(json.dumps(dict(scope='Finite exact certificate checks, not a sampled success-rate study.',
                      negative_families=records,positive_canonical_example=positive),indent=2))
