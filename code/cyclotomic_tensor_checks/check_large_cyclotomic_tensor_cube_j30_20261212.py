"""Large native j=30 fixture; imports the modulus-only tensor-cube extractor."""
import hashlib
import json
from math import gcd,isqrt,lcm,prod
from random import Random
from check_cyclotomic_tensor_cube_j30_20261212 import (
    AXES,BITS,Ring,extract,eval_table,from_roots,monomials,pack,phi30,poly_eval)

def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def trim(xs):
    while xs and xs[-1]==0:
        xs.pop()
    return xs

def rem(a,f,p):
    while len(a)>=len(f):
        k=len(a)-len(f)
        s=a[-1]*pow(f[-1],-1,p)%p
        for j,c in enumerate(f):
            a[k+j]=(a[k+j]-s*c)%p
        trim(a)
    return a

def xpower(m,f,p):
    def mul(u,v):
        c=[0]*(len(u)+len(v)-1)
        for i,a in enumerate(u):
            for j,b in enumerate(v):
                c[i+j]=(c[i+j]+a*b)%p
        return rem(trim(c),f,p)
    a,b=[1],[0,1]
    while m:
        if m&1:
            a=mul(a,b)
        m>>=1
        if m:
            b=mul(b,b)
    return a

def irred(f,p):
    # Degrees 2,3,5 are prime. Only degree-1 proper factors can
    # divide a squarefree divisor of X^(p^d)-X.
    f=trim([c%p for c in f]); d=len(f)-1
    assert prime(d) and f[-1]==1
    if xpower(p**d,f,p)!=[0,1]:
        return False
    a=xpower(p,f,p)+[0,0]
    a[1]=(a[1]-1)%p
    a=trim(a)
    lhs,rhs=f,a
    while rhs:
        lhs,rhs=rhs,rem(lhs[:],rhs,p)
    return len(lhs)==1

def build(p,q,E):
    rng=Random(20261212)
    fs=[];roots=[]
    for d in AXES:
        while True:
            f=[rng.randrange(1,p) for i in range(d)]+[1]
            if irred(f,p):
                break
        while True:
            root=sorted(rng.sample(range(2,q-1),d))
            fq=from_roots(root,q)
            if all(fq):
                break
        roots.append(root)
        fs.append([a+p*((b-a)*pow(p,-1,q)%q) for a,b in zip(f,fq)])
    n=p*q
    z=[rng.randrange(n) for i in range(30)]
    return dict(N=n,E=E,polys=fs,z=z),roots

def main():
    p,q=1_000_000_007,2_147_483_647
    n=p*q
    assert prime(p) and prime(q) and min(p,q)>2*30**2+2
    rng=Random(984792); multiplier=rng.getrandbits(140)|1
    while gcd(multiplier,n*(p-1)*(q-1))!=1:
        multiplier+=2
    E=phi30(p)*multiplier
    assert gcd(E,n*(p-1)*(q-1))==1
    public,rs=build(p,q,E)
    fs,z=public['polys'],public['z']
    assert all(gcd(c,n)==1 for f in fs for c in f) and all(gcd(c,n)==1 for c in z)
    assert all(irred(f,p) for f in fs)
    assert all(all(poly_eval(f,x,q)==0 for x in r) and len(set(r))==d
               for f,r,d in zip(fs,rs,AXES))
    res,delta,v=extract(public)
    assert res==p and len(delta)==900 and all(x%p==0 for x in delta)
    orders=[p**(30//l)-1 for l in AXES]
    ambient=p**30-1
    H=lcm(*orders)
    assert ambient//H==phi30(p) and gcd(ambient,prod(orders))==H
    ap=Ring(p,fs)
    vp={pack(ex):a%p for ex,a in zip(monomials(AXES),v) if a%p}
    assert ap.power(vp,H)=={0:1}
    for t in range(30):
        total=0
        for mask in BITS:
            k=next(k for k in range(30) if all(k%l==(t if bit else 0)%l
                                                 for bit,l in zip(mask,AXES)))
            total+=(-1)**sum(mask)*p**k
        assert total%H==0

    zv=eval_table(AXES,z,rs,q)
    pv=eval_table(AXES,v,rs,q)
    assert all(a!=0 for a in zv.values())
    assert all(pv[k]==pow(x,E,q) for k,x in zv.items())
    dd=[s for s in rs for _ in range(2)]
    vals=eval_table(tuple(map(len,dd)),delta,dd,q)
    witness=None; mismatches=0
    for idx,vv in vals.items():
        ent=[pv[tuple(idx[2*i+b] for i,b in enumerate(mask))] for mask in BITS]
        even=prod(a for a,m in zip(ent,BITS) if sum(m)%2==0)%q
        odd=prod(a for a,m in zip(ent,BITS) if sum(m)%2==1)%q
        assert vv==(even-odd)%q
        if vv:
            mismatches+=1
            if witness is None:
                witness=dict(corners=idx,eight_entries=ent,even=even,odd=odd)
    assert witness and mismatches>0
    g2=extract(dict(public,N=p*p*q))[0]
    assert g2 in (p,p*p)
    # Ordinary predecessor ladder at publicly specified base 2.
    u=E; ladder=[]
    while u%2==0:
        u//=2
    while u<=E:
        ladder.append(gcd(pow(2,u,n)-1,n))
        u*=2
    assert ladder==[1]
    return dict(public_input=public,validation=dict(
        conditioned_fixture_primes=[p,q],native_cutoff=2*30**2+2,
        N_bits=n.bit_length(),E_bits=E.bit_length(),supplied_phi30=phi30(p),
        fixture_multiplier=multiplier,gcd_E_N=gcd(E,n),
        gcd_E_p_predecessor=gcd(E,p-1),gcd_E_q_predecessor=gcd(E,q-1),
        base2_predecessor_ladder=ladder,all_written_coefficients_units=True,
        field_order_index=ambient//H,axes_irreducible_at_p=[irred(f,p) for f in fs],
        separate_frobenius_embeddings_verified=30,split_grid_roots=rs,
        all_coefficients_vanish_at_p=True,
        composite_nonzero_coefficients=sum(x%n!=0 for x in delta),
        split_side_grid_size=len(vals),split_side_mismatches=mismatches,cube_witness=witness,
        coefficient_vector_sha256=hashlib.sha256(json.dumps(delta,separators=(',',':')).encode()).hexdigest(),
        returned_gcd=res,repeated_native_modulus=p*p*q,repeated_native_gcd=g2))

if __name__=='__main__':
    print(json.dumps(main(),indent=2))
