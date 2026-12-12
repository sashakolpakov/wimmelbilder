"""Blind composite-modulus tensor cube extraction and independent j=30 fixture checks."""
import argparse
import hashlib
import json
from itertools import product
from math import gcd, lcm, prod
from pathlib import Path
from random import Random


AXES = (2, 3, 5)
BITS = list(product(range(2),repeat=3))


def monomials(degrees):
    return product(*(range(d) for d in degrees))


def pack(ds):
    # Four binary bits suffice for each raw degree (at most 2*(5-1)).
    return sum(n << (4*i) for i,n in enumerate(ds))


class Ring:
    """Tensor of independent, monic univariate quotients over Z/nZ."""
    def __init__(self,n,polys):
        self.n=n
        self.degrees=tuple(len(f)-1 for f in polys)
        assert all(f[-1]==1 for f in polys) and max(self.degrees)<=8
        self.powers=[]
        for f,d in zip(polys,self.degrees):
            rows=[]
            cur=[1]+[0]*(d-1)
            for k in range(2*d-1):
                rows.append([(i,v) for i,v in enumerate(cur) if v])
                head=cur[-1]
                cur=[(v-head*c)%n for v,c in zip([0]+cur[:-1],f)]
            self.powers.append(rows)

    def mul(self,a,b):
        raw={}
        for i,v in a.items():
            for j,w in b.items():
                raw[i+j]=raw.get(i+j,0)+v*w
        for axis,d in enumerate(self.degrees):
            shift=4*axis
            reduced={}
            for idx,val in raw.items():
                exponent=(idx>>shift)&15
                x=val%self.n
                if not x:
                    continue
                base=idx-(exponent<<shift)
                for t,v in self.powers[axis][exponent]:
                    key=base+(t<<shift)
                    reduced[key]=reduced.get(key,0)+x*v
            raw=reduced
        return {idx:val%self.n for idx,val in raw.items() if val%self.n}

    def power(self,a,n):
        out={0:1}
        while n:
            if n&1:
                out=self.mul(out,a)
            n>>=1
            if n:
                a=self.mul(a,a)
        return out

    def coeffs(self,a):
        return [a.get(pack(e),0) for e in monomials(self.degrees)]


def embed(v,mask):
    return {pack([digit for i,bit in enumerate(mask)
                 for digit in ((0,(idx>>(4*i))&15) if bit else ((idx>>(4*i))&15,0))]):a
            for idx,a in v.items()}


def extract(public):
    """Only the composite input, public multiple, formal polynomials and z are used."""
    n,E,polys,z=map(public.__getitem__,('N','E','polys','z'))
    A=Ring(n,polys)
    C=Ring(n,[f for f in polys for _ in (0,1)])
    vec={pack(e):v%n for e,v in zip(monomials(A.degrees),z,strict=True) if v%n}
    powered=A.power(vec,E)
    left={0:1}; right={0:1}
    for mask in BITS:
        if sum(mask)%2==0:
            left=C.mul(left,embed(powered,mask))
        else:
            right=C.mul(right,embed(powered,mask))
    delta=[(x-y)%n for x,y in zip(C.coeffs(left),C.coeffs(right))]
    return gcd(n,*delta),delta,A.coeffs(powered)


def poly_eval(f,x,p):
    acc=0
    for c in reversed(f):
        acc=(acc*x+c)%p
    return acc


def divides(f,g,p):
    a=list(f); d=len(g)-1
    for k in range(len(a)-1,d-1,-1):
        t=a[k]
        for i,c in enumerate(g):
            a[k-d+i]=(a[k-d+i]-t*c)%p
    return not any(a[:d])


def irreducible(f,p):
    return not any(divides(f,list(lo)+[1],p) for d in range(1,(len(f)-1)//2+1)
                   for lo in monomials([p]*d))


def from_roots(roots,q):
    f=[1]
    for a in roots:
        g=[0]*(len(f)+1)
        for i,v in enumerate(f):
            g[i]=(g[i]-a*v)%q
            g[i+1]=(g[i+1]+v)%q
        f=g
    return f


def phi30(x):
    return x**8+x**7-x**5-x**4-x**3+x+1


def eval_table(degrees,coeff,domains,p):
    # Successive contractions on the value grid are independent of quotient-ring arithmetic.
    vals=list(coeff)
    sizes=list(degrees)
    for axis,domain in enumerate(domains):
        inner=prod(sizes[axis+1:]); outer=prod(sizes[:axis]); d=sizes[axis]
        nxt=[]
        for a in range(outer):
            for x in domain:
                for b in range(inner):
                    total=0
                    for t in range(d-1,-1,-1):
                        total=(total*x+vals[(a*d+t)*inner+b])%p
                    nxt.append(total)
        vals=nxt; sizes[axis]=len(domain)
    return dict(zip(product(*domains),vals,strict=True))


def seed(p,q):
    rng=Random(20261212)
    n=p*q
    polys=[]; roots=[]
    for d in AXES:
        while True:
            fp=[rng.randrange(1,p) for _ in range(d)]+[1]
            if irreducible(fp,p):
                break
        while True:
            rq=sorted(rng.sample(range(2,q-1),d));fq=from_roots(rq,q)
            if all(fq):
                break
        fq_merged=[x+p*((y-x)*pow(p,-1,q)%q) for x,y in zip(fp,fq)]
        polys.append(fq_merged); roots.append(rq)
    mult=rng.randrange(2**58,2**59)|1
    while gcd(mult*phi30(p),n)!=1:
        mult+=2
    E=mult*phi30(p)
    trials=0
    while True:
        trials+=1
        z=[rng.randrange(n) for _ in range(30)]
        if all(gcd(a,n)==1 for a in z) and all(eval_table(AXES,z,roots,q).values()):
            break
    return dict(N=n,E=E,polys=polys,z=z),roots,trials


def fixture_receipt(public,p,q,roots):
    n,E,fs,z=map(public.__getitem__,('N','E','polys','z'))
    result,delta,powered=extract(public)
    assert p*q==n and gcd(E,n)==1 and E%phi30(p)==0 and E%(q-1)!=0
    assert all(gcd(c,n)==1 for f in fs for c in f)
    assert all(gcd(v,n)==1 for v in z)
    assert all(irreducible(f,p) for f in fs)
    assert all(all(poly_eval(f,x,q)==0 for x in rs) for f,rs in zip(fs,roots))
    omitted_order=lcm(*(p**(30//l)-1 for l in AXES))
    assert (p**30-1)//omitted_order==phi30(p)
    Ap=Ring(p,fs)
    target_v={pack(e):x%p for e,x in zip(monomials(AXES),powered) if x%p}
    assert Ap.power(target_v,omitted_order)=={0:1}

    # Each of the 30 pairs of embeddings of the doubled algebra into the target field.
    for j in range(30):
        exps=[]
        for mask in BITS:
            k=next(k for k in range(30) if all(k%l==(j if bit else 0)%l
                                                for bit,l in zip(mask,AXES)))
            exps.append(((-1)**sum(mask))*p**k)
        assert sum(exps)%omitted_order==0
    assert all(c%p==0 for c in delta)

    # All 900 points homomorphisms on the split side; each checks a scalar cube.
    T=eval_table(AXES,z,roots,q)
    V=eval_table(AXES,powered,roots,q)
    assert all(v==pow(T[node],E,q) for node,v in V.items()) and all(T.values())
    domains=[rs for rs in roots for _ in (0,1)]
    cube=eval_table(tuple(map(len,domains)),delta,domains,q)
    different=0; witness=None
    for corners,residual in cube.items():
        entries=[V[tuple(corners[2*i+bit] for i,bit in enumerate(mask))] for mask in BITS]
        left=prod(x for x,mask in zip(entries,BITS) if sum(mask)%2==0)%q
        right=prod(x for x,mask in zip(entries,BITS) if sum(mask)%2==1)%q
        assert residual==(left-right)%q
        if residual:
            different+=1
            if witness is None:
                assert all(corners[2*i]!=corners[2*i+1] for i in range(3))
                witness=dict(corners=list(corners),entries=entries,even=left,odd=right)
    assert witness is not None and result==p
    repeated=dict(public,N=p*p*q)
    repeat_gcd,repeat_delta,_=extract(repeated)
    assert repeat_gcd in (p,p*p) and all(x%p==0 for x in repeat_delta) and repeat_gcd%q!=0
    digest=hashlib.sha256(json.dumps(delta,separators=(',',':')).encode()).hexdigest()
    return dict(conditioned_test_primes=[p,q],phi30_target=phi30(p),
                multiplier=E//phi30(p),native_subgroup_order=omitted_order,
                prime_field_ladder_covers=[E%(p-1)==0,E%(q-1)==0],
                split_roots=roots,target_embedding_checks=30,coordinates_checked=900,
                composite_nonzero_coordinates=sum(x!=0 for x in delta),
                nonzero_residual_evaluations_at_split_prime=different,
                cube_witness=witness,coefficient_vector_sha256=digest,
                extracted_gcd=result,repeated_factor_modulus=repeated['N'],
                extracted_gcd_repeated=repeat_gcd)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--extract',type=Path,help='extract from a receipt or a public fixture JSON')
    args=parser.parse_args()
    if args.extract:
        data=json.loads(args.extract.read_text())
        print(extract(data.get('public_input',data))[0])
    else:
        p,q=17,47
        inputs,roots,trials=seed(p,q)
        print(json.dumps(dict(public_input=inputs,
                              validation=fixture_receipt(inputs,p,q,roots),
                              z_vectors_considered_in_conditioned_fixture=trials),indent=2))
