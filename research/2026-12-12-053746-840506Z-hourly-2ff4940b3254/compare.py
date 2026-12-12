"""Compare the pooled native tags and the pairwise ordinary integer norm references."""
import argparse
import json
import math
import sys
from pathlib import Path


def compare_reference(N, D, a, b, r, s):
    v = 4*a*b+D
    if v < 0:
        return None
    u = math.isqrt(v)
    if u*u != v:
        return None
    divisors = {math.gcd(2*r*s+sign*u,N) for sign in (-1,1)}
    return sorted(d for d in divisors if 1<d<N)


def run(base, parity):
    sys.path.insert(0,str(base))
    sys.path.insert(0,str(parity))
    from original_verifier import bezout, compose, square_times
    from replay_parity import dependencies, tag
    assert compare_reference(2501,-47519,102,118,1502,937) == [41,61]
    primary = base/'primary'
    output = []
    for lock in json.loads((primary/'lock.json').read_bytes()):
        raw = json.loads((primary/lock['name']).read_bytes())
        N = raw['N']
        values,roots,field_ix,refs,mixed_refs = [],[],[],[],[]
        for field in raw['fields']:
            D,draw = field['D'],field['draw']
            h = square_times(tuple(draw['form']),2*abs(D).bit_length()+7,D)
            first = len(values)
            for j in range(64):
                f = compose(h,h,D)
                if j==0:
                    assert f == tuple(draw['key'])
                a = f[0]
                assert math.gcd(a,N)==1
                values.append(a)
                roots.append(tag(h,f,D,N,bezout))
                field_ix.append(field['ell'])
                pos = len(values)-1
                for i in range(first,pos+1):
                    factors = compare_reference(N,D,values[i],a,roots[i],roots[pos])
                    if factors is not None:
                        row = [field['ell'],i-first,j,factors]
                        refs.append(row)
                        if factors:
                            mixed_refs.append(row)
                h = f
        dim, mixed_basis = 0,[]
        for mask in dependencies(values):
            dim+=1
            subset = [i for i in range(len(values)) if (mask >> i) & 1]
            product = math.prod(values[i] for i in subset)
            t = math.isqrt(product)
            assert t*t == product
            z = math.prod(roots[i] for i in subset)*pow(t,-1,N)%N
            assert z*z%N==1
            factors = sorted({g for sign in (-1,1) if 1<(g:=math.gcd(z+sign,N))<N})
            if factors:
                mixed_basis.append(dict(word_positions=[[field_ix[i],i%64] for i in subset],z=z,factors=factors))
        output.append(dict(N=N,pooled_dimension=dim,mixed_basis=mixed_basis,reference_count=len(refs),references=refs))
    return output


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('spread',type=Path)
    p.add_argument('parity',type=Path)
    args=p.parse_args()
    print(json.dumps(run(args.spread.resolve(),args.parity.resolve()),indent=2))
