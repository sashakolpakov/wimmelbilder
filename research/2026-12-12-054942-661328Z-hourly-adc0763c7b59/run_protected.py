"""Build the two complete native-root banks and their coupled conditional sign distributions."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import math
import sys
from pathlib import Path


def gcd_pair(root, n):
    return sorted({math.gcd(root-1,n), math.gcd(root+1,n)}-{1,n})


def index_bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def make_words(n, field):
    from original_verifier import compose, bezout
    from replay_parity import tag

    g = tuple(field['draw']['form'])
    d = field['D']
    h = compose(g,g,d)
    banks = {}
    for arm in ['powers','odd']:
        w, half = h, g
        step = compose(h,h,d) if arm=='odd' else None
        bank = []
        for j in range(64):
            a = w[0]
            check = math.gcd(a,n)
            native = tag(half,w,d,n,bezout) if check==1 else None
            if native is not None:
                assert native*native%n == a%n
            bank.append(dict(public=w,half=half,norm_gcd=check,half_gcd=math.gcd(half[0],n),root=native))
            if j<63:
                if arm=='powers':
                    half,w = w,compose(w,w,d)
                else:
                    half,w = compose(half,h,d),compose(w,step,d)
        banks[arm] = bank
    return dict(ell=field['ell'],D=d,seed=g,key=h,words=banks)


def analyze(n, fields, arm):
    from replay_parity import dependencies

    words = [v for field in fields for v in field['words'][arm]]
    unit = [i for i,w in enumerate(words) if w['norm_gcd']==1]
    excluded = [[i,w['norm_gcd']] for i,w in enumerate(words) if w['norm_gcd']!=1]
    public_cuts = sorted({g for _,g in excluded if g<n})
    half_cuts = sorted({w['half_gcd'] for w in words}-{1,n})
    values = [words[i]['public'][0] for i in unit]
    pivot = {}
    basis, kernel = [], []
    hits = set()
    for mask in dependencies(values):
        labels = [unit[j] for j in index_bits(mask)]
        product = math.prod(words[i]['public'][0] for i in labels)
        square = math.isqrt(product)
        assert square*square==product
        z = math.prod(words[i]['root'] for i in labels)*pow(square,-1,n)%n
        assert z*z % n==1
        cuts = gcd_pair(z,n)
        hits.update(cuts)
        seed_mask = 0
        for i in labels:
            if arm=='odd' or i%64==0:
                seed_mask ^= 1 << (i//64)
        basis.append(dict(words=labels, seed_mask=seed_mask, z=z, cuts=cuts))
        combined = 1 << (len(basis)-1)
        residual, product_z = seed_mask,z
        while residual and residual.bit_length() in pivot:
            old, old_combo, old_z = pivot[residual.bit_length()]
            residual ^= old
            combined ^= old_combo
            product_z = product_z*old_z%n
        if residual:
            pivot[residual.bit_length()] = residual,combined,product_z
        else:
            kernel.append(dict(basis_indices=list(index_bits(combined)), z=product_z, cuts=gcd_pair(product_z,n)))
    invariant_hit = any(v['cuts'] for v in kernel)
    always = invariant_hit or bool(public_cuts)
    theory = Fraction(1) if always else 1-Fraction(1,2**len(pivot))
    hit_by_flip = [
        bool(public_cuts) or any(bool(row['cuts']) ^ bool((flip & row['seed_mask']).bit_count()%2) for row in basis)
        for flip in range(1<<len(fields))
    ]
    assert Fraction(sum(hit_by_flip),len(hit_by_flip))==theory
    assert len(basis) == len(kernel)+len(pivot)
    actual = bool(public_cuts or hits)
    assert hit_by_flip[0] == actual
    result=dict(unit_count=len(unit), excluded=excluded, public_gcds=public_cuts,
                private_half_gcds=half_cuts, dimension=len(basis), seed_rank=len(pivot),
                kernel_dimension=len(kernel), invariant_mixed=invariant_hit, actual_mixed_gcds=sorted(hits),
                actual_hit=actual, conditional_probability=[theory.numerator,theory.denominator],
                basis=basis, zero_mask_basis=kernel)
    return result,hit_by_flip


def work(args):
    n,fields,base,norms = args
    sys.path[:0] = [base,norms]
    words = [make_words(n,field) for field in fields]
    powers,x = analyze(n,words,'powers')
    odd,y = analyze(n,words,'odd')
    counts = [0,0,0,0]
    for a,b in zip(x,y,strict=True):
        counts[int(a)+2*int(b)]+=1
    return dict(N=n,fields=words,powers=powers,odd=odd,
                paired_counts=dict(neither=counts[0],powers_only=counts[1],odd_only=counts[2],both=counts[3]))


def run(base,norms,workers):
    inputs=[]
    for lock in json.loads((base/'primary/lock.json').read_bytes()):
        raw=(base/'primary'/lock['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==lock['sha256']
        item=json.loads(raw)
        assert len(item['fields'])==12
        inputs.append((item['N'],item['fields'],str(base),str(norms)))
    assert len(inputs)==12
    if workers==1:
        return list(map(work,inputs))
    with ProcessPoolExecutor(max_workers=workers) as executor:
        return list(executor.map(work,inputs))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('spread',type=Path)
    parser.add_argument('norms',type=Path)
    parser.add_argument('--workers',type=int,default=1)
    args=parser.parse_args()
    print(json.dumps(run(args.spread.resolve(),args.norms.resolve(),args.workers),separators=(',',':')))
