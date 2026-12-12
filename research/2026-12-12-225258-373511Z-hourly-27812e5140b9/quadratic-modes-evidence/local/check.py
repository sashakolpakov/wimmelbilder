"""Exact local grading and bare-composite shifted norm-prefix controls."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
from math import gcd, isqrt, prod, comb
from pathlib import Path
import argparse
import json
import random

BASE = Path(__file__).resolve().parent
PROTOCOL = '0011a31b710355c8bfe17f40cde2ba8edd23894254509a86043df70a26d2491b'
PRIMES = (5,7,11,13,17,19,23,29,31)


def factors(n):
    out = []
    d = 2
    while d*d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d,e))
        d += 1
    if n > 1:
        out.append((n,1))
    return out


def phi(n):
    return prod((p-1)*p**(e-1) for p,e in factors(n))


def divs(n):
    out = [1]
    for p,e in factors(n):
        out = [d*p**j for d in out for j in range(e+1)]
    return sorted(out)


def mul(x,y,a,n):
    return ((x[0]*y[0]+a*x[1]*y[1])%n,
            (x[0]*y[1]+x[1]*y[0])%n)


def power(x,k,a,n):
    acc = (1,0)
    while k:
        if k & 1:
            acc = mul(acc,x,a,n)
        x = mul(x,x,a,n)
        k //= 2
    return acc


def norm(x,a,n):
    return (x[0]*x[0]-a*x[1]*x[1])%n


def chi(x,p):
    x %= p
    return 0 if not x else (1 if pow(x,(p-1)//2,p)==1 else -1)


def logs(p,a=None):
    m = p-1 if a is None else p*p-1
    pf = [q for q,e in factors(m)]
    choices = range(1,p) if a is None else ((u,v) for u in range(p) for v in range(p) if u or v)
    for g in choices:
        if all((pow(g,m//q,p)!=1 if a is None else power(g,m//q,a,p)!=(1,0)) for q in pf):
            break
    out = {}
    z = 1 if a is None else (1,0)
    for i in range(m):
        assert z not in out
        out[z] = i
        z = z*g%p if a is None else mul(z,g,a,p)
    assert len(out)==m
    return out


def shortest(p, predicate):
    best = None
    shell = []
    for s in range(-p-1,p+2):
        for t in range(-p-1,p+2):
            if (s or t) and predicate(s,t):
                d = s*s+t*t
                if best is None or d < best:
                    best,shell = d,[(s,t)]
                elif d == best:
                    shell.append((s,t))
    assert best is not None
    return {'squared_norm':best,'vectors':sorted(shell)}


def fraction(x,y):
    z = Fraction(x,y)
    return [z.numerator,z.denominator]


def inert(p,h):
    a = next(a for a in range(2,p) if chi(a,p)==-1)
    table = logs(p,a)
    m = p*p-1
    signatures, reps = Counter(), {}
    zero = early = sufficient = 0
    for u,v in product(range(p),repeat=2):
        alpha = (u,v)
        conjugate = (u,-v%p)
        assert power(alpha,p,a,p)==conjugate
        first = next(k for k in range(1,p+1,2) if power(alpha,k,a,p)==conjugate)
        order = None if alpha==(0,0) else m//gcd(m,table[alpha])
        expected = 1 if order is None else next(k for k in range(1,p+1,2) if (p-k)%order==0)
        assert first==expected
        early += first<p
        if order and order>p-1:
            assert first==p
            sufficient += 1
        bank = [((u+i)%p,v) for i in range(h)]
        if (0,0) in bank:
            zero += 1
            continue
        index = gcd(m,*(table[z] for z in bank))
        signatures[index] += 1
        reps.setdefault(index,[u,v])
    assert early <= 1+sum(phi(d) for d in divs(m) if d<=p-1)
    total = sum(signatures.values())
    full = sum(c*d for i,c in signatures.items() for j,d in signatures.items() if gcd(i,j)==1)
    failed = total*total-full
    shell = shortest(p,lambda s,t:(s+p*t)%m==0)
    assert shell == {'squared_norm':p*p+1,'vectors':sorted([(-p,1),(p,-1),(1,-p),(-1,p)])}
    bad = []
    for index,seed in sorted(reps.items()):
        if index>1:
            D=m//index
            bad.append({'index':index,'seed':seed,'repeated_bank_shell':shortest(p,lambda s,t:(s+p*t)%D==0)})
    return {'p':p,'h':h,'nonresidue':a,'seeds':p*p,'zero_banks':zero,
            'unit_signature_counts':dict(sorted(signatures.items())),
            'two_bank_all_unit_pairs':total*total,'two_bank_full_pairs':full,
            'two_bank_nonfull_unit_pairs':failed,'two_bank_full_probability':fraction(full,p**4),
            'first_row_early_hits':early,'first_row_high_order_count':sufficient,
            'early_hit_upper_numerator':1+sum(phi(d) for d in divs(m) if d<=p-1),
            'full_shortest_shell':shell,'nonfull_signature_examples':bad}


def determinant_index(rows,m):
    columns=list(rows)+[(m,0),(0,m)]
    return gcd(*(abs(a*d-b*c) for (a,b),(c,d) in combinations(columns,2)))


def split(p,h):
    m=p-1
    table=logs(p)
    characters=[(ell,u,v) for ell,e in factors(m)
                for u,v in ([(1,b) for b in range(ell)]+[(0,1)])]
    signatures,reps=Counter(),{}
    contained=[0]*len(characters)
    zero=0
    for x,y in product(range(p),repeat=2):
        if any((x+i)%p==0 or (y+i)%p==0 for i in range(h)):
            zero+=1
            continue
        rows=[(table[(x+i)%p],table[(y+i)%p]) for i in range(h)]
        mask=0
        for j,(ell,u,v) in enumerate(characters):
            if all((u*a+v*b)%ell==0 for a,b in rows):
                mask |= 1<<j
                contained[j]+=1
        signatures[mask]+=1
        reps.setdefault(mask,{'seed':[x,y],'logs':rows})
    for count,(ell,u,v) in zip(contained,characters):
        bound=Fraction(1,ell**h)+(Fraction(4*h*h,p) if u*v else Fraction(2*h*(isqrt(p)+1),p))
        assert Fraction(count,p*p)<=bound
    full=0
    checks=0
    for a,ca in signatures.items():
        for b,cb in signatures.items():
            criterion=(a&b)==0
            assert criterion == (determinant_index(reps[a]['logs']+reps[b]['logs'],m)==1)
            checks+=1
            if criterion:
                full+=ca*cb
    total=sum(signatures.values())
    shell=shortest(p,lambda s,t:s%m==0 and t%m==0)
    assert shell=={'squared_norm':m*m,'vectors':sorted([(-m,0),(m,0),(0,-m),(0,m)])}
    bad=[]
    for mask,rep in sorted(reps.items()):
        if mask:
            rows=rep['logs']
            bad.append({'kernel_mask':mask,'seed':rep['seed'],
                        'repeated_bank_shell':shortest(p,lambda s,t:all((s*a+t*b)%m==0 and (s*b+t*a)%m==0 for a,b in rows))})
    return {'p':p,'h':h,'seeds':p*p,'zero_banks':zero,
            'character_kernels':characters,'kernel_containment_counts':contained,
            'unit_signature_counts':dict(sorted(signatures.items())),
            'two_bank_all_unit_pairs':total*total,'two_bank_full_pairs':full,
            'two_bank_nonfull_unit_pairs':total*total-full,
            'two_bank_full_probability':fraction(full,p**4),
            'independent_minor_checks':checks,'full_shortest_shell':shell,
            'nonfull_signature_examples':bad}


def word_control(p,h):
    words=[tuple(chi(x+i,p) for i in range(h)) for x in range(p)]
    hist=Counter(words)
    valid=[w for w in words if 0 not in w]
    moments=[]
    for mask in range(1<<h):
        moments.append(sum(prod(w[i] for i in range(h) if mask>>i&1) for w in valid))
    walsh=sum(x*x for x in moments)
    assert walsh%(1<<h)==0
    collisions=sum(c*c for c in hist.values())
    assert collisions==walsh//(1<<h)+h
    offdiag=collisions-p
    assert offdiag==walsh//(1<<h)-(p-h)
    sqrt_upper=isqrt(p)+1
    bound=(p-h)**2+sum(comb(h,s)*((s-1)*sqrt_upper+h-s)**2 for s in range(1,h+1))
    assert walsh<=bound
    blockers=zero_blockers=0
    for x,y in product(range(p),repeat=2):
        for i in range(h):
            if words[x][i] != words[y][i]:
                xx,yy=(x+i)%p,(y+i)%p
                assert all((pow(xx,k,p)-yy)*(pow(yy,k,p)-xx)%p != 0 for k in range(1,2*p,2))
                blockers+=1
                zero_blockers+=not(xx and yy)
    return {'p':p,'h':h,'word_collision_pairs':collisions,'offdiagonal_collision_pairs':offdiag,
            'walsh_square_sum':walsh,'walsh_upper_numerator':bound,
            'collision_probability':fraction(collisions,p*p),
            'blocking_rows_checked':blockers,'one_zero_blocking_rows':zero_blockers}


def public_prefix(n,a,seeds,h,cap=13):
    """Bare-modulus computation; its only returned arithmetic readings are bits."""
    rows=[((u+i)%n,v) for u,v in seeds for i in range(h)]
    accum=[(1,0)]*len(rows)
    powers=list(rows)
    squares=[mul(z,z,a,n) for z in rows]
    out=[]
    for k in range(1,cap+1,2):
        for i,(z,zk) in enumerate(zip(rows,powers)):
            difference=((zk[0]-z[0])%n,(zk[1]+z[1])%n)
            accum[i]=mul(accum[i],difference,a,n)
            powers[i]=mul(powers[i],squares[i],a,n)
        out.append(gcd(n,*(norm(z,a,n) for z in accum))>1)
    return out


def native_prefix(p,a,seeds,h,cap=13):
    rows=[((u+i)%p,v%p) for u,v in seeds for i in range(h)]
    root=next((x for x in range(p) if x*x%p==a%p),None)
    hits=[]
    coherent=[]
    for k in range(1,cap+1,2):
        flags=[]
        strict=[]
        for u,v in rows:
            if root is not None:
                x,y=(u+v*root)%p,(u-v*root)%p
                left,right=pow(x,k,p)==y,pow(y,k,p)==x
                flags.append(left or right)
                strict.append(left and right)
            else:
                z=power((u,v),k,a%p,p)
                hit=z==(u,-v%p)
                flags.append(hit)
                strict.append(hit)
        hits.append(flags)
        coherent.append(all(strict))
    first=[next((2*j+1 for j in range(len(hits)) if hits[j][i]),None) for i in range(len(rows))]
    law=[all(t is not None and t<=k for t in first) for k in range(1,cap+1,2)]
    common=[all(flags) for flags in hits]
    return {'p':p,'character':chi(a,p),'row_first_hits':first,'prefix_bits':law,
            'same_exponent_norm_bits':common,'same_exponent_ring_bits':coherent}


def composite_controls():
    ns=(25,35,49,55,77,125,143,175,245,385,625,1001)
    records=[]
    counts=Counter()
    for n in ns:
        fs=factors(n)
        rng=random.Random(202612122233+n)
        for trial in range(40):
            while True:
                a=rng.randrange(n)
                if gcd(a,n)==1:
                    break
            seeds=[(rng.randrange(n),rng.randrange(n)) for _ in range(2)]
            for h in (3,4):
                bits=public_prefix(n,a,seeds,h)
                native=[native_prefix(p,a,seeds,h) for p,e in fs]
                expected=[any(row['prefix_bits'][j] for row in native) for j in range(7)]
                assert bits==expected
                first=next((2*j+1 for j,b in enumerate(bits) if b),None)
                target=min((row['p'] for row in native if row['character']==-1),default=None)
                if target is not None:
                    assert bits[(target-1)//2]
                same=next((2*j+1 for j in range(7) if any(row['same_exponent_norm_bits'][j] for row in native)),None)
                outcome=('least_inert' if first==target and target is not None else
                         'absent_no_inert' if first is None and target is None else
                         'incidental_no_inert' if target is None else 'earlier_than_least_inert')
                counts[f'h={h}/{outcome}']+=1
                if first is not None and (same is None or first<same):
                    counts[f'h={h}/prefix_before_any_common_exponent']+=1
                records.append({'n':n,'trial':trial,'h':h,'public_a':a,'public_seeds':seeds,
                                'public_prefix_bits':bits,'grader_factorization':fs,'native_grader':native,
                                'first_prefix':first,'least_inert':target,'first_common_norm_exponent':same,'outcome':outcome})
    return records,dict(sorted(counts.items()))


def main(path):
    assert sha256((BASE/'protocol.md').read_bytes()).hexdigest()==PROTOCOL
    inert_rows=[inert(p,h) for p in PRIMES for h in (3,4)]
    split_rows=[split(p,h) for p in PRIMES for h in (3,4)]
    words=[word_control(p,h) for p in PRIMES for h in (3,4)]
    records,counts=composite_controls()
    data=''.join(json.dumps(r,sort_keys=True,separators=(',',':'))+'\n' for r in records).encode()
    if path:
        path.write_bytes(data)
    result={'protocol_sha256':PROTOCOL,'inert':inert_rows,'split':split_rows,'legendre_words':words,
            'composite_outcomes':counts,'composite_records':len(records),
            'transcript_bytes':len(data),'transcript_sha256':sha256(data).hexdigest(),
            'all_assertions_passed':True,'scope':'Exact finite forward grading; no bare-input generation or large-prefix acquisition theorem.'}
    print(json.dumps(result,sort_keys=True,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--transcript',type=Path)
    main(parser.parse_args().transcript)
