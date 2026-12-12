"""Compare independent GP banks, classwise roots and all published dependency certificates."""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

primary,independent=tuple(json.loads(Path(s).read_bytes()) for s in sys.argv[1:3])
fields={(a['N'],a['ell']):a for a in independent['fields']}
totals=[Fraction(0) for _ in range(6)]
checked=unit=basis_count=zero_count=slots=0
for p in primary:
    n=p['N']; stats=independent['by_input'][str(n)]
    for arm, tag in enumerate(['powers','odd']):
        q=p[tag]
        words=[];coeffs=[];has_nonunit=False
        for fi,f in enumerate(p['fields']):
            gp=fields[n,f['ell']]['banks'][arm]
            for j,(row,rep) in enumerate(zip(f['words'][tag],gp,strict=True)):
                h,k,r=rep
                assert row['public']==h and row['half']==k
                a=h[0];g=math.gcd(n,a)
                assert row['norm_gcd']==g and row['half_gcd']==math.gcd(n,k[0])
                if g==1:
                    assert r in (row['root'],n-row['root'])
                    unit+=1
                else:
                    has_nonunit |= 1<g<n
                    assert row['root'] is None and r<0
                words.append((a,r));coeffs.append((1<<fi) if arm or j==0 else 0)
                checked+=1
        basis=q['basis'];nb=len(basis)
        for dep in basis:
            s=prod=root=1;mask=0
            for j in dep['words']:
                a,r=words[j];assert r>=0
                prod*=a;root=root*r%n;mask^=coeffs[j]
            t=math.isqrt(prod);assert t*t==prod
            z=root*pow(t,-1,n)%n
            assert z in (dep['z'],n-dep['z']) and mask==dep['seed_mask']
            assert dep['cuts']==sorted({math.gcd(n,z-1),math.gcd(n,z+1)}-{1,n})
        basis_count+=nb
        for dep in q['zero_mask_basis']:
            z=1;mask=0
            for j in dep['basis_indices']:
                z=z*basis[j]['z']%n;mask^=basis[j]['seed_mask']
            assert mask==0 and z in (dep['z'],n-dep['z'])
            assert dep['cuts']==sorted({math.gcd(n,z-1),math.gcd(n,z+1)}-{1,n})
        zero_count+=len(q['zero_mask_basis'])
        v=stats[['dyadic','odd'][arm]]
        assert (v['dimension'],v['mask_rank'],v['mixed_zero'],v['actual'])==(q['dimension'],q['seed_rank'],q['invariant_mixed'],q['actual_hit'])
        assert v['dimension']==nb and len(q['zero_mask_basis'])==q['dimension']-q['seed_rank']
        assert Fraction(v['flip_hits'],4096)==Fraction(*q['conditional_probability'])
    counts=stats['joint_00_01_10_11']
    assert counts==[p['paired_counts'][k] for k in ('neither','odd_only','powers_only','both')]
    slots+=sum(counts)
    p00,p01,p10,p11=[Fraction(k,4096) for k in counts]
    x=p10+p11;y=p01+p11
    increments=[x,y,y-x,x*(1-x),y*(1-y),p01+p10-(y-x)**2]
    totals=[a+b for a,b in zip(totals,increments,strict=True)]
print(json.dumps(dict(checked_words=checked,unit_roots=unit,prime_factored_unit_norms=independent['distinct_factored_unit_norms'],
                      primary_basis_rows=basis_count,primary_zero_mask_rows=zero_count,paired_flips=slots,
                      powers_mean=str(totals[0]),odd_mean=str(totals[1]),odd_minus_powers_mean=str(totals[2]),
                      powers_variance=str(totals[3]),odd_variance=str(totals[4]),difference_variance=str(totals[5])),indent=2))
