"""Post-outcome prime-parity and direct-integer check, independent of compare.py."""
import argparse, hashlib, json, math
from pathlib import Path

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def nullity(values, factorizations):
    primes=sorted({p for a in values for p,e in factorizations[str(a)] if e%2})
    positions={p:j for j,p in enumerate(primes)}
    pivots={}
    for a in values:
        v=sum(1<<positions[p] for p,e in factorizations[str(a)] if e%2)
        while v:
            i=v.bit_length()-1
            if i not in pivots:
                pivots[i]=v
                break
            v^=pivots[i]
    return len(values)-len(pivots)

def run(cross,panel):
    scores=json.loads((panel/'scores.json').read_text())
    verified=json.loads((panel/'independent_audit.json').read_text())
    comparison=json.loads((cross/'comparison.json').read_text())
    facts=verified['factorizations']
    assert len(comparison)==12
    output=[]; total_pairs=negative=nonsquare=squares=0
    for row in comparison:
        N=row['N']; fields=[f for f in scores if f['N']==N]
        assert len(fields)==12
        values=[a for f in fields for a in f['leading_norms']]
        assert all(math.gcd(a,N)==1 for a in values)
        dimension=nullity(values,facts)
        assert dimension==row['pooled_dimension']
        by_helper={f['ell']:f for f in fields}
        factors=[]
        for m in row['mixed_basis']:
            assert len({tuple(x) for x in m['word_positions']})==len(m['word_positions'])
            product=math.prod(by_helper[h]['leading_norms'][j] for h,j in m['word_positions'])
            assert math.isqrt(product)**2==product
            z=m['z']; assert z*z%N==1
            got=sorted({math.gcd(z-1,N),math.gcd(z+1,N)})
            assert got==m['factors'] and all(1<g<N and N%g==0 for g in got)
            factors.extend(got)
        count=0
        for f in fields:
            ns=f['leading_norms']
            for i,a in enumerate(ns):
                for b in ns[i:]:
                    total_pairs+=1; v=4*a*b+f['D']
                    if v<0: negative+=1
                    elif math.isqrt(v)**2==v: squares+=1;count+=1
                    else: nonsquare+=1
        assert count==row['reference_count']==len(row['references'])==0
        output.append(dict(N=N,dimension=dimension,mixed_count=len(row['mixed_basis']),
                           factors=sorted(set(factors)),reference_count=count))
    assert total_pairs==299520 and negative+nonsquare+squares==total_pairs and squares==0
    N,D,a,b,r,s=2501,-47519,102,118,1502,937
    assert r*r%N==a and s*s%N==b
    v=4*a*b+D; assert v==625
    u=math.isqrt(v)
    demo=sorted({math.gcd(2*r*s-u,N),math.gcd(2*r*s+u,N)})
    assert demo==[41,61] and math.isqrt(a*b)**2!=a*b
    return dict(scope='post-outcome; prime factorizations reused from the separately verified norm audit',
        pins={str(p.name):sha(p) for p in [
            cross/'design.txt',cross/'compare.py',cross/'comparison.json',
            cross/'combining-native-square-roots-across-twelve-prime-twists.md',
            panel/'scores.json',panel/'independent_audit.json']},
        rows=output,total_dimension=sum(x['dimension'] for x in output),
        mixed_basis_count=sum(x['mixed_count'] for x in output),
        unordered_pairs=total_pairs,negative_values=negative,
        nonnegative_nonsquares=nonsquare,nonnegative_squares=squares,
        selected_demo=dict(N=N,D=D,a=a,b=b,r=r,s=s,value=v,root=u,factors=demo))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cross',type=Path);p.add_argument('panel',type=Path)
    a=p.parse_args();print(json.dumps(run(a.cross,a.panel),indent=2))
