"""Verify compressed public residues offline, optionally against the original full tables."""
import argparse
from hashlib import sha256
import json
from math import gcd
from urllib.request import urlopen

from hecke import BASE, evaluate, load_prime_tables, read_coefficients

def remainder_rows(terms,n):
    return sorted((i,j,c%n) for (i,j),c in terms.items() if c%n)

def verify_original(n,entry,rows):
    with urlopen(entry["url"],timeout=45) as response:
        data=response.read(entry["bytes"]+1)
    assert len(data)==entry["bytes"] and sha256(data).hexdigest()==entry["sha256"]
    assert remainder_rows(read_coefficients(data),n)==rows

def specialize(terms,x,n):
    degree=max(i for i,j in terms)
    coeff=[0]*(degree+1)
    for (i,j),c in terms.items():
        coeff[j]=(coeff[j]+c*pow(x,i,n))%n
        if i!=j:
            coeff[i]=(coeff[i]+c*pow(x,j,n))%n
    return list(reversed(coeff))

def resultant(f,g):
    # Fraction-free Sylvester determinant over integer lifts. All operations
    # commute with reducing the final determinant modulo the composite.
    m,n=len(f)-1,len(g)-1
    rows=[[0]*i+f+[0]*(n-i-1) for i in range(n)]
    rows.extend([0]*i+g+[0]*(m-i-1) for i in range(m))
    previous=sign=1
    for k in range(m+n-1):
        if not rows[k][k]:
            j=next((j for j in range(k+1,m+n) if rows[j][k]),None)
            if j is None: return 0
            rows[k],rows[j]=rows[j],rows[k]
            sign=-sign
        pivot=rows[k][k]
        for i in range(k+1,m+n):
            first=rows[i][k]
            for j in range(k+1,m+n):
                v=rows[i][j]*pivot-first*rows[k][j]
                assert v%previous==0
                rows[i][j]=v//previous
            rows[i][k]=0
        previous=pivot
    return sign*rows[-1][-1]

def run(fetch=False):
    source=json.loads((BASE/'tables.json').read_text())
    small=load_prime_tables()
    # The fixed public input levels alone select both numerical polynomials.
    modes={}
    for n in (35,55):
        snapshot=json.loads((BASE/'coefficients'/f'phi_{n}-mod-{n}.json').read_text())
        rows=[tuple(v) for v in snapshot['nonzero triangular residues']]
        assert rows==sorted(set(rows))
        if fetch: verify_original(n,source[str(n)],rows)
        coeff={(i,j):v for i,j,v in rows}
        assert len(coeff)==len(rows)
        ans=evaluate(coeff,2*1728,1728**2,n)
        modes[n]={'residue':ans,'gcd':gcd(ans,n),'stored triangular residues':len(rows)}
    for n,p,q in ((35,5,7),(55,5,11)):
        out=modes[n]; z=out['residue']
        res=resultant(specialize(small[p],1728,n),specialize(small[q],1728,n))%n
        assert res==z
        native={}
        for r,l in ((p,q),(q,p)):
            v=evaluate(small[l],2*1728,1728**2,r)
            native[r]=pow(v,2,r)
            assert native[r]==z%r
        assert out['gcd']==q
        out['independent resultant']=res
        out['known-prime Kronecker check']=native
    assert source['65'].get('over_limit')
    return {'single public level':modes,'over original download cap':[65],'j':1728}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fetch',action='store_true',help='also verify the original full MIT tables')
    args=parser.parse_args()
    print(json.dumps(run(args.fetch),sort_keys=True,indent=2))
