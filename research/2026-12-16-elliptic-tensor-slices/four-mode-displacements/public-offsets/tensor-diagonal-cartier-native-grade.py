"""Independent finite-field coefficient grading for the quartic and diagonal sections."""
import argparse
import json
from collections import Counter
from functools import lru_cache
from hashlib import sha256, shake_256
from math import comb, gcd, isqrt
from pathlib import Path

from flint import fmpz_mod_poly_ctx


HERE = Path(__file__).resolve().parent
GENUS_TWO = (1,0,0,0,0,0,-1)
QUARTIC = (1,0,0,0,4)
FIRST = dict(plus=(1,0,-2,-3,-2), minus=(1,-4,6,-5,2),
             diagonal=GENUS_TWO, quartic=QUARTIC)
SECOND = dict(plus=(1,-2,0,1,-2), minus=(1,-2,0,-1,2),
              diagonal=GENUS_TWO, elliptic_quotient=(1,0,0,-1))
THREE = dict(cyclotomic=(1,1,1,1,1), four_branches=(1,-10,35,-50,24),
             three_branches=(1,-9,26,-24), diagonal=(1,0,0,0,0,-1))
PANELS = {
    'three-mixed': ('tensor-three-cyclotomic-mixed','tensor-three-cyclotomic-keys','tensor-three-cyclotomic-protocol',THREE),
    'three-repeat': ('tensor-three-cyclotomic-repeat','tensor-diagonal-cartier-repeat-keys','tensor-three-cyclotomic-protocol',THREE),
    'first': ('tensor-diagonal-cartier-small','tensor-diagonal-cartier-keys','tensor-diagonal-cartier-protocol',FIRST),
    'differential': ('cm-formal-differential-small','cm-formal-section-keys','tensor-diagonal-cartier-protocol',{'quartic':QUARTIC}),
    'repeat': ('tensor-diagonal-cartier-repeat','tensor-diagonal-cartier-repeat-keys','tensor-diagonal-cartier-repeat-protocol',SECOND),
}


def arcs(n):
    def public(tag):
        bits=n.bit_length()
        for i in range(10000):
            block=shake_256(f'bielliptic-prescribed-row/v1/{n}/{tag}/{i}'.encode()).digest((bits+7)//8)
            value=int.from_bytes(block,'big')%(1<<bits)
            if value<n:
                return value
    return [(0,0,0),(0,1,0)]+[tuple(public(f'formal/arcs/{j}/{k}') for k in ('D','c0','c1')) for j in range(2)]


@lru_cache(None)
def inverse_square_series(p,q,degree):
    # Q G^2 = 1. At degree k the leading triangular coefficient is always 2.
    values=[1]
    squares=[1]
    for k in range(1,degree+1):
        preceding=sum(q[j]*squares[k-j] for j in range(1,min(k,len(q)-1)+1))
        interior=sum(values[j]*values[k-j] for j in range(1,k))
        v=(-preceding-interior)*pow(2,-1,p)%p
        values.append(v)
        squares.append((2*v+interior)%p)
    return values


@lru_cache(None)
def native_polynomial(p,q):
    ctx=fmpz_mod_poly_ctx(p)
    polynomial=ctx(list(q))
    assert polynomial.degree()==len(q)-1 and polynomial.gcd(polynomial.derivative()).degree()==0
    return tuple(map(int,(polynomial**((p-1)//2)).coeffs()))


@lru_cache(None)
def binomial(n,k,p):
    return comb(n,k)%p


def grade_local(p, partner, q, g, data):
    d, c0, c1=(value%p for value in data)
    def prod(x,y):
        a,b=x
        c,e=y
        return (a*c+d*b*e)%p, (a*e+b*c)%p
    def add(x,y):
        return (x[0]+y[0])%p,(x[1]+y[1])%p
    def minus(x,y):
        return (x[0]-y[0])%p,(x[1]-y[1])%p
    def sc(v,b):
        return v[0]*b%p,v[1]*b%p
    def determinant(matrix):
        return matrix[0] if g==1 else minus(prod(matrix[0],matrix[3]),prod(matrix[1],matrix[2]))
    eps=pow(d,(p-1)//2,p)
    def frob(v):
        return v[0],eps*v[1]%p
    powers=[(1,0)]
    for _ in range(g*max(p,partner)):
        powers.append(prod(powers[-1],(c0,c1)))
    def eval_coeff(weights):
        return tuple(sum(powv[d]*a for powv,a in zip(powers,weights))%p for d in (0,1))
    H0=native_polynomial(p,q)
    coeff=inverse_square_series(p,q,g*partner-1)
    ceiling=(g+1)*(p-1)
    h, a=[],[]
    for i in range(1,g+1):
        for j in range(1,g+1):
            mh=p*i-j
            h.append(eval_coeff([((-1)**k)*binomial(ceiling-mh+k,k,p)*H0[mh-k]
                                 if mh-k<len(H0) else 0 for k in range(mh+1)]))
            ma=partner*i-j
            a.append(frob(eval_coeff([binomial(g+ma,k,p)*coeff[ma-k] for k in range(ma+1)])))
    result=[]
    for i in range(g):
        for j in range(g):
            total=(0,0)
            for k in range(g):
                total=add(total,prod(a[g*i+k],h[g*k+j]))
            result.append(total)
    return result,determinant(result),h,determinant(h)


def run(panel, fast=False):
    stem,key,protocol,models=PANELS[panel]
    if fast:
        stem={'repeat':'tensor-diagonal-fast-repeat-bielliptic',
              'three-repeat':'tensor-diagonal-fast-repeat-three'}[panel]
    rows=[json.loads(s) for s in (HERE/(stem+'.jsonl')).read_text().splitlines()]
    keys=json.loads((HERE/(key+'.json')).read_text())
    assert {r['name'] for r in rows}==keys.keys() and len(rows)==(55 if panel=='three-mixed' else 40)
    digest=sha256((HERE/(protocol+'.md')).read_bytes()).hexdigest()
    receipt, counts, hits = {}, Counter(), Counter()
    for row in rows:
        name,n=row['name'],row['n']
        pq=keys[name]
        assert len(pq)==2 and pq[0]*pq[1]==n and pq[0]!=pq[1]
        assert all(all(r%i for i in range(2,isqrt(r)+1)) for r in pq)
        assert row['protocol_sha256']==digest
        orders={}
        mask={k:[] for k in models}
        sources = ('cyclotomic','four_branches','three_branches') if models==THREE else ('plus','minus')
        for data,arc in zip(arcs(n),row['arcs'],strict=True):
            assert data==(arc['D'],arc['c0'],arc['c1'])
            flags={}
            for model,q in models.items():
                g=2 if model=='diagonal' else 1
                predicted=1
                first_row_gcd=1
                ranks=[]
                for p in pq:
                    m,det,h,det_h=grade_local(p,n//p,q,g,data)
                    stored=arc[model]
                    actual=[tuple(t%p for t in z) for z in stored['matrix']]
                    assert m==actual and det==tuple(t%p for t in stored['det']),(name,model,p,data)
                    if det==(0,0):
                        predicted*=p
                    if g==2 and all(t==(0,0) for t in m[:2]):
                        first_row_gcd*=p
                    if data==(0,0,0):
                        rank=g if det_h!=(0,0) else int(any(t!=(0,0) for t in h))
                        ranks.append(rank)
                        if model=='diagonal':
                            expected = ({1:2,2:1,3:1,4:0}[p%5] if models==THREE else
                                        (2 if p%6==1 else 0))
                            assert rank==expected
                    counts['native_matrices']+=1
                    counts['native_entries']+=g*g
                assert predicted==arc[model]['gcd']==gcd(n,*arc[model]['det'])
                if models==THREE and model=='diagonal':
                    assert first_row_gcd==arc[model]['first_row_gcd']==gcd(n,*arc[model]['matrix'][0],*arc[model]['matrix'][1])
                    mask.setdefault('diagonal_first_row',[]).append(first_row_gcd)
                    hits['diagonal_first_row_proper_arcs']+=1<first_row_gcd<n
                if ranks:
                    orders[model]=ranks
                flags[model]=1<predicted<n
                mask[model].append(predicted)
                counts['integer_determinants']+=1
                hits[model+'_proper_arcs']+=flags[model]
            if 'diagonal' in models and flags['diagonal']:
                hits['diagonal_arcs_all_sources_miss']+=not any(flags[key] for key in sources)
                hits['diagonal_arcs_all_scalar_miss']+=all(not v for k,v in flags.items() if k!='diagonal')
        positive={k:any(1<v<n for v in vs) for k,vs in mask.items()}
        for k,value in positive.items():
            hits[k+'_inputs']+=value
        if 'diagonal' in models:
            a=positive['diagonal'] and not any(positive[key] for key in sources)
            b=positive['diagonal'] and not any(positive[key] for key in models if key!='diagonal')
            hits['diagonal_inputs_all_sources_miss']+=a
            if models==THREE:
                row_extra=positive['diagonal_first_row'] and not any(positive[key] for key in sources)
                hits['diagonal_first_row_only_vs_sources']+=row_extra
                hits['diagonal_either_rank_test_all_sources_miss']+=(a or row_extra)
            hits['diagonal_inputs_all_scalars_miss']+=b
            hits['every_source_ordinary_at_both_primes_on_tensor_only_wins']+=a and all(orders[key]==[1,1] for key in sources)
        receipt[name]=dict(n=n,primes=pq,ranks_at_zero=orders,arc_divisors=mask)
    result=dict(pair_panel=stem,checks=counts,measured=hits,rows=receipt)
    suffix = panel + ('-fast' if fast else '')
    (HERE/('tensor-diagonal-cartier-native-grade-'+suffix+'.json')).write_text(json.dumps(result,indent=1)+'\n')
    print(panel,dict(counts),dict(hits))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('panel',choices=list(PANELS))
    ap.add_argument('--fast',action='store_true')
    args=ap.parse_args()
    run(args.panel,args.fast)
