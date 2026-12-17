"""Local Cartier-factorization check, independent of the original large-index Newton series."""
from pathlib import Path
from itertools import combinations, permutations,product
from math import comb,gcd
from hashlib import sha256
from functools import lru_cache
import json,time
from flint import nmod_poly

HERE=Path(__file__).resolve().parent

def datafile(s):return [json.loads(t) for t in (HERE/s).read_text().splitlines()]

@lru_cache(None)
def local_parts(p,s,kind):
    # Cubic-order arithmetic reduced with polynomial remainder in FLINT, independently
    # from the product table of the original solver. Even rational models use this grade.
    el=lambda val:nmod_poly(val,p)
    poly=el([-1,-2,1,1])
    if kind=='conjugate':Q=[el(t) for t in [[1],[-5,-1],[7,5],[-5,-6],[6]]]; g=1
    elif kind=='triple':Q=[el(t) for t in ([1],[-1,-1],[1,1],[-1])];g=1
    elif kind=='rational':Q=[el([t]) for t in (1,-6,11,-6)];g=1
    else:Q=[el([int(j==0)-int(j==7)]) for j in range(8)];g=3
    # H=Q^((p-1)/2), G=Q^-1/2, both unshifted and only to native-size exponents.
    H=[el([1])]
    for _ in range((p-1)//2):
        new=[el([]) for _ in range(len(H)+len(Q)-1)]
        for i,a in enumerate(H):
            for j,b in enumerate(Q):
                if a and b:new[i+j]+=(a*b)%poly
        H=new
    if kind=='diagonal':
        G=[el([comb(2*(j//7),j//7)*pow(4,-(j//7),p)%p if j%7==0 else 0]) for j in range(g*s)]
    else:
        G=[el([1])];sq=[el([1])];inv=pow(2,-1,p)
        for i in range(1,s):
            rem=sum((G[k]*G[i-k] for k in range(1,i)),el([]))%poly
            orig=sum((Q[k]*sq[i-k] for k in range(1,min(i,len(Q)-1)+1)),el([]))%poly
            G.append((-inv*(orig+rem))%poly);sq.append((2*G[-1]+rem)%poly)
    return poly,g,G,H

def grade(p,s,kind,D,c0,c1):
    poly,g,G,H=local_parts(p,s,kind); el=lambda v:nmod_poly(v,p);zero=el([])
    def mul(x,y):
        a,b=x;c,d=y
        return ((a*c+D*b*d)%poly,(a*d+b*c)%poly)
    def add(x,y):return (x[0]+y[0],x[1]+y[1])
    def scale(x,b):return (b*x[0],b*x[1])
    def eval_lin(seq,cf,pows,cap):
        ans=(zero,zero)
        for k in range(cap+1):
            j=cap-k
            if j<len(seq) and seq[j]:
                fac=cf(k)%p
                if fac:ans=add(ans,mul(pows[k],(fac*seq[j],zero)))
        return ans
    c=(el([c0]),el([c1]));pows=[(el([1]),zero)]
    for _ in range(g*max(p,s)):pows.append(mul(c,pows[-1]))
    A=[];B=[]
    for i in range(1,g+1):
        for j in range(1,g+1):
            m=i*s-j;val=eval_lin(G,lambda k:comb(g+m,k),pows,m)
            A.append((pow(val[0],p,poly),pow(D,(p-1)//2,p)*pow(val[1],p,poly)))
            m=i*p-j;top=(g+1)*(p-1)
            B.append(eval_lin(H,lambda k:(-1)**k*comb(top-m+k,k),pows,m))
    out=[]
    for i,j in product(range(g),repeat=2):
        v=(zero,zero)
        for k in range(g):v=add(v,mul(A[g*i+k],B[g*k+j]))
        tdim=3 if kind in ('triple','conjugate') else 1
        out.append([int(w[l]) for w in v[:2 if c1 else 1] for l in range(tdim)])
    return out


def decode_input_group(file):
    ans={}
    for r in datafile(file):
        div=lambda d:1<d<r['n']
        ds=[any(div(v['diagonal']['gcd']) for v in r['arcs']), any(div(v['diagonal']['first_row_gcd']) for v in r['arcs'])] if 'first_row_gcd' in r['arcs'][0]['diagonal'] else [any(div(v['diagonal']['gcd']) for v in r['arcs']), any(div(gcd(r['n'],*sum(v['diagonal']['matrix'][:2],[]))) for v in r['arcs'])]
        ans[r['name']]=ds
    return ans


def main():
    start=time.process_time(); file=HERE/'tensor-four-cyclotomic-blind.jsonl'; rows=datafile(file.name)
    assert len(rows)==40
    keys=json.loads((HERE/'tensor-diagonal-cartier-repeat-keys.json').read_text())
    three=decode_input_group('tensor-diagonal-fast-repeat-three.jsonl'); bi=decode_input_group('tensor-diagonal-fast-repeat-bielliptic.jsonl')
    results=[];checks=0
    for row in rows:
        n=row['n'];p,q=keys[row['name']];assert p*q==n
        out=[]; hits={k:set() for k in ['i1','i2','i3','all_ideals','source','norm','rows','individual','source_or_norm']}
        for j,arc in enumerate(row['arcs']):
            D,c0,c1=(arc[x] for x in ('D','c0','c1'))
            for r,s in ((p,q),(q,p)):
                for kind,expected in [('diagonal',arc['diagonal']['matrix']),('rational',[arc['rational_source']['coefficient']]),('conjugate',[arc['conjugate_sources']['coefficients'][0]])]:
                    obs=grade(r,s,kind,D,c0,c1)
                    assert obs==[[x%r for x in e] for e in expected],(n,r,j,kind,obs,expected)
                    checks+=len(obs)
                conjug=arc['conjugate_sources']; E=nmod_poly([-1,-2,1,1],r)
                t=nmod_poly([0,1],r)
                for k,P in enumerate((t,(t*t-2)%E,(-(t*t)-t+1)%E)):
                    ref=conjug['coefficients'][0]; v=conjug['coefficients'][k]
                    for index in range(0,len(v),3):
                        assert sum((int(a)*(P**i) for i,a in enumerate(ref[index:index+3])),nmod_poly([],r))%E==nmod_poly(v[index:index+3],r)
            good=lambda z:1<z<n and n%z==0
            for k,b in arc['diagonal']['minor_orders'].items():
                if good(b['ideal']):
                    hits['i'+k].add(b['ideal']);hits['all_ideals'].add(b['ideal'])
                for z in b['single']:
                    if good(z):hits['individual'].add(z)
            for z in arc['diagonal']['row_ideals']:
                if good(z):hits['rows'].add(z)
            for z in [arc['rational_source']['gcd'],*arc['conjugate_sources']['ideals']]:
                if good(z):hits['source'].add(z)
            z=arc['conjugate_sources']['norm_gcd']
            if good(z):hits['norm'].add(z)
        hits['source_or_norm']=hits['norm']|hits['source'];h={k:sorted(v) for k,v in hits.items()}
        rank=lambda v:sum((i*v%7) in (1,2,3) for i in (1,2,3))
        results.append(dict(name=row['name'],n=n,p=p,q=q,rank=[rank(p),rank(q)],good_sources=row['setup_gcd']==1,
                            g7=h,g5=three[row['name']],g6=bi[row['name']]))
    def counts(r):
        return dict(rows=len(r),rank_mismatch=sum(x['rank'][0]!=x['rank'][1] for x in r),
            rank_mismatch_ideals=sum(x['rank'][0]!=x['rank'][1] and bool(x['g7']['all_ideals']) for x in r),
            per_register={k:sum(bool(x['g7'][k]) for x in r) for k in r[0]['g7']},
            ideal_over_source=sum(bool(x['g7']['all_ideals']) and not x['g7']['source_or_norm'] for x in r),
            only_i2=sum(bool(x['g7']['i2']) and not x['g7']['i1'] and not x['g7']['i3'] for x in r),
            new_vs_g5_g6_old=sum(bool(x['g7']['all_ideals']) and not any(x['g5']+x['g6']) for x in r),
            old_g5_det_row=sum(any(x['g5']) for x in r),old_g6_det_row=sum(any(x['g6']) for x in r))
    ans=dict(rows=results,all=counts(results),good=counts([x for x in results if x['good_sources']]),
             native_checked_coefficients=checks,solver_cpu=sum(a[g]['cpu'] for r in rows for a in r['arcs'] for g in ('diagonal','rational_source','conjugate_sources')),
             solver_wall=sum(r['wall'] for r in rows),native_grade_cpu=time.process_time()-start,
             input_sha=rows[0]['panel'],sealed_raw_sha=sha256(file.read_bytes()).hexdigest())
    (HERE/'tensor-four-cyclotomic-grade.json').write_text(json.dumps(ans,indent=1)+'\n')
    print(json.dumps({k:v for k,v in ans.items() if k!='rows'},indent=1))

if __name__=='__main__':main()
