"""Independent local verification with sparse Cartier coefficients and Lagrange interpolation."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import comb, gcd, isqrt
from pathlib import Path
from random import Random
from time import process_time
import json

here=Path(__file__).resolve().parent


@lru_cache(None)
def local(n,p,d,D,c0,c1,chart):
    g=(d-1)//2
    other=n//p
    D%=p; c0%=p; c1%=p
    def mul(x,y):
        a,b=x; u,v=y
        return (a*u+D*b*v)%p, (a*v+b*u)%p
    def scale(x,a):return x[0]*a%p,x[1]*a%p
    def add(x,y):return (x[0]+y[0])%p,(x[1]+y[1])%p
    zero=(0,0); one=(1,0); powers=[one]
    for _ in range(g*max(p,other)):
        powers.append(mul(powers[-1],(c0,c1)))
    @lru_cache(None)
    def lucas(m,k):
        if k>m:return 0
        ans=1
        while m or k:
            a,b=m%p,k%p
            if a<b:return 0
            ans=ans*comb(a,b)%p;m//=p;k//=p
        return ans
    frob=pow(D,(p-1)//2,p)
    def coeff(i,j,hasse):
        m=(p if hasse else other)*i-j
        width=(g+1)*(p-1); val=zero
        terms=m//d if not hasse else min(m//d,(p-1)//2)
        for t in range(terms+1):
            k=m-d*t
            if hasse:
                w=(-1 if (t+k)%2 else 1)*lucas((p-1)//2,t)*lucas(width-d*t,k)
            else:
                w=lucas(2*t,t)*pow(4,-t,p)*lucas(g+m,k)
            val=add(val,scale(powers[k],w))
        return val if hasse else (val[0],val[1]*frob%p)
    S=[[coeff(i,j,False) for j in range(1,g+1)] for i in range(1,g+1)]
    H=[[coeff(i,j,True) for j in range(1,g+1)] for i in range(1,g+1)]
    def matrix_product(a,b):
        out=[]
        for r in a:
            row=[]
            for col in zip(*b):
                v=zero
                for x,y in zip(r,col):v=add(v,mul(x,y))
                row.append(v)
            out.append(row)
        return out
    M=matrix_product(S,H)
    rand=Random(f'prime-section-compression/v1/{n}/{chart}/{d}')
    def mixer():return [[(rand.randrange(n)%p,0) for _ in range(g)] for _ in range(g)]
    L=mixer();R=mixer()
    A=matrix_product(matrix_product(L,M),R)
    def scalar_det(a):
        a=[row.copy() for row in a]; det=1
        for i in range(len(a)):
            pivot=next((j for j in range(i,len(a)) if a[j][i]),None)
            if pivot is None:return 0
            if pivot!=i:
                a[pivot],a[i]=a[i],a[pivot];det=-det
            v=a[i][i];det=det*v%p;inv=pow(v,-1,p)
            for j in range(i+1,len(a)):
                h=a[j][i]*inv
                a[j][i:]=[(x-h*y)%p for x,y in zip(a[j][i:],a[i][i:])]
        return det%p
    nested=[]
    for k in range(1,g+1):
        # Distinct interpolation nodes give the determinant in Fp[s]/(s²-D).
        value=zero
        for t in range(k+1):
            m=[[ (a+t*b)%p for a,b in row[:k]] for row in A[:k]]
            det=scalar_det(m); num=one; denom=1
            for h in range(k+1):
                if h!=t:num=mul(num,(-h,1));denom=denom*(t-h)%p
            value=add(value,scale(num,det*pow(denom,-1,p)))
        nested.append(value==zero)
    def scalar_rank(table):
        assert all(b==0 for row in table for _,b in row)
        values=[[a for a,_ in row] for row in table]
        rank=0
        for j in range(g):
            pivot=next((i for i in range(rank,g) if values[i][j]),None)
            if pivot is None:continue
            values[rank],values[pivot]=values[pivot],values[rank]
            inverse=pow(values[rank][j],-1,p)
            for i in range(rank+1,g):
                factor=values[i][j]*inverse
                values[i]=[(x-factor*y)%p for x,y in zip(values[i],values[rank])]
            rank+=1
        return rank
    ranks=(scalar_rank(H),scalar_rank(M),scalar_rank(A)) if chart==1 else ()
    return tuple(nested),tuple(v==zero for r in M for v in r) if chart==0 else (),ranks


def grade():
    start=process_time()
    keys=json.loads((here/'tensor-adaptive-holdout-key.json').read_text())
    source=here/'tensor-adaptive-holdout.jsonl'
    records=[json.loads(x) for x in source.read_text().splitlines()]
    assert len(records)==16 and set(keys)=={r['name'] for r in records}
    modes=('fixed5','chosen')
    totals={k:Counter() for k in modes};by_degree={}; costs={k:Counter() for k in modes}
    pos={k:{} for k in modes};checked=Counter(); per=[]
    for record in records:
        n=record['n'];p,q=keys[record['name']]
        assert p*q==n and all(all(r%j for j in range(2,isqrt(r)+1)) for r in (p,q))
        fields={}
        for mode in modes:
            row=record[mode];d=row['degree'];guard=row['guard'];g=(d-1)//2
            gradeguard=gcd(n,6*d*(2**d-1)*((3**d-1)//2))
            assert gradeguard==guard and int(row['n'])==n
            caps=[];divs=set();rank_evidence=None
            for ci,a in enumerate(row['charts']):
                u=local(n,p,d,*a['parameters'],ci);v=local(n,q,d,*a['parameters'],ci)
                want=lambda pair:(p if pair[0] else 1)*(q if pair[1] else 1)
                for j,name in enumerate(('nested_minors','individual_zero_chart')):
                    preds=[want(w) for w in zip(u[j],v[j],strict=True)]
                    assert preds==a[name],(n,mode,ci,name,preds,a[name])
                    checked[name]+=len(preds)
                if ci==1:
                    smaller,larger=sorted((u[2][1],v[2][1]))
                    separating=[k for k,z in enumerate(a['nested_minors'],1) if smaller<k<=larger and 1<z<n]
                    rank_evidence=dict(prime_order=[p,q],hasse=[u[2][0],v[2][0]],
                                       uncompressed=[u[2][1],v[2][1]],after_mixing=[u[2][2],v[2][2]],
                                       separating_minor_orders=separating)
                proper=sorted({v for v in a['nested_minors']+a['individual_zero_chart'] if 1<v<n})
                assert all(n%v==0 and v in (p,q) for v in proper)
                checked['proper_gcds_including_repeats']+=sum(1<v<n for v in a['nested_minors']+a['individual_zero_chart'])
                caps.append(proper);divs.update(proper)
            assert sorted(divs)==row.get('factors',[])
            scores={'section':bool(divs),'guard':1<guard<n,'joint':bool(divs) or 1<guard<n,
                    'zero':bool(caps and caps[0]),'rational_one':bool(len(caps)>1 and caps[1]),
                    'rational_pair':any(caps[:2])}
            pos[mode][n]=scores
            totals[mode].update(scores)
            costs[mode]['four_chart_cpu']+=row['cpu']
            for j,s in enumerate(row['chart_cpu']):costs[mode][str(j)]+=s
            fields[mode]=dict(guard=guard,degree=d,prime_classes=[p%d,q%d],
                              legendre=[pow(t%d,g,d) for t in (p,q)],divisors_by_chart=caps,scores=scores,
                              rational_one_native_ranks=rank_evidence)
            if mode=='chosen':
                counts=by_degree.setdefault(d,Counter())
                counts['inputs']+=1;counts.update(scores)
        if fields['chosen']['degree']==5:
            assert record['chosen']['charts']==record['fixed5']['charts']
        per.append(dict(name=record['name'],n=n,primes=[p,q],methods=fields))
    paired={tag:dict(Counter(('both' if x[tag] and y[tag] else 'adaptive_only' if y[tag] else
                             'fixed_only' if x[tag] else 'neither')
                            for n,x in pos['fixed5'].items() for y in (pos['chosen'][n],)))
            for tag in ('section','guard','joint','zero','rational_one','rational_pair')}
    out=dict(raw_sha256=sha256(source.read_bytes()).hexdigest(),totals=totals,paired=paired,
             by_degree=by_degree,checked=checked,cpu=costs,
             adaptive_select_cpu=sum(r['select_cpu'] for r in records),
             wall=sum(r['wall'] for r in records),grade_cpu=process_time()-start,rows=per)
    (here/'tensor-adaptive-holdout-grade.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'},indent=1))
if __name__=='__main__':grade()
