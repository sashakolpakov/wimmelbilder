"""Verify two-table completeness with independent affine arithmetic on the released small primes."""
from collections import Counter
from itertools import product
from math import comb, gcd
from pathlib import Path
import json
from flint import fmpz

HERE=Path(__file__).resolve().parent


def field_walk(p, coefficients, P, M, count):
    a,b,c=(x%p for x in coefficients)
    P=(P[0]%p,P[1]%p)
    assert (P[1]**2-P[0]**3-a*P[0]**2-b*P[0]-c)%p==0

    def add(pt,other):
        if pt is None:
            return other
        if other is None:
            return pt
        x,y=pt
        t,w=other
        if x==t and (y+w)%p==0:
            return None
        if x==t:
            slope=(3*x*x+2*a*x+b)*pow(2*y,-1,p)%p
        else:
            slope=(w-y)*pow(t-x,-1,p)%p
        nxt=(slope*slope-a-x-t)%p
        return nxt,(slope*(x-nxt)-y)%p

    pt=None
    power=P
    while M:
        if M&1:
            pt=add(pt,power)
        power=add(power,power)
        M//=2
    seq=[]
    for _ in range(count):
        pt=add(pt,P)
        assert pt is not None
        assert (pt[1]**2-pt[0]**3-a*pt[0]**2-b*pt[0]-c)%p==0
        seq.append(pt)
    return seq


def census(row, primes, name, result):
    n=int(row['n'])
    M=1 if name=='short' else n
    cfg=row['setup']
    d,h,k=cfg['D'],int(cfg['h']),int(cfg['k'])
    co=list(map(int,cfg['e2']))
    twist=[c*d**j%n for j,c in enumerate(co,1)]
    B=tuple(map(int,cfg['starts'][1]))
    A=(-d*h*h%n,-k*h*h*d*d%n)
    tables=[]
    for lane,(coeffs,P) in enumerate([(co,B),(twist,A)]):
        points=[field_walk(r,coeffs,P,M,result['lanes'][lane]['seen']) for r in primes]
        pairs=[(i+1,pp,qq) for i,(pp,qq) in enumerate(zip(*points)) if pp[1] and qq[1]]
        assert len(pairs)==result['lanes'][lane]['kept']
        tables.append(pairs)
    events={}
    for test in ('registered','unscaled'):
        hashed=[]
        for i, table in enumerate(tables):
            divs=[pow(d,-1,r) if i==1 and test=='registered' else 1 for r in primes]
            hashed.append({j:(p[0]*divs[0]%primes[0],q[0]*divs[1]%primes[1]) for j,p,q in table})
        def shared(left,right):
            a,b=Counter(left),Counter(right)
            return sum(count*b[x] for x,count in a.items())
        global_count=shared(hashed[0].values(),hashed[1].values())
        counts=[shared((v[l] for v in hashed[0].values()),(v[l] for v in hashed[1].values()))-global_count for l in (0,1)]
        witness=result[test]['witness']
        assert bool(sum(counts))==bool(witness)
        sides=[int(fmpz(d).jacobi(fmpz(r))) for r in primes]
        assert sorted(sides)==[-1,1]
        if test=='registered':
            assert global_count==0 and counts[sides.index(-1)]==0
        if witness:
            x1,x2=(hashed[i][j] for i,j in enumerate(witness['offsets']))
            p=int(witness['divisor'])
            slot=primes.index(p)
            assert x1[slot]==x2[slot] and x1[1-slot]!=x2[1-slot]
            for lane,val in zip(witness['lanes'],witness['values']):
                idx=lane[0]
                assert tuple(int(val)%r for r in primes)==hashed[idx][witness['offsets'][idx]]
            assert gcd(int(witness['values'][0])-int(witness['values'][1]),n)==p
        events[test]={'square_side_pairs':counts[sides.index(1)],'inert_side_pairs':counts[sides.index(-1)],'both_primes':global_count}
    return events


def main():
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    panels={}
    local={}
    for group in ['holdout','known','matched','hard']:
        rows=[json.loads(s) for s in (HERE/f'bielliptic-eigen-cross-{group}.jsonl').read_text().splitlines()]
        assert len(rows)==(160 if group=='holdout' else 28)
        stats=Counter(); per_size={}; scenarios=Counter()
        for row in rows:
            assert 'factor' not in row['setup']
            n=int(row['n'])
            marks={test:[] for test in ('registered','unscaled')}
            small_bits=row['name'].split('-')[1] if group=='holdout' else None
            native={}
            for name,res in row['runs'].items():
                for lane in res['lanes']:
                    stats['guards']+=bool(lane['guard'])
                    stats['ordinate_guards']+=len(lane['ordinate_guards'])
                    stats['global_boundaries']+=bool(lane['global_boundary'])
                    stats['affine_points']+=lane['seen']
                    stats['scalar_additions']+=lane['adds']
                stats['charged_pairs_per_test']+=res['lanes'][0]['kept']*res['lanes'][1]['kept']
                for test in marks:
                    w=res[test]['witness']
                    marks[test].append(bool(w))
                    stats[name+'_'+test]+=bool(w)
                    if w:
                        assert 1<int(w['divisor'])<n and n%int(w['divisor'])==0
                        stats[test+'_equal_indices']+=w['offsets'][0]==w['offsets'][1]
                if group=='holdout' or any(res[t]['witness'] for t in marks):
                    primes=list(map(int,keys[str(n)]))
                    assert primes[0]*primes[1]==n
                    native[name]=census(row,primes,name,res)
            if native:
                local[row['name']]=native
            flags=tuple(any(marks[t]) for t in marks)
            scenarios[str(flags)]+=1
            if small_bits:
                cc=per_size.setdefault(small_bits,Counter())
                for t in marks:
                    cc[t]+=any(marks[t])
                cc['total']+=1
            stats['cpu_s']+=row['cpu_s']
            for t,vals in marks.items():
                stats[t+'_either']+=any(vals)
                stats[t+'_both']+=all(vals)
            stats['n']+=1
        panels[group]=dict(totals=stats,by_size=per_size,paired=scenarios)
    out=dict(panels=panels,native_pair_census=local)
    (HERE/'bielliptic-eigen-cross-grade.json').write_text(json.dumps(out,indent=1)+'\n')
    print(json.dumps(panels,indent=1))


if __name__=='__main__':
    main()
