"""Verify the complete known-factor benchmark by independent local PARI addition."""
from collections import Counter, defaultdict
from hashlib import shake_256
from itertools import product
import json
from math import gcd
from pathlib import Path
import subprocess

HERE=Path(__file__).resolve().parent
GP=r'''
grade(p,d,h,k,L,extra,depth)={
 my(a=k^2-2*h-d,b=h^2+2*h*d,c=-h^2*d,ss=kronecker(d,p),
 s=if(ss==1,sqrt(Mod(d,p)),ffgen(Mod(1,p)*(x^2-d),'s)),base=s^0,
 E=ellinit([0,b*base,0,a*c*base,c^2*base]),U=[(-h*d+k*h*s)*base,k*h^2*s],V=[(-h*d-k*h*s)*base,-k*h^2*s],
 A=[0],B=[0],rs=vector(L,i,[-1,-1]),pts=vector(4),cur);
 for(i=1,L,A=elladd(E,A,U); B=elladd(E,B,V);
 if(ss==1,rs[i]=[if(#A>1,lift(A[1]),-1),if(#B>1,lift(B[1]),-1)],
 if(#A>1&&#B>1&&A[1]==B[1],rs[i]=[A[1],B[1]])));
 for(j=1,4,
 E=ellinit([0,extra[j][1],0,extra[j][2],extra[j][3]],p);
 U=Mod(1,p)*[extra[j][4],extra[j][5]]; if(!ellisoncurve(E,U),error("start"));
 cur=U;pts[j]=vector(depth[j],i,cur=elladd(E,cur,U);if(#cur>1,lift(cur[1]),-1)));
 print([rs,pts]);
}
'''


def ticket(n,tag):
    bits=n.bit_length()
    for i in range(10000):
        b=shake_256(f'bielliptic-prescribed-row/v1/{n}/{tag}/{i}'.encode()).digest((bits+7)//8)
        x=int.from_bytes(b,'big')%2**bits
        if x<n:
            return x
    raise ArithmeticError(tag)


def exact_inputs(n,cfg):
    h,k,d=map(int,(cfg['h'],cfg['k'],cfg['D']))
    a,b,c=k*k-2*h-d,h*h+2*h*d,-h*h*d
    x=int(cfg['x0'])
    curves=[[a,b,c,h,k*h],[b,a*c,c*c,-h*d,c*k*pow(x,-1,n)]]
    for j in (2,3):
        for retry in range(100):
            u,x,y=[ticket(n,f'multisection/{j}/{retry}/{t}') for t in ('a','x','y')]
            v=(y*y-x**3-u*x)%n
            if gcd(6*x*y*(4*u**3+27*v*v),n)==1:
                curves.append([0,u,v,x,y])
                break
    assert len(curves)==4
    return [[z%n for z in row] for row in curves]


def native(row,cfg,pq,wide,shape):
    n=int(row['n'])
    coeff=exact_inputs(n,cfg)
    h,k,d=map(int,(cfg['h'],cfg['k'],cfg['D']))
    prog=[f'grade({r},{d},{h%r},{k%r},{row["targets"]},{coeff},{[wide,wide,*shape[2:]]})' for r in pq]
    result=subprocess.run(['gp','-fq'],input=GP+'\n'+'\n'.join(prog)+'\n',text=True,capture_output=True,check=True)
    if result.stderr.strip():
        raise ValueError(result.stderr)
    return [json.loads(v) for v in result.stdout.splitlines() if v.startswith('[')]


def grade(row,cfg,pq,wide,shape):
    n=int(row['n'])
    assert n==pq[0]*pq[1] and not row['curve_guards'] and row['target_ladder_guard'] is None
    native_data=native(row,cfg,pq,wide,shape)
    tables=[]
    for prime,(roots,coords) in zip(pq,native_data):
        assert all(x!=-1 for axis in coords for x in axis)
        rootmap=defaultdict(set)
        for m,pair in enumerate(roots,1):
            for x in pair:
                if x!=-1:
                    rootmap[x].add(m)
        tables.append(rootmap)
        split=pow(cfg['D'],(prime-1)//2,prime)==1
        if row['certified_degree'] is not None:
            assert len(rootmap)==(row['certified_degree'] if split else 0)
    scalar=[[ticket(n,f'multisection/scalar/{i}/{j}') for j in range(2,z+2)] for i,z in enumerate(shape)]
    graded={}
    for name in ('two','four','scalar'):
        lengths=[wide,wide] if name=='two' else shape
        matches=[{},{}]
        for side,(prime,(_,coords)) in enumerate(zip(pq,native_data)):
            active=scalar if name=='scalar' else coords
            for pos in product(*(range(z) for z in lengths)):
                t=sum(active[i][v] for i,v in enumerate(pos))%prime
                if t in tables[side]:
                    matches[side][pos]=(t,tables[side][t])
        witnesses=[]
        for side in (0,1):
            for pos,(t,roots) in matches[side].items():
                for m in roots-matches[1-side].get(pos,(None,set()))[1]:
                    witnesses.append((pos,m,pq[side],t))
        witnesses.sort()
        report=row[name]['hit']
        assert bool(report)==bool(witnesses)
        if report:
            pos,m,r,t=witnesses[0]
            assert (tuple(i-2 for i in report['indices']),report['m'],int(report['factor']))==(pos,m,r)
            assert int(report['T'])%r==t
        graded[name]=len(witnesses)
    return graded


if __name__=='__main__':
    keys=json.loads((HERE/'bielliptic-horizontal-grading-keys.json').read_text())
    output={}
    for group in ('holdout','known','matched','hard'):
        rows=list(map(json.loads,(HERE/f'bielliptic-conjugate-multisection-{group}.jsonl').read_text().splitlines()))
        assert len(rows)==(160 if group=='holdout' else 28)
        config={q['name']:q['setup'] for q in map(json.loads,(HERE/f'bielliptic-prescribed-row-{group}.jsonl').read_text().splitlines())}
        wide,shape=(64,[8]*4) if group=='holdout' else (32,[8,8,4,4])
        stats=Counter()
        census={}
        for row in rows:
            name=row['name']; n=int(row['n'])
            stats['rows']+=1
            stats['squarefree_certificates']+=row['certificate_guard'] is None
            stats['guard_splits']+=int(row['certificate_guard'] is not None and 1<int(row['certificate_guard']['gcd'])<n)
            for key in ('two','four','scalar'):
                hit=row[key]['hit']
                stats[key+'_splits']+=bool(hit)
                stats[key+'_cpu']+=row[key]['cpu']
                if hit:
                    assert 1<int(hit['factor'])<n and n%int(hit['factor'])==0
            stats['prep_cpu']+=row['prep_cpu']+row['curve_prep_cpu']
            if group!='hard':
                census[name]=grade(row,config[name],list(map(int,keys[str(n)])),wide,shape)
            else:
                assert row['certified_degree']==256
                assert not row['curve_guards'] and row['target_ladder_guard'] is None
                assert [row[z]['tested'] for z in ('two','four','scalar')]==[1024]*3
        output[group]=dict(totals=stats,native_witness_counts=census)
        print(group,stats,flush=True)
    (HERE/'bielliptic-conjugate-multisection-grade.json').write_text(json.dumps(output,indent=1)+'\n')
