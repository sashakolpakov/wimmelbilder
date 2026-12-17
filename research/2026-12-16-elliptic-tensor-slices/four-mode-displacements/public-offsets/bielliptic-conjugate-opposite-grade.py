"""Grade the first split and every finite earlier pair by independent PARI elliptic arithmetic."""
import argparse, hashlib,json,math,re,subprocess,time
from collections import Counter,defaultdict
from pathlib import Path

here=Path(__file__).resolve().parent
gs=here/'bielliptic-conjugate-opposite-grade.gp'
arms=['literal','doubled']


def small(r,d,h,k,cap):
    """Naive repeated double/add over an explicit field element represented by a pair."""
    def add(a,b):return ((a[0]+b[0])%r,(a[1]+b[1])%r)
    def neg(a):return (-a[0]%r,-a[1]%r)
    def mul(a,b):return ((a[0]*b[0]+d*a[1]*b[1])%r,(a[0]*b[1]+a[1]*b[0])%r)
    def sub(a,b):return add(a,neg(b))
    def div(a,b):
        norm=(b[0]*b[0]-d*b[1]*b[1])%r
        inv=pow(norm,-1,r);return mul(a,(b[0]*inv%r,-b[1]*inv%r))
    a=(h*h+2*h*d,0);b=((k*k-2*h-d)*(-h*h*d),0)
    def plus(A,B):
        if A is None:return B
        if B is None:return A
        x,y=A;u,v=B
        if x==u:
            if add(y,v)==(0,0):return None
            slope=div(add(b,mul(x,add(mul((3,0),x),mul(a,(2,0))))),mul((2,0),y))
        else:slope=div(sub(y,v),sub(x,u))
        tx=sub(sub(sub(mul(slope,slope),a),x),u)
        return (tx,sub(mul(slope,sub(x,tx)),y))
    def times(n,P):
        Q=None
        while n:
            if n&1:Q=plus(Q,P)
            n//=2
            if n:P=plus(P,P)
        return Q
    roots=[j for j in range(r) if j*j%r==d%r]
    embeddings=[(min(roots),0),(-min(roots)%r,0)] if roots else [(0,1)]
    ans={}
    for ori,s in enumerate(embeddings,1):
        Z=(add((-h*d,0),mul((k*h,0),s)),mul((k*h*h,0),s));bar=(sub((-h*d,0),mul((k*h,0),s)),neg(Z[1]))
        if roots:
            # PARI may choose the other root of D; only the unordered pair is invariant.
            ori=1 if s[0]==min(roots) else 2
        X=[None]+[times(i,Z) for i in range(1,4*cap+1)];Y=[None]+[times(i,bar) for i in range(1,4*cap+1)]
        for scale in [1,2]:
            t={}
            for i in range(2,2*cap+1,2):
                for j in range(1,2*cap,2):
                    aa=X[scale*i];bb=Y[scale*j]
                    if aa is not None and bb is not None and aa[0]==bb[0]:t[i,j]=1 if aa==bb else -1
            ans[ori,scale]=t
    return ans


def gp_run(commands):
    buf=gs.read_text()+'\n'+'\n'.join(commands)+'\nquit;\n'
    proc=subprocess.run(['gp','-fq','-s','160000000'],input=buf,text=True,capture_output=True,check=True)
    assert not proc.stderr.strip(),proc.stderr[:3000]
    found=defaultdict(dict);inf=defaultdict(set);passes={}
    for line in proc.stdout.splitlines():
        t=line.split('|');kind=t[0];i,p=map(int,t[1:3])
        if kind=='pass':passes[i,p]=tuple(map(int,t[3:]))
        elif kind=='nonfinite':inf[i,p].add(int(t[3]))
        elif kind=='hit':
            ori,scale,x,y,sgn=map(int,t[3:])
            found[i,p,ori,scale][x,y]=sgn
        else:raise ValueError(line)
    return passes,inf,found


def main():
    ap=argparse.ArgumentParser();ap.add_argument('panel',choices=['known','hard','holdout','matched','toy']);args=ap.parse_args()
    started=time.monotonic();panel=args.panel
    if panel=='toy':
        rs=(13,103);d,h,k,cap=2,9,4,12
        report={}
        passes,inf,found=gp_run([f'grade(0,{r},{d},{h},{k},{cap},{4*cap});' for r in rs])
        for r in rs:
            flat=small(r,d,h,k,cap)
            for scale in [1,2]:
                gp_signs=[found[0,r,o,scale] for o in range(1,3 if r==103 else 2)]
                py_signs=[flat[o,scale] for o in range(1,3 if r==103 else 2)]
                canon=lambda s:sorted(sorted((i,j,v) for (i,j),v in b.items()) for b in s)
                assert canon(gp_signs)==canon(py_signs)
                report[r,scale]=sum(map(len,py_signs))
        target=dict(D=d,h=h,k=k,cap=cap,checks=[dict(p=r,chi=passes[0,r][0],scale=s,pairs_considered_per_embedding=cap**2,embedding_signed_hits=t) for (r,s),t in report.items()],wall=time.monotonic()-started)
    else:
        keys=json.loads((here/'bielliptic-horizontal-grading-keys.json').read_text())
        rows=list(map(json.loads,(here/f'bielliptic-conjugate-opposite-{panel}.jsonl').read_text().splitlines()))
        cfg={z['n']:z['setup'] for l in (here/f'bielliptic-prescribed-row-{panel}.jsonl').read_text().splitlines() if (z:=json.loads(l))}
        assert len(rows)==(160 if panel=='holdout' else 28)
        cmds=[];reconstructed={};tot=Counter();hits=[]
        for idx,row in enumerate(rows):
            n=int(row['n']);d=row.get('D');c=cfg[row['n']];cap=row['cap']
            assert row['protocol_sha256']==hashlib.sha256((here/'bielliptic-conjugate-opposite-protocol.md').read_bytes()).hexdigest()
            if row['guard']:
                fac=row['guard']['factor']
                if fac:assert 1<int(fac)<n and n%int(fac)==0
                tot['guards']+=1
            if not d:continue
            assert d==int(c['D'])
            assert not row['guard'],'new production arithmetic guard requires independent local grading'
            assert row['finite']==4*cap,'new nonfinite production origin requires masked-prefix audit'
            if row['n'] in keys:primes=tuple(map(int,keys[row['n']]))
            elif any(row[t]['hit'] for t in arms):
                fac=int(next(row[t]['hit']['factor'] for t in arms if row[t]['hit']));primes=(fac,n//fac)
            else:primes=()
            reconstructed[idx]=primes
            if primes:assert math.prod(primes)==n
            for p in primes:
                cmds.append(f"grade({idx},{p},{d},{int(c['h'])%p},{int(c['k'])%p},{cap},{4*cap});")
            for arm in arms:
                w=row[arm]['hit']
                if w:
                    dif=int(w['factor']);assert 1<dif<n and n%dif==0 and w['i']%2==0 and w['j']%2==1
                elif not primes:assert row[arm]['tested']==cap**2
        passes,inf,found=gp_run(cmds) if cmds else ({},{},{})
        for idx,row in enumerate(rows):
            if idx not in reconstructed:continue
            primes=reconstructed[idx];cap=row['cap'];n=int(row['n'])
            if not primes:continue
            assert {passes[idx,p][0] for p in primes}=={1,-1}
            for p in primes:
                assert passes[idx,p][1]==4*cap
                assert not inf[idx,p]
                tot['native_trace_twist_doubled_checks']+=1
            for scale,arm in enumerate(arms,1):
                scan=row[arm];coordinates={}
                for p in primes:
                    for ori in ([1,2] if passes[idx,p][0]==1 else [1]):
                        for pos,sgn in found[idx,p,ori,scale].items():
                            coordinates.setdefault(pos,defaultdict(dict))[p][ori]=sgn
                first=None;global_cnt=0
                for (i,j),record in sorted(coordinates.items()):
                    if len(record)==2:global_cnt+=1;continue
                    p=next(iter(record));first=dict(i=i,j=j,factor=str(p));break
                assert scan['hit']==first and scan['global_norms']==global_cnt
                assert scan['tested']==(cap*first['i']//2 if first else cap*cap)
                tot[arm+'_fully_reconstructed_grids']+=1
                tot[arm+'_both_field_indices']+=sum(len(x)==2 for x in coordinates.values())
                tot[arm+'_all_native_indices']+=len(coordinates)
                if first:
                    pos=first['i'],first['j'];p=int(first['factor'])
                    entry=dict(panel=panel,id=row['name'],n=str(n),**first,arm=arm,scale=scale,cofactor=str(n//p),
                           matching_chi=passes[idx,p][0],matching_embeddings=coordinates[pos][p],other_chi=passes[idx,n//p][0],other_embedding_hits=0)
                    hits.append(entry)
        target=dict(panel=panel,inputs=len(rows),gradeable=len(passes)//2,totals=tot,hits=hits,wall=time.monotonic()-started)
    dest=here/f'bielliptic-conjugate-opposite-grade-{panel}.json';dest.write_text(json.dumps(target,indent=1)+'\n')
    print(panel,target.get('totals',{}),target.get('hits',[]),target['wall'])


if __name__=='__main__':main()
