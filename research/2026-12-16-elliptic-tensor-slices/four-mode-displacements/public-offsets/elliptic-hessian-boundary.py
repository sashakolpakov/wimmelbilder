"""Compress directed comparisons by forward propagation of equality."""
import hashlib,json,math,runpy,sys
from pathlib import Path
from time import process_time,perf_counter
from flint import fmpz
here=Path(__file__).resolve().parent
core=runpy.run_path(str(here/'elliptic-hessian-orbit.py'));draw,ladder,L=core['draw'],core['shared']['ladder'],core['L']
J=2048

def affine_prefix(n,s,m):
    x,y=draw(n,s,'x'),draw(n,s,'y');B=(y*y-x**3)%n;N=fmpz(n);early=[];vals=[];batch=[];last=None
    for tag,v in [('x',x),('y',y),('6B',6*B)]:
        g=math.gcd(v,n)
        if g!=1:early.append([tag,str(g)])
    if early:return [],early
    (X,Z),ev=ladder(N,fmpz(x),fmpz(0),fmpz(B),m,audit=True)
    early.extend([f'prefix-{i}',str(g)] for i,g in ev if 1<g<n)
    U,V=(-1728*pow(X,3,N))%N,(B*pow(Z,3,N))%N
    def finish(batch):
        pre=[fmpz(1)]
        for u,v in batch:pre.append(pre[-1]*v%N)
        g=int(pre[-1].gcd(N))
        if g!=1:
            for i,(u,v) in enumerate(batch):
                if (g:=int(v.gcd(N)))!=1:break
            assert g!=1
            if i:finish(batch[:i]);
            early.append([f'hessian-Z-{len(vals)}',str(g)]);return False
        inv=pow(pre[-1],-1,N);block=[0]*len(batch)
        for i in reversed(range(len(batch))):
            u,v=batch[i];block[i]=int(u*(inv*pre[i]%N)%N);inv=inv*v%N
        vals.extend(block);return True
    for i in range(J+1):
        batch.append((U,V))
        if len(batch)==128 or i==J:
            if not finish(batch):break
            batch.clear()
        if i<J:U,V=pow((6912*V-U)%N,3,N),27*(U*U%N)*V%N
    return vals,early

def scan(n,a,b,same=False):
    N=fmpz(n);todo=[];result={'cells':len(a)*(len(a)-1)//2 if same else len(a)*len(b),'boundary':0,'batch_gcd':0,'individual_gcd':0,'comparisons_to_find_global':0,'proper':0,'whole':0,'factors':{}}
    if not a or not b:return result
    def flush():
        prod=fmpz(1)
        for x,y,length,v in todo:prod=prod*v%N
        result['batch_gcd']+=1
        if prod.gcd(N)!=1:
            for x,y,tmax,v in todo:
                def diff(t):return a[x+t]-b[y+t]
                def first(test,hi):
                    lo=-1
                    while hi-lo>1:
                        mid=(hi+lo)//2
                        if test(mid):hi=mid
                        else:lo=mid
                    return hi
                def getg(v):
                    result['individual_gcd']+=1;return math.gcd(v,n)
                gb=getg(v)
                if gb==1:continue
                t0=first(lambda t:getg(diff(t))>1,tmax)
                if gb==n:
                    def whole(t):result['comparisons_to_find_global']+=1;return not diff(t)
                    tn=first(whole,tmax);result['whole']+=1+tmax-tn
                else:tn=tmax+1
                result['proper']+=tn-t0
                if tn>t0:
                    for t in sorted({t0,tn-1}):
                        g=getg(diff(t));assert 1<g<n
                        result['factors'].setdefault(str(g),[x+t,y+t,str(n//g),str(a[x+t]),str(b[y+t])])
        todo.clear()
    for delta in (range(1,len(b)) if same else range(1-len(a),len(b))):
        x=max(-delta,0);y=max(delta,0);tm=min(len(a)-x,len(b)-y)-1
        assert tm>=0
        result['boundary']+=1;todo.append((x,y,tm,a[x+tm]-b[y+tm]));
        if len(todo)==256:flush()
    if todo:flush()
    return result

def run():
    frozen=[json.loads(i) for i in (here/'elliptic-hessian-orbit-sealed.jsonl').read_text().splitlines()];assert len(frozen)==126
    proto=hashlib.sha256((here/'elliptic-hessian-boundary-protocol.md').read_bytes()).hexdigest()
    with (here/'elliptic-hessian-boundary-sealed.jsonl').open('w') as f:
        for old in frozen:
            n=int(old['n']);cpu=process_time();wall=perf_counter();out={'label':old['label'],'cohort':old['cohort'],'n':old['n'],'protocol_sha256':proto,'arms':{}}
            for name,m in [('raw',1),('N2-1',n*n-1),('L256',L),('L256(N2-1)',L*(n*n-1))]:
                aa=[affine_prefix(n,s,m) for s in (0,1)];sets=[v for v,e in aa];small=[a[:65] for a in sets];ref=old['arms'][name]
                assert [len(a) for a in small]==[r['regular_positions'] for r in ref['sites']]
                for a,b,same,expected in [(small[0],small[1],False,ref['cross'])]+[(a,a,True,v) for a,v in zip(small,ref['within'])]:
                    got=scan(n,a,b,same);assert (got['cells'],got['proper'],got['whole'])==(expected['compared'],expected['proper_cells'],expected['whole_cells']),(old['label'],name,same,got,expected)
                r={'regular_lengths':list(map(len,sets)),'guards':[e for v,e in aa], 'cross':scan(n,*sets),'within':[scan(n,a,a,True) for a in sets]};out['arms'][name]=r
                if old['cohort']=='hard' and (r['cross']['proper'] or any(t['proper'] for t in r['within']) or any(1<int(g)<n for e in r['guards'] for _,g in e)):print('HARD SPLIT',old['label'],name,r,flush=True)
            out['cpu_seconds']=process_time()-cpu;out['wall_seconds']=perf_counter()-wall;print(json.dumps(out,separators=(',',':')),file=f,flush=True)
    print('finished',len(frozen),flush=True)
if __name__=='__main__':run()
