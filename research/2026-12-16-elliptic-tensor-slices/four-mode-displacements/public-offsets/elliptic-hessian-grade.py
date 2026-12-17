"""Read sealed receipts; verify native orbit values by affine group triples, grade cohorts."""
from collections import Counter,defaultdict
from functools import lru_cache
import csv,hashlib,json,math,runpy,subprocess
from pathlib import Path
from time import process_time,perf_counter
here=Path(__file__).resolve().parent
core=runpy.run_path(str(here/'elliptic-hessian-orbit.py')); draw,L,add=core['draw'],core['L'],core['shared']['affine_add']
audit=here/'../../cubic-reproducibility-audit'

def sealed(name):return [json.loads(a) for a in (here/name).read_text().splitlines()]

@lru_cache(None)
def local(n,s,r,m,depth):
    x,y=draw(n,s,'x')%r,draw(n,s,'y')%r;B=(y*y-x**3)%r; assert B and y and x
    P=(x,y);out=None
    for bit in bin(m)[2:]:
        out=add(out,out,0,r)
        if bit=='1':out=add(out,P,0,r)
    ans=[]
    for i in range(depth//2+1):
        if out is None:ans.extend([None,None]);continue
        t=pow(out[0],3,r)
        ans.extend([(-1728*t*pow(B,-1,r))%r,64*pow(t+4*B,3,r)*pow(B*t*t,-1,r)%r if t else None]);out=add(out,add(out,out,0,r),0,r)
    return ans[:depth+1]

def get_key(n,r,keys):
    if n in keys:return keys[n]
    if r['cohort']=='small known':
        p=next(d for d in range(2,math.isqrt(n)+1) if n%d==0);return [p,n//p]
    if r['cohort']=='named Mersenne':
        o=subprocess.run(['gp','-q'],input=f'print(Vec(factor({n})[,1]));\n',text=True,capture_output=True,check=True);return json.loads(o.stdout)
    raise ValueError('unexpected grade target')

def report():
    cpu=process_time();wall=perf_counter()
    short=sealed('elliptic-hessian-orbit-sealed.jsonl');large=sealed('elliptic-hessian-boundary-sealed.jsonl');assert len(short)==len(large)==126
    keys={};key0=json.loads((here/'class-prime-form-small-principal-key.json').read_text());pub=json.loads((here/'class-prime-form-small-principal-inputs.json').read_text());
    for v in pub:keys[int(v['n'])]=list(map(int,key0[v['id']]))
    for v in json.loads((audit/'known-rsa/grading-key.json').read_text()):keys[int(v['p'])*int(v['q'])]=[int(v['p']),int(v['q'])]
    counters=defaultdict(Counter);input_summary=[];pairs=checks=0;new=[]
    for s,r in zip(short,large):
        assert (r['cohort'],r['label'],r['n'])==(s['cohort'],s['label'],s['n']);n=int(r['n']);row={'cohort':r['cohort'],'id':r['label'],'bits':n.bit_length(),'n':str(n)}
        for name,m in [('raw',1),('N2-1',n*n-1),('L256',L),('L256(N2-1)',L*(n*n-1))]:
            a=r['arms'][name];b=s['arms'][name];gp={int(g) for l in a['guards'] for _,g in l if 1<int(g)<n};g0={int(j) for l in b['sites'] for j in l['guard_proper']};local_grade=None
            for tag,u0,u1 in [('cross',b['cross'],a['cross']),('self0',b['within'][0],a['within'][0]),('self1',b['within'][1],a['within'][1])]:
                for depth,t in [(64,u0),(2048,u1)]:
                    for ds,d in t['factors'].items():
                        fac=int(ds);assert 1<fac<n and n%fac==0
                        if depth==64:i,j=d['first'];v,w=int(d['value_left']),int(d['value_right'])
                        else:i,j,co,v,w=map(int,d);assert co==n//fac
                        assert math.gcd(v-w,n)==fac
                        if r['cohort']=='hard':continue
                        if local_grade is None:local_grade=get_key(n,r,keys)
                        assert math.prod(local_grade)==n
                        groups=(0,1) if tag=='cross' else (int(tag[-1]),)*2
                        for rr in local_grade:
                            assert local(n,groups[0],rr,m,2048)[i]==v%rr and local(n,groups[1],rr,m,2048)[j]==w%rr,(r['label'],name,i,j,rr)
                            checks+=2
                        pairs+=1
            for depth,x,gset in [(64,b,g0),(2048,a,gp)]:
                cross={int(k) for k in x['cross']['factors']};within={int(k) for t in x['within'] for k in t['factors']};allg=cross|within|gset
                row[f'{name}_{depth}_cross']=','.join(map(str,sorted(cross)));row[f'{name}_{depth}_self']=','.join(map(str,sorted(within)));row[f'{name}_{depth}_guards']=','.join(map(str,sorted(gset)))
                if depth==2048 and (cross or within) and not (b['cross']['proper_cells'] or any(z['proper_cells'] for z in b['within']) or g0):new.append([r['cohort'],r['label'],name,sorted(cross),sorted(within)])
                c=counters[(r['cohort'],name,depth)];c.update(dict(n=1,cross=bool(cross),within=bool(within),guards=bool(gset),any=bool(allg),cross_alone=bool(cross) and not (within or gset),cross_guard_clear=bool(cross) and not gset,cross_cells=x['cross'].get('cells',x['cross'].get('compared')),self_cells=sum(t.get('cells',t.get('compared')) for t in x['within'])))
                if depth==2048:c.update(boundary=x['cross']['boundary'],batch_gcd=x['cross']['batch_gcd'],extra_gcd=x['cross']['individual_gcd'])
        input_summary.append(row)
    with (here/'elliptic-hessian-orbit-by-input.tsv').open('w') as f:
        w=csv.DictWriter(f,list(input_summary[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(input_summary)
    totals={}
    for c in sorted({r['cohort'] for r in large}):
        totals[c]={}
        for depth,rs in [(64,short),(2048,large)]:
            v=[r for r in rs if r['cohort']==c];totals[c][depth]={'union_splits':sum(any(row[f'{name}_{depth}_{stage}'] for name in v[0]['arms'] for stage in ('guards','self','cross')) for row in input_summary if row['cohort']==c),'cpu_seconds':sum(r['cpu_seconds'] if depth==2048 else sum(a['cpu_seconds'] for a in r['arms'].values()) for r in v),'wall_seconds':sum(r['wall_seconds'] if depth==2048 else sum(a['wall_seconds'] for a in r['arms'].values()) for r in v)}
    receipt=dict(graded_witnesses=pairs,local_affine_comparisons=checks,new_strictly_by_arm=new,cohorts=totals,results=[dict(cohort=c,arm=a,depth=d,**x) for (c,a,d),x in counters.items()],cpu_seconds=process_time()-cpu,wall_seconds=perf_counter()-wall)
    (here/'elliptic-hessian-orbit-grade.json').write_text(json.dumps(receipt,indent=2)+'\n');print(totals);print('witnesses',pairs,checks,'new',len(new));
if __name__=='__main__':report()
