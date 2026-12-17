"""Cross-check all explicit and folded decisions and replay the prewritten CPU budget."""
import csv,hashlib,json,math
from collections import Counter,defaultdict
from pathlib import Path
from runpy import run_path
HERE=Path(__file__).resolve().parent
S=run_path(str(HERE/'elliptic-hessian-selector.py'))
def read(stem):
    return [json.loads(l) for f in sorted(HERE.glob(stem+'-*of*.jsonl')) for l in f.read_text().splitlines()]
def main():
    orig=read('elliptic-hessian-selector');rep=read('elliptic-hessian-folded')
    old={(r['cohort'],r['id']):r for r in orig};assert len(old)==len(orig)==len(rep)==620
    new={(r['cohort'],r['id']):r for r in rep};assert set(old)==set(new)
    native={}
    with (HERE/'elliptic-hessian-selector-by-input.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['cohort']=='fresh':native[r['id']]=[int(v) for v in r['mixed_hits'].split(',')]
    protocol=hashlib.sha256((HERE/'elliptic-hessian-folded-protocol.md').read_bytes()).hexdigest()
    tables=defaultdict(Counter);rows=[];common=0;nativechecks=0;trial_costs={}
    for k,r in new.items():
        n=int(r['n']);ref=old[k]
        assert r['n']==ref['n'] and r['protocol_sha256']==protocol and r['lengths']==ref['lengths'] and r['guards']==ref['guards']
        zz=r['results'];wf=zz['0']['witness'];w1=zz['1']['witness'];w2=zz['2']['witness']
        assert w1==ref['sections'][1]['witness'] and w2==ref['sections'][2]['witness']
        f,a,b=map(bool,(wf,w1,w2));assert f==(a or b)
        if r['cohort']=='fresh':
            cmp=native[r['id']]
            assert f==(cmp[1]+cmp[2]>0);nativechecks+=1
        if f:
            g=int(wf['divisor']);assert 1<g<n and g*int(wf['cofactor'])==n
            u,v=map(int,wf['values']);assert math.gcd(u-v,n)==g
            x,y=map(int,wf['ratios']);z,w=map(int,wf['folded']);assert ((x+pow(x,-1,n))%n,(y+pow(y,-1,n))%n)==(z,w)
            assert any(math.gcd(z,n)==g for z in (x-y,x*y-1))
            if zz['0']['exit']=='common':common+=1
        a0,af,a1,a2=r['prep_cpu'],zz['0']['cpu'],zz['1']['cpu'],zz['2']['cpu']
        costs=dict(fold=a0+af,single=a0+a1,seq=a0+a1+(0 if a else a2),both=a0+a1+a2)
        flags=dict(fold=f,single=a,seq=f,both=f)
        trial_costs[k]=(costs,flags)
        base=dict(n=1,fold=f,single=a,second=b,seq=f,add=f and not a,overlap=a and b,whole=zz['0']['common_fold_values'],
                  common_exit=(zz['0']['exit']=='common'),cpu_fold=costs['fold'],cpu_single=costs['single'],
                  cpu_seq=costs['seq'],cpu_both=costs['both'],all_three_cpu=a0+af+a1+a2,all_three_wall=r['wall'])
        sizes=[r['cohort']]
        if r['cohort']=='fresh':sizes.append('fresh-'+r['id'].split('-')[1])
        for gs in sizes:tables[gs].update(base)
        rows.append(dict(cohort=k[0],id=k[1],n=r['n'],width=r['width'],full_factor=wf['divisor'] if f else '',
                         folded_orientation=wf['partition'] if f else '',factor_02_13=w1['divisor'] if a else '',
                         factor_03_12=w2['divisor'] if b else '',**{x+'_cpu':v for x,v in costs.items()}))
    order=[('fresh',s[0]) for s in S['panels']('fresh')]
    total={name:sum(trial_costs[k][0][name] for k in order) for name in ['fold','single','seq','both']}
    budget=min(total[x] for x in ['fold','single','seq']);prefix={}
    for name in ['fold','single','seq','both']:
        seconds=0;completed=winners=0
        for k in order:
            c,hit=trial_costs[k]
            if seconds+c[name]>budget+1.e-10:break
            seconds+=c[name];completed+=1;winners+=int(hit[name])
        prefix[name]=dict(complete=completed,split=winners,seconds=seconds)
    with (HERE/'elliptic-hessian-folded-by-input.tsv').open('w') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)
    grade=dict(h=protocol,sealed_explicit_checks=2*len(rep),fresh_native_checks=nativechecks,common_whole_exit_count=common,
               panels=tables,fresh_shared_cpu=budget,fresh_cpu_prefix=prefix)
    (HERE/'elliptic-hessian-folded-grade.json').write_text(json.dumps(grade,indent=2)+'\n')
    print(dict(tables['fresh']));print('common budget',budget,prefix)
if __name__=='__main__':main()
