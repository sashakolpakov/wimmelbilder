"""Check the sealed holdouts by decimal identity and grade any generated factors."""
import csv,hashlib,json,math
from pathlib import Path
from runpy import run_path

HERE=Path(__file__).resolve().parent
SOURCE=HERE/"elliptic-large-balanced.tsv"

def main():
    native=run_path(str(HERE/"elliptic-hessian-four-grade.py"))
    g=run_path(str(HERE/"elliptic-hessian-four-holdout.py"))
    inputs=[s.split('\t') for s in SOURCE.read_text().splitlines()]
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==g["EXPECTED"]
    results=[json.loads(l) for j in [0,1] for l in (HERE/f"elliptic-hessian-four-holdout{j}.jsonl").read_text().splitlines()]
    found={r['id']:r for r in results}
    assert len(inputs)==len(results)==len(found)==28
    for label,n in inputs:
        assert found[label]['n']==n and found[label]['input_sha256']==g["EXPECTED"]
    levels={};cpu=wall=0;out=[]
    for label,decimal in inputs:
        r=found[label];n=int(decimal);row=dict(id=label,n=decimal,proper_gcds=[])
        for name,l in r['layers'].items():
            masks=l['masks'];key,width=name.split('/');m=1 if key=='raw' else n*n-1
            full=set();other={int(e[2]) for lane in l['guards'] for e in lane if 1<int(e[2])<n};assert all(n%q==0 for q in other)
            for tag,test in list(masks.items())+list(l['other_pairs'].items()):
                if test:
                    native['verified'](n,m,test,test['lanes'],test['indices'],test['values'])
                    (full if tag=='15' else other).add(int(test['divisor']))
            for k,test in enumerate(l['self_returns']):
                if test:
                    native['verified'](n,m,test,[(k,),(k,)],[[i] for i in test['ix']],test['values'])
                    other.add(int(test['divisor']))
            cover=levels.setdefault(name,dict(inputs=0,cells=0,four=0,lower=0,union=0,cpu=0.0,wall=0.0))
            cover['inputs']+=1;cover['cells']+=math.prod(l['lengths']);cover['four']+=bool(full);cover['lower']+=bool(other);cover['union']+=bool(full|other);cover['cpu']+=l['cpu'];cover['wall']+=l['wall']
            row['proper_gcds']+=list(full|other);row[name+'_lengths']=l['lengths']
        row['proper_gcds']=sorted(set(row['proper_gcds']));out.append(row)
        cpu+=sum(x['cpu'] for d in [r['preparation'],r['layers']] for x in d.values())
        wall+=sum(x['wall'] for d in [r['preparation'],r['layers']] for x in d.values())
    data=dict(input_sha256=g['EXPECTED'],levels=levels,cpu_seconds=cpu,summed_wall_seconds=wall,split_inputs=sum(bool(row['proper_gcds']) for row in out),rows=out)
    (HERE/"elliptic-hessian-four-holdout-grade.json").write_text(json.dumps(data,indent=2)+'\n')
    print({k:v for k,v in data.items() if k not in ['rows','levels']})
if __name__=="__main__":main()
