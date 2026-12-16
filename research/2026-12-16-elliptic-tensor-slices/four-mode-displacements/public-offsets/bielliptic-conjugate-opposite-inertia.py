"""Classify every inert-side opposite-parity equality by base and twist point orders."""
import json,math,subprocess,time
from collections import Counter
from pathlib import Path
here=Path(__file__).resolve().parent

def localpairs(orderB,orderS,valuation,scale,cap):
    if valuation>int(scale==2):return 'even order',[]
    b=orderB//math.gcd(orderB,scale);s=orderS//math.gcd(orderS,scale)
    if max(b,s)>4*cap-1:return 'order exceeds window',[]
    return 'two congruences',[(i,j,sgn) for i in range(2,2*cap+1,2) for j in range(1,2*cap,2) for sgn in [1,-1] if (i-sgn*j)%b==0 and (i+sgn*j)%s==0]

def main():
    start=time.monotonic();keys=json.loads((here/'bielliptic-horizontal-grading-keys.json').read_text())
    configs={r['n']:r['setup'] for l in (here/'bielliptic-prescribed-row-holdout.jsonl').read_text().splitlines() if (r:=json.loads(l))}
    bank=list(map(json.loads,(here/'bielliptic-conjugate-opposite-holdout.jsonl').read_text().splitlines()))
    ins=[];rows=[]
    for i,r in enumerate(bank):
        d=r['D'];primes=map(int,keys[r['n']])
        p=next(p for p in primes if pow(d,(p-1)//2,p)==p-1)
        cfg=configs[r['n']]
        ins.append(f"inertia({i},{p},{d},{int(cfg['h'])%p},{int(cfg['k'])%p});")
        rows.append(dict(id=r['name'],n=r['n'],inert=str(p)))
    for i,(p,d,h,k) in enumerate([(13,2,9,4)],len(bank)):ins.append(f"inertia({i},{p},{d},{h},{k});")
    proc=subprocess.run(['gp','-s','160000000','-fq'],input=(here/'bielliptic-conjugate-opposite-inertia.gp').read_text()+'\n'+'\n'.join(ins)+'\nquit;\n',text=True,capture_output=True,check=True)
    assert not proc.stderr.strip(),proc.stderr[:1000]
    seen=set();hist=Counter();rules=Counter();sample={}
    for l in proc.stdout.splitlines():
        ix,p,v,ob,os,cb,cs=map(int,l.split('|'));assert ix not in seen;seen.add(ix)
        if ix==len(bank):
            for s in (1,2):
                label,pairs=localpairs(ob,os,v,s,12);sample[str(s)]=pairs
            continue
        row=rows[ix];assert p==int(row['inert']);row.update(two_valuation=v,trace_order=ob,twist_order=os,trace_curve_order=cb,twist_curve_order=cs)
        hist[v]+=1
        for scale,tag in [(1,'literal'),(2,'doubled')]:
            rule,pairs=localpairs(ob,os,v,scale,bank[ix]['cap']);rules[tag+' '+rule]+=1
            assert not pairs  # independent native field census on every production grid
            row[tag]=rule
    assert len(seen)==161
    prior=json.loads((here/'bielliptic-conjugate-opposite-grade-toy.json').read_text())
    for row in prior['checks']:
        if row['p']==13:
            assert len(sample[str(row['scale'])])==row['embedding_signed_hits']
    output=dict(v2_histogram=hist,exclusions=rules,toy_inert_signed_pairs=sample,inputs=rows,wall=time.monotonic()-start)
    (here/'bielliptic-conjugate-opposite-inertia.json').write_text(json.dumps(output,indent=1)+'\n')
    print(hist,rules,output['wall'])

if __name__=='__main__':main()
