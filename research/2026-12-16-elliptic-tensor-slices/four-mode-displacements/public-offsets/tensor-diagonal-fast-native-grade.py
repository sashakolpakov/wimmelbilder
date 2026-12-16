"""Grade the middle-size dense chart and synthesized CM column by local Cartier factorization."""
from collections import Counter
from math import gcd
from pathlib import Path
from runpy import run_path
from time import process_time
import json

HERE=Path(__file__).resolve().parent
native=run_path(str(HERE/'tensor-diagonal-cartier-native-grade.py'))


def read(label):
    return [json.loads(s) for s in (HERE/(label+'.jsonl')).read_text().splitlines()]


def grade(n,primes,polynomial,g,c,observed,counts):
    cuts=[]
    for p in primes:
        m,det,_,_=native['grade_local'](p,n//p,tuple(polynomial),g,c)
        assert m==[tuple(v%p for v in u) for u in observed['matrix']]
        assert det==tuple(v%p for v in observed['det'])
        cuts.append(det==(0,0))
        counts['native_matrices']+=1
        counts['native_entries']+=len(m)
    a,b=primes
    assert observed['gcd']==(a if cuts[0] else 1)*(b if cuts[1] else 1)==gcd(n,*observed['det'])
    counts['determinants']+=1


def main():
    begin=process_time()
    tally=Counter(); cells={}
    conf={r['name']:r for r in read('cm-two-quartics-small')}
    keys=json.loads((HERE/'cm-formal-section-keys.json').read_text())
    for row in read('cm-two-quartics-column-blind'):
        cfg=conf[row['name']]
        assert row['status']==cfg['status'] and row['n']==cfg['n']
        pq=keys[row['name']]; n=row['n']
        assert pq[0]*pq[1]==n
        tally['rows']+=1
        if row['status']!='constructed':
            assert row['guard']==cfg['divisor'] and 1<row['guard']<n and n%row['guard']==0
            tally['setup_splits']+=1
            continue
        hits={}
        for c,raw in zip(native['arcs'](n),row['arcs'],strict=True):
            assert c==(raw['D'],raw['c0'],raw['c1'])
            grade(n,pq,cfg['diagonal'],2,c,raw,tally)
            for tag,expected in [('first_gcd',gcd(n,*raw['matrix'][1])),('second_gcd',gcd(n,*raw['matrix'][3])),('gcd',gcd(n,*raw['det']))]:
                assert raw[tag]==expected
                hits.setdefault(tag,[]).append(expected)
                tally[tag+'_arc_splits']+=1<expected<n
        cells[row['name']]=hits
        for tag,results in hits.items():
            tally[tag+'_input_splits']+=any(1<v<n for v in results)
    out=dict(synthesis=dict(checked=tally,inputs=cells,tally_cpu=process_time()-begin))
    timer=process_time()
    counts=Counter(); sets={}; mul={}
    middle=read('tensor-three-cyclotomic-middle')
    keys=json.loads((HERE/'tensor-three-cyclotomic-middle-keys.json').read_text())
    assert len(middle)==len(keys)==12
    for row in middle:
        name,n=row['name'],row['n']
        assert keys[name][0]*keys[name][1]==n
        flags={}
        for label,model in native['THREE'].items():
            s=row['charts'][label]
            grade(n,keys[name],model,2 if label=='diagonal' else 1,(0,1,0),s,counts)
            flags[label]=1<s['gcd']<n
            counts[label+'_input_splits']+=flags[label]
            mul[label]=mul.get(label,0)+s['cpu']
        counts['diagonal_exclusive']+=flags['diagonal'] and not any(v for k,v in flags.items() if k!='diagonal')
        sets[name]=dict(n=n,primes=keys[name],proper=flags)
    out['middle']=dict(checked=counts,inputs=sets,unique_moduli=len({r['n'] for r in middle}),tally_cpu=process_time()-timer,blind_cpu=mul)
    (HERE/'tensor-diagonal-fast-native-grade.json').write_text(json.dumps(out,indent=1)+'\n')
    print(tally,counts,out['middle']['unique_moduli'],mul)


if __name__=='__main__':
    main()
