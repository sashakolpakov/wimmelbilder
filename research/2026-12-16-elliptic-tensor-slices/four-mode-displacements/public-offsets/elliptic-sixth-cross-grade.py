import json
from math import gcd
from pathlib import Path
from statistics import median
import runpy
import subprocess
from time import process_time
from flint import fmpz_mod_poly_ctx

here=Path(__file__).resolve().parent
data=runpy.run_path(str(here/'elliptic-sixth-cross.py'))


def load(kind):
    return [json.loads(line) for line in (here/f'elliptic-sixth-cross-{kind}.jsonl').read_text().splitlines()]


def base_over(n):
    ctx=fmpz_mod_poly_ctx(n)
    mod=ctx([1]*7)
    return mod,[ctx([int(t.p)*pow(int(t.q),-1,n)%n for t in row]) for row in data['TABLE']['cross']]


def native_check(n,entry,primes):
    result=[]
    for r,q in (primes,primes[::-1]):
        if r%7 not in (3,5):
            continue
        M=r*r-r+1
        mod,conj=base_over(r)
        w=conj[0]
        assert w.pow_mod(M,mod)==1
        details=[]
        for j in range(6):
            autom=pow(r,j,7)
            residue=pow(r,(j-1)%6,M)
            g=gcd(q-residue,M)
            accept=w.pow_mod(g,mod)==1
            content,res=map(int,entry['tests']['cross'][autom-1])
            assert accept==(content%r==0)==(res%r==0)
            details.append({'j':autom,'gcd':str(g),'accepted':accept})
        result.append({'r':str(r),'checks':details})
    return result


def costs(n):
    mod,c=base_over(n)
    times=[[],[]]
    for i in range(7):
        for idx in ([0,1] if i%2==0 else [1,0]):
            start=process_time()
            if idx==0:
                word=c[0].pow_mod(n,mod)
                result=[data['detect'](word-v,n) for v in c]
            else:
                result=[data['detect'](c[0].pow_mod(n**6-1,mod)-1,n)]
            assert any(1<int(g)<n for pair in result for g in pair)
            times[idx].append(process_time()-start)
    return [median(row) for row in times]


known=json.loads((here.parent.parent/'cubic-reproducibility-audit/known-rsa/grading-key.json').read_text())
key={int(k['p'])*int(k['q']):(int(k['p']),int(k['q'])) for k in known}
certs={}
for line in (here/'elliptic-sixth-cross-constructed-key.tsv').read_text().splitlines():
    label,p,q,a,t=line.split()
    p,q,a,t=map(int,(p,q,a,t))
    assert q==t*(p*p-p+1)+pow(p,a,p*p-p+1)
    primality=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}))\n',text=True,capture_output=True,check=True)
    assert primality.stdout.strip()=='1 1',primality
    certs[p*q]=(p,q)
native=[]
constructed=[]
for kind,keys in [('known',key),('constructed',certs)]:
    for entry in load(kind):
        n=int(entry['n']); p,q=keys[n]
        assert n==p*q
        records=native_check(n,entry,(p,q))
        if kind=='known':
            native.extend(records)
        else:
            assert any(int(rec[0])==p for rec in entry['tests']['cross'])
            assert int(entry['tests']['full_order'][0])==p
            assert all(int(g)==1 for g in entry['tests']['scalar'])
            assert all(int(g) in (1,n) for mode in ('cubic','quadratic') for pair in entry['tests'][mode] for g in pair)
            constructed.append({'id':entry['id'],'n':str(n),'bits':n.bit_length(),'factor':str(p),'cofactor':str(q),
                                'reduced-gcd-grades':records,'primality':'PARI isprime, both 1','median_cpu_s':costs(n)})
sums={}
for kind,want in [('known',28),('hard',28),('repeat',96),('constructed',3)]:
    rows=load(kind); assert len(rows)==want
    counts={}
    for row in rows:
        n=int(row['n'])
        for method,v in row.get('tests',{}).items():
            vals=[i for pair in v for i in pair] if method in ('cross','quadratic','cubic') else v
            hits=[int(d) for d in vals if 1<int(d)<n]
            assert all(n%d==0 for d in hits)
            counts[method]=counts.get(method,0)+bool(hits)
    sums[kind]={'inputs':want,'counts':counts,'cpu_s':round(sum(r['cpu_s'] for r in rows),3)}
assays=[int(s['gcd']) for row in native for s in row['checks']]
summary={'panels':sums,'constructed':constructed,'known_degree_six_primes':len(native),
         'known_degree_six_matched_tests':len(assays),'max_known_annihilator':max(assays),'native':native}
(here/'elliptic-sixth-cross-grade.json').write_text(json.dumps(summary,indent=1)+'\n')
print(sums, len(native),max(assays))
print([[s['bits'],s['median_cpu_s']] for s in constructed])
