from pathlib import Path
import json
from math import gcd
import subprocess
root=Path(__file__).resolve().parent
graded=[]
case={line.split()[0]:list(map(int,line.split()[1:])) for line in (root/'tensor-power-rank-structured-key.tsv').read_text().splitlines()}
for entry in map(json.loads,(root/'tensor-power-rank-structured.jsonl').read_text().splitlines()):
    name=entry['id']
    p,q=case[name]
    n=int(entry['n'])
    assert n==p*q and q%(p**6-1)==1
    cert=subprocess.run(['gp','-fq','-s','256M'],input=f'print(isprime({p})," ",isprime({q}))\n',text=True,capture_output=True,check=True)
    assert cert.stdout.strip()=='1 1',cert
    native=entry['groups']['endpoint full determinant']['witnesses']
    assert str(p) in native
    scalar=gcd(pow(2,n-1,n)-1,n)
    assert n%scalar==0
    graded.append(dict(id=name,bits=n.bit_length(),prime=str(p),cofactor=str(q),primality='PARI isprime, both 1',tensor_factor=str(p),scalar_gcd=str(scalar),single_coefficients=entry['groups']['endpoint single-curve coefficients']['witnesses']))
print([(x['bits'],x['scalar_gcd']==x['prime'],bool(x['single_coefficients'])) for x in graded])
(root/'tensor-power-rank-structured-grade.json').write_text(json.dumps(graded,indent=1)+'\n')
