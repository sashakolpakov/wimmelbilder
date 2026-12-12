"""Post-lock group diagnosis with capped PARI calls and exact order witnesses."""
import ast
import hashlib
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from sympy import factorint
from original_verifier import power

root=Path(__file__).resolve().parent
E=math.lcm(*range(1,1001))
E//=E & -E


def gp(source,limit):
    try:
        out=subprocess.run(['gp','-fq','-s','128M'],input=source+'\n',text=True,capture_output=True,timeout=limit)
    except subprocess.TimeoutExpired:
        return 'timeout',None
    if out.returncode or '***' in out.stderr or not out.stdout.strip():
        return 'error',(out.stderr or out.stdout)[-400:]
    return 'ok',ast.literal_eval(out.stdout.strip())


def exact_order(f,upper,D):
    identity=(1,D%2,(D%2-D)//4)
    if f==identity:return 1
    if power(f,upper,D,identity)!=identity:return None
    order=upper
    for p in factorint(upper):
        while order%p==0 and power(f,order//p,D,identity)==identity:
            order//=p
    assert power(f,order,D,identity)==identity
    assert all(power(f,order//p,D,identity)!=identity for p in factorint(order))
    return order


def image_size(invariants):
    odd=[n//(n & -n) for n in invariants]
    return math.prod(n//math.gcd(n,E) for n in odd)


def assess(job):
    index,field,tests=job
    D=field['D']
    state,invariants=gp(f'print(Vec(quadclassunit({D}).cyc))',2)
    poly=f'x^2-x+{(1-D)//4}' if D%4==1 else f'x^2+{-D//4}'
    cert_status,cert=gp(f'b=bnfinit({poly});print([bnfcertify(b),Vec(b.cyc)])',1)
    proved=cert_status=='ok' and cert[0]==1
    cycles=cert[1] if proved else (invariants if state=='ok' else None)
    if proved and state=='ok':assert cert[1]==invariants
    size=image_size(cycles) if cycles is not None else None
    orders=[]
    for observed in tests:
        f=tuple(observed['identity_test'])
        # On a successful relation the saved test is principal as independently verified.
        if observed['relation']:order=1
        else:order=exact_order(f,size,D) if size is not None else None
        orders.append(order)
    return dict(index=index,ell=field['ell'],D=D,quadclassunit_status=state,quadclassunit_output=invariants,
        certification_status=cert_status,certification_output=cert,certified=proved,
        exact_image_size=size if proved else None,GRH_image_size=size if not proved else None,
        exact_observed_image_element_orders=orders)


if __name__=='__main__':
    primary=Path(sys.argv[1])
    old={a['N']:a for a in json.loads((root/'original_data.json').read_bytes()) if a['arm']=='prime'}
    jobs=[]
    for lock in json.loads((primary/'lock.json').read_bytes()):
        if lock['status']!='complete':continue
        raw=(primary/lock['name']).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==lock['sha256']
        r=json.loads(raw)
        for j,f in enumerate(r['fields']):
            tests=old[r['N']]['draws'] if j==0 else [f['draw']]
            jobs.append((lock['index'],f,tests))
    with ThreadPoolExecutor(max_workers=4) as pool:
        data=list(pool.map(assess,jobs))
    print(json.dumps(data,indent=2))
