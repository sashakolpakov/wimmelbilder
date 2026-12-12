"""Check every retained image-element order using a second composition implementation."""
import ast
import json
import math
from pathlib import Path
import subprocess
import sys
from sympy import factorint, isprime

root=Path(__file__).resolve().parent
E=math.lcm(*range(1,1001));E//=E & -E


def main():
    primary=Path(sys.argv[1])
    groups=json.loads((root/'mechanism.json').read_bytes())
    old={v['N']:v['draws'] for v in json.loads((root/'original_data.json').read_bytes()) if v['arm']=='prime'}
    fieldmap={}
    for row in json.loads((primary/'lock.json').read_bytes()):
        data=json.loads((primary/row['name']).read_bytes())
        for j,f in enumerate(data['fields']):
            fieldmap[f['D']]=(row['index'],f['ell'],old[row['N']] if j==0 else [f['draw']])
    assert set(fieldmap)=={d['D'] for d in groups} and len(groups)==len(fieldmap)
    lines=[]
    for d in groups:
        index,ell,draws=fieldmap[d['D']]
        assert (index,ell)==(d['index'],d['ell'])
        cycles=d['quadclassunit_output'] if d['quadclassunit_status']=='ok' else None
        if d['certified']:
            assert d['certification_output'][0]==1
            cycles=d['certification_output'][1]
        if cycles is not None:
            odd=[n//(n & -n) for n in cycles]
            size=math.prod(n//math.gcd(n,E) for n in odd)
            assert (d['exact_image_size'] if d['certified'] else d['GRH_image_size'])==size
        for w,n in zip(draws,d['exact_observed_image_element_orders'],strict=True):
            if n is None:continue
            factors=dict(factorint(n))
            assert n>=1 and math.prod(p**e for p,e in factors.items())==n and all(isprime(p) for p in factors)
            a,b,c=w['identity_test']
            checks=[f'Vec(qfbred(qfbpow(f,{n})))[1]==1']
            checks+=[f'Vec(qfbred(qfbpow(f,{n//p})))[1]!=1' for p in factors]
            lines.append(f'f=Qfb({a},{b},{c});print('+'&&'.join(checks)+')')
    done=subprocess.run(['gp','-fq'],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True)
    assert not done.stderr and done.stdout.splitlines()==['1']*len(lines)
    print(f'{len(lines)} recorded image element orders verified across {len(groups)} fields')


if __name__=='__main__':main()
