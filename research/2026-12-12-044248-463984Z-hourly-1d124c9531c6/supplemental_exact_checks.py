"""Additional post-run verification only; does not alter selection or scoring."""
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

SEED='divisor-window-independent-panel-20261212-v1'
def prime(n):
    out=subprocess.run([shutil.which('gp'),'-fq'],input=f'print(isprime({n}))\n',
                       text=True,capture_output=True,check=True)
    assert not out.stderr and out.stdout.strip() in ('0','1')
    return out.stdout.strip()=='1'

def main(folder):
    keys=json.loads((folder/'verification-key/fixture_verification_key.json').read_text())
    fixture_checks=[];point_checks=[]
    for k,(index,bits) in zip(keys,[(0,40),(1,40),(2,48),(3,48)]):
        assert k['index']==index and k['bits']==bits
        for side in ('p','q'):
            e=k[side];label=f'{SEED}|{index}|{bits}|{side}'
            assert e['label']==label
            lo,hi=e['interval']
            start=lo+int(hashlib.sha256(label.encode('ascii')).hexdigest(),16)%(hi-lo)
            assert start==e['start']
            checked=0
            for j in range(hi-lo):
                n=lo+(start-lo+j)%(hi-lo);checked+=1
                if prime(n):break
            assert n==e['prime']
            fixture_checks.append(dict(index=index,side=side,candidates_certified=checked))
        outdir=folder/f'panel-{index}'
        astatus=json.loads((outdir/'acquisition-status.json').read_text())
        wstatus=json.loads((outdir/'windows-status.json').read_text())
        if astatus['status']!='complete' or wstatus['status']!='complete':
            point_checks.append(dict(index=index,status='incomplete-search-skipped'));continue
        a=json.loads((outdir/'acquisition.json').read_text())['panels'][0]
        w=json.loads((outdir/'windows.json').read_text())[0]
        original={}
        for lower in a['lowers']:
            for upper in lower['upper']:
                for channel,values in upper['channels'].items():
                    original[(lower['b'],upper['v'],channel)]={
                        (abs(p['a']),abs(p['b']),p['d']) for p in values['points']}
        count=0
        for row in w['rows']:
            key=(row['center'],row['v'],row['channel'])
            baseline={(r['a'],r['b'],r['d']) for r in row['records'] if r['m']==1}
            assert original[key]==baseline
            count+=len(baseline)
        point_checks.append(dict(index=index,status='PASS',channels=len(original),baseline_points=count))
    return dict(status='PASS',fixture_rule_replayed=True,fixture_checks=fixture_checks,
                complete_baseline_point_set_checks=point_checks)

if __name__=='__main__':print(json.dumps(main(Path(sys.argv[1])),indent=2))
