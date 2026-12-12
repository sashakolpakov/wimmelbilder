"""Run the prespecified primary jobs, lock outputs and check each shared first draw."""
import hashlib
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

root=Path(__file__).resolve().parent


def launch(args):
    index,N,dest=args
    start=time.monotonic()
    name=f'input-{index:02}.json'
    with (dest/name).open('xb') as output, (dest/f'input-{index:02}.stderr').open('xb') as errors:
        try:
            result=subprocess.run([sys.executable,'-B',root/'spread.py',str(N)],stdout=output,stderr=errors,timeout=180)
            status='complete' if result.returncode==0 else 'error'
        except subprocess.TimeoutExpired:
            status='timeout'
    return dict(index=index,N=N,name=name,status=status,elapsed=round(time.monotonic()-start,3),
                sha256=hashlib.sha256((dest/name).read_bytes()).hexdigest())


if __name__=='__main__':
    dest=Path(sys.argv[1]).resolve()
    dest.mkdir(exist_ok=False)
    ns=json.loads((root/'fixtures.json').read_bytes())
    with ThreadPoolExecutor(max_workers=4) as workers:
        locks=list(workers.map(launch,[(i,N,dest) for i,N in enumerate(ns)]))
    (dest/'lock.json').write_text(json.dumps(locks,indent=2)+'\n')
    original={a['N']:a for a in json.loads((root/'original_data.json').read_bytes()) if a['arm']=='prime'}
    for item in locks:
        if item['status']=='complete':
            new=json.loads((dest/item['name']).read_bytes())
            old=original[item['N']]
            first=new['fields'][0]
            assert (old['helper'],old['D'],old['draws'][0])==(first['ell'],first['D'],first['draw'])
    print([(r['index'],r['status']) for r in locks])
