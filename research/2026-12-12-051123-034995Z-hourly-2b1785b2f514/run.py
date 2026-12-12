"""Launch two N-only arms per public input with a separate timeout."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

root=Path(__file__).resolve().parent
def one(job):
    ix,N,arm,dest=job
    begin=time.monotonic()
    output=dest/f'{ix}-{arm}.json';err=output.with_suffix('.stderr')
    with output.open('xb') as out,err.open('xb') as errors:
        try:
            run=subprocess.run([sys.executable,'-B',root/'pilot.py',str(N),arm],
                               stdout=out,stderr=errors,timeout=180)
            state='complete' if run.returncode==0 else 'error'
        except subprocess.TimeoutExpired:
            state='timeout'
    return dict(index=ix,N=N,arm=arm,state=state,seconds=round(time.monotonic()-begin,3),
                sha256=hashlib.sha256(output.read_bytes()).hexdigest())

if __name__=='__main__':
    dest=Path(sys.argv[1]).resolve();dest.mkdir(exist_ok=False)
    jobs=[(f['index'],f['N'],arm,dest) for f in json.loads((root/'fixtures.json').read_bytes())
          for arm in ('ordinary','recycle')]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        runs=list(pool.map(one,jobs))
    (dest/'status.json').write_text(json.dumps(runs,indent=2)+'\n')
    print([(r['index'],r['arm'],r['state']) for r in runs],flush=True)
