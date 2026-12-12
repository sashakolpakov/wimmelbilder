"""Run unchanged public search programs. This program never reads the factor key."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

def one(fixture,folder,phase):
    index,N=fixture['index'],fixture['N']
    outdir=folder/f'panel-{index}'
    outdir.mkdir(exist_ok=True)
    if phase=='acquisition':
        inp=outdir/'public-N.json'
        inp.write_text(json.dumps([N])+'\n')
        code=folder/'acquire.py'; cap=600
    else:
        prior=json.loads((outdir/'acquisition-status.json').read_text())
        if prior['status']!='complete':
            status=dict(index=index,N=N,phase=phase,status='not_run_acquisition_incomplete')
            (outdir/f'{phase}-status.json').write_text(json.dumps(status,indent=2)+'\n')
            return status
        data=json.loads((outdir/'acquisition.json').read_text())['panels'][0]
        if 'error' in data:
            status=dict(index=index,N=N,phase=phase,status='not_run_acquisition_error',error=data['error'])
            (outdir/f'{phase}-status.json').write_text(json.dumps(status,indent=2)+'\n')
            return status
        rectangles=[dict(lower=l['lower_primes'],upper=u['upper_primes'],v=u['v'])
                    for l in data['lowers'] for u in l['upper']]
        inp=outdir/'public-rectangles.json'
        inp.write_text(json.dumps([dict(N=N,rectangles=rectangles)],indent=2)+'\n')
        code=folder/'search.py'; cap=180
    out=outdir/f'{phase}.json'; err=outdir/f'{phase}.stderr'
    started=time.time()
    with out.open('w') as stdout,err.open('w') as stderr:
        proc=subprocess.Popen([sys.executable,str(code),str(inp)],stdout=stdout,stderr=stderr,
                              start_new_session=True)
        try:
            rc=proc.wait(timeout=cap)
            state='complete' if rc==0 else 'process_error'
        except subprocess.TimeoutExpired:
            import os,signal
            os.killpg(proc.pid,signal.SIGKILL);rc=proc.wait();state='time_cap'
    status=dict(index=index,N=N,phase=phase,status=state,exit_code=rc,
                wall_seconds=time.time()-started,cap_seconds=cap,
                output_bytes=out.stat().st_size,output_sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    (outdir/f'{phase}-status.json').write_text(json.dumps(status,indent=2)+'\n')
    return status

def main(folder,phase):
    assert phase in ('acquisition','windows')
    fixtures=json.loads((folder/'moduli.json').read_text())
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(one,f,folder,phase) for f in fixtures]
        for future in concurrent.futures.as_completed(futures):
            print(json.dumps(future.result()),flush=True)

if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2])
