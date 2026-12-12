"""Run each fixed fixture in a time-capped, key-blind subprocess; pin outputs."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main(base):
    results=[]
    for fixture in json.loads((base/'fixtures.json').read_text()):
        panel=base/f"panel-{fixture['index']}"
        panel.mkdir()
        inp=panel/'input.json'
        inp.write_text(json.dumps(fixture)+'\n')
        path=panel/'search.json'
        started=time.monotonic()
        with path.open('wb') as out, (panel/'search.stderr').open('wb') as err:
            try:
                proc=subprocess.run([sys.executable,str(base/'search.py'),str(inp)],stdout=out,stderr=err,timeout=180)
                state='completed' if proc.returncode==0 else 'error'
            except subprocess.TimeoutExpired:
                state='timed_out'
        row={'index':fixture['index'],'state':state,'seconds':time.monotonic()-started,'output_sha256':digest(path)}
        results.append(row)
        (panel/'status.json').write_text(json.dumps(row,indent=2)+'\n')
    (base/'primary-lock.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results))

if __name__=='__main__':
    main(Path(__file__).resolve().parent)
