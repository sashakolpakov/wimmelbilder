"""Reproduce the immutable spread outputs, then verify element-order certificates."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

source=Path(__file__).resolve().parent
output=Path(sys.argv[1]).resolve()
for name,pin in json.loads((source/'freeze.json').read_bytes()).items():
    if hashlib.sha256((source/name).read_bytes()).hexdigest()!=pin:
        raise ValueError(f'Frozen file differs: {name}')
subprocess.run([sys.executable,'-B',source/'run.py',output],check=True)
original=json.loads((source/'primary/lock.json').read_bytes())
replayed=json.loads((output/'lock.json').read_bytes())
for before,after in zip(original,replayed,strict=True):
    if any(before[k]!=after[k] for k in ('index','N','status','name','sha256')) or after['status']!='complete':
        raise ValueError(f'Primary outcome differs at {before["index"]}')
if subprocess.check_output([sys.executable,'-B',source/'replay.py',output])!=(source/'replay.json').read_bytes():
    raise ValueError('Independent replay differs')
subprocess.run([sys.executable,'-B',source/'verify_diagnostics.py',output],check=True)
print('All twelve primary outputs, all held-first overlaps, and independent arithmetic matched.')
