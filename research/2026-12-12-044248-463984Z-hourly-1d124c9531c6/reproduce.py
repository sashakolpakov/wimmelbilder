"""Portable replay driver; never overwrites the archived run or an existing target."""
import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

def main(target):
    source=Path(__file__).resolve().parent
    assert shutil.which('gp'), 'PARI/GP must be available on PATH'
    assert importlib.util.find_spec('sympy'), 'SymPy must be installed in this Python'
    target.mkdir(parents=True,exist_ok=False)
    names=['protocol.txt','make_fixtures.py','run_panel.py','verify_and_summarize.py',
           'acquire.py','search.py','freeze-manifest.json','supplemental_exact_checks.py']
    for name in names:shutil.copyfile(source/name,target/name)
    for code,args,output in [
        ('make_fixtures.py',[str(target)],'fixture-generation.json'),
        ('run_panel.py',[str(target),'acquisition'],'acquisition-run.jsonl'),
        ('run_panel.py',[str(target),'windows'],'windows-run.jsonl'),
        ('verify_and_summarize.py',[str(target)],'verified-summary.json'),
        ('supplemental_exact_checks.py',[str(target)],'supplemental-checks.json')]:
        with (target/output).open('w') as stdout:
            subprocess.run([sys.executable,str(target/code),*args],stdout=stdout,check=True)
    match=[]
    for i in range(4):
        for phase in ('acquisition','windows'):
            rel=Path(f'panel-{i}')/f'{phase}.json'
            same=(target/rel).read_bytes()==(source/rel).read_bytes()
            match.append(dict(path=str(rel),exact_match=same))
            assert same, f'mathematical output differs at {rel}; inspect retained status/errors'
    print(json.dumps(dict(status='PASS',outputs=match),indent=2))

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('usage: python3 reproduce.py NEW_REPLAY_DIRECTORY')
    main(Path(sys.argv[1]).resolve())
