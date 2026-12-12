"""Re-run all eight factor-blind primary outputs and both checks in a new directory."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(src,dest):
    dest.mkdir(parents=True,exist_ok=False)
    frozen=json.loads((src/'freeze.json').read_text())
    for name in [*frozen,'freeze.json','verify.py','cofactor_diagnostic.py']:
        shutil.copyfile(src/name,dest/name)
    assert all(sha(dest/n)==v for n,v in frozen.items())
    def run(script,target):
        with (dest/target).open('wb') as stream:
            subprocess.run([sys.executable,str(dest/script)],stdout=stream,check=True)
    run('make_fixtures.py','fixture-generation.json')
    run('run_primary.py','runner-output.json')
    assert sha(src/'fixture-generation.json')==sha(dest/'fixture-generation.json')
    before=json.loads((src/'primary-lock.json').read_text());after=json.loads((dest/'primary-lock.json').read_text())
    for a,b in zip(before,after,strict=True):
        assert (a['index'],a['state'],a['output_sha256'])==(b['index'],b['state'],b['output_sha256'])
    run('verify.py','verified.json')
    assert json.loads((src/'verified.json').read_text())['panels']==json.loads((dest/'verified.json').read_text())['panels']
    run('cofactor_diagnostic.py','cofactor-diagnostic.json')
    assert sha(src/'cofactor-diagnostic.json')==sha(dest/'cofactor-diagnostic.json')
    print('All eight full primary outputs matched byte-for-byte. Verification panel contents and retrospective arithmetic matched.')

if __name__=='__main__':
    main(Path(__file__).resolve().parent,Path(sys.argv[1]).resolve())
