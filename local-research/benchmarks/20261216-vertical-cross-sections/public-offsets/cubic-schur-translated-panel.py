from pathlib import Path
from hashlib import sha256
from shutil import copyfile
import json, subprocess, tempfile, sys
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parent
STEM='cubic-schur-translated'
def digest(p):return sha256(p.read_bytes()).hexdigest()
def spec():
    src=[Path(__file__).resolve(),*(ROOT/p for p in [STEM+'-protocol.md',STEM+'.py','cubic-rank-cayley.py','cubic-rank-cayley-manifest.json'])]
    return {'width':1024,'sha256':{p.name:digest(p) for p in src},'rows':json.loads(src[-1].read_text())['rows']}

def main():
    frozen=ROOT/(STEM+'-manifest.json')
    if sys.argv[1]=='freeze':
        with frozen.open('x') as f:f.write(json.dumps(spec(),indent=2)+'\n')
        print(digest(frozen))
        return
    saved=json.loads(frozen.read_text())
    assert spec()==saved
    profile='(version 1)(allow default)(deny network*)(deny file-read* (subpath "/Users/sasha/rumor"))(deny file-write*)'
    dest=ROOT/(STEM+'-rows.jsonl')
    with tempfile.TemporaryDirectory(prefix='cubic-schur-') as tmp, dest.open('x') as out:
        worker=Path(tmp)/(STEM+'.py')
        for nm in (worker.name,'cubic-rank-cayley.py'):copyfile(ROOT/nm,Path(tmp)/nm)
        for family,label,n in saved['rows']:
            now=datetime.now(timezone.utc)
            if (now.hour,now.minute)>=(20,28):break
            p=subprocess.run(['/usr/bin/sandbox-exec','-p',profile,sys.executable,'-IB',str(worker),n],cwd=tmp,
                             env={'PATH':'/usr/bin:/bin','LC_ALL':'C'},capture_output=True,text=True)
            if p.returncode:raise RuntimeError(p.stderr)
            row=json.loads(p.stdout);assert row['n']==n
            out.write(json.dumps(dict(family=family,label=label,**row),separators=(',',':'))+'\n');out.flush()
    print(digest(dest))

if __name__=='__main__':main()
