from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parent
NAME='cubic-rank-cayley'
def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def spec():
    vertical=ROOT/'cm-five-vertical-manifest.json'
    wide=ROOT/'cm-five-million-crossing-manifest.json'
    old=json.loads(vertical.read_bytes())['rows']
    fres=[row for row in json.loads(wide.read_bytes())['rows'] if row[0]=='fresh']
    groups={k:[row for row in old if row[0]==k] for k in ('solved','hard','matched','small','structured','sanity')}
    rows=[]
    for i in range(28):
        rows.extend(groups[f][i] for f in ('solved','hard','matched'))
        rows.extend(groups['small'][2*i:2*i+2])
        if i<len(fres):rows.append(fres[i])
        if i in (0,7,14,21):rows.append(groups['structured'][i//7])
    rows.extend(groups['sanity'])
    rows=[list(x[:3]) for x in rows]
    assert len(rows)==149 and len({r[2] for r in rows})==149,Counter(x[0] for x in rows)
    return dict(rows=rows,sha256={f.name:digest(f) for f in [ROOT/(NAME+'-protocol.md'),ROOT/(NAME+'.py'),Path(__file__).resolve(),vertical,wide]})


def main():
    sealed=ROOT/(NAME+'-manifest.json')
    if sys.argv[1]=='freeze':
        with sealed.open('x') as f:
            f.write(json.dumps(spec(),indent=2)+'\n')
        print(digest(sealed))
        return
    saved=json.loads(sealed.read_bytes())
    assert saved==spec()
    with tempfile.TemporaryDirectory(prefix='elliptic-cubic-rank-') as tmp:
        worker=Path(tmp)/'worker.py'
        copyfile(ROOT/(NAME+'.py'),worker)
        profile='(version 1)(allow default)(deny network*)(deny file-read* (subpath "/Users/sasha/rumor"))(deny file-write*)'
        with (ROOT/(NAME+'-rows.jsonl')).open('x') as out:
            for family,label,n in saved['rows']:
                now=datetime.now(timezone.utc)
                if (now.hour,now.minute)>=(20,28):
                    break
                task=subprocess.run(['/usr/bin/sandbox-exec','-p',profile,sys.executable,'-IB',str(worker),n],cwd=tmp,
                                env={'PATH':'/usr/bin:/bin','LC_ALL':'C'},text=True,capture_output=True)
                if task.returncode:
                    raise RuntimeError(task.stderr)
                r=json.loads(task.stdout)
                assert r['n']==n
                out.write(json.dumps(dict(family=family,label=label,**r),separators=(',',':'))+'\n')
                out.flush()
    print(digest(ROOT/(NAME+'-rows.jsonl')))


if __name__=='__main__':main()
