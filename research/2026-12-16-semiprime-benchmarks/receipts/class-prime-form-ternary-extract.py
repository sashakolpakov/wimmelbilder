"""Grade a relation's norm scalar or ambiguous factor; combine all recorded scalar roots."""
from pathlib import Path
import json,sys,subprocess
from math import gcd,prod
from time import perf_counter
HERE=Path(__file__).resolve().parent
source="".join((HERE/f).read_text() for f in ("class-prime-form-panel.gp","class-prime-form-half.gp","class-prime-form-ternary-extract.gp"))
def extract(row):
    n=int(row["n"]);k=row["k"];pr=row["primes"];vectors=row["examples"]
    original=[f"print(read_word({n},{k},{pr},{v}));\n" for v in vectors]
    run=subprocess.run(["gp","-fq","-s","64M"],input=source+"".join(original),
                       capture_output=True,text=True,check=True)
    if run.stderr:raise RuntimeError(run.stderr)
    results=[json.loads(line) for line in run.stdout.splitlines()]
    assert len(results)==len(vectors)
    pivots={};first=None;factors=set();totals=[0,0,0];cycles=0;crossed=0
    for i,(v,(u,kind,val)) in enumerate(zip(vectors,results)):
        assert u==prod(p for p,bit in zip(pr,v) if bit)
        totals[kind]+=1
        if kind==1:
            assert 1<val<n and n%val==0
            factors.add(val);first=first or (i+1,"ambiguous")
        if kind!=2:continue
        assert val**2%n==u%n
        mask=sum(1<<j for j,x in enumerate(v) if x)
        while mask and mask.bit_length() in pivots:
            other,r=pivots[mask.bit_length()]
            cancel=prod(p for j,p in enumerate(pr) if (mask&other)&(1<<j))
            val=val*r*pow(cancel,-1,n)%n;mask^=other
        if mask:
            pivots[mask.bit_length()]=mask,val
        else:
            cycles+=1
            assert val**2%n==1
            f=gcd(val-1,n)
            if 1<f<n:
                crossed+=1;factors.add(f);first=first or (i+1,"square-root relation")
    return dict(label=row["label"],n=str(n),k=k,screened_words=len(vectors),raw=results,
        auxiliary_only=totals[0],ambiguous_splits=totals[1],roots=totals[2],dependencies=cycles,
        mixed_dependencies=crossed,proper_divisors=list(map(str,sorted(factors))),first_split=first)
start=perf_counter()
rows=[extract(row) for row in json.loads(Path(sys.argv[1]).read_text())["rows"] if row["examples"]]
Path(sys.argv[2]).write_text(json.dumps(dict(wall_seconds=perf_counter()-start,results=rows),indent=1)+"\n")
print([(r["label"],r["screened_words"],r["ambiguous_splits"],r["roots"],r["mixed_dependencies"]) for r in rows])
