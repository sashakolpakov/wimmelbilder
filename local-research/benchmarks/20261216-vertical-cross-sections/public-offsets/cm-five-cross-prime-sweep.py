"""Freeze and execute the fixed cross-center prime-exponent sweep."""
from collections import Counter
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile

HERE=Path(__file__).resolve().parent
NAME="cm-five-cross-prime-sweep"
PROTOCOL=HERE/(NAME+"-protocol.md")
SOURCE=HERE/(NAME+".c")
MANIFEST=HERE/(NAME+"-freeze.json")
RECORDS=HERE/(NAME+"-rows.jsonl")
PROFILE='(version 1)(allow default)(deny network*)(deny file-read* (subpath "/Users/sasha/rumor"))(deny file-write*)'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def spec():
    parent=HERE/"cm-five-vertical-manifest.json"
    diagnostic=HERE/"cm-five-cross-resultant.json"
    rows=[row for row in json.loads(parent.read_text())["rows"] if row[0] in {"hard","matched","solved","structured"}]
    rows.append(["diagnostic","planted-cross-986",json.loads(diagnostic.read_text())["n"]])
    assert Counter(f for f,l,n in rows)=={"hard":28,"matched":28,"solved":28,"structured":4,"diagnostic":1}
    return dict(rows=rows,sha256={p.name:digest(p) for p in (PROTOCOL,SOURCE,Path(__file__).resolve(),parent,diagnostic)})


def freeze():
    with MANIFEST.open("x") as out:
        out.write(json.dumps(spec(),indent=2)+"\n")
    print(digest(MANIFEST))


def parse(lines,n):
    rec=dict(setup=[],nonunit=[],audit=[])
    for line in lines.splitlines():
        tag,*args=line.split()
        if tag=="E":
            k1,low,high,batches=args[:4]
            rec.update(counts=[int(k1),int(low),int(high)],nonunit_batches=int(batches),cpu_seconds=float(args[4]))
        elif tag=="S":
            c,v=args
            rec["setup"].append(dict(c=int(c),g=v))
        elif tag in ("A","H"):
            k,c,d,v=args
            rec["audit" if tag=="A" else "nonunit"].append(dict(k=int(k),c=int(c),d=int(d),v=v))
        else:
            raise ValueError(line)
    assert len(rec["counts"])==3
    for value in [r["v"] for r in rec["nonunit"]]+[r["g"] for r in rec["setup"]]:
        assert int(value)>1 and n%int(value)==0
    return rec


def run():
    saved=json.loads(MANIFEST.read_text())
    assert spec()==saved
    with tempfile.TemporaryDirectory(prefix="integer-portfolio-") as tmp:
        binary=Path(tmp)/"worker"
        subprocess.run(["clang","-O3","-std=c11","-Wall","-Wextra","-Werror","-I/opt/homebrew/opt/gmp/include",
                        "-L/opt/homebrew/opt/gmp/lib",str(SOURCE),"-lgmp","-o",str(binary)],check=True)
        with RECORDS.open("x") as stream:
            for family,label,n in saved["rows"]:
                proc=subprocess.run(["/usr/bin/sandbox-exec","-p",PROFILE,str(binary)],input=n+"\n",
                                    text=True,capture_output=True,cwd=tmp,env={"PATH":"/usr/bin:/bin","LC_ALL":"C"},check=True)
                rec=parse(proc.stdout,int(n))
                stream.write(json.dumps(dict(family=family,label=label,n=n,**rec),separators=(",",":"))+"\n")
                stream.flush()
    print(digest(RECORDS))


def quad(a,b):
    return a[0]*b[0]+5*a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def qp(a,k):
    power=(1,0)
    while k:
        if k&1:
            power=quad(power,a)
        a=quad(a,a)
        k//=2
    return power


def trace_raw(c,k):
    # Independently power c+X in Z[X]/(X^4-20X^2-80). Adding its X->-X image
    # gives the even part; convert X^2=10+6sqrt(5) and rationalize the trace.
    def multiply(a,b):
        coeff=[0]*7
        for i in range(4):
            for j in range(4):
                coeff[i+j]+=a[i]*b[j]
        for u in range(6,3,-1):
            coeff[u-2]+=20*coeff[u]
            coeff[u-4]+=80*coeff[u]
        return coeff[:4]
    exponent=2*k
    v=[c,1,0,0]
    r=[1,0,0,0]
    while exponent:
        if exponent&1:
            r=multiply(r,v)
        v=multiply(v,v)
        exponent//=2
    return quad((2*r[0]+20*r[2],12*r[2]),qp((c*c-10,6),k)),(c**4-20*c*c-80)**k


def raw_probe(k,c,d):
    nc,dc=trace_raw(c,k)
    nd,dd=trace_raw(d,k)
    return (nc[0]*dd-nd[0]*dc)**2-5*(nc[1]*dd+nd[1]*dc)**2, (dc*dd)**2


def grade():
    rows=[json.loads(line) for line in RECORDS.read_text().splitlines()]
    assert [[r["family"],r["label"],r["n"]] for r in rows]==json.loads(MANIFEST.read_text())["rows"]
    assert len({r["n"] for r in rows})==len(rows)
    probes={(k,c,d):raw_probe(k,c,d) for k,c,d in ((3,1,2),(23,3,7),(257,2,5),(4093,7,8))}
    groups={}
    checks=0
    for row in rows:
        n=int(row["n"])
        recorded={(p["k"],p["c"],p["d"]):int(p["v"]) for p in row["audit"]}
        for key,(raw,scale) in probes.items():
            if gcd(n,scale)==1:
                assert recorded[key]*(scale%n)%n==raw%n
                checks+=1
            else:
                assert key not in recorded
        group=groups.setdefault(row["family"],dict(inputs=0,proper_inputs=0,proper_k1=0,proper_low=0,
                            proper_high=0,setup_proper=0,coincidences_mod_n=0,nonunit_batches=0,
                            checked=[0,0,0],cpu_seconds=0,proper_records=[]))
        group["inputs"]+=1
        group["cpu_seconds"]+=row["cpu_seconds"]
        group["nonunit_batches"]+=row["nonunit_batches"]
        group["checked"]=[a+b for a,b in zip(group["checked"],row["counts"])]
        setup=[r for r in row["setup"] if 1<int(r["g"])<n]
        proper=[r for r in row["nonunit"] if 1<int(r["v"])<n]
        for r in setup+proper:
            assert n%int(r.get("v",r.get("g")))==0
        group["proper_inputs"]+=bool(setup or proper)
        group["setup_proper"]+=bool(setup)
        group["proper_k1"]+=any(r["k"]==1 for r in proper)
        group["proper_low"]+=any(3<=r["k"]<=251 for r in proper)
        group["proper_high"]+=any(r["k"]>=257 for r in proper)
        group["coincidences_mod_n"]+=len(row["nonunit"])-len(proper)
        if setup or proper:
            group["proper_records"].append(dict(label=row["label"],n=row["n"],setup=setup,pairs=proper))
    result=dict(freeze_sha256=digest(MANIFEST),rows_sha256=digest(RECORDS),groups=groups,
                exact_raw_residue_checks=checks,independent_raw_bit_counts={str(k):abs(a).bit_length() for k,(a,v) in probes.items()})
    (HERE/(NAME+"-grade.json")).write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:[v["proper_inputs"],v["inputs"],round(v["cpu_seconds"],3)] for k,v in groups.items()}))


if __name__=="__main__":
    commands={"freeze":freeze,"run":run,"grade":grade}
    commands[sys.argv[1]]()
