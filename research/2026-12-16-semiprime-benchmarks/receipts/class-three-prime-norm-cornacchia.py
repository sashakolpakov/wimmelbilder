"""Run only the frozen public inputs through the norm comparator."""
from collections import Counter
from hashlib import sha256
import argparse
import json
from pathlib import Path
import shlex
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

HERE=Path(__file__).resolve().parent


def solve(path,run_id):
    source=HERE/"class-three-prime-norm-cornacchia.cpp"
    raw=json.loads(path.read_text())
    if isinstance(raw,dict):
        raw=raw["rows"]
    cases=[]
    for r in raw:
        cohort=r.get("cohort",run_id)
        if run_id=="ordinary" and cohort=="planted":
            continue
        cases.append((cohort,str(r.get("label") or r.get("id")),int(r["n"])))
    assert all(label!="None" and not any(ch.isspace() for ch in label) for _,label,_ in cases)
    expected={(cohort,label,30) for cohort,label,n in cases}
    wall=perf_counter()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/"norm"
        pc=subprocess.check_output(["pkg-config","--cflags","--libs","flint","gmpxx"],text=True)
        subprocess.run(["c++","-O3","-std=c++17",str(source),"-o",str(exe),*shlex.split(pc)],check=True)
        build=perf_counter()-wall
        inp="".join(f"{cohort} {label} {n}\n" for cohort,label,n in cases)
        rawout=subprocess.check_output([str(exe)],input=inp,text=True)
    rows=[]; hits=[]
    for line in rawout.splitlines():
        typ,cohort,label,c,*v=line.split("\t"); c=int(c)
        if typ=="end":
            rows.append(dict(cohort=cohort,label=label,c=c,scheduled=int(v[0]),below_modulus=int(v[1]),
                             root_orbits=int(v[2]),bounded_fractions=int(v[3]),certificates=int(v[4]),
                             cpu=float(v[5]),wall=float(v[6])))
        else:
            assert typ=="hit"
            hits.append(dict(cohort=cohort,label=label,c=c,e=int(v[0]),X=v[1],Y=v[2],
                             factor=v[3],sqrt_c=v[4]))
    assert {(r["cohort"],r["label"],r["c"]) for r in rows}==expected
    ns={(cohort,label):n for cohort,label,n in cases}
    for r in hits:
        n=ns[r["cohort"],r["label"]]; c,e=r["c"],r["e"]; X,Y=int(r["X"]),int(r["Y"])
        assert X*X+n*Y*Y==4*c**(2*e)
        f,sc=int(r["factor"]),int(r["sqrt_c"])
        assert (1<f<n and n%f==0) or (sc and (sc*sc-c)%n==0)
    out=dict(input=path.name,input_sha256=sha256(path.read_bytes()).hexdigest(),
             solver_sha256=sha256(source.read_bytes()).hexdigest(),runner_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
             protocol_sha256=sha256((HERE/"class-three-prime-norm-protocol.md").read_bytes()).hexdigest(),
             cases=dict(Counter(c for c,_,_ in cases)),rows=rows,hits=hits,
             solver_cpu=sum(r["cpu"] for r in rows),solver_wall=sum(r["wall"] for r in rows),
             build_wall=build,end_to_end=perf_counter()-wall)
    target=HERE/f"class-three-prime-norm-cornacchia.json"
    target.write_text(json.dumps(out,indent=1)+"\n")
    print(run_id,out["cases"],len(rows),len(hits),out["solver_cpu"],out["solver_wall"],out["end_to_end"],sha256(target.read_bytes()).hexdigest(),flush=True)


if __name__=="__main__":
    solve(HERE/"class-three-prime-norm-public.json","three-norm")
