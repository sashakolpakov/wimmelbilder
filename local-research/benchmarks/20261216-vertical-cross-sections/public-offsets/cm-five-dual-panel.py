"""Separately frozen quadratic Lucas diagonal and the fixed Jacobi-torus baseline."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time
import json

HERE=Path(__file__).resolve().parent
ARCHIVE=HERE.parent/"square-probes/smooth-successor-high-bit"
BASE=run_path(str(ARCHIVE/"replay.py"))
SMOOTH=lcm(*range(1,8193))


def source_hashes():
    files=[HERE/"cm-five-dual-protocol.md",Path(__file__).resolve(),HERE/"cm-five-dual-lucas.c",
           HERE/"cm-five-vertical-manifest.json", ARCHIVE/"replay.py",ARCHIVE/"jacobi-lucas.c"]
    return {str(f.relative_to(HERE.parent)):sha256(f.read_bytes()).hexdigest() for f in files}


def build_worker(src,path):
    run(["clang","-O3","-I/opt/homebrew/opt/gmp/include","-L/opt/homebrew/opt/gmp/lib",str(src),"-lgmp","-o",str(path)],check=True)


def quadratic(worker,n,e,z):
    inp=f"{n:x} {e:x} {z[0]:x} {z[1]:x}\n"
    out=run([str(worker)],input=inp,text=True,capture_output=True,check=True,timeout=90).stdout.split()
    assert len(out)==3
    return (int(out[0],16),int(out[1],16)),float(out[2])


def positive_result_score(z,n):
    return gcd(n,((z[0]-2)**2+80*z[1]**2)%n)


def single(n,worker):
    before=process_time()
    x,draws,t,selection_g=BASE["select"](n)
    rec=dict(x=str(x),draws=draws,selection_cpu=process_time()-before)
    if t is not None:
        v,g,secs=BASE["run"](worker,n,t)
        v,g=int(v,16),int(g,16)
        assert gcd(v,n)==g
        rec.update(t=str(t),V=str(v),gcd=str(g),ladder_cpu=float(secs))
    else:
        rec.update(gcd=str(selection_g),ladder_cpu=0,early=True)
    g=int(rec["gcd"])
    assert 1<=g<=n and n%g==0
    return rec


def solve(n,quad,ordinary):
    assert n%2 and n>1
    rec=[]
    lift=n**4-1
    for c in (1,2,3):
        divisor=c**4-20*c*c-80
        g=gcd(n,divisor)
        lane=dict(c=c,setup_gcd=str(g))
        if g==1:
            inv=pow(divisor,-1,n)
            z=(2*(c**4+20*c*c-80)*inv%n,8*c*c*inv%n)
            a,ts=quadratic(quad,n,SMOOTH,z)
            b,tl=quadratic(quad,n,lift,a)
            lane.update(initial=list(map(str,z)),smooth=list(map(str,a)),lifted=list(map(str,b)),
                        smooth_gcd=str(positive_result_score(a,n)),lifted_gcd=str(positive_result_score(b,n)),
                        smooth_cpu=ts,lift_cpu=tl)
        rec.append(lane)
    return rec,single(n,ordinary)


def main():
    ap=ArgumentParser()
    ap.add_argument("--freeze",action="store_true")
    args=ap.parse_args()
    frozen=HERE/"cm-five-dual-freeze.json"
    if args.freeze:
        from datetime import datetime,timezone
        with frozen.open("x") as f:
            print(json.dumps(dict(frozen_utc=datetime.now(timezone.utc).isoformat(),sha256=source_hashes()),indent=2),file=f)
        return
    assert json.loads(frozen.read_text())["sha256"]==source_hashes()
    inputs=json.loads((HERE/"cm-five-vertical-manifest.json").read_text())["rows"]
    assert len(inputs)==137
    assert BASE["E"]==SMOOTH//(SMOOTH & -SMOOTH)
    with TemporaryDirectory() as scratch, (HERE/"cm-five-dual-rows.jsonl").open("x") as out:
        q=Path(scratch)/"quadratic"
        s=Path(scratch)/"ordinary"
        build_worker(HERE/"cm-five-dual-lucas.c",q)
        build_worker(ARCHIVE/"jacobi-lucas.c",s)
        for cohort,label,decimal_n in inputs:
            n = int(decimal_n)
            result,cmp=solve(n,q,s)
            print(json.dumps(dict(family=cohort,label=label,n=decimal_n,dual=result,
                       jacobi_negative_torus=cmp),separators=(",",":")),file=out,flush=True)
    print(sha256((HERE/"cm-five-dual-rows.jsonl").read_bytes()).hexdigest())


if __name__=="__main__":
    main()

