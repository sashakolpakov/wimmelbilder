"""Post-run point counts on four prescribed controls. The search never imports this file."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import importlib.util
import json
from math import gcd, lcm, log2
from pathlib import Path
import subprocess
from time import monotonic

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("five",HERE/"five-point-section.py")
five=importlib.util.module_from_spec(spec)
spec.loader.exec_module(five)


def field(job):
    label, n, r=job
    a,b,points=five.curve(n)
    x,y=points[0]
    c=(y*y-((x+a)*x+b)*x)%r
    expr=f"print(ellcard(ellinit([0,{a%r},0,{b%r},{c}],{r})));\n"
    start=monotonic()
    try:
        s=subprocess.run(["gp","-q","-f","-s","128M"],input=expr,text=True,
                         capture_output=True,timeout=65,check=True)
    except subprocess.TimeoutExpired:
        return dict(label=label,prime=str(r),status="65 s wall limit")
    if not s.stdout.strip().isdigit():
        return dict(label=label,prime=str(r),status="PARI failed",message=s.stderr[:500])
    h=int(s.stdout)
    assert (h-r-1)**2 <= 4*r
    counts={}
    incidence={}
    for B in (43,1021):
        clock=lcm(*range(1,B+1))
        bound=Fraction(0)
        for g in range(16,0,-1):
            count=(16//g)**5-sum(counts[t] for t in range(2*g,17,g))
            counts[g]=count
            k=clock*g
            bound+=Fraction(2*count*gcd(h,k*gcd(k,r-1)),h-55)
        residual=h//gcd(h,clock*gcd(clock,r-1))
        incidence[B]=dict(residual_group_lower=str(residual),
                          five_slot_hit_log2_upper=min(0,log2(float(bound))))
    return dict(label=label,prime=str(r),group_order=str(h),seconds=monotonic()-start,
                status="counted",by_clock=incidence)


if __name__=="__main__":
    prior=(HERE/"five-point-section-grade.json")
    assert json.loads(prior.read_text())["five-point-section-rows.jsonl"]["summary"]["matched"]["count"]==28
    keys=json.loads((HERE/"bielliptic-horizontal-grading-keys.json").read_text())
    matched=json.loads((HERE/"six-isogeny-neighbor-generated-keys.json").read_text())
    rows=json.loads((HERE/"three-point-section-manifest.json").read_text())["rows"]
    jobs=[]
    for family,label,n in rows:
        if label in {"row01","row03","row25","matched-hard-0"}:
            fs=list(map(int,matched[label] if family=="matched" else keys[n]))
            assert fs[0]*fs[1]==int(n)
            jobs.extend((label,int(n),r) for r in sorted(fs))
    jobs.sort(key=lambda t:t[2].bit_length())
    with (HERE/"point-section-native-orders.jsonl").open("x") as f:
        with ThreadPoolExecutor(max_workers=2) as pool:
            for r in pool.map(field,jobs):
                f.write(json.dumps(r)+"\n")
                f.flush()
