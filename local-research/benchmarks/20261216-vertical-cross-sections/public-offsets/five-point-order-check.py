"""Compare the bare order screen with independent native group orders on small controls."""
import importlib.util
import json
from math import lcm
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("screen",HERE/"five-point-order-clearance.py")
screen=importlib.util.module_from_spec(spec)
spec.loader.exec_module(screen)


def main():
    generator_spec=importlib.util.spec_from_file_location("panel",HERE/"three-point-section-panel.py")
    generator=importlib.util.module_from_spec(generator_spec)
    generator_spec.loader.exec_module(generator)
    archived=[json.loads(s) for s in (HERE/"five-point-n-clock-rows.jsonl").read_text().splitlines()]
    results=[]
    for row in archived:
        if row["family"] not in ("fresh","new"):
            continue
        n=int(row["n"])
        g=row["factor"]
        if g is None:
            _,bits,index=row["label"].split("-")
            g=generator.holdout_prime(int(bits),int(index),"p")
        assert g and n%g==0
        rec=json.loads(subprocess.run([sys.executable,"-I",str(HERE/"five-point-order-clearance.py"),str(n)],
                       capture_output=True,text=True,check=True,cwd="/tmp").stdout)
        if rec["factor"]:
            assert n%rec["factor"]==0 and 1<rec["factor"]<n
        a,b,pts=screen.five.curve(n)
        x,y=pts[0]
        M=lcm(*range(1,1022))*(n*n-1)
        orders=[]
        for r in (g,n//g):
            c=(y*y-((x+a)*x+b)*x)%r
            expr=f"E=ellinit([0,{a%r},0,{b%r},{c}],{r});print(ellorder(E,ellmul(E,[{x%r},{y%r}],{M})));\n"
            proc=subprocess.run(["gp","-q","-f"],input=expr,text=True,capture_output=True,check=True)
            orders.append(int(proc.stdout))
        if rec["status"]=="cleared":
            assert min(orders)>8192**2
        results.append(dict(n=str(n),family=row["family"],label=row["label"],screen=rec,pari_native_orders=orders))
    assert len(results)==36
    print(json.dumps(results,indent=2))


if __name__=="__main__":
    main()
