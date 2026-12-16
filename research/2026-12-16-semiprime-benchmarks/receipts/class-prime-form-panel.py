"""Run the identical two-stage reduced-form schedule on n-only panels."""
from pathlib import Path
from math import gcd
import argparse
import json
import resource
import subprocess
import time

HERE = Path(__file__).resolve().parent
SMALL_PRIMES = (3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127)

def jacobi(a, n):
    sign = 1
    a %= n
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                sign = -sign
        if a % 4 == n % 4 == 3:
            sign = -sign
        a, n = n % a, a
    return sign if n == 1 else 0

def schedule(n):
    for c in (2,3,5):
        if jacobi(c, n) != 1:
            continue
        added_prime = False
        for k in (1,*SMALL_PRIMES):
            if k == c or gcd(k,n) != 1 or -k*n % 4 != 1:
                continue
            split = -k*n % 8 == 1 if c == 2 else pow((-k*n) % c,(c-1)//2,c) == 1
            if not split:
                continue
            if k != 1:
                if jacobi(k,n) != -1 or added_prime:
                    continue
                added_prime = True
            yield k,c

def run(inputs,path,residual=False):
    rows = []
    wall = time.perf_counter()
    source = Path(__file__).with_suffix(".gp").read_text()
    routine = "run_case"
    if residual:
        source += (HERE/"class-prime-form-residual.gp").read_text()
        routine = "run_residual"
    for case in inputs:
        if case.get("cohort") == "planted":
            continue
        # The solver reads only the published identifier, cohort and modulus.
        n = int(case["n"])
        batch = list(schedule(n))
        code = source + "".join(
            f"print({routine}({n},{k},{c}));\n" for k,c in batch
        )
        before = resource.getrusage(resource.RUSAGE_CHILDREN)
        result = subprocess.run(["gp","-fq"],input=code,text=True,capture_output=True,check=True)
        after = resource.getrusage(resource.RUSAGE_CHILDREN)
        if result.stderr:
            raise RuntimeError(result.stderr)
        lines = result.stdout.splitlines()
        if len(lines) != len(batch):
            raise RuntimeError("Incomplete form schedule")
        arms = []
        for (k,c),line in zip(batch,lines):
            if residual:
                kind,value,odd_multiple,reduced = json.loads(line)
                assert not kind or (kind==1 and 1<value<n and n%value==0) or (kind==2 and value*value%n==c)
                arms.append(dict(k=k,c=c,factor=str(value) if kind==1 else None,
                    roots=[str(value)] if kind==2 else [],odd_multiple=odd_multiple,
                    reduced_residual=[str(x) for x in reduced]))
                continue
            factor, roots, stages, steps, ambiguous, principal = json.loads(line)
            assert not factor or (1 < factor < n and n % factor == 0)
            assert all(x*x % n == c for x in roots)
            arms.append(dict(k=k,c=c,factor=str(factor) if factor else None,
                roots=[str(x) for x in roots],stages=stages,forms=steps,
                ambiguous=ambiguous,principal=principal))
        row = dict(label=case["label"],cohort=case.get("cohort","structured"),
            n=str(n),bits=n.bit_length(),arms=arms,
            cpu_seconds=after.ru_utime+after.ru_stime-before.ru_utime-before.ru_stime)
        rows.append(row)
        path.write_text(json.dumps({"wall_seconds":time.perf_counter()-wall,"rows":rows},indent=1)+"\n")
        print(row["label"],len(batch),sum(bool(z["factor"]) for z in arms),round(row["cpu_seconds"],3),flush=True)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("input",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--cohort")
    ap.add_argument("--residual",action="store_true")
    args = ap.parse_args()
    cases=json.loads(args.input.read_text())
    if args.cohort:
        cases = [r for r in cases if r.get("cohort","structured") == args.cohort]
    run(cases,args.output,args.residual)
