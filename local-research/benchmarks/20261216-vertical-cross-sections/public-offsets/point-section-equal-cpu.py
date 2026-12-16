"""Compare depth and restarts on identical interpolated five-point curves."""
import concurrent.futures
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import signal
import subprocess
import sys
from time import process_time

HERE = Path(__file__).resolve().parent
CPU_SECONDS = 0.08


def load(name):
    spec = importlib.util.spec_from_file_location("section",HERE/name)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class Budget(Exception):
    pass


def run_solver(n, arity):
    five = load("five-point-section.py")
    three = five.three
    ordinate = three.ordinate
    curve_index = 0
    three.ordinate = lambda n, i, tag: ordinate(n, i, f"paired-cpu-v1|{curve_index}|{tag}")
    def first_three(n, _):
        curve = five.curve(n)
        return (curve[0],curve[1],curve[2][:3]) if curve is not None else None
    three.curve = first_three
    def expire(signum, frame):
        raise Budget()
    signal.signal(signal.SIGPROF,expire)
    start = process_time()
    signal.setitimer(signal.ITIMER_PROF,CPU_SECONDS)
    try:
        while True:
            result = five.search(n) if arity==5 else three.search(n)
            if result["factor"]:
                return dict(factor=result["factor"],stage=result["stage"],address=result["address"],
                            curve_index=curve_index,cpu=process_time()-start)
            curve_index += 1
    except Budget:
        return dict(factor=None,stage="CPU cap",curve_index=curve_index,cpu=process_time()-start)
    finally:
        signal.setitimer(signal.ITIMER_PROF,0)


def run_pair(row):
    i,n = row
    result = {}
    for arity in ((3,5) if i%2==0 else (5,3)):
        child = subprocess.run([sys.executable,"-I",str(Path(__file__).resolve()),str(n),str(arity)],
                               cwd="/tmp",capture_output=True,text=True,check=True)
        r=json.loads(child.stdout)
        assert r["factor"] is None or (1<r["factor"]<n and n%r["factor"]==0)
        result[str(arity)]=r
    return dict(index=i,n=str(n),solvers=result)


def panel():
    generator = load("three-point-section-panel.py")
    rows=[]
    for bits in (27,29,31,33,35,37):
        for j in range(16):
            p=generator.holdout_prime(bits,j,"cpu-phase-p")
            q=generator.holdout_prime(bits,j,"cpu-phase-q")
            assert p!=q
            rows.append(p*q)
    assert len(set(rows))==96
    files = [Path(__file__),HERE/"five-point-section.py",HERE/"three-point-section.py",HERE/"three-point-section-panel.py"]
    settings=dict(cpu_seconds=CPU_SECONDS,five_width=16,three_width=32,
        rule="Compare upper arities five and three on disjoint ordinary inputs. Share the same interpolated curves and first three points, allow independent restarts at the common CPU cap and stop on verified division.",
        hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in files},rows=list(map(str,rows)))
    with (HERE/"point-section-equal-cpu-freeze.json").open("x") as f:
        json.dump(settings,f,indent=2)
        f.write("\n")
    with (HERE/"point-section-equal-cpu-rows.jsonl").open("x") as f:
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as workers:
            for row in workers.map(run_pair,enumerate(rows)):
                f.write(json.dumps(row)+"\n")
                f.flush()


if __name__=="__main__":
    if sys.argv[1:]==["panel"]:
        panel()
    else:
        print(json.dumps(run_solver(int(sys.argv[1]),int(sys.argv[2]))))
