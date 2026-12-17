"""Compare complete CPU and hybrid workers on disjoint modulus-only seeds."""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from runpy import run_path
import subprocess
import sys
import tempfile
from time import monotonic

from flint import fmpz


HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "linked-torsor-ten-hour" / "src"
PREFIX = "gpu-hard-control-pilot-dec17-"


def lanes_for(spec, n):
    a, c, p, lam, q, _ = spec
    return [(a,c,*p), (lam*a % n, lam*lam*c % n, *q)]


def prepare(job):
    n, task = job
    geometry = run_path(str(SRC / "torsor-linked-twist-self-bsgs.py"))
    return geometry["origins"](n, PREFIX + str(task))


def one_worker(job):
    n, task, clock, setup, gpu_points = job
    worker = run_path(str(SRC / "linked-torsor-ten-hour.py"))["worker"]
    worker.__globals__["PREFIX"] = PREFIX
    used = []

    def load(path):
        model = run_path(str(path))
        multiply = model["J"]["multiplier"]
        if setup is not None:
            model["SELF"]["origins"] = lambda modulus, seed: setup
        lookup = {}
        if gpu_points is not None:
            lookup = dict(zip(lanes_for(setup[1], n), gpu_points))

        def with_receipt(modulus, *args):
            original, size = multiply(modulus, *args)

            def at(k):
                if k != clock:
                    return original(k)
                point = original(k) if gpu_points is None else lookup[tuple(map(int, args))]
                used.append(hashlib.sha256("|".join(map(str, point)).encode()).hexdigest())
                return tuple(map(fmpz, point))

            return at, size

        model["J"]["multiplier"] = with_receipt
        return model

    worker.__globals__["run_path"] = load
    row = worker(n, task)
    row.pop("cpu_s")
    row["projective_sha256"] = used
    return row


def run(args):
    search = run_path(str(SRC / "linked-torsor-ten-hour.py"))
    manifest = json.loads((SRC.parent / "freeze.json").read_bytes())
    n = int(manifest["rows"][0][2])
    assert n.bit_length() == 928
    clock = search["clock_value"](args.bound)
    level = manifest["B1_cycle"].index(args.bound)
    tasks = [84*i + 28*level for i in range(args.start, args.start + args.count)]
    inputs = [(n, i) for i in tasks]
    with tempfile.TemporaryDirectory() as tmp, ProcessPoolExecutor(args.workers) as pool:
        folder = Path(tmp)
        if args.backend == "metal":
            (folder / "combined.metal").write_bytes((HERE / "mul.metal").read_bytes() + b"\n" +
                                                   (HERE / "clock.metal").read_bytes())
            subprocess.run(["xcrun","clang","-O2","-fobjc-arc",str(HERE/"clock-host.m"),
                            "-framework","Metal","-framework","Foundation","-o",str(folder/"clock-host")],
                           check=True)
            runner = None
        devices = args.devices if args.devices else [args.device]
        # Start the host pool before either timed measurement.
        list(pool.map(int, range(args.workers)))
        start = monotonic()
        reference = list(pool.map(one_worker, ((n,t,clock,None,None) for t in tasks)))
        cpu_wall = monotonic() - start
        start = monotonic()
        setups = list(pool.map(prepare, inputs))
        lanes = [lane for _, spec in setups if spec is not None for lane in lanes_for(spec, n)]
        points = []
        gpu = None
        if lanes:
            api = run_path(str(HERE/"clock-replay.py"))
            if args.backend == "metal":
                points, gpu = api["scalar_batch"](folder, n, clock, lanes, runner)
            else:
                def submit(item):
                    i, device = item
                    # Keep the two points of a curve together. Preserve curve order on reassembly.
                    pairs = len(lanes)//2
                    selected = lanes[2*(pairs*i//len(devices)):2*(pairs*(i+1)//len(devices))]
                    if not selected:
                        return [], dict(device=device, lanes=0)
                    workspace = folder / f"device-{device}"
                    workspace.mkdir()
                    command = [sys.executable, str(HERE / "cuda-clock.py"), "--device", str(device)]
                    if args.backend == "emulate":
                        command.append("--emulate")
                    elif args.ptx:
                        command.extend(["--ptx", str(args.ptx.resolve())])
                    return api["scalar_batch"](workspace, n, clock, selected, command)
                with ThreadPoolExecutor(len(devices)) as send:
                    parts = list(send.map(submit, enumerate(devices)))
                points = [point for part, stats in parts for point in part]
                gpu = [stats for part, stats in parts]
        jobs, offset = [], 0
        for task, setup in zip(tasks, setups):
            pair = None
            if setup[1] is not None:
                pair = points[offset:offset+2]
                offset += 2
            jobs.append((n,task,clock,setup,pair))
        assert offset == len(points)
        actual = list(pool.map(one_worker, jobs))
        hybrid_wall = monotonic() - start
    if reference != actual:
        raise RuntimeError("CPU and hybrid complete workers disagree")
    return dict(backend=args.backend, devices=devices, bits=n.bit_length(), B1=args.bound,
                seed_prefix=PREFIX, first_task=tasks[0], last_task=tasks[-1], seeds=len(tasks),
                budget_scope="one wall-time pair, CPU first, shared CPU pool", cpu_workers=args.workers,
                cpu_wall_s=cpu_wall, hybrid_wall_s=hybrid_wall, gpu=gpu,
                identical_complete_workers=len(actual), exact_points=len(points),
                linked_cells=sum(row["linked_cells"] for row in actual),
                left_self_cells=sum(row["left_self_cells"] for row in actual),
                right_self_cells=sum(row["right_self_cells"] for row in actual),
                hits=[dict(task=i, hits=r["hits"]) for i,r in zip(tasks,actual) if r["hits"]],
                verified_rows_sha256=hashlib.sha256(json.dumps(actual,sort_keys=True).encode()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--start", type=int, default=0)
    p.add_argument("--count", type=int, default=32)
    p.add_argument("--bound", type=int, choices=(255,2047,8191), default=255)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--backend", choices=("metal","cuda","emulate"), default="metal")
    p.add_argument("--device", type=int, default=0)
    p.add_argument("--ptx", type=Path, help="load a precompiled PTX module on CUDA")
    p.add_argument("--devices", type=int, nargs="+", help="partition independent point pairs across CUDA devices")
    args = p.parse_args()
    if args.start < 0 or min(args.count,args.workers) < 1:
        p.error("start must be nonnegative and count and workers must be positive")
    if args.devices and (args.backend == "metal" or len(set(args.devices)) != len(args.devices)):
        p.error("--devices accepts distinct CUDA device indices")
    if args.ptx and args.backend != "cuda":
        p.error("--ptx requires the CUDA backend")
    print(json.dumps(run(args), indent=2))
