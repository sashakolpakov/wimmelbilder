"""Time the two initial scalar multiplications in archived modulus-only workers."""

import json
from pathlib import Path
from runpy import run_path
import hashlib
from time import monotonic, process_time


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE / "linked-torsor-ten-hour"
TASKS = (0, 27, 28, 55, 56, 83)


def profile(task, manifest, accepted):
    module = run_path(str(CAMPAIGN / "src" / "linked-torsor-ten-hour.py"))
    worker = module["worker"]
    bound = manifest["B1_cycle"][(task // 28) % 3]
    clock = module["clock_value"](bound)
    durations = []

    def load_model(path):
        model = run_path(str(path))
        original = model["J"]["multiplier"]

        def instrument(*args):
            multiply, cache_size = original(*args)

            def measured(k):
                if k != clock:
                    return multiply(k)
                started = process_time()
                point = multiply(k)
                durations.append(process_time() - started)
                return point

            return measured, cache_size

        model["J"]["multiplier"] = instrument
        return model

    worker.__globals__["run_path"] = load_model
    n = int(manifest["rows"][task % 28][2])
    start = monotonic()
    result = worker(n, task)
    elapsed = monotonic() - start
    assert len(durations) == 2
    canonical = json.dumps({k:v for k,v in result.items() if k != "cpu_s"}, sort_keys=True, separators=(",", ":"))
    assert hashlib.sha256(canonical.encode()).hexdigest() == accepted
    return dict(task=task, bits=n.bit_length(), B1=bound, curve_id=result["curve_id"],
                worker_cpu_s=result["cpu_s"], elapsed_s=elapsed, scalar_cpu_s=durations,
                fraction=sum(durations) / result["cpu_s"], matched_frozen_row=True)


if __name__ == "__main__":
    manifest = json.loads((CAMPAIGN / "freeze.json").read_text())
    accepted = {int(k):v for k,v in json.loads((HERE / "linked-torsor-clock-profile-hashes.json").read_bytes()).items()}
    rows = [profile(i, manifest, accepted[i]) for i in TASKS]
    fraction = sum(sum(r["scalar_cpu_s"]) for r in rows) / sum(r["worker_cpu_s"] for r in rows)
    print(json.dumps(dict(scope="six frozen endpoint workers", scalar_cpu_fraction=fraction, rows=rows), indent=2))
