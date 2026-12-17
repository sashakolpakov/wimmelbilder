"""Evaluate the Gaussian quotient j from the two symmetric abscissa functions."""

from hashlib import shake_256
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import json


HERE = Path(__file__).resolve().parent


def quotient(n, trace, prod):
    square_sum = trace * trace - 2 * prod
    cube_sum = trace * (trace * trace - 3 * prod)
    a = (-1 - 5 * (6 * square_sum - 4)) % n
    b = (-7 * (10 * cube_sum - 6 * trace)) % n
    num = 4 * a**3 % n
    den = (num + 27 * b*b) % n
    assert gcd(den, n) == 1
    invariant = 1728 * num * pow(den, -1, n) % n
    return {"a": str(a), "b": str(b), "j": str(invariant),
            "coefficient_gcd": str(gcd(trace, n)), "j_gcd": str(gcd(invariant - 1728, n))}


def main():
    known = json.loads((HERE / "cm-five-kernel-local-grade.json").read_text())
    rows = []
    for cohort, data in known.items():
        for row in data["rows"]:
            for k in row.get("five", {}).get("crt_kernels", []):
                n = int(row["n"])
                out = quotient(n, -int(k["coefficient_x"]), int(k["constant"]))
                assert out["j_gcd"] == out["coefficient_gcd"] == row["ordinary"]
                rows.append({"cohort": cohort, "label": row["label"], "n": str(n),
                             **k, **out})
    assert len(rows) == 28
    n = 344283083
    blind = run_path(str(HERE / "cm-line-section-blind.py"))
    factor = (n*n-1)*lcm(*range(1, 257))
    while factor%5 == 0:
        factor //= 5
    seed = f"cm-line-section-v1/{n}/1".encode()
    xraw = 1 + int.from_bytes(shake_256(seed).digest((n.bit_length()+31)//8), "big")%(n-1)
    x, z = list(map(int, blind["multiply"](factor, xraw, n)))
    xq = x * pow(z, -1, n) % n
    x, z = list(map(int, blind["double"]((xq, 1), n)))
    x2 = x * pow(z, -1, n) % n
    trace, prod = (xq+x2)%n, xq*x2%n
    checker = run_path(str(HERE / "cm-five-kernel-local-grade.py"))
    checker["verify_kernel"](n,trace,prod)
    honest = quotient(n, trace, prod)
    assert honest["j_gcd"] == "18217" == honest["coefficient_gcd"]
    small = {"label":"small-12","n":str(n),"seed_index":1,"raw_x":str(xraw),
             "powered_x":str(xq),"doubled_x":str(x2),"S":str(trace),"P":str(prod),**honest}
    n247 = []
    for s in (65, 182):
        for p in (68, 163):
            checker["verify_kernel"](247,s,p)
            item = quotient(247,s,p)
            assert item["j_gcd"] == "247" and item["coefficient_gcd"] == "13"
            n247.append({"S":s, "P":p, **item})
    print(json.dumps({"known_kernel_count":len(rows), "known_kernel_results":rows,
                      "replayed_modulus_only_seed":small,"below_guard_247":n247}, indent=2))


if __name__ == "__main__":
    main()
