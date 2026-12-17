"""Read decimal hard controls on stdin and test five product lifts per written harmonic."""
import hashlib
import json
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path
from runpy import run_path
from time import monotonic

from flint import fmpz

HERE = Path(__file__).resolve().parent
CORE = run_path(str(HERE / "ordinary-critical-all-harmonics.py"))
CURVES = run_path(str(HERE / "cm-gaussian-square-hard.py"))
RADIUS = 2


def elliptic_coordinates(n):
    group = CURVES["GEOMETRY"]
    curve = tuple(map(fmpz, (0, -1156, 0)))
    coords = []
    for x, y in ((-16, 120), (-2, 48)):
        point = group["scale"]((fmpz(x % n), fmpz(y)), CURVES["CLOCK"], curve, fmpz(n))
        if point is None:
            return None
        x1, y1 = map(int, point)
        assert (y1*y1 - x1*(x1*x1-1156)) % n == 0
        coords.append(x1 % n)
    return coords


def lifted_classes(n, d, winding_product, target):
    k = n*abs(winding_product)
    multiple = 1
    while (multiple*d)**3 <= k or math.gcd(multiple, k*d) != 1:
        multiple += 1
    modulus = multiple*d
    if modulus >= k:
        raise ValueError("hard-panel lift requires modulus < dividend")
    classes = {r + d*j for r in {target % d, -target % d} for j in range(multiple)}
    return k, modulus, sorted(r for r in classes if math.gcd(r, modulus) == 1)


def test_setting(n, d, a, b, h):
    product = a*b*h*h*pow(n, -1, d) % d
    if product > d//2:
        product -= d
    assert product and a*b*h % d
    commands = []
    jobs = []
    factors = set()
    for t in range(-RADIUS, RADIUS+1):
        w = product+t*d
        k, modulus, classes = lifted_classes(n, d, w, a*h)
        g = math.gcd(w, n)
        if 1 < g < n:
            factors.add(g)
        # A divisor known from the public lift checks the enumerator on this same K.
        witness = abs(w)
        assert math.gcd(witness, modulus) == 1
        commands.append(f"k={k};s={modulus};print(setsearch(Set(divisorslenstra(k,{witness % modulus},s)),{witness})>0);")
        jobs.append((k, modulus, None))
        for r in classes:
            commands.append(f"print(divisorslenstra(k,{r},s));")
            jobs.append((k, modulus, r))
    gp = subprocess.run(["gp", "-fq"], input="\n".join(commands)+"\n",
                        capture_output=True, text=True, check=True)
    replies = gp.stdout.splitlines()
    if gp.stderr or len(replies) != len(jobs):
        raise RuntimeError("incomplete GP output: "+gp.stderr)
    found = 0
    for (k, modulus, r), reply in zip(jobs, replies):
        if r is None:
            if reply != "1":
                raise ArithmeticError("PARI missed the public divisor")
            continue
        for x in json.loads(reply):
            assert 0 < x <= k and k % x == 0 and x % modulus == r
            found += 1
            g = math.gcd(x, n)
            if 1 < g < n:
                assert n % g == 0
                factors.add(g)
    return dict(h=str(h), centered_product=str(product), lift_radius=RADIUS,
                divisor_calls=len(jobs)-(2*RADIUS+1), divisors_returned=found,
                public_witness_checks=2*RADIUS+1, proper_divisors=list(map(str, sorted(factors))),
                clearance=(None if factors else str(Fraction(d*d, 2*n*((RADIUS+1)*d-abs(product))))))


def solve(n):
    d = CORE["certified_arm"](n)
    result = dict(n=str(n), D=str(d), settings=[], proper_divisors=[])
    guard = math.gcd(68*d, n)
    if guard != 1:
        if guard < n:
            result["proper_divisors"].append(str(guard))
        return result
    try:
        coords = elliptic_coordinates(n)
    except CURVES["GEOMETRY"]["Guard"] as exc:
        guard = math.gcd(int(exc.args[0]), n)
        assert 1 < guard < n
        result["proper_divisors"].append(str(guard))
        return result
    if coords is None:
        result["identity_at_start"] = True
        return result
    xp, xq = coords
    a, b = (xp+xq) % n, (xp-xq) % n
    seed = b"ordinary-critical-winding-v1|" + str(n).encode("ascii")
    hashed = int.from_bytes(hashlib.shake_256(seed).digest(2*((d.bit_length()+7)//8)), "big")
    h_menu = [("hash", 1 + hashed % (d-1)), ("x(MP)", xp % d)]
    result.update(A=str(a), B=str(b), x_MP=str(xp))
    factors = {math.gcd(x, n) for x in (a, b, xp)}
    for name, left, right in (("unit", 1, 1), ("A,B", a, b), ("B,A", b, a)):
        for source, h in h_menu:
            if left*right*h % d == 0:
                result["settings"].append(dict(axes=name, source=source, skipped="zero residue"))
                continue
            setting = test_setting(n, d, left, right, h)
            factors.update(map(int, setting["proper_divisors"]))
            result["settings"].append(dict(axes=name, source=source, **setting))
    result["proper_divisors"] = [str(g) for g in sorted(factors) if 1 < g < n and n % g == 0]
    return result


if __name__ == "__main__":
    for line in sys.stdin:
        start = monotonic()
        row = solve(int(line))
        row["wall_seconds"] = monotonic()-start
        print(json.dumps(row, separators=(",", ":")), flush=True)
