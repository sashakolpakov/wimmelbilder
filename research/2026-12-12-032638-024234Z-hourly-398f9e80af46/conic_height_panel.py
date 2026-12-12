"""Blinded two-panel check of one ordinary-conic height score.
Run python conic_height_panel.py --draw to generate independent seeds; to replay run without --draw.
Requires PARI/GP and SymPy. All inputs and failures appear in the written report.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import random
import secrets
import subprocess

from sympy import isprime, jacobi_symbol

HERE = Path(__file__).resolve().parent
MODULI = (1147, 3127, 8633)
TRIALS = 256
ROOT_BITS = 256


def crt(left, m, right, n):
    return left + m * ((right - left) * pow(m, -1, n) % n)


def pick_class(modulus, native, old, rng):
    for _ in range(16384):
        residue = 3 + 8 * rng.randrange(modulus // 8)
        if math.gcd(modulus, residue) != 1 or jacobi_symbol(native, residue) != 1:
            continue
        if all(pow(residue, (p - 1) // 2, p) == 1 for p in old):
            return residue
    raise ValueError("residue attempt cap")


def prime(residue, modulus, excluded):
    for step in range(1, 4097):
        candidate = residue + step * modulus
        if candidate not in excluded and isprime(candidate):
            return candidate
    raise ValueError("prime search cap")


def groups(native, square, rng):
    old = []
    for group in range(2):
        previous = math.prod(old)
        modulus = 8 * native * previous
        target = crt(square, native, 2 * previous - 1, 8 * previous)
        b = pick_class(modulus, native, old, rng)
        p = prime(b, modulus, old)
        q = prime(target * pow(b, -1, modulus) % modulus, modulus, old + [p])
        old += [p, q]
    A, B = old[0] * old[1], old[2] * old[3]
    assert A % native == B % native == square
    assert all(p % 8 == 3 for p in old) and len(set(old)) == 4
    assert all(B % p == p - 1 for p in old[:2])
    assert all(pow(A, (p - 1) // 2, p) == 1 for p in old[2:])
    return old, A, B


def solve(native, square, seed):
    primes, A, B = groups(native, square, random.Random(seed))
    code = (
        f"v={primes};if(!prod(i=1,#v,isprime(v[i])),error(\"primality\"));"
        f"addprimes(v);P=qfsolve(matdiagonal([{A},-{B},-1]));print(Vec(P));"
    )
    out = subprocess.run(["gp", "-q", "-f"], input=code + "\n", text=True,
                         capture_output=True, check=True, timeout=15)
    if out.stderr.strip():
        raise ValueError(out.stderr.strip())
    coords = json.loads(out.stdout.strip())
    g = math.gcd(*coords)
    x, y, z = [v // g for v in coords]
    assert g > 0 and A * x * x - B * y * y == z * z
    score = Fraction(z * z, z * z + A * B)
    return {"primes": primes, "point": [x, y, z], "score": [score.numerator, score.denominator]}


def sample(job):
    native, arm, idx, address_seed, helper_seed = job
    address = random.Random(address_seed)
    stop = native // native.bit_length() if arm == "interval" else native - 1
    while True:
        t = address.randint(1, stop)
        if math.gcd(t, native) == 1:
            break
    square = t * t % native
    record = {"N": native, "arm": arm, "trial": idx, "c": square}
    try:
        record.update(solve(native, square, helper_seed))
    except (ValueError, subprocess.SubprocessError) as exc:
        record.update(error=str(exc), score=[0, 1])
    return record


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--draw", action="store_true")
    args = parser.parse_args()
    seed_path = HERE / "seeds.json"
    if args.draw:
        seeds = [[secrets.randbits(ROOT_BITS), secrets.randbits(ROOT_BITS)]
                 for _ in range(len(MODULI) * 2 * TRIALS)]
        with seed_path.open("x") as out:
            json.dump(seeds, out)
    seeds = iter(json.loads(seed_path.read_text()))
    jobs = [(n, arm, i, *next(seeds)) for n in MODULI
            for arm in ("interval", "uniform") for i in range(TRIALS)]
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(sample, jobs, chunksize=4))
    panel = {}
    for n in MODULI:
        means = []
        fails = []
        for arm in ("interval", "uniform"):
            part = [r for r in rows if r["N"] == n and r["arm"] == arm]
            means.append(math.fsum(a / b for a, b in (r["score"] for r in part)) / TRIALS)
            fails.append(sum("error" in r for r in part))
        panel[n] = dict(interval=means[0], uniform=means[1], difference=means[0]-means[1], failures=fails)
    result = dict(source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  seeds_sha256=hashlib.sha256(seed_path.read_bytes()).hexdigest(), trials=rows, summary=panel,
                  simultaneous_hoeffding_radius=math.sqrt(math.log(120)/TRIALS))
    (HERE / "results.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(panel, indent=2))


if __name__ == "__main__":
    main()
