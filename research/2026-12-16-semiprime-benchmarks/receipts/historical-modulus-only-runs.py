"""Recover the named moduli from their formulas, or verify the saved proof in Python.

  python3 historical-modulus-only-runs.py verify historical-modulus-prime-proofs.json
  python3 historical-modulus-only-runs.py recover --siqs /path/to/msiqs --proof-output result.json

The solver receives a single decimal integer. The proof builder only runs on
returned divisors and may use PARI to factor their predecessors.
"""

import argparse
from functools import cache
import json
from math import gcd, isqrt, prod
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from time import monotonic


MODULI = {"F7": 2**128 + 1, "F8": 2**256 + 1,
          "Phi49(95)": (95**49 - 1) // (95**7 - 1)}
TRIAL_BOUND = 10000


def pari_factor(n):
    program = (f"setrand(1);m=factorint({n});"
               "for(i=1,matsize(m)[1],print(m[i,1],\" \",m[i,2],\" \",isprime(m[i,1])));quit\n")
    result = subprocess.run(["gp", "-q", "-f", "-s", "256M"], input=program,
                            text=True, capture_output=True, check=True)
    rows = [tuple(map(int, line.split())) for line in result.stdout.splitlines()]
    assert rows and all(p >= 2 and e >= 1 and proven == 1 for p, e, proven in rows)
    assert prod(p**e for p, e, _ in rows) == n
    return [(p, e) for p, e, _ in rows]


def parse_siqs(log, n):
    rows = re.findall(rf"^{n}: ((?:[0-9]+\s*)+)$", log, re.MULTILINE)
    assert len(rows) == 1
    factors = [int(s) for s in rows[0].split()]
    assert len(factors) == 2 and all(1 < p < n for p in factors) and prod(factors) == n
    return sorted(factors)


def recover_siqs(executable, n):
    with TemporaryDirectory(prefix="historical-siqs-") as work:
        run = subprocess.run([str(executable.resolve()), "-t", "2", "-vv"], cwd=work,
                             input=str(n) + "\n", text=True, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, check=True)
    print(run.stdout, end="", flush=True)
    return parse_siqs(run.stdout, n)


def prove(inputs):
    nodes = {}

    def visit(p):
        if p <= TRIAL_BOUND or p in nodes:
            return
        rows = []
        for q, e in pari_factor(p - 1):
            visit(q)
            a = 2
            while not (pow(a, p - 1, p) == 1 and gcd(pow(a, (p - 1) // q, p) - 1, p) == 1):
                a += 1
            rows.append([q, e, a])
        nodes[p] = rows

    for factors in inputs.values():
        for p in factors:
            visit(p)
    proof = {"factors": inputs, "p_minus_one_proofs": {str(p): rows for p, rows in sorted(nodes.items())}}
    verify(proof)
    return proof


def verify(proof):
    nodes = {int(p): rows for p, rows in proof["p_minus_one_proofs"].items()}

    @cache
    def is_prime(p):
        if p <= TRIAL_BOUND:
            return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))
        rows = nodes[p]
        if len({q for q, _, _ in rows}) != len(rows):
            return False
        if any(not 2 <= q < p or e < 1 for q, e, _ in rows) or prod(q**e for q, e, _ in rows) != p - 1:
            return False
        return all(is_prime(q) and pow(a, p - 1, p) == 1 and
                   gcd(pow(a, (p - 1) // q, p) - 1, p) == 1 for q, _, a in rows)

    assert set(proof["factors"]) == set(MODULI)
    for name, n in MODULI.items():
        factors = proof["factors"][name]
        assert len(factors) == 2 and factors[0] != factors[1]
        assert prod(factors) == n and all(is_prime(p) for p in factors)
    return len(nodes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    check = subs.add_parser("verify")
    check.add_argument("proof", type=Path)
    recover = subs.add_parser("recover")
    recover.add_argument("--siqs", type=Path, required=True)
    recover.add_argument("--proof-output", type=Path, required=True)
    args = parser.parse_args()
    if args.action == "verify":
        count = verify(json.loads(args.proof.read_text()))
        print(f"Verified three products, six primes and {count} recursive certificate nodes.")
        return
    inputs = {}
    for name, n in MODULI.items():
        start = monotonic()
        if name.startswith("F"):
            inputs[name] = sorted(p for p, e in pari_factor(n) for _ in range(e))
        else:
            inputs[name] = recover_siqs(args.siqs, n)
        print(name, n, inputs[name], "elapsed", round(monotonic() - start, 3), flush=True)
    args.proof_output.write_text(json.dumps(prove(inputs), indent=2) + "\n")


if __name__ == "__main__":
    main()
