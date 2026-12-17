#!/usr/bin/env python3
"""Generate synthetic public semiprimes and separately committed grading data.

The solver must read public-inputs.json only. This generator never prints factors.
It refuses to overwrite any existing generation artifact.
"""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import secrets
import sys
import time
from datetime import datetime, timezone

import flint


SPECS = (
    ("generated-arse-16-01", 16, "calibration"),
    ("generated-arse-16-02", 16, "calibration"),
    ("generated-arse-50-01", 50, "challenge"),
    ("generated-arse-50-02", 50, "challenge"),
    ("generated-arse-100-01", 100, "challenge"),
)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def encoded(value):
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode("utf-8")


def proved_prime(digits):
    lower = 10 ** (digits - 1)
    odd_count = 9 * lower // 2
    attempts = 0
    while True:
        candidate = lower + 1 + 2 * secrets.randbelow(odd_count)
        attempts += 1
        if bool(flint.fmpz(candidate).is_prime()):
            return candidate, attempts


def exclusive_write(path, data, mode):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, mode)
    with os.fdopen(fd, "wb") as stream:
        stream.write(data)
        stream.flush()
        os.fsync(stream.fileno())
    path.chmod(mode)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    directory = args.output_dir.resolve()
    directory.mkdir(parents=True, exist_ok=True)
    names = ("public-inputs.json", "grading-private.json", "generation-receipt.json")
    if any((directory / name).exists() for name in names):
        raise SystemExit("Generation artifacts already exist; refusing to overwrite.")

    created_utc = datetime.now(timezone.utc).isoformat()
    started = time.monotonic()
    source_hash = sha256(Path(__file__).read_bytes())
    primality = {
        "kind": "proved-library-check",
        "routine": "flint.fmpz.is_prime",
        "python_flint_version": flint.__version__,
        "flint_version": flint.__FLINT_VERSION__,
        "standalone_certificates_saved": False,
        "documentation": "https://flintlib.org/doc/fmpz/fmpz_is_prime.html",
        "versioned_source": "https://github.com/flintlib/flint/blob/v3.6.0/src/fmpz/is_prime.c",
    }
    procedure = {
        "entropy": "Python secrets.randbelow using fresh operating-system randomness; no seed retained",
        "candidate_sampling": "Independent uniform odd integers of the required prime decimal width; rejection using the proved primality routine",
        "pair_acceptance": "Distinct primes of equal decimal width, exact requested product width, larger prime at most twice the smaller, and no shared prime with an earlier fixture",
        "pair_rejection": "Resample both primes when any pair acceptance condition fails",
        "input_hash_encoding": "SHA-256 of the canonical unsigned decimal modulus encoded as ASCII, without a newline",
        "solver_input": "public-inputs.json only; grading-private.json is withheld until grading",
    }
    public_rows = []
    private_rows = []
    used_primes = set()
    for name, digits, role in SPECS:
        prime_digits = digits // 2
        attempts_total = 0
        pair_rejections = 0
        while True:
            p, attempts_p = proved_prime(prime_digits)
            q, attempts_q = proved_prime(prime_digits)
            attempts_total += attempts_p + attempts_q
            p, q = sorted((p, q))
            n = p * q
            if (p != q and p not in used_primes and q not in used_primes
                    and len(str(n)) == digits and q <= 2 * p):
                break
            pair_rejections += 1
        assert bool(flint.fmpz(p).is_prime()) and bool(flint.fmpz(q).is_prime())
        assert len(str(p)) == len(str(q)) == prime_digits
        assert all(math.gcd(n, int(row["n"])) == 1 for row in public_rows)
        used_primes.update((p, q))
        common = {
            "name": name,
            "role": role,
            "synthetic": True,
            "historical_numbered_input": False,
            "n": str(n),
            "n_sha256": sha256(str(n).encode("ascii")),
            "decimal_digits": digits,
            "bits": n.bit_length(),
            "prime_decimal_digits": prime_digits,
            "prime_ratio_upper_bound": 2,
        }
        public_rows.append(common)
        private_rows.append({
            **common,
            "p": str(p),
            "q": str(q),
            "p_is_prime": True,
            "q_is_prime": True,
            "primality_rechecked": True,
            "product_verified": p * q == n,
            "candidate_tests_including_rejected_pairs": attempts_total,
            "rejected_prime_pairs": pair_rejections,
        })

    grading = {
        "schema": "synthetic-small-arse-grading-v1",
        "created_utc": created_utc,
        "generator_sha256": source_hash,
        "primality": primality,
        "generation_procedure": procedure,
        "inputs": private_rows,
    }
    grading_bytes = encoded(grading)
    grading_hash = sha256(grading_bytes)
    manifest = {
        "schema": "synthetic-small-arse-public-v1",
        "created_utc": created_utc,
        "description": "Fresh synthetic semiprimes; these names do not refer to numbered historical ARSE inputs",
        "generator_file": "generate.py",
        "generator_sha256": source_hash,
        "grading_file": "grading-private.json",
        "grading_sha256": grading_hash,
        "primality": primality,
        "generation_procedure": procedure,
        "inputs": public_rows,
    }
    manifest_bytes = encoded(manifest)
    receipt = {
        "schema": "synthetic-small-arse-generation-receipt-v1",
        "created_utc": created_utc,
        "generator_sha256": source_hash,
        "public_manifest_sha256": sha256(manifest_bytes),
        "grading_sha256": grading_hash,
        "python_version": sys.version,
        "elapsed_seconds": time.monotonic() - started,
        "input_count": len(public_rows),
        "decimal_digit_counts": [row["decimal_digits"] for row in public_rows],
        "all_primes_proved_and_rechecked": True,
        "all_products_exact": True,
        "all_moduli_pairwise_coprime": True,
    }
    exclusive_write(directory / "grading-private.json", grading_bytes, 0o400)
    exclusive_write(directory / "public-inputs.json", manifest_bytes, 0o444)
    exclusive_write(directory / "generation-receipt.json", encoded(receipt), 0o444)
    print(json.dumps({
        "public_manifest": str(directory / "public-inputs.json"),
        "public_manifest_sha256": receipt["public_manifest_sha256"],
        "grading_sha256": grading_hash,
        "inputs": [{k: row[k] for k in ("name", "decimal_digits", "bits", "n_sha256")} for row in public_rows],
    }, sort_keys=True))


if __name__ == "__main__":
    main()
