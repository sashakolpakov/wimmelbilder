"""Check regenerated decimal-only rows against the sealed arithmetic of the original run."""
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def arithmetic(value):
    if isinstance(value, dict):
        return {key: arithmetic(v) for key, v in value.items() if not key.endswith(("_seconds", "_s"))}
    if isinstance(value, list):
        return [arithmetic(v) for v in value]
    return value


def verify(path):
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    reference = json.loads((HERE/"matched-section-checkpoint.json").read_bytes())
    expected = reference["receipts"][path.name]["canonical_arithmetic_sha256"]
    encoded = json.dumps(arithmetic(rows), sort_keys=True, separators=(",", ":")).encode()
    actual = hashlib.sha256(encoded).hexdigest()
    if actual != expected:
        raise ValueError(f"arithmetic mismatch in {path}")
    return actual


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        print(verify(Path(arg)), arg)
