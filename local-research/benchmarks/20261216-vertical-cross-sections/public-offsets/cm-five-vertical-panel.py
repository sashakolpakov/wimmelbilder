"""Freeze a modulus-only manifest, then run successive solved/challenge/generated triplets."""
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
NAME = "cm-five-vertical"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    original = defaultdict(list)
    for line in (ROOT / "cm-line-section-blind.jsonl").read_text().splitlines():
        row = json.loads(line)
        original[row["cohort"]].append([row["cohort"], row["label"], row["n"]])
    structured = []
    for line in (ROOT.parent/"square-probes/smooth-successor-high-bit/inputs.jsonl").read_text().splitlines():
        row = json.loads(line)
        structured.append(["structured", f"{row['cohort']}-{row['bits']}", row["n"]])
    rows = original["sanity"] + original["small"]
    known = sorted(original["solved"], key=lambda row: int(row[2]).bit_length(), reverse=True)
    for i, triplet in enumerate(zip(known, original["hard"], original["matched"], strict=True)):
        rows.extend(triplet)
        if i in (0, 7, 14, 21):
            rows.append(structured[i//7])
    paths = [ROOT/f"{NAME}-sections.py", Path(__file__).resolve(), ROOT/f"{NAME}-protocol.md"]
    manifest = {"sha256": {p.name: digest(p) for p in paths}, "rows": rows}
    frozen = ROOT/f"{NAME}-manifest.json"
    serialized = json.dumps(manifest, indent=2)+"\n"
    if frozen.exists() and frozen.read_text() != serialized:
        raise RuntimeError("the original manifest differs")
    frozen.write_text(serialized)
    search = run_path(str(paths[0]))["search"]
    with (ROOT/f"{NAME}-rows.jsonl").open("x") as stream:
        for family, label, n in rows:
            result = search(int(n))
            stream.write(json.dumps(dict(family=family,label=label,**result),separators=(",",":"))+"\n")
            stream.flush()


if __name__ == "__main__":
    main()
