"""Generate certificates from the original PR checkout and its two benchmark reports."""
from pathlib import Path
from hashlib import sha256
import json
import sys

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "local-research/src"))
from relation_study.balanced_field import anchors, make_field

reports = root / "var/local-research/results/relations"
fixed = json.loads((reports / "balanced-fields-100.json").read_text())
multi = json.loads((reports / "balanced-fields-five-inputs.json").read_text())
groups = [("fixed", fixed), *(("multiple", group) for group in multi["groups"])]
cases = {}
experiments = []
for group_name, group in groups:
    n = group["N"]
    seed_data = anchors(n)
    experiment = {"sample": group_name, "N": n, "rows": []}
    for row in group["rows"]:
        seed = row["seed"]
        identifier = f"{n}-{seed}"
        field = make_field(n, seed_data, seed)
        assert field["exit"] == row["exit"]
        assert field["irreducibility_attempts"] == row["irreducibility_attempts"]
        if field["exit"] == "field":
            coefficients = field["F_coefficients"]
            encoded = json.dumps(coefficients,separators=(",",":")).encode()
            if "field_sha256" in row:
                assert sha256(encoded).hexdigest() == row["field_sha256"]
            f = {"F": coefficients, "A": field["A_coefficients"], "B": field["B_coefficients"],
                 "exit": "field", "n": n, "seed": seed}
            experiment["rows"].append({"id":identifier,"attempts":row["irreducibility_attempts"],
                                       "witnesses":row["independent_witnesses"]})
        else:
            assert field["factor"] == row["factor"]
            f = {"exit": field["exit"], "factor": field["factor"], "n": n, "seed": seed}
            experiment["rows"].append({"id":identifier,"attempts":row["irreducibility_attempts"]})
        if identifier in cases:
            assert f == cases[identifier]
        cases[identifier] = f
    experiments.append(experiment)
print(json.dumps({"cases":cases, "experiments":experiments},sort_keys=True,separators=(",",":")))
