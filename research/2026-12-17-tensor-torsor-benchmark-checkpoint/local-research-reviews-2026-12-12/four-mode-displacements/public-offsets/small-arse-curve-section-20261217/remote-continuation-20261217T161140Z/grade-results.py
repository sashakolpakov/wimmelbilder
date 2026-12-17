#!/usr/bin/env python3
"""Independent verification of this continuation's closed mirrored receipts.

Arithmetic is copied unchanged from the completed local pilot grader. Requires
a normal terminal execution receipt before reading local saved generation
factors. Never starts or resumes a worker and makes no network connection.
"""

from dataclasses import dataclass
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path, PurePosixPath
from time import monotonic, process_time

BASE_GRADER_SHA256 = "0a74cf553990b337b6506b44c2bcde605eb33fae19533c073500160e0b0446de"


@dataclass
class AffineCurve:
    prime: int
    A: int
    Gamma: int
    additions: int = 0
    doublings: int = 0

    def contains(self, point):
        if point is None:
            return True
        x, y = point
        return (y * y - x * (x * x + self.A * x + self.Gamma)) % self.prime == 0

    def add(self, left, right):
        p = self.prime
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            if y1 != y2:
                raise ArithmeticError("Equal abscissas with incompatible ordinates")
            slope = (3 * x1 * x1 + 2 * self.A * x1 + self.Gamma) * pow(2 * y1, -1, p) % p
            self.doublings += 1
        else:
            slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
            self.additions += 1
        x3 = (slope * slope - self.A - x1 - x2) % p
        y3 = (slope * (x1 - x3) - y1) % p
        return x3, y3

    def negate(self, point):
        return None if point is None else (point[0], -point[1] % self.prime)

    def multiply(self, scalar, point):
        if scalar < 0:
            scalar = -scalar
            point = self.negate(point)
        if not self.contains(point):
            raise ArithmeticError("Initial affine point is not on the recorded curve")
        result = None
        current = point
        while scalar:
            if scalar & 1:
                result = self.add(result, current)
            scalar >>= 1
            if scalar:
                current = self.add(current, current)
        if not self.contains(result):
            raise ArithmeticError("Affine scalar result is not on the recorded curve")
        return result


def curve_invariants(prime, A, Gamma):
    """Quotient and source-Jacobian j; None means singular reduction."""
    A %= prime
    Gamma %= prime
    delta = (A * A - 4 * Gamma) % prime
    if Gamma == 0 or delta == 0:
        return None
    quotient = 256 * pow(A * A - 3 * Gamma, 3, prime) * pow(Gamma * Gamma * delta % prime, -1, prime) % prime
    source = 16 * pow(A * A + 12 * Gamma, 3, prime) * pow(Gamma * delta * delta % prime, -1, prime) % prime
    return quotient, source


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def section_operands(n, a, data, point):
    X, Y, Z = point
    b, d, c, t0 = (int(data[k]) for k in ("b", "d", "c", "t0"))
    z2, z3 = Z * Z % n, Z * Z * Z % n
    R = (Y - c * X * Z) % n
    H = 2 * a * Z * (4 * b * z2 - X) % n
    returned = (R - t0 * H) % n
    q0 = (R * R - d * t0 * t0 * H * H) % n
    q1 = (returned * returned - d * t0 * t0 * H * H) % n
    return R, H, {
        "axis_u_zero": (X, Y),
        "axis_v_zero": (X - int(data["B_X"]) * z2, Y - int(data["B_Y"]) * z3),
        "scalar_infinity": (Z,), "return": (returned,),
        "shift_2": (R - 2 * t0 * H,), "shift_3": (R - 3 * t0 * H,),
        "quadratic_0": (q0,), "quadratic_1": (q1,),
        "control_R": (R,), "control_R_square": (R * R,),
        "control_R_return_product": (R * returned,), "control_Q0_square": (q0 * q0,),
    }


def audit_arithmetic_fixture():
    """Compare with a separate chord law after shifting to a short model."""
    prime, A, Gamma = 101, 3, 5
    curve = AffineCurve(prime, A, Gamma)
    points = [None] + [(x,y) for x in range(prime) for y in range(prime) if curve.contains((x,y))]
    shift = A * pow(3, -1, prime) % prime
    short_a = (Gamma - A*A*pow(3, -1, prime)) % prime
    def shifted(point):
        return None if point is None else ((point[0]+shift) % prime, point[1])
    def short_add(left, right):
        if left is None:
            return right
        if right is None:
            return left
        x1,y1 = left
        x2,y2 = right
        if x1 == x2 and (y1+y2) % prime == 0:
            return None
        slope = ((3*x1*x1+short_a)*pow(2*y1,-1,prime) if left == right
                 else (y2-y1)*pow((x2-x1)%prime,-1,prime)) % prime
        x3 = (slope*slope-x1-x2) % prime
        return x3,(slope*(x1-x3)-y1) % prime
    for left in points:
        for right in points:
            require(shifted(curve.add(left,right)) == short_add(shifted(left),shifted(right)),
                    "Short-model addition fixture failed")
    for point in points:
        repeated = None
        for scalar in range(21):
            require(shifted(curve.multiply(scalar,point)) == repeated, "Repeated-addition scalar fixture failed")
            repeated = short_add(repeated,shifted(point))
    return {"prime":prime,"A":A,"Gamma":Gamma,"points_including_infinity":len(points),
            "addition_pairs_checked":len(points)**2,"scalar_cases_checked":21*len(points)}


def bind_terminal_execution(here, records, source):
    """Validate closed execution and source commitments before any grading."""
    receipt_path = records / "execution-receipt.json"
    require(receipt_path.is_file(), "Normal terminal execution receipt required before grading")
    execution = json.loads(receipt_path.read_bytes())
    require(execution.get("schema") == "research-process-execution-v1"
            and execution.get("state") == "exited" and execution.get("exit_code") == 0
            and execution.get("termination") is None and execution.get("supervisor_failure") is None,
            "Execution is partial, interrupted, or failed; no normal-result grading performed")
    deployment_path = here / "deployment.json"
    deployment = json.loads(deployment_path.read_bytes())
    require(deployment.get("state") == "supervisor_started", "Deployment does not record a launched supervisor")
    manifest_path = source / "bundle-manifest.json"
    manifest_hash = digest(manifest_path)
    require(manifest_hash == deployment["bundle_manifest_sha256"] == execution["bundle_manifest_sha256"],
            "Deployment, bundle and execution commitments disagree")
    manifest = json.loads(manifest_path.read_bytes())
    for relative, expected in manifest["files"].items():
        relative_path = PurePosixPath(relative)
        require(not relative_path.is_absolute() and ".." not in relative_path.parts,
                "Invalid source path in bundle manifest")
        local = source / relative
        require(local.resolve().is_relative_to(source.resolve()) and not local.is_symlink(),
                "Bundle source escapes its committed directory")
        require(digest(local) == expected, "Committed bundle source changed")
    names = {"execution-launch.json", "pilot-calibration.json", "pilot-freeze.json",
             "pilot-rows.jsonl", "pilot-summary.json", "worker.log"}
    committed = execution.get("files_sha256", {})
    require(set(committed) == names, "Normal execution lacks the exact six required output commitments")
    for name, expected in committed.items():
        local = records / name
        require(local.is_file() and not local.is_symlink(), "Committed output missing from mirror")
        require(digest(local) == expected, "Mirrored output differs from terminal execution commitment")
    launch_path = records / "execution-launch.json"
    launch = json.loads(launch_path.read_bytes())
    require(launch["bundle_manifest_sha256"] == manifest_hash, "Launch bundle commitment mismatch")
    require(launch["pid"] == execution["pid"] and launch["started_utc"] == execution["started_utc"],
            "Execution does not match the launched worker")
    require(launch["supervisor_pid"] == deployment["supervisor_pid"], "Supervisor identity mismatch")
    return {"deployment_sha256": digest(deployment_path), "bundle_manifest_sha256": manifest_hash,
            "execution_launch_sha256": digest(launch_path), "execution_receipt_sha256": digest(receipt_path),
            "verified_execution_files_sha256": committed, "worker_pid": execution["pid"],
            "supervisor_pid": launch["supervisor_pid"], "base_local_grader_sha256": BASE_GRADER_SHA256}


def main():
    here = Path(__file__).resolve().parent
    source = here / "bundle"
    records = here / "mirror" / "run"
    fixtures = here.parent
    output = here / "pilot-independent-grade.json"
    require(not output.exists(), "Existing audit receipt must be preserved")
    execution_bindings = bind_terminal_execution(here, records, source)
    summary_path = records / "pilot-summary.json"
    require(summary_path.is_file(), "Closed pilot-summary.json required before grading")
    summary = json.loads(summary_path.read_bytes())
    require(summary["state"] in ("complete","wall_budget"), "Run lacks an auditable terminal state")
    started_wall,started_cpu = monotonic(),process_time()
    public_path = fixtures / "public-inputs.json"
    public_hash = digest(public_path)
    require(public_hash == "86bcdd0f74f37241e988e3c41d470edd02fbab2bde1a2ad51c44e8c667ca94cf", "Public commitment mismatch")
    public = json.loads(public_path.read_bytes())
    require(digest(source / "run" / "public-inputs.json") == public_hash, "Bundle public input differs from original fixtures")
    key_path = fixtures / "grading-private.json"
    require(digest(key_path) == public["grading_sha256"], "Saved generation factors commitment mismatch")
    key = json.loads(key_path.read_bytes())
    inputs = {r["name"]:r for r in public["inputs"]}
    factors = {r["name"]:(int(r["p"]),int(r["q"])) for r in key["inputs"]}
    for name,item in inputs.items():
        p,q = factors[name]
        require(p != q and p*q == int(item["n"]), "Saved generation product mismatch")
        require(sha256(item["n"].encode("ascii")).hexdigest() == item["n_sha256"], "Decimal input hash mismatch")
    freeze_path = records / "pilot-freeze.json"
    require(digest(freeze_path) == summary["freeze_sha256"], "Freeze commitment mismatch")
    freeze = json.loads(freeze_path.read_bytes())
    require(len(set(freeze["input_names"])) == len(freeze["input_names"])
            and set(freeze["input_names"]).issubset(inputs), "Frozen input selection is invalid")
    inputs = {name: inputs[name] for name in freeze["input_names"]}
    require(freeze["public_manifest_sha256"] == public_hash, "Frozen manifest mismatch")
    require(summary["source_hashes_unchanged"] is True, "Run reported changed sources")
    for relative,expected in freeze["source_sha256"].items():
        require(digest(source/relative) == expected, "Frozen source commitment mismatch")
    require(digest(records/"pilot-calibration.json") == freeze["calibration_sha256"], "Calibration commitment mismatch")
    raw_rows = (records/"pilot-rows.jsonl").read_bytes()
    require(sha256(raw_rows).hexdigest() == summary["rows_sha256"], "Rows commitment mismatch")
    require(not raw_rows or raw_rows.endswith(b"\n"), "Partial final JSONL record")
    rows = [json.loads(line) for line in raw_rows.splitlines()]
    expected_order = [(name,seed,a,bound) for seed in freeze["seeds"] for a in freeze["a_values"]
                      for name in freeze["input_names"] for bound in freeze["bounds"]]
    require([(r["name"],r["seed"],r["a"],r["bound"]) for r in rows] == expected_order[:len(rows)],
            "Cells are not the frozen ordered prefix")
    require(len(rows)%len(freeze["bounds"]) == 0, "Run closed inside a curve group")
    states = Counter(r["state"] for r in rows)
    require({**dict(states),"completed_cells":len(rows)} == summary["counts"], "State counts mismatch")
    if summary["state"] == "complete":
        require(len(rows) == freeze["planned_cells"], "Complete run omits planned cells")
    clocks = {}
    for bound in freeze["bounds"]:
        value = 1
        for odd in range(1,bound+1,2):
            value = lcm(value,odd)
        recorded = freeze["clocks"][str(bound)]
        require(str(value) == recorded["decimal"] and value.bit_length() == recorded["bits"], "Odd-LCM clock mismatch")
        require(sha256(str(value).encode()).hexdigest() == recorded["sha256"], "Clock hash mismatch")
        clocks[bound] = value
    qa = audit_arithmetic_fixture()
    origin_data,model_data,curve_native_j = {},{},{}
    witness_counts = Counter()
    witness_inputs,claimed_divisors = defaultdict(set),defaultdict(set)
    sections_checked = 0
    for index,row in enumerate(rows):
        name,seed,a,bound = row["name"],row["seed"],row["a"],row["bound"]
        n,data,primes = int(inputs[name]["n"]),row["curve"],factors[name]
        require(row["input_sha256"] == inputs[name]["n_sha256"], "Row input identity mismatch")
        require(row["clock_sha256"] == freeze["clocks"][str(bound)]["sha256"], "Row clock mismatch")
        b,d,u0,v0,c,A,Gamma = (int(data[k]) for k in ("b","d","u0","v0","c","A","C"))
        t0 = u0*v0 % n
        require(int(data["t0"]) == t0, "Origin product mismatch")
        require(c == (d-b*u0*u0-v0*v0+a*u0*u0*v0*v0)*pow(t0,-1,n)%n, "Compiled coefficient mismatch")
        require(A == (c*c-4*(b+a*d))%n and Gamma == 16*a*b*d%n, "Quotient coefficient mismatch")
        w0 = (2*(1-a*u0*u0)*v0+c*u0)%n
        initial = (4*a*b*u0*u0%n,4*a*b*u0*w0%n)
        require(initial == (int(data["initial_X"]),int(data["initial_Y"])), "Registered point mismatch")
        require((4*a*d%n,4*a*c*d%n) == (int(data["B_X"]),int(data["B_Y"])), "Axis image mismatch")
        require(int(data["integer_lift_D"]) == d and int(data["integer_lift_d"]) == d-a*n*n+c*n, "Integer lift mismatch")
        origin_key,origin_value = (name,seed),(b,d,u0,v0,t0)
        require(origin_data.setdefault(origin_key,origin_value) == origin_value, "Origin changed across paired curves")
        model_key = (name,seed,a)
        require(model_data.setdefault(model_key,data) == data, "Model changed across bounds")
        guards = {"model_units":gcd(n,2*a*b*d*u0*v0),"model_discriminant":gcd(n,A*A-4*Gamma),
                  "initial_X":gcd(n,initial[0]),"initial_Y":gcd(n,initial[1])}
        require({k:str(v) for k,v in guards.items()} == data["setup_gcds"], "Setup guard mismatch")
        expected_witnesses = []
        if bound == freeze["bounds"][0]:
            expected_witnesses += [(k,"setup_guard",v) for k,v in guards.items() if 1<v<n]
            if row["origin_generation_charged"]:
                for value in data["generation_gcds"]:
                    value = int(value)
                    require(1<value<n and n%value == 0, "Origin generation divisor invalid")
                    expected_witnesses.append(("origin_generation","setup_guard",value))
        curve_native_j[model_key] = [curve_invariants(p,A,Gamma) for p in primes]
        if "projective" in row:
            require(all(g == 1 for g in guards.values()), "Point evaluated after failed setup guard")
            point = tuple(map(int,row["projective"]))
            X,Y,Z = point
            require((Y*Y-X**3-A*X*X*Z*Z-Gamma*X*Z**4)%n == 0, "Projective equation fails")
            common = gcd(n,X,Y,Z)
            require(int(row["projective_common_gcd"]) == common, "Common-coordinate gcd mismatch")
            if 1<common<n:
                expected_witnesses.append(("projective_common_gcd","chart_guard",common))
            if common == 1:
                R,H,operands = section_operands(n,a,data,point)
                require((R,H) == (int(row["R"]),int(row["H"])), "Section coordinate mismatch")
                chart = gcd(n,H)
                require(chart == int(row["uv_chart_gcd"]) and row["uv_chart_valid"] == (chart == 1), "Chart validity mismatch")
                if 1<chart<n:
                    expected_witnesses.append(("uv_denominator","chart_guard",chart))
                require(set(row["results"]) == set(operands) == set(freeze["methods"]), "Method set mismatch")
                for method,values in operands.items():
                    value = gcd(n,*values)
                    native = 1
                    for p in primes:
                        if all(v%p == 0 for v in values):
                            native *= p
                    require(native == value, "Native section divisibility mismatch")
                    result = row["results"][method]
                    valid = method in ("axis_u_zero","axis_v_zero","scalar_infinity") or chart == 1
                    require(int(result["gcd"]) == value and result["proper"] == (1<value<n)
                            and result["interpretation_valid"] == valid, "Section gcd/interpretation mismatch")
                    sections_checked += 1
                    if 1<value<n:
                        category = "section" if valid else "raw_invalid_chart"
                        if method == "scalar_infinity":
                            category = "scalar_infinity"
                        expected_witnesses.append((method,category,value))
            else:
                require(row["state"] == "projective_guard" and row["results"] == {}, "Invalid projective guard record")
        else:
            require(row["state"] == "setup_guard" and any(g != 1 for g in guards.values()), "Missing point without setup guard")
        observed_witnesses = []
        for found in row["witnesses"]:
            divisor,cofactor = int(found["divisor"]),int(found["cofactor"])
            require(1<divisor<n and n%divisor == 0 and divisor*cofactor == n, "Claimed divisor/cofactor invalid")
            require(divisor in primes and cofactor in primes, "Claim mismatches saved generation factors")
            require(all(found[k] == row[k] for k in ("name","input_sha256","seed","a","bound")), "Witness identity mismatch")
            observed_witnesses.append((found["method"],found["classification"],divisor))
            label = found["classification"]+"/"+found["method"]
            witness_counts[label] += 1
            witness_inputs[label].add(name)
            claimed_divisors[name].add(str(divisor))
        require(Counter(observed_witnesses) == Counter(expected_witnesses), "Witness list omits or adds an event")
    require({k:sorted(v) for k,v in sorted(witness_inputs.items())} == summary["distinct_inputs_by_witness_class_and_method"],
            "Summary witness cohorts mismatch")

    selected = {i for i,row in enumerate(rows) if row["witnesses"] and "projective" in row}
    winning_rows = set(selected)
    sample_rows,missing_samples = [],[]
    for name,item in inputs.items():
        if item["role"] != "challenge":
            continue
        for a in freeze["a_values"]:
            candidates = [i for i,r in enumerate(rows) if r["name"] == name and r["a"] == a
                          and r["bound"] == max(freeze["bounds"]) and r["state"] == "regular" and not r["witnesses"]]
            if candidates:
                selected.add(candidates[0])
                sample_rows.append(candidates[0])
            else:
                missing_samples.append({"name":name,"a":a,"reason":"No completed regular no-hit row at largest frozen bound"})
    replay = []
    for index in sorted(selected):
        row = rows[index]
        data,name,a = row["curve"],row["name"],row["a"]
        initial = int(data["initial_X"]),int(data["initial_Y"])
        projective = tuple(map(int,row["projective"]))
        for side,prime in enumerate(factors[name]):
            curve = AffineCurve(prime,int(data["A"])%prime,int(data["C"])%prime)
            point = curve.multiply(clocks[row["bound"]],(initial[0]%prime,initial[1]%prime))
            X,Y,Z = (v%prime for v in projective)
            degenerate = X == Y == Z == 0
            if not degenerate:
                observed = None if Z == 0 else (X*pow(Z,-2,prime)%prime,Y*pow(Z,-3,prime)%prime)
                require(point == observed, "Independent affine replay differs from recorded point")
            else:
                require(row["state"] == "projective_guard", "Degenerate native point lacks guard")
            predicates_checked = 0
            if row.get("results"):
                canonical = (1,1,0) if point is None else (point[0],point[1],1)
                _,H,operands = section_operands(prime,a,data,canonical)
                require((H == 0) == (int(row["uv_chart_gcd"])%prime == 0), "Replayed chart event mismatch")
                for method,values in operands.items():
                    require(all(v%prime == 0 for v in values) == (int(row["results"][method]["gcd"])%prime == 0),
                            "Replayed section incidence mismatch")
                    predicates_checked += 1
            replay.append({"row_index":index,"name":name,"seed":row["seed"],"a":a,"bound":row["bound"],
                           "native_side":"smaller" if side == 0 else "larger","winning_row":index in winning_rows,
                           "point_comparison":"unavailable_degenerate_record" if degenerate else "equal",
                           "section_predicates_checked":predicates_checked,
                           "affine_additions":curve.additions,"affine_doublings":curve.doublings})

    diversity = []
    for name,seed in sorted(origin_data):
        available = [a for a in freeze["a_values"] if (name,seed,a) in curve_native_j]
        for side in (0,1):
            quotient,source_j,singular = defaultdict(list),defaultdict(list),[]
            for a in available:
                values = curve_native_j[name,seed,a][side]
                if values is None:
                    singular.append(a)
                else:
                    quotient[values[0]].append(a)
                    source_j[values[1]].append(a)
            diversity.append({"name":name,"seed":seed,"native_side":"smaller" if side == 0 else "larger",
                              "observed_a_values":available,"singular_a_values":singular,
                              "quotient_j_classes_by_a":sorted(quotient.values()),"source_j_classes_by_a":sorted(source_j.values()),
                              "distinct_quotient_j":len(quotient),"distinct_source_j":len(source_j)})
    cohorts = {}
    for role in ("calibration","challenge"):
        names = [name for name,item in inputs.items() if item["role"] == role]
        relevant = [row for row in rows if row["name"] in names]
        cohorts[role] = {"names":names,"completed_cells":len(relevant),
                         "inputs_with_any_verified_witness":sorted(name for name in names if claimed_divisors[name]),
                         "distinct_inputs_by_witness_class_and_method":
                             {k:sorted(v.intersection(names)) for k,v in witness_inputs.items() if v.intersection(names)}}
    result = {
        "schema":"synthetic-paired-sections-independent-grade-v1","state":"verified",
        "utc":datetime.now(timezone.utc).isoformat(),"run_state":summary["state"],
        "deployment_sha256":execution_bindings["deployment_sha256"],
        "bundle_manifest_sha256":execution_bindings["bundle_manifest_sha256"],
        "execution_receipt_sha256":execution_bindings["execution_receipt_sha256"],
        "execution_bindings":execution_bindings,
        "input_scope":"Only this continuation's frozen input names; saved generation factors read locally from the original fixture directory",
        "public_manifest_sha256":public_hash,"saved_generation_factors_sha256":public["grading_sha256"],
        "summary_sha256":digest(summary_path),"rows_sha256":summary["rows_sha256"],
        "freeze_sha256":summary["freeze_sha256"],"grader_sha256":digest(Path(__file__)),
        "verified_cells":len(rows),"verified_curve_models":len(model_data),
        "verified_section_gcds":sections_checked,"verified_witness_records":sum(witness_counts.values()),
        "witness_records_by_class_and_method":dict(witness_counts),"cohorts":cohorts,
        "reported_proper_divisors":{k:sorted(v) for k,v in claimed_divisors.items() if v},
        "affine_arithmetic_fixture":qa,
        "affine_replay":{"selected_curve_clock_rows":len(selected),"winning_curve_clock_rows":len(winning_rows),
                         "native_scalar_replays":len(replay),"no_hit_sample_rows":sample_rows,
                         "missing_requested_no_hit_samples":missing_samples,
                         "selection":"Every winning row with a computed point, plus first completed regular no-hit row at bound 8191 for each challenge and a",
                         "setup_witness_rows_without_a_computed_point":sum(bool(r["witnesses"]) and "projective" not in r for r in rows),
                         "records":replay},
        "native_j_diversity":diversity,
        "scope":"All archived model identities, section gcds, witnesses and cohort counts checked. Scalar actions replayed only for the explicit selection. Distinct j classes do not assert independent samples or improved cost.",
        "wall_seconds":monotonic()-started_wall,"process_cpu_seconds":process_time()-started_cpu,
    }
    with output.open("x") as stream:
        json.dump(result,stream,indent=2,sort_keys=True)
        stream.write("\n")
    print(json.dumps({"state":result["state"],"receipt":str(output),"verified_cells":len(rows),
                      "verified_section_gcds":sections_checked,"verified_witness_records":result["verified_witness_records"],
                      "native_scalar_replays":len(replay),"cohorts":cohorts},sort_keys=True))


if __name__ == "__main__":
    main()
