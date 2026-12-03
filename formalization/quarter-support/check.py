"""Check only the two optional finite appendices using pinned cached dependencies.

The Lean version and dependency revision checks follow ../check_cached.py.
No download, dependency build, repository write, or numerical sample is run.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import re
import subprocess
import tempfile
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
SOURCES = {
    "FullWordResetMargin": {
        "sha256": "de3b5901a95a0a56ca40468f56e8905b5d212be3d282f02445cb5cbfea4ef734",
        "exports": [
            "coordinate_le_oneNorm", "sign_pairing", "refinement_oneNorm_le",
            "child_pairing_le", "reset_pairing_eq", "reset_margin",
            "coefficient_bound", "normalized_margin", "margin_constant",
            "reset_strict_negative", "normalize_oneNorm",
            "normalize_coordinate", "normalize_pairing",
        ],
    },
    "PositiveSchur": {
        "sha256": "e3a21388baa3cfd4ca5143833b1e7937c10e96ea46ff472dbc96bfa43e3029b4",
        "exports": ["forced_pivot_coeff", "kernel_schur_iff", "nonnegative_kernel_iff"],
    },
}
STANDARD_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lean", default="lean", help="Lean 4.35.0 executable")
    parser.add_argument("--packages", type=Path, default=ROOT / ".lake/packages",
                        help="existing package checkout directory with compiled dependencies")
    parser.add_argument("--dependency-overlay", type=Path, action="append", default=[],
                        help="additional existing compiled dependency root (read only)")
    parser.add_argument("--output-dir", type=Path,
                        help="outside-repository parent for a new immutable receipt directory")
    args = parser.parse_args()
    output_parent = args.output_dir.resolve() if args.output_dir else Path(tempfile.gettempdir()).resolve()
    if output_parent == ROOT or ROOT in output_parent.parents:
        raise SystemExit("The output directory must be outside the repository")
    output_parent.mkdir(parents=True, exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix="quarter-support-", dir=output_parent))
    receipt = {"checker_sha256": digest(Path(__file__)), "output": str(output),
               "sources": {}, "dependency_revisions": {}, "status": "incomplete"}
    try:
        version = subprocess.check_output([args.lean, "--version"], text=True).strip()
        receipt["lean"] = version
        if "version 4.35.0," not in version:
            raise RuntimeError("Expected Lean 4.35.0; found " + version)
        manifest_path = ROOT / "lake-manifest.json"
        receipt["manifest_sha256"] = digest(manifest_path)
        manifest = json.loads(manifest_path.read_text())
        packages = args.packages.resolve()
        dependencies = []
        for package in manifest["packages"]:
            location = packages / package["name"]
            commit = subprocess.check_output(
                ["git", "-C", str(location), "rev-parse", "HEAD"], text=True).strip()
            receipt["dependency_revisions"][package["name"]] = commit
            if commit != package["rev"]:
                raise RuntimeError("Dependency revision mismatch: " + package["name"])
            library = location / ".lake/build/lib/lean"
            if library.is_dir():
                dependencies.append(library)
        overlays = [path.resolve() for path in args.dependency_overlay]
        if any(not path.is_dir() for path in overlays):
            raise RuntimeError("Each dependency overlay must be an existing directory")
        env = os.environ.copy()
        env["LEAN_PATH"] = os.pathsep.join(map(str, [*overlays, *dependencies]))
        receipt["lean_path"] = env["LEAN_PATH"]
        for module, spec in SOURCES.items():
            source = HERE / (module + ".lean")
            if digest(source) != spec["sha256"]:
                raise RuntimeError("Reviewed source hash mismatch: " + module)
            (output / source.name).write_bytes(source.read_bytes())
            target = output / (module + ".olean")
            command = [args.lean, "-o", str(target), str(source)]
            start = time.monotonic()
            result = subprocess.run(command, cwd=ROOT, env=env, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            log = output / (module + ".log")
            log.write_text(result.stdout)
            axioms = {name: [a.strip() for a in values.split(",") if a.strip()]
                      for name, values in re.findall(
                          r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", result.stdout)}
            entry = {"source_sha256": digest(source), "command": command,
                     "cwd": str(ROOT), "exit": result.returncode,
                     "wall_seconds": time.monotonic() - start,
                     "log_sha256": digest(log), "axioms": axioms}
            receipt["sources"][module] = entry
            if target.exists():
                entry["olean_sha256"] = digest(target)
            print(module + ": exit " + str(result.returncode), flush=True)
            if result.returncode != 0:
                raise RuntimeError("Lean rejected " + module + "; see " + str(log))
            if entry["source_sha256"] != spec["sha256"]:
                raise RuntimeError("Source changed during checking: " + module)
            expected = {module + "." + name for name in spec["exports"]}
            if set(axioms) != expected:
                raise RuntimeError("Unexpected axiom-report export set: " + module)
            if any(not set(values) <= STANDARD_AXIOMS for values in axioms.values()):
                raise RuntimeError("Nonstandard axiom reported: " + module)
        receipt["status"] = "pass"
        print("All 16 finite theorem exports checked; standard axioms only.")
    except Exception as error:
        receipt["status"] = "fail"
        receipt["error"] = str(error)
        raise
    finally:
        path = output / "receipt.json"
        path.write_text(json.dumps(receipt, indent=2) + "\n")
        print("Receipt: " + str(path), flush=True)


if __name__ == "__main__":
    main()
