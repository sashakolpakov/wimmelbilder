"""Archive a rolling block's frozen file commitments. See historical-recollect.md."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path, PurePosixPath
import re
import sys
import tempfile
import zipfile


RELEASE = "src/historical-cycle-registered-release.json"
DISPATCHER = "historical-continuous.py"
ECM = "src/ecm-packages/packages/usr/bin/ecm"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()


def add(files, name, expected):
    path = PurePosixPath(name)
    if (not path.parts or path.is_absolute() or ".." in path.parts or str(path) != name
            or "\\" in name or not re.fullmatch(r"[0-9a-f]{64}", expected)):
        raise ValueError(f"invalid manifest entry {name!r}")
    if files.setdefault(name, expected) != expected:
        raise ValueError(f"conflicting SHA-256 commitments for {name}")


def checked(data, expected, name):
    if sha(data) != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")
    return data


def members(freeze_bytes, get):
    """Read only entries named by the frozen schema, never a live table or log."""
    spec = json.loads(freeze_bytes)
    if not isinstance(spec["block"], int) or not spec["sources"]:
        raise ValueError("expected a numbered rolling block with frozen sources")
    maps = {"sources", "gmp_sources", "comparison_sources"}
    if any(k.endswith("_sources") and k not in maps for k in spec):
        raise ValueError("unrecognized frozen source map")
    files = {}
    for key in sorted(maps):
        for name, digest in spec.get(key, {}).items():
            if not name.endswith((".py", ".c")) and name != "cpu-gmp-clock/clock":
                raise ValueError(f"unrecognized frozen source file {name!r}")
            add(files, "src/" + name, digest)
    add(files, DISPATCHER, spec["queue_sha256"])
    add(files, ECM, spec["ecm_sha256"])
    comparison = spec.get("comparison_sources", {})
    if bool(comparison) != bool(spec.get("comparison_release_sha256")):
        raise ValueError("incomplete comparison release commitment")
    data = {"freeze.json": freeze_bytes}
    if comparison:
        add(files, RELEASE, spec["comparison_release_sha256"])
        data[RELEASE] = checked(get(RELEASE), files[RELEASE], RELEASE)
        release = json.loads(data[RELEASE])
        receipts = release["validation"]
        if release["files"] != comparison or set(receipts) != {
            "historical-cycle-registered-sections-audit.json",
            "historical-cycle-registered-report-grade.json",
        } or set(receipts).intersection(comparison):
            raise ValueError("comparison source and validation maps disagree")
        identity = sha(canonical({"files":comparison, "validation":receipts}))
        if release["snapshot"] != "registered-section-releases/" + identity:
            raise ValueError("comparison release address mismatch")
        for name, digest in receipts.items():
            add(files, "src/" + name, digest)
    for name, digest in files.items():
        if name not in data:
            data[name] = checked(get(name), digest, name)
    return data


def serialized(data):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w") as archive:
        for name in sorted(data):
            info = zipfile.ZipInfo(name)  # fixed timestamp for byte-identical exports
            info.create_system = 3
            info.external_attr = 0o100444 << 16
            archive.writestr(info, data[name], compress_type=zipfile.ZIP_DEFLATED)
    return stream.getvalue()


def pack(block, dispatcher):
    def get(name):
        path = dispatcher if name == DISPATCHER else block / name
        if not path.is_file():
            raise ValueError(f"missing named artifact {name}")
        if name not in {ECM, DISPATCHER} and not path.resolve().is_relative_to((block / "src").resolve()):
            raise ValueError(f"source escapes the frozen directory: {name}")
        return path.read_bytes()
    return serialized(members((block / "freeze.json").read_bytes(), get))


def verify(packed, mirrored_freeze):
    with zipfile.ZipFile(io.BytesIO(packed)) as archive:
        freeze_bytes = archive.read("freeze.json")
        if canonical(json.loads(mirrored_freeze)) != canonical(json.loads(freeze_bytes)):
            raise ValueError("archive freeze differs from the local mirrored freeze")
        data = members(freeze_bytes, archive.read)
        if sorted(archive.namelist()) != sorted(data):
            raise ValueError("extra or duplicate archive members")
    return data


def store(packed, freeze_path, directory):
    mirrored_freeze = freeze_path.read_bytes()
    data = verify(packed, mirrored_freeze)
    block = json.loads(data["freeze.json"])["block"]
    freeze_hash = sha(data["freeze.json"])
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / f"block-{block:05d}-{freeze_hash}.zip"
    with tempfile.NamedTemporaryFile(dir=directory, delete=False) as tmp:
        staging = Path(tmp.name)
    try:
        staging.write_bytes(packed)
        with staging.open("rb") as stream:
            os.fsync(stream.fileno())
        staging.chmod(0o444)
        try:
            os.link(staging, target)
        except FileExistsError:
            pass
        stored_bytes = target.read_bytes()
        if verify(stored_bytes, mirrored_freeze) != data:
            raise ValueError("existing immutable archive has different members")
        # A filesystem may persist file contents before its new directory entry.
        fd = os.open(directory, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)
    finally:
        staging.unlink(missing_ok=True)
    return dict(block=block, archive=target.name, freeze_sha256=freeze_hash,
                archive_sha256=sha(stored_bytes), verified_members=len(data))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    writer = commands.add_parser("pack", help="write the verified ZIP to stdout")
    writer.add_argument("block", type=Path)
    writer.add_argument("--dispatcher", type=Path, required=True, help="bytes matching the queue_sha256 in the freeze")
    keeper = commands.add_parser("store", help="independently grade a ZIP and atomically keep one local copy")
    keeper.add_argument("zip", help="use - for stdin")
    keeper.add_argument("--freeze", required=True, type=Path, help="independently mirrored freeze.json")
    keeper.add_argument("--dest", required=True, type=Path)
    args = parser.parse_args()
    try:
        if args.command == "pack":
            sys.stdout.buffer.write(pack(args.block, args.dispatcher))
        else:
            packed = sys.stdin.buffer.read() if args.zip == "-" else Path(args.zip).read_bytes()
            print(json.dumps(store(packed, args.freeze, args.dest), indent=2))
    except (ValueError, KeyError, OSError, zipfile.BadZipFile) as exc:
        parser.exit(1, f"archive check failed: {exc}\n")


if __name__ == "__main__":
    main()
