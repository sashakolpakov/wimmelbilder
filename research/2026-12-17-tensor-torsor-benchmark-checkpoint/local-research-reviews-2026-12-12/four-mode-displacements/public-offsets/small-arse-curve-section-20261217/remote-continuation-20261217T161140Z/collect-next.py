#!/usr/bin/env python3
"""Read-only, bounded collection of this continuation's named output files.

Requires deployment.json supplied by the launch owner. Never launches arithmetic,
changes a remote file, or reads the saved generation factors.
"""
import argparse
import base64
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path, PurePosixPath
import signal
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
MIRROR = HERE / "mirror" / "run"
STATE = HERE / "collector-state.json"
LOCK = HERE / ".collector.lock"
IMMUTABLE = ("execution-launch.json", "pilot-calibration.json", "pilot-freeze.json",
             "pilot-summary.json", "execution-receipt.json")
APPEND = ("pilot-rows.jsonl", "worker.log")
ALLOWED = set(IMMUTABLE + APPEND + ("supervisor-status.json",))
CHUNK = 1024 * 1024
ROUND_BUDGET = 8 * CHUNK

# This remote program uses only stdlib reads of a fixed whitelist. Its request is
# injected as JSON, never as executable shell text.
REMOTE = r'''
import base64, hashlib, json, os, stat
from pathlib import Path, PurePosixPath

allowed = ("execution-launch.json", "pilot-calibration.json", "pilot-freeze.json",
           "pilot-summary.json", "execution-receipt.json", "supervisor-status.json",
           "pilot-rows.jsonl", "worker.log")
append = {"pilot-rows.jsonl", "worker.log"}
root = Path(request["guest_dir"]).resolve()
relative = PurePosixPath(request["remote_relative_path"])
if relative.is_absolute() or ".." in relative.parts:
    raise ValueError("Invalid deployment relative path")
run = (root / str(relative) / "bundle" / "run").resolve()
if not run.is_relative_to(root):
    raise ValueError("Remote run path escapes guest directory")
budget = min(int(request["budget"]), 8 * 1024 * 1024)
chunk = min(int(request["chunk"]), 1024 * 1024)
reply = {"schema": "read-only-continuation-packet-v1", "files": {}, "terminal": False}

def opened(name):
    path = run / name
    try:
        info = path.lstat()
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(info.st_mode) or path.is_symlink():
        raise ValueError("Named output is not a regular file")
    fd = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    stream = os.fdopen(fd, "rb")
    after = os.fstat(stream.fileno())
    if (info.st_dev, info.st_ino) != (after.st_dev, after.st_ino):
        stream.close()
        raise ValueError("Output changed identity while opening")
    return stream

terminal_stream = opened("execution-receipt.json")
if terminal_stream is not None:
    with terminal_stream as stream:
        raw = stream.read(2 * 1024 * 1024 + 1)
    if len(raw) > 2 * 1024 * 1024:
        raise ValueError("Execution receipt exceeds size bound")
    if raw.endswith(b"\n"):
        try:
            receipt = json.loads(raw)
            reply["terminal"] = receipt.get("state") == "exited"
        except (ValueError, UnicodeError):
            pass

for name in allowed:
    if name == "worker.log" and not reply["terminal"]:
        continue
    stream = opened(name)
    if stream is None:
        continue
    with stream:
        size = os.fstat(stream.fileno()).st_size
        limit = 512 * 1024 * 1024 if name == "pilot-rows.jsonl" else (16 * 1024 * 1024 if name == "worker.log" else 2 * 1024 * 1024)
        if size > limit:
            raise ValueError("Named output exceeds configured size bound")
        if name in append:
            prior = request["prefixes"][name]
            offset = int(prior["bytes"])
            if offset < 0 or offset > size:
                raise ValueError("Remote append-only file shrank")
            hasher = hashlib.sha256()
            left = offset
            while left:
                part = stream.read(min(left, 65536))
                if not part:
                    raise ValueError("Remote prefix shortened while reading")
                hasher.update(part)
                left -= len(part)
            if hasher.hexdigest() != prior["sha256"]:
                raise ValueError("Remote append-only prefix changed")
            amount = min(chunk, budget, size - offset)
            data = stream.read(amount)
            read_bytes = len(data)
            complete = True
            if name == "pilot-rows.jsonl" and data:
                end = data.rfind(b"\n") + 1
                if end == 0 and len(data) == chunk:
                    raise ValueError("One JSONL record exceeds chunk bound")
                data = data[:end]
                complete = offset + len(data) == size
            budget -= len(data)
            reply["files"][name] = {"kind": "append", "remote_bytes": size,
                "offset": offset, "prefix_sha256": prior["sha256"],
                "chunk_sha256": hashlib.sha256(data).hexdigest(),
                "data_b64": base64.b64encode(data).decode("ascii"),
                "more": offset + len(data) < size and len(data) > 0,
                "trailing_incomplete": name == "pilot-rows.jsonl" and read_bytes > len(data) and offset + read_bytes == size,
                "complete_to_observed_size": complete and offset + len(data) == size}
        else:
            if size > budget:
                continue
            data = stream.read(limit + 1)
            if len(data) > limit:
                raise ValueError("Metadata exceeds size bound")
            if not data.endswith(b"\n"):
                continue
            try:
                json.loads(data)
            except (ValueError, UnicodeError):
                continue
            budget -= len(data)
            reply["files"][name] = {"kind": "metadata", "sha256": hashlib.sha256(data).hexdigest(),
                "data_b64": base64.b64encode(data).decode("ascii"), "remote_bytes": len(data)}
print(json.dumps(reply, separators=(",", ":")))
'''


def utc():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    value = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(CHUNK), b""):
            value.update(block)
    return value.hexdigest()


def atomic_json(path, value):
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w") as stream:
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temporary, path)


def prefixes():
    values = {}
    for name in APPEND:
        path = MIRROR / name
        if path.is_symlink():
            raise ValueError("Local append file is a symlink")
        values[name] = {"bytes": path.stat().st_size if path.exists() else 0,
                        "sha256": digest(path) if path.exists() else sha256(b"").hexdigest()}
        if name.endswith(".jsonl") and values[name]["bytes"]:
            with path.open("rb") as stream:
                stream.seek(-1, os.SEEK_END)
                if stream.read(1) != b"\n":
                    raise ValueError("Existing local JSONL prefix ends with an incomplete record")
    return values


def fetch(config, deployment, budget):
    request = {"guest_dir": config["guest_dir"], "remote_relative_path": deployment["remote_relative_path"],
               "prefixes": prefixes(), "chunk": CHUNK, "budget": budget}
    script = "import json\nrequest=json.loads(" + repr(json.dumps(request)) + ")\n" + REMOTE
    result = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "--",
                             config["ssh_alias"], "python3 -B -"], input=script.encode(),
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
    if result.returncode:
        for reason in ("Remote append-only file shrank", "Remote append-only prefix changed",
                       "One JSONL record exceeds chunk bound", "Named output exceeds configured size bound",
                       "Named output is not a regular file", "Remote run path escapes guest directory"):
            if reason.encode() in result.stderr:
                raise ValueError(reason)
        # Do not include SSH diagnostics that may identify a private destination.
        raise ConnectionError("Read-only SSH collection failed with exit status " + str(result.returncode))
    if len(result.stdout) > 12 * CHUNK:
        raise ValueError("Remote response exceeds transport bound")
    packet = json.loads(result.stdout)
    if packet.get("schema") != "read-only-continuation-packet-v1":
        raise ValueError("Unexpected packet schema")
    return packet


def apply_packet(packet):
    if not set(packet["files"]).issubset(ALLOWED):
        raise ValueError("Packet includes a non-whitelisted output")
    transferred, rows_added, more = 0, 0, False
    observations = {}
    for name, item in packet["files"].items():
        path = MIRROR / name
        if path.is_symlink():
            raise ValueError("Local mirror output is a symlink")
        data = base64.b64decode(item["data_b64"], validate=True)
        transferred += len(data)
        if name in APPEND:
            if item["kind"] != "append" or len(data) > CHUNK:
                raise ValueError("Invalid append packet")
            if name == "worker.log" and not packet["terminal"]:
                raise ValueError("Worker log supplied before execution receipt")
            current = prefixes()[name]
            if current["bytes"] != item["offset"] or current["sha256"] != item["prefix_sha256"]:
                raise ValueError("Local append prefix changed since request")
            if sha256(data).hexdigest() != item["chunk_sha256"]:
                raise ValueError("Append chunk hash mismatch")
            if name == "pilot-rows.jsonl" and data:
                if not data.endswith(b"\n"):
                    raise ValueError("Append chunk contains an incomplete final JSONL record")
                for line in data.splitlines():
                    if not isinstance(json.loads(line), dict):
                        raise ValueError("JSONL row is not an object")
                rows_added += data.count(b"\n")
            if data or not path.exists():
                with path.open("ab") as stream:
                    stream.write(data)
                    stream.flush()
                    os.fsync(stream.fileno())
            more |= item["more"]
            observations[name] = {k: item[k] for k in ("remote_bytes", "trailing_incomplete", "complete_to_observed_size")}
        else:
            if item["kind"] != "metadata" or len(data) > 2 * CHUNK:
                raise ValueError("Invalid metadata packet")
            if sha256(data).hexdigest() != item["sha256"]:
                raise ValueError("Metadata hash mismatch")
            json.loads(data)
            if path.exists() and name in IMMUTABLE:
                if digest(path) != item["sha256"]:
                    raise ValueError("Previously mirrored immutable metadata changed: " + name)
            else:
                temporary = path.with_name(path.name + ".incoming")
                with temporary.open("wb") as stream:
                    stream.write(data)
                    stream.flush()
                    os.fsync(stream.fileno())
                os.replace(temporary, path)
    return transferred, rows_added, more, observations


def terminal_validation(deployment, observations):
    path = MIRROR / "execution-receipt.json"
    if not path.exists():
        return None
    receipt = json.loads(path.read_bytes())
    if receipt.get("state") != "exited":
        raise ValueError("Execution receipt does not describe a terminal process")
    committed = receipt.get("files_sha256")
    if not isinstance(committed, dict) or not set(committed).issubset(ALLOWED - {"execution-receipt.json", "supervisor-status.json"}):
        raise ValueError("Execution receipt has invalid file commitments")
    for name, expected in committed.items():
        local = MIRROR / name
        if not local.exists():
            return {"state": "pending_files", "pending": [name]}
        observation = observations.get(name, {})
        if name == "pilot-rows.jsonl" and observation.get("trailing_incomplete"):
            raise ValueError("Terminal JSONL has an incomplete trailing record; complete prefix retained")
        if local.stat().st_size < observation.get("remote_bytes", 0):
            return {"state": "pending_files", "pending": [name]}
        if digest(local) != expected:
            raise ValueError("Terminal file hash mismatch: " + name)
    launch_path = MIRROR / "execution-launch.json"
    if not launch_path.exists():
        if "execution-launch.json" in committed:
            return {"state": "pending_files", "pending": ["execution-launch.json"]}
        raise ValueError("Terminal execution has no launch receipt; committed outputs retained")
    launch = json.loads(launch_path.read_bytes())
    if launch.get("bundle_manifest_sha256") != receipt.get("bundle_manifest_sha256"):
        raise ValueError("Launch and execution bundle commitments disagree")
    expected_bundle = deployment.get("bundle_manifest_sha256")
    local_bundle = HERE / "bundle" / "bundle-manifest.json"
    if local_bundle.exists():
        local_hash = digest(local_bundle)
        if expected_bundle is not None and expected_bundle != local_hash:
            raise ValueError("Deployment and local bundle commitments disagree")
        expected_bundle = local_hash
    if expected_bundle is not None and receipt.get("bundle_manifest_sha256") != expected_bundle:
        raise ValueError("Execution bundle commitment differs from deployment")
    summary_path = MIRROR / "pilot-summary.json"
    summary = json.loads(summary_path.read_bytes()) if summary_path.exists() else None
    if summary is not None:
        for filename, field in (("pilot-rows.jsonl", "rows_sha256"), ("pilot-freeze.json", "freeze_sha256")):
            local = MIRROR / filename
            if not local.exists() or digest(local) != summary.get(field):
                raise ValueError("Summary commitment mismatch: " + filename)
    normal = receipt.get("exit_code") == 0 and receipt.get("termination") is None and summary is not None and summary.get("state") in ("complete", "wall_budget") and summary.get("source_hashes_unchanged") is True
    required = {"execution-launch.json", "pilot-calibration.json", "pilot-freeze.json", "pilot-rows.jsonl", "pilot-summary.json", "worker.log"}
    if normal and not required.issubset(committed):
        raise ValueError("Successful execution receipt omits required file commitments")
    return {"state": "terminal_verified" if normal else "terminal_archived_worker_failure",
            "execution_receipt_sha256": digest(path), "verified_files_sha256": committed,
            "exit_code": receipt.get("exit_code"), "termination": receipt.get("termination"),
            "run_state": summary.get("state") if summary else None,
            "source_hashes_unchanged": summary.get("source_hashes_unchanged") if summary else None}


def acquire_lock():
    if LOCK.exists():
        previous = json.loads(LOCK.read_bytes())
        try:
            os.kill(int(previous["pid"]), 0)
        except ProcessLookupError:
            LOCK.unlink()
        else:
            raise RuntimeError("An existing collector owns this phase")
    with LOCK.open("x") as stream:
        json.dump({"pid": os.getpid(), "started_utc": utc()}, stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-seconds", type=int, default=10800,
                        help="Finite monitoring interval, default three hours; one in-flight SSH call may add at most 45 seconds")
    parser.add_argument("--once", action="store_true", help="One bounded read-only collection round")
    args = parser.parse_args()
    if not 1 <= args.max_seconds <= 86400:
        raise ValueError("Monitoring interval must be between 1 and 86400 seconds")
    deployment_path = HERE / "deployment.json"
    if not deployment_path.is_file():
        raise RuntimeError("Launch owner must supply deployment.json before collection")
    deployment = json.loads(deployment_path.read_bytes())
    relative = PurePosixPath(deployment["remote_relative_path"])
    if relative.is_absolute() or ".." in relative.parts or not relative.parts:
        raise ValueError("Invalid deployment relative path")
    configuration = Path.home() / ".config" / "rumor" / "historical-recollect.json"
    if configuration.stat().st_mode & 0o077:
        raise PermissionError("Authorized SSH configuration must be private to its owner")
    config = json.loads(configuration.read_bytes())
    for key in ("ssh_alias", "guest_dir"):
        if not isinstance(config.get(key), str) or not config[key]:
            raise ValueError("Authorized SSH configuration is incomplete")
    if config["ssh_alias"].startswith("-"):
        raise ValueError("Invalid authorized SSH alias")
    os.umask(0o077)
    MIRROR.mkdir(parents=True, exist_ok=True)
    if not MIRROR.resolve().is_relative_to(HERE.resolve()):
        raise ValueError("Mirror directory escapes its phase")
    acquire_lock()
    start = time.monotonic()
    state = {"schema": "read-only-continuation-collector-v1", "state": "starting",
             "pid": os.getpid(), "started_utc": utc(), "updated_utc": utc(),
             "deployment_sha256": digest(deployment_path), "collector_sha256": digest(Path(__file__)),
             "remote_relative_path": str(relative), "remote_run_suffix": "bundle/run",
             "poll_seconds": 60, "max_seconds": args.max_seconds,
             "chunk_bytes": CHUNK, "max_transfer_bytes_per_round": ROUND_BUDGET,
             "source_access": "Read-only whitelist; no arithmetic or remote mutations",
             "mirrored_complete_rows": 0, "rounds": 0, "consecutive_transport_errors": 0}
    row_path = MIRROR / "pilot-rows.jsonl"
    if row_path.exists():
        prefixes()
        with row_path.open("rb") as stream:
            state["mirrored_complete_rows"] = sum(1 for _ in stream)
    def interrupted(signum, frame):
        raise KeyboardInterrupt("Collector interrupted; remote worker untouched")
    signal.signal(signal.SIGTERM, interrupted)
    signal.signal(signal.SIGINT, interrupted)
    observations = {}
    try:
        while time.monotonic() - start < args.max_seconds:
            state.update(state="collecting", updated_utc=utc(), rounds=state["rounds"] + 1)
            atomic_json(STATE, state)
            remaining = ROUND_BUDGET
            try:
                for _ in range(8):
                    if time.monotonic() - start >= args.max_seconds:
                        break
                    packet = fetch(config, deployment, remaining)
                    used, added, more, seen = apply_packet(packet)
                    remaining -= used
                    state["mirrored_complete_rows"] += added
                    observations.update(seen)
                    state["last_success_utc"] = utc()
                    state["consecutive_transport_errors"] = 0
                    state.pop("error", None)
                    terminal = terminal_validation(deployment, observations)
                    if terminal is not None:
                        state["terminal_validation"] = terminal
                        if terminal["state"] != "pending_files":
                            state.update(state=terminal["state"], updated_utc=utc(), prefixes=prefixes())
                            atomic_json(STATE, state)
                            print(json.dumps({k: state[k] for k in ("state", "updated_utc", "mirrored_complete_rows")}), flush=True)
                            return 0 if terminal["state"] == "terminal_verified" else 2
                    if not more or remaining <= 0:
                        break
                status_path = MIRROR / "supervisor-status.json"
                if status_path.exists():
                    status = json.loads(status_path.read_bytes())
                    state["supervisor_status"] = {k: status[k] for k in ("state", "utc", "pid", "elapsed_wall_seconds") if k in status}
                state.update(state="awaiting_terminal_receipt", updated_utc=utc(), prefixes=prefixes())
            except (ConnectionError, subprocess.TimeoutExpired) as error:
                state["consecutive_transport_errors"] += 1
                state.update(state="transport_retry", updated_utc=utc(), error=type(error).__name__ + ": " +
                             (str(error) if isinstance(error, ConnectionError) else "SSH read exceeded 45 seconds"))
                if state["consecutive_transport_errors"] >= 3:
                    raise RuntimeError("Three consecutive read-only transport checks failed") from error
            atomic_json(STATE, state)
            print(json.dumps({k: state[k] for k in ("state", "updated_utc", "mirrored_complete_rows")}), flush=True)
            if args.once:
                return 0
            time.sleep(min(60, max(0, args.max_seconds - (time.monotonic() - start))))
        state.update(state="monitoring_timeout", updated_utc=utc(), error="Finite monitoring interval expired before a verified terminal receipt")
        atomic_json(STATE, state)
        return 2
    except KeyboardInterrupt:
        state.update(state="interrupted", updated_utc=utc(), error="Collection interrupted; remote worker untouched")
        atomic_json(STATE, state)
        return 130
    except Exception as error:
        state.update(state="failed", updated_utc=utc(), error=type(error).__name__ + ": " + str(error))
        atomic_json(STATE, state)
        print(json.dumps({"state": "failed", "error": state["error"]}), flush=True)
        return 2
    finally:
        if LOCK.exists() and json.loads(LOCK.read_bytes()).get("pid") == os.getpid():
            LOCK.unlink()


if __name__ == "__main__":
    raise SystemExit(main())
