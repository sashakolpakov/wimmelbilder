"""Install a committed bundle in a new directory and start its one supervisor."""
import base64, hashlib, io, json, os, subprocess, tarfile, time
from datetime import datetime, timezone
from pathlib import Path

def main(payload):
    os.umask(0o077)
    base = Path.cwd().resolve()
    relative = Path(payload["remote_relative_path"])
    assert not relative.is_absolute() and ".." not in relative.parts
    dest = base / relative
    assert dest.resolve().is_relative_to(base)
    archive = base64.b64decode(payload["archive_b64"], validate=True)
    assert hashlib.sha256(archive).hexdigest() == payload["archive_sha256"]
    dest.mkdir(parents=True, exist_ok=False)
    (dest / "bundle.tar.gz").write_bytes(archive)
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as stream:
        for member in stream.getmembers():
            name = Path(member.name)
            assert name.parts[0] == "bundle" and not name.is_absolute() and ".." not in name.parts
            assert member.isfile() or member.isdir()
        stream.extractall(dest, filter="data")
    bundle = dest / "bundle"
    manifest_path = bundle / "bundle-manifest.json"
    assert hashlib.sha256(manifest_path.read_bytes()).hexdigest() == payload["bundle_manifest_sha256"]
    manifest = json.loads(manifest_path.read_bytes())
    for name, wanted in manifest["files"].items():
        path = bundle / name
        assert path.resolve().is_relative_to(bundle) and not path.is_symlink()
        assert hashlib.sha256(path.read_bytes()).hexdigest() == wanted
    python = base / "venv/bin/python"
    assert python.is_file()
    with (dest / "supervisor.log").open("xb") as log:
        child = subprocess.Popen(
            ["nice", "-n", "10", str(python), "-u", "-B", str(bundle / "supervise.py")],
            cwd=bundle, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
            start_new_session=True, close_fds=True)
    stat = Path(f"/proc/{child.pid}/stat").read_text().rsplit(")", 1)[1].split()
    receipt = {
        "schema": "generated-section-remote-deployment-v1",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "owner": "/root", "remote_relative_path": str(relative),
        "supervisor_pid": child.pid, "supervisor_start_ticks": int(stat[19]),
        "archive_sha256": payload["archive_sha256"],
        "bundle_manifest_sha256": payload["bundle_manifest_sha256"],
        "bootstrap_sha256": payload["bootstrap_sha256"],
        "state": "supervisor_started", "requested_nice": 10,
        "launch_command": ["nice", "-n", "10", "<guest>/venv/bin/python", "-u", "-B", "bundle/supervise.py"]}
    with (dest / "deployment.json").open("x") as f:
        json.dump(receipt, f, indent=2, sort_keys=True); f.write("\n")
    time.sleep(2)
    receipt["initial_poll_exit_code"] = child.poll()
    receipt["initial_nice"] = os.getpriority(os.PRIO_PROCESS, child.pid) if child.poll() is None else None
    print(json.dumps(receipt, sort_keys=True), flush=True)

