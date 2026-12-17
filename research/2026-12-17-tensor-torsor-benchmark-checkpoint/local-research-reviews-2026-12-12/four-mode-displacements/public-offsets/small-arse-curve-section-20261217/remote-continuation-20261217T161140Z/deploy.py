"""One explicit deployment attempt; reconcile any failed transport read-only."""
import base64, hashlib, json, shlex, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path
HERE = Path(__file__).resolve().parent

def main():
    assert sys.argv[1:] == ["--launch"], "Explicit --launch required"
    config_bytes = (Path.home()/".config/rumor/historical-recollect.json").read_bytes()
    config = json.loads(config_bytes)
    archive = (HERE / "bundle.tar.gz").read_bytes()
    manifest = HERE / "bundle/bundle-manifest.json"
    bootstrap = (HERE / "remote-bootstrap.py").read_text()
    payload = {
        "remote_relative_path": "generated-section-continuations/" + HERE.name,
        "archive_b64": base64.b64encode(archive).decode(),
        "archive_sha256": hashlib.sha256(archive).hexdigest(),
        "bundle_manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(),
        "bootstrap_sha256": hashlib.sha256(bootstrap.encode()).hexdigest()}
    attempt = {k: v for k, v in payload.items() if k != "archive_b64"}
    attempt["destination_config_sha256"] = hashlib.sha256(config_bytes).hexdigest()
    attempt["attempted_utc"] = datetime.now(timezone.utc).isoformat()
    with (HERE / "deployment-attempt.json").open("x") as f:
        json.dump(attempt, f, indent=2, sort_keys=True); f.write("\n")
    remote = "cd " + shlex.quote(config["guest_dir"]) + " && ./venv/bin/python -IB -"
    code = bootstrap + "\nmain(json.loads(" + repr(json.dumps(payload)) + "))\n"
    try:
        result = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10",
                                 config["ssh_alias"], remote], input=code, text=True,
                                capture_output=True, timeout=60)
    except subprocess.TimeoutExpired as exc:
        for suffix, data in (("stdout", exc.stdout), ("stderr", exc.stderr)):
            if isinstance(data, bytes): data = data.decode("utf-8", "replace")
            (HERE / ("deployment-transport." + suffix)).write_text(data or "")
        raise SystemExit("Deployment transport timed out; reconcile the unique remote path before any action.")
    (HERE / "deployment-transport.stdout").write_text(result.stdout)
    (HERE / "deployment-transport.stderr").write_text(result.stderr)
    if result.returncode:
        raise SystemExit("Deployment transport failed; reconcile the unique remote path before any action.")
    receipt = json.loads(result.stdout)
    assert receipt["archive_sha256"] == payload["archive_sha256"]
    assert receipt["bundle_manifest_sha256"] == payload["bundle_manifest_sha256"]
    for key in ("remote_relative_path", "bootstrap_sha256"):
        assert receipt[key] == payload[key]
    assert receipt["state"] == "supervisor_started"
    assert isinstance(receipt["supervisor_pid"], int) and receipt["supervisor_pid"] > 0
    assert isinstance(receipt["supervisor_start_ticks"], int) and receipt["supervisor_start_ticks"] > 0
    with (HERE / "deployment.json").open("x") as f:
        json.dump(receipt, f, indent=2, sort_keys=True); f.write("\n")
    print(json.dumps(receipt, indent=2, sort_keys=True))

if __name__ == "__main__": main()
