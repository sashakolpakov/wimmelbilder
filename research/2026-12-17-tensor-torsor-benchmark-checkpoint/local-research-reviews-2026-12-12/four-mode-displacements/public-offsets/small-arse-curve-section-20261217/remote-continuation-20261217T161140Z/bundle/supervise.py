"""Supervise one bounded research process and retain its execution receipts."""
from datetime import datetime, timezone, timedelta
from hashlib import sha256
import json, os, resource, signal, subprocess, sys, time
from pathlib import Path
import flint
HERE=Path(__file__).resolve().parent
RUN=HERE/"run"
pending_signal=None

def utc(): return datetime.now(timezone.utc).isoformat()
def digest(path): return sha256(path.read_bytes()).hexdigest()
def save(path,data,exclusive=False):
    if exclusive:
        with path.open("x") as f: json.dump(data,f,indent=2,sort_keys=True);f.write("\n")
    else:
        tmp=path.with_suffix(path.suffix+".tmp")
        tmp.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
        os.replace(tmp,path)

def interrupted(signum, frame):
    global pending_signal
    if pending_signal is None:
        pending_signal=signum

def check_interrupted():
    if pending_signal is not None:
        raise InterruptedError(f"supervisor signal {pending_signal}")

def stop(worker):
    if worker is not None and worker.poll() is None:
        worker.terminate()
        try: worker.wait(timeout=30)
        except subprocess.TimeoutExpired: worker.kill(); worker.wait()

def main():
    global pending_signal
    pending_signal=None
    os.umask(0o077)
    manifest=json.loads((HERE/"bundle-manifest.json").read_text())
    for rel,wanted in manifest["files"].items():
        path=HERE/rel
        assert path.resolve().is_relative_to(HERE) and not path.is_symlink()
        assert digest(path)==wanted,(rel,"source commitment mismatch")
    if any((RUN/n).exists() for n in ("execution-launch.json","pilot-freeze.json","pilot-rows.jsonl","pilot-summary.json")):
        raise RuntimeError("Run evidence already exists; refusing duplicate execution")
    assert os.getpriority(os.PRIO_PROCESS,0)==10
    start=time.monotonic(); started=utc(); termination=None; worker=None; failure=None
    signal.signal(signal.SIGTERM,interrupted)
    signal.signal(signal.SIGINT,interrupted)
    try:
        with (RUN/"worker.log").open("xb") as log:
            worker=subprocess.Popen([sys.executable,"-u","-B","run-pilot.py"],cwd=RUN,stdout=log,stderr=subprocess.STDOUT)
            check_interrupted()
            launch={"schema":"research-process-launch-v1","started_utc":started,"pid":worker.pid,
                    "supervisor_pid":os.getpid(),"nice":os.getpriority(os.PRIO_PROCESS,worker.pid),
                    "soft_budget_seconds":7200,"outer_limit_seconds":7320,
                    "outer_deadline_utc":(datetime.fromisoformat(started)+timedelta(seconds=7320)).isoformat(),
                    "python":sys.version,"python_flint":flint.__version__,"platform":" ".join((os.uname().sysname,os.uname().release,os.uname().machine)),
                    "allowed_cpus":len(os.sched_getaffinity(0)),"bundle_manifest_sha256":digest(HERE/"bundle-manifest.json")}
            save(RUN/"execution-launch.json",launch,True)
            while worker.poll() is None:
                check_interrupted()
                elapsed=time.monotonic()-start
                status={"state":"running","utc":utc(),"pid":worker.pid,"supervisor_pid":os.getpid(),
                        "elapsed_wall_seconds":elapsed,"nice":10}
                rows=RUN/"pilot-rows.jsonl"
                if rows.exists():status["rows_bytes"]=rows.stat().st_size
                freeze=RUN/"pilot-freeze.json"
                if freeze.exists():
                    try:
                        frozen=json.loads(freeze.read_text())
                        status["estimated_soft_cutoff_utc"]=(datetime.fromisoformat(frozen["created_utc"])+timedelta(seconds=7200)).isoformat()
                    except (ValueError,OSError):pass
                check_interrupted()
                save(RUN/"supervisor-status.json",status)
                if elapsed>=7320:
                    termination="outer_time_limit"
                    worker.terminate()
                    try:worker.wait(timeout=30)
                    except subprocess.TimeoutExpired:worker.kill();worker.wait()
                    break
                time.sleep(10)
            check_interrupted()
            code=worker.wait()
    except BaseException as exc:
        failure=repr(exc); termination="supervisor_failure"
    finally:
        signal.signal(signal.SIGTERM,signal.SIG_IGN)
        signal.signal(signal.SIGINT,signal.SIG_IGN)
        stop(worker)
    code=worker.returncode if worker is not None else None
    usage=resource.getrusage(resource.RUSAGE_CHILDREN)
    receipt={"schema":"research-process-execution-v1","state":"exited","started_utc":started,
             "finished_utc":utc(),"pid":worker.pid if worker is not None else None,"exit_code":code,"termination":termination,"supervisor_failure":failure,
             "wall_seconds":time.monotonic()-start,"worker_user_cpu_seconds":usage.ru_utime,
             "worker_system_cpu_seconds":usage.ru_stime,"worker_maxrss_kib":usage.ru_maxrss,
             "nice":10,"bundle_manifest_sha256":digest(HERE/"bundle-manifest.json"),
             "files_sha256":{n:digest(RUN/n) for n in ("execution-launch.json","pilot-calibration.json","pilot-freeze.json","pilot-rows.jsonl","pilot-summary.json","worker.log") if (RUN/n).exists()}}
    save(RUN/"execution-receipt.json",receipt,True)
    save(RUN/"supervisor-status.json",{"state":"exited","utc":utc(),"pid":worker.pid if worker is not None else None,"exit_code":code,"termination":termination})
    print(json.dumps(receipt,sort_keys=True),flush=True)
    return code if code is not None and failure is None else 1

if __name__=="__main__":sys.exit(main())
