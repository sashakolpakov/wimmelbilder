# Two-hour generated-input continuation

Started on the authorized remote at **2026-12-17 16:20:24 UTC**. The expected soft cutoff is **18:20:24 UTC**. Calibration passed and the deployed source commitments match. Root owns the worker and read-only collector; the benchmark peer owns independent provenance and cost accounting. Current output and heartbeat are in `mirror/run/` and `collector-state.json`.

This continues the completed local section pilot on the two generated 50-digit inputs and the generated 100-digit input. It uses the same arithmetic and twelve section/control tests, four curve parameters, and three ascending bounds. Seeds 4 through 1027 are available; seeds 4 through 7 were planned but unstarted in the earlier pilot. The maximum matrix has 36,864 cells, with a two-hour elapsed budget checked between complete three-bound groups.

One remote worker runs at nice 10. The historical campaign retains its workers, seeds and deadlines. The supervisor checks its 7,320-second termination threshold on a ten-second polling cycle and allows 30 seconds for child termination before killing it. This is a polled outer threshold, not an exact wall-clock cap. A supervisor failure terminates and reaps its child.

The runner reports timed-loop CPU after calibration and setup. The supervisor separately reports the child's full-lifetime user and system CPU. Do not add these overlapping measures. Scalar caches are shared across bounds; section evaluation and witness work are timed jointly.

The unchanged public five-input manifest permits the original calibration before selecting the three challenge inputs. The deployment bundle contains no saved generation factors. A different curve or target polynomial does not by itself establish independent sampling or additional rigidity on the registered factor curve.

`execution-handoff.json` records ownership and current state. `deployment.json` records actual launch evidence when present. `mirror/run/` holds read-only collected output. Missing launch evidence after a transport interruption requires reconciliation of the single recorded remote path, not a new launch. An exited supervisor alone does not establish experiment completion; consult its exit code, termination reason, complete row prefix, and runner summary.
