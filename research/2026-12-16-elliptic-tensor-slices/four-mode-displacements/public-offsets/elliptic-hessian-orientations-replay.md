# Choosing and combining four-curve sections

[Jacobi selector and all three choices](elliptic-hessian-selector-results.md) · [Two orientations in a single folded search](elliptic-hessian-folded-results.md) · [Quadratic-twist masking proof](elliptic-hessian-selector-masking.md)

Python 3 and python-flint 0.9.0 suffice. The 480 fresh inputs, all 140 earlier inputs, frozen protocols, factor-free solver outputs, per-input evaluations and a separate post-solve grading key are included. Replaying a solver replaces its output file. Read the frozen JSONL or rerun from a separate copy. To reproduce the exact sharding in the package use these commands for fresh inputs, then run each script once for each remaining group (prior, hard, known, matched).

    python3 elliptic-hessian-selector.py --group fresh --shard 0 --shards 2
    python3 elliptic-hessian-selector.py --group fresh --shard 1 --shards 2
    python3 elliptic-hessian-folded.py --selftest
    python3 elliptic-hessian-folded.py --group fresh --shard 0 --shards 2
    python3 elliptic-hessian-folded.py --group fresh --shard 1 --shards 2

Independent grading on the saved outputs:

    python3 elliptic-hessian-selector-grade.py
    python3 elliptic-hessian-folded-grade.py
