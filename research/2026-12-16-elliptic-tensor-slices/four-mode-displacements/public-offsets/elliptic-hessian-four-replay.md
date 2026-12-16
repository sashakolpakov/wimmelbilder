# Four independently moved elliptic sections

[Results and verified divisors](elliptic-hessian-four-results.md) · [Frozen protocol](elliptic-hessian-four-protocol.md) · [Matched comparisons](elliptic-hessian-four-matched-pairs-protocol.md) · [Coverage proof](elliptic-hessian-four-raw-incidence.md)

The solver reads only public decimal moduli and four deterministic seeds. The main panel contains 152 named or previously generated moduli. The second blinded cohort contains 28 newly generated semiprimes matched to the bit lengths of the corrected RSA challenges. Python 3 and python-flint 0.9.0 were used.

    python3 elliptic-hessian-four.py --selftest
    python3 elliptic-hessian-four.py --integer 3375030445044317
    python3 elliptic-hessian-four.py --group hard
    python3 elliptic-hessian-four.py --group known
    python3 elliptic-hessian-four.py --group other
    python3 elliptic-hessian-four-grade.py
    python3 elliptic-hessian-four-matched-pairs.py
    python3 elliptic-hessian-four-holdout.py --parity 0
    python3 elliptic-hessian-four-holdout.py --parity 1
    python3 elliptic-hessian-four-holdout-grade.py

The single-integer replay writes to stdout. The other runs replace the corresponding result files in the current copy of the package. The grader recomputes native coordinates using affine tripling after checking every reported divisor. The separate arithmetic incidence check runs with the same Python environment.

    python3 elliptic-hessian-four-fiber-check.py

For the final generated panel, the input hash and every per-lane depth are recorded in [the separate holdout grade](elliptic-hessian-four-holdout-grade.json). To check distinct rational twist classes across all 180 moduli run the following command.

    python3 elliptic-hessian-four-twist-check.py
