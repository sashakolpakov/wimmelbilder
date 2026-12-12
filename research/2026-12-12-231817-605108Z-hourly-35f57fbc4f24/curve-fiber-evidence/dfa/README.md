# Integral twist lattice controls

Independent structural controls for `hidden-prime-orders-from-coincident-curve-values.md`, final 25,333 bytes, SHA-256 `166beee4fdb1af12132355900cf8306310bbde4b60faa41beeec449a5d7670f0`.

The protocol was saved and hashed before execution. No fixture or assertion was changed after execution. Two runs produced identical JSON, SHA-256 `deca96bfd99d6ecab5efa8cdd99ac4036d3c831e71513f5985bc3b6a3a042186`.

Replay with python-flint installed:

```sh
cd /tmp/20261212-integral-twist-lattices
/Users/sasha/.venvs/global/bin/python3 -B check.py
```

The 62 small comparisons cover 2,980 distinct literal endpoint vectors. The reference enumerates all endpoint vectors by letter actions, removing only equal vectors, and then applies HNF. The optimized calculation repeatedly applies letter matrices to an HNF basis. Both use FLINT's exact HNF routine. Full-rank two-dimensional indices are also checked by direct gcds of determinant minors. Fixtures include noncommuting upper/lower SL2 unipotents, nonprimitive and zero seeds, their degree-two homogeneous-form action, a three-state score register, and a two-state parity register.

Three binary-length cases use `2^80+17` or `2^80+1`. The idle three-state system stabilizes after four updates at the full rank-six lattice. Identity-block systems stabilize after two block updates. The odd parity case returns only the odd state. Four negative controls show that adding an idle letter changes the exact-length lattice of a sole swap matrix. The identity-block variant is used only with a valid two-letter identity, including on the state register.

These are exact span controls, not a benchmark on arbitrary dimensions or indices. They do not compute reachable sets, word multiplicities, signed probabilities or an unknown native congruence, and do not acquire a concentrated arithmetic fiber. There are no native factors in the checker. The numerical state-space dimension and identity-block length must be charged. Protocol, code, results, README and manifest are public-clear for the authorized combined checkpoint.
