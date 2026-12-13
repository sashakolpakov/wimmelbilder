# Reproducing the eight-site controls

The four registered programs require Python 3, NumPy and python-flint. Run each comparison from this directory.

```sh
python3 -B check.py | cmp - results.json
python3 -B tickets.py | cmp - ticket-results.json
python3 -B circuit_check.py | cmp - circuit-results.json
python3 -B pair_check.py | cmp - pair-results.json
```

The full-grid program grades the literal signed projections, positive Fourier baseline, the separate paired-translation discussion, the endpoint Jacobi bank and the two 150-bit public root-window searches. The latter use a copied, byte-identical FLINT shortness certificate from the previously archived adaptive cubic controls. Its finite dimensional cap is explicit. The second program gives the executable retained-ticket sampler and performs separate direct same-ticket comparisons. The circuit checker supplies its grading oracle by enumerating squares only at the registered small moduli. The fourth executable validates the all-input prime-pair decomposition by using known native margins; it does not claim that a full physical frequency can be acquired without the factors.

The signed shell projection and its cubic coordinate were introduced in the centered-shifts paper. The local-Jacobi circuit reduction was derived jointly with the release reviewer. The scope and assumptions of all unconditioned and prescribed-bin operations appear in the mathematical source. The independent three-translation proof is included here as discussion evidence.

Historical source for the FLINT certificate:
https://github.com/sashakolpakov/wimmelbilder/blob/b4f99e713fcd3c403d657405f2d12dece5db2654/research/2026-12-13-010651-538297Z-hourly-3bb43cfa1ba9/adaptive-cubic-evidence/conditional-cubic/small_roots.py
