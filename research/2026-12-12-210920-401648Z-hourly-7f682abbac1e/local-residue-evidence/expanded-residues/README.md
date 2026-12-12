# Native Laurent-residue controls

Run `python3 -B check.py > replay.json` with python-flint installed, then compare `replay.json` with `results.json`. The author used `/Users/sasha/.venvs/global/bin/python3`. Two fresh final-code executions matched exactly. Public-clear inventory: this README, protocol.md, check.py, results.json and manifest.json. Scratch files are excluded.

All 179 parameter cases across 37 known native indices passed, including valuations 1, 2 and 3. The primary computation expands the actual integer binomial polynomial `S_n(1+Z)`, locates its initial zero coefficients after native reduction, and inverts the remaining unit series. It uses the proposed residue formula only to grade the resulting coefficient. There are also 284 literal finite-pole expansions across 52 quadratic-extension cases, retaining 12 coalescing quadratic/root-of-unity poles. All finite residues sum to 1, cancelling the residue -1 at infinity. Forty separated-quadratic comparisons passed. Ten public coefficient scans gave proper gcds, including nonzero nonunits supported at every native prime in repeated-factor examples.

For the mathematical identity, put `P=p^e` and `u=n/P`. Up to the coefficient needed for the residue at T=1, `S_n(1+Z)/Z^(P-1)` is the constant u and `(1+Z)^(n-1)` is `1/(1+Z)`. Thus the residue is u inverse times the coefficient of degree P-2 in

`(T+a)/(T(T^2-a)) = -1/T + (T+1)/(T^2-a)`, with T=1+Z.

In a quadratic splitting field, writing a=s squared gives `s^P=chi_p(a)^e s`. The coefficient is exactly `1-chi_p(a)^e`, including a=-1 and higher native valuations. Characteristic-zero regularity at T=1 is a different statement: its literal denominator has nonzero constant n(1-a).

A paid whole-root aggregate is available without native data. When `a^n-1` is a unit, the two quadratic-root residues sum to

`(a-1) a^((n-1)/2) / (a^n-1)`.

Binary powering and one unit inversion compute this scalar. The sum over all remaining root-of-unity poles is its complement to 1. It need not isolate the residue at T=1. For n=35 and a=-1, that aggregate is the public constant 2, whereas the native residues at T=1 are 0 modulo 5 and 6 modulo 7. Their CRT value is 20 and its gcd is 5. The aggregate has lost that distinction.

These are forward known-field controls, not a fast native-residue extractor. The literal composite-ring expansion can encounter a proper nonunit coefficient and split, but reaching it by the displayed scan pays its numerical index. The residue's native pole order is p^e-1; a short characteristic-blind circuit for the rational differential does not by itself acquire the needed Laurent coefficient.
