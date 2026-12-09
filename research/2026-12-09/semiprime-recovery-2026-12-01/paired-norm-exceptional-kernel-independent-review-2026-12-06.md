# Independent whole review: exceptional paired norm-two kernel

Reviewed 2026-12-06T19:14:58.344771+00:00 by `shared_coefficient_joint_yield`.

**PASS. No correction requested.** I read the complete frozen 11,416-byte subject, including the parity corollary, coordinate equations, provenance, and scope limitations. I did not author its derivation. Before the final file was written, I independently checked the proposed formulas and communicated the projected-kernel notation and parity validation. This whole-file receipt completes that same review; it is not an additional uninvolved review beyond those preliminary checks.

## Finite verification

1. **Field and norm premises.** Even anchors give Eisenstein at two and the claimed degrees. The monotonicity calculation below `-2w` and positivity elsewhere give the stated real signature. The relative norms are `-P_i`; the rational norms are `-2` and `-2A`, with the odd-degree signs retained. The predecessor remains unchanged.

2. **Augmented kernel.** Projection of `U` to the first `k` coordinates is injective because `eta` is nonsquare. The last-coordinate map gives `dim U=nu+eps`, with `eps` zero or one. Taking the relative norm of a square word forces its XOR to have even weight and lie in `V_F`. The exact kernel is the diagonal of `D=projection(U)`. This proves `dim V_K=nu+eps+rho`, `0<=rho<=nu`, and the stated nonzero equivalence without assuming surjectivity. The rational norm test shows that a twisted relation requires square `A` and odd subset size; it does not assert sufficiency.

3. **Cubic invariants.** For one pair, `V_F=0` follows from norm `-2`. The upstairs pair product is `u`; the criterion upstairs is correctly transferred to the squarehood of `v=eta*u` downstairs. Rationality of `v` would contradict the cubic degree of `u`. Direct symmetric-function calculations give `p=2wc`, `q=6a-4c`, and norm `4A`, hence the stated cubic minimal polynomial.

4. **Integral trace criterion and signs.** A square root of integral `v` is integral. Its odd-degree norm can be made `+2sigma` by changing its sign, with `sigma>0`. Squaring its conjugates gives `p=tau^2-2kappa` and `q=kappa^2-4sigma*tau`, proving necessity of the quartic. Conversely, the displayed numerator identity is exactly the negative of the minimal polynomial of `v`; `v+kappa` cannot be zero because `v` has degree three. Thus the formula proves sufficiency without a denominator exception. The quartic itself also implies `tau^2-p` is even, so `kappa` is in fact integral. The note does not need this extra observation for its valid sufficiency argument. A rational root of the monic integral quartic is an integer, as stated.

5. **Parity corollary.** For `b=2r_0` with `r_0` odd, the substitutions `p=4P`, `q=8Q` are exact. Square `A` makes `sigma` odd; the quartic forces `tau=2t`. The reduced equation gives `t=P=w mod 2`, so its right side is two modulo four while its left side is zero modulo four. This excludes every positive `w` in that parameter class. The symbolic choice `w=2+b^4` does give `A=(1+b^4)^2`, proving that square `A` alone is not sufficient. Nothing here excludes `4|b` beyond the exact quartic criterion.

6. **Coordinate check and scope.** Reducing `u^3` and `u^4` gives all three coefficients in equation (15), with no nonzero-coordinate restriction. These equations are jointly equivalent to the square identity. The note makes no source, modular readout, useful-incidence, or factoring-complexity claim from this finite criterion.

## Provenance read and bindings

The predecessor was previously read in full during my independent review and its current hash is verified again. The quadratic-tower scalar criterion and proof in Section 4 were read for that review. For this pass I read the complete completed `pair-norm-completion.md`; its different source and stronger certificate ansatz are correctly identified as provenance only, with no transfer of its source law or necessity claims. I do not claim a new whole review of the quadratic-tower algorithm or a formal verification.

| File relative to `/Users/sasha/rumor` | SHA-256 |
| --- | --- |
| `semiprime-recovery-2026-12-01/paired-norm-exceptional-kernel-criterion-2026-12-06.md` | `7023b7e68f9e87d3f7cf24e2b12ad1afd7e5d1315f94f57d06cce7ac71c1523f` |
| `semiprime-recovery-2026-12-01/paired-norm-two-involution-audit-2026-12-06.md` | `87e21505b7fd2ed4fe49e68dbbf9a551c851f1cd9ff0492e10fd149ee05d2898` |
| `wimmelbilder/notes/quadratic-tower-square-kernel.md` | `bb38cd7eea63d5a365ba1bdc65a0115cd90afca2d8cf1bb665fbea218de6a9ff` |
| `wimmelbilder/notes/pair-norm-completion.md` | `9773ca2df23dc3bce94f3c751380d876b29c236f21e59852bf3b1155be1ad4ef` |

Only this review file was written. No subject or input was edited, and no source/factoring instance, numerical experiment, build, Git operation, C optimization, or historical stopped-task/partial access was performed.
