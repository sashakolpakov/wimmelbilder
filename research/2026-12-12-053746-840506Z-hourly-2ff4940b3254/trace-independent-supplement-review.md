# Independent pooled-root supplement audit

Whole-read source: combining-native-square-roots-across-twelve-prime-twists.md, 4,576 bytes, SHA-256 f0669f14af1fd960387ebd2c0da8052496da2babb47ca00525e0b9b4fbeb77e7.

Verdict: PASS, with no correction requested. The pooled square-product homomorphism does not depend on the source class group. The mixed-basis count is correctly distinguished from the basis-independent existence of a mixed sign. The reduced-norm bounds force |v|<=1 in the integral quadratic-norm reference equation, and the required parity condition and native comparison follow as stated. The selected N=2501 example and retrospective scope are accurate.

The separately written independent_cross_check.py uses the actual prime factorizations already verified in the companion norm audit, rather than the study's gcd-free routine. It recomputed the pooled nullities as 13, 3, 13, 5, 8, 5 on the six 48-bit inputs and zero on each 64-bit input. The total is 47. Every reported mixed word has an exact square product. All 25 reported native ratios square to one and give exactly their stated proper gcds, in the displayed groups of 5, 1, 9, 1, 6 and 3.

Independent integer enumeration checked all 299,520 unordered same-field position pairs. There are 297,647 negative values of 4*a_i*a_j+Delta and 1,873 nonnegative nonsquares, with no square. The selected reference has 4*102*118-47519=625=25^2; its supplied roots square to 102 and 118 modulo 2501, and comparison gives precisely 41 and 61.

This checks the pooled parity dimensions, each reported square word and gcd, the exhaustive pair test, and the source proof. It does not constitute a new prospective experiment or a separate reconstruction of every underlying ideal tag. The companion audit independently reconstructs all five single-field certificates.

Run:

    python3 independent_cross_check.py CROSS_DIRECTORY NORM_PANEL_DIRECTORY

Standard output matches independent_cross_check.json. The norm panel must contain scores.json and the companion independently verified factorization file independent_audit.json.

Public pins:

* independent_cross_check.py: 3,734 bytes, b76ce93e1b1c6c07268c00408fd3d135546c9077afc8dba70ce25b01eea07f3d.
* independent_cross_check.json: 2,981 bytes, b4d590675b773d12f5df20a4e9d50780a7b0b9a1c955ecd6fa8286577e4ad049.

The receipt and checker are team-authored public material. No source or original outcome file was modified.
