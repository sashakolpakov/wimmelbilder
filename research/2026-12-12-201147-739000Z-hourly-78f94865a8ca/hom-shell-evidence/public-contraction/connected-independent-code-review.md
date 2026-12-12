# Independent review of the conjugate modular-polynomial controls

I read the public `hecke.py` reducer and both finite checkers. The symmetric off-diagonal monomial pair of bidegrees (i,j) and (j,i), i>j, contributes the j-th norm power times the (i−j)-th power sum. A diagonal entry contributes one norm power. The recurrence therefore works over the original composite ring, with no split assumption. The six prime-level tables are checked by digest, bidegree and the full characteristic-level Kronecker identity. The native fields and point counts occur only in grading. Distinct ordinary endomorphism fields, or different ordinary/supersingular status, suffice for the quoted nonisogeny certificate; the opposite outcome remains inconclusive.

The single-level program evaluates the public level directly from its stored triangular reduction. Its separate prime-factor grader builds a Sylvester determinant by exact integer elimination and checks both local residues. I also ran the `--fetch` option, which checked the original length and SHA-256 of both complete MIT tables and reproduced their stored reductions. Level 65 exceeds the registered retrieval cap.

| Program | SHA-256 of independently regenerated stdout |
| --- | --- |
| `python3 -B check.py` | `ad08e4a0f97a004c10c3d76ef0c493fbbb45a4c93f29fe4b8a6dced3540ad33f` |
| `python3 -B diagonal.py` and `python3 -B diagonal.py --fetch` | `3ea7ee0a06bdd6ac43084a2a5f4a2f8b02d1edbb0e944f617327088bf04fb851` |

The fresh streams match the frozen JSONs. Across 2,100 composite comparisons the fixture includes 247 characteristic-level zeros at inert sites and 568 certified split-site nonisogenous pairs. The two single-level residues at 1728 were 21 modulo 35 and 11 modulo 55; they returned divisors 7 and 11. This checks those explicit contractions and the stated numerical scope. A short binary description of a large level does not furnish its classical modular polynomial in these tests.
