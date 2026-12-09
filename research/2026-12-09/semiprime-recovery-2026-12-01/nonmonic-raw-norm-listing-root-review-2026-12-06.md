# Root review of the nonmonic raw-norm listing extension

I read the complete final proof, 19,662 bytes, SHA-256 e1b1f7049d6cf2173ab3dcff2f4a4cf28351239fce307400fad483dbef290d81:

[Complete small-norm listing for nonmonic defining polynomials](nonmonic-raw-norm-complete-listing-2026-12-06.md).

The finite algebra, listing argument, and stated complexity bounds pass this ordinary mathematical review. This is not a formal verification. I contributed the proposed normalization, precision estimate, and leading-coefficient correction to the height argument, so this receipt is not independent of the derivation. A separate reader with no derivation involvement is reviewing the final file.

The normalization uses the padded resultant at the fixed atom degree t=r−1. It is an integral homogeneous form even when the atom's leading coefficients vanish. On the stratum of actual degree s it is A^(t−s) Res(f,P). For a linear atom a−bX it is exactly the original binary value F(a,b), including its sign, content, and the boundary b=0. The norm bound therefore remains the original raw bound. This does not assert that the unscaled field element is integral.

Integrality and nonvanishing bound every root evaluation away from zero at nonzero integer coefficient vectors. Including t times the bit length of the leading coefficient in the lower cutoff gives polynomial-bit root precision. The face tests retain the scalar |A|^t. Every target lies in a retained face; every nonzero integer candidate in such a face satisfies the stated 16^degree relaxed bound. I checked the threshold boundaries, the discarded origin, rational strict inequalities, optional lattice substitution, bisection, and charging of empty faces and failed children. These establish the complete output-sensitive cost, including rejected candidates.

I directly read Evertse's definition (1.2), nondegeneracy condition (1.4), and Theorem 1 in the primary paper. The definition permits a rational scalar making the form integral; it does not require monicity, primitive content, or an integral coefficient basis. The power-basis nondegeneracy argument uses only distinct conjugates and degree at least twice the coefficient dimension. The two-form union count and relaxed thresholds therefore retain the original raw budgets. Repeated copies of a polynomial are allowed for this argument and for bounded-box listing.

I also directly read the abstract and opening pages of Mehlhorn–Sagraloff–Wang, including the arbitrary-leading-coefficient normalization and integer-input precision bound. These justify the root approximation operation at the required written precision. The integer-feasibility operation and its dimension dependence are inherited explicitly from the prior complete listing proof, which I reread in full.

For the optional height theorem, pairwise nonassociate irreducible inputs are essential. Their product is squarefree. Its nonzero integer discriminant gives the additional leading-product factor L^(−(D−1)) in root separation. Lagrange interpolation then gives the displayed coefficient bound of polynomial bit length. The converse concerns real and rational coefficient vectors, not integer solutions. The one-odd-field case still fails that real boundedness criterion in dimension at least two; it remains covered when a finite box is supplied. The ordinary-resultant version correctly separates actual-degree strata.

The actual research gain is an algorithmic interface: existing nonmonic coefficient sources can now be passed directly to the complete raw-norm listing procedure without the previous monic-presentation budget inflation. It supplies no new field distribution, useful-list lower bound, rational-side joint probability, or saved-root admission theorem. In particular the classical expected L_N[1/4,O(1)] objective is still unproved.

No mathematical instances, factoring runs, numerical experiments, builds, Git operations, or stopped research material were used. The prior manuscript and prior frozen proofs were not changed. The author's two interrupted long writes occurred before dispatch; the first actual proof was saved in bounded chunks and no existing draft was replaced.
