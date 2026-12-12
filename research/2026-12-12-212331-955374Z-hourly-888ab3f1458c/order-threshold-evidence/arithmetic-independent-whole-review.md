# Independent arithmetic review

Reviewed the complete source `a-factor-threshold-in-the-constant-mode-of-a-shifted-tensor-power.md`, 10,511 bytes, SHA-256 `b14e1177a41531dc9f05ae7adbef29007ca10503de377ba826428c5c4bd3bda9`.

Result: PASS. No must-fix identified.

For r^v exactly dividing n, the pure r-power shell has A-valuation E/phi(r^j), while the other nonidentity roots have A-valuation zero. Unit strides preserve these facts. Odd E excludes equality to v. Every Fourier summand is consequently integral at r, and reduction counts an initial subgroup of pure roots. The factors zeta^(-j) reduce to one on that subgroup, so all T_j have the stated common threshold bit. This proves both inverse existence and denominator coprimality, including repeated native powers.

The public separating order for a distinct odd-prime semiprime has the strict inequalities p-1<E<q-1. For all composites, the unit predicate is monotone on odd orders, and the first successful order is t_*+1. Trying the written multiplicities recovers a proper native divisor even when several prime thresholds tie. The proof does not infer a radical split from the first modular zero pattern. The sqrt(n) bound after perfect-power preprocessing follows from the displayed inequality v(p-1)<=p^((v+1)/2); the v=1,2 cases and its induction are valid.

The squarefree factorial benchmark computes the exact zero-prime set, and the CRT reconstruction is legitimate since the two cofactors are coprime. Its numerical n^(1/4) cost is distinct from the requested subexponential quarter exponent. Formula (3), including its sign and normalization, follows from the partial-fraction identity and selects the constant coefficient in the rank-E quotient.

The Fourier-Dedekind expansion is also consistent. P_1 has the stated representative formula; the periodic difference recurrence and zero mean determine P_s. Convolution after unit-stride permutations gives exactly the displayed lattice moment with its factor n. The native tail beyond b(E+1) has valuation greater than bv. With a fixed number of strides, polynomial moments of the quotient-coordinate box can be obtained from fixed-dimensional rational generating functions with polynomial degree and coefficient-bit cost. This argument pays numerical E and explicitly excludes the separating regime. The linked Barvinok-Woods fixed-dimensional theorem and the factorial reference were opened and checked against those uses.

The finite checker was whole-read and freshly replayed with the global Python environment. Its stdout matches `results.json` byte for byte: SHA-256 `d6fb4bfd1d4f83f19b2b9acab3c0541efc9af3877d1fc18c41d3ee5fdd58ca75`, 2,197 bytes. It contains 270 single-stride quotient comparisons, 135 mixed-stride comparisons, seven separating semiprime controls and seven unit-bit searches. The tied examples 189 and 1625 and the prime power 243 are retained. Native factors grade the rational outputs and expected thresholds; they are not inputs to either coefficient evaluator or the boolean search. The suite does not implement the fixed-dimensional mixed-stride contractor or a quarter-budget evaluator.

This receipt is public-clear for the authorized archive. Reviewed by the arithmetic-support agent, 12 December 2026.
