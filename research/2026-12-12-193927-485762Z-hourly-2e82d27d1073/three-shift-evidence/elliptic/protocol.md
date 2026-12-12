# Registered formal-root descent and elliptic toy

Registration precedes code and numerical searches. This is a tiny exact algebra/elliptic control, not an implementation in dimension 2^40 and not a proof that a useful zero divisor is encountered at the target cost.

## Finite etale algebra controls

Use n=143 and A=(Z/n)[T,U]/(T^2-3,U^2-14), including its rank-two T subalgebra. Implement multiplication matrices and Gaussian elimination over Z/n; every attempted nonzero pivot is gcd-tested. A proper nonunit pivot returns a verified factor. For equal intermediate rank with no factor, compute the kernel/image decomposition of multiplication by h, obtain the corresponding idempotents, choose the smaller component (ties may choose either), and build its multiplication table and identity. Verify closure, idempotence, direct-sum dimensions, and equality with independently enumerated native embeddings.

Registered examples: h=T-5 in rank two has unequal native ranks and must factor. The global roots a=126 of3 and b=105 of14 are reference-generated cross-embedding fixtures: h=T-a followed by the restricted U-b should descend4->2->1 without requiring a native split. Check all four choices of equal-rank component, including the recovered scalar values of T and U. Also test h=(T-a)(U-b), whose smaller image has rank one, and h=0,1 as nonsplitting cases. Factors and embedding roots enter only the independent grading and construction of explicitly disclosed h fixtures; the elimination/descent routine receives the ring structure and h only.

## Elliptic full-product and all-sign test

Use E:y^2=x^3-34^2 x at p=59,q=79, n=4661 and the ordinary base point P0=(-16,120). Enumerate the two native groups and2E exactly. Draw a fixed public pseudorandom stream of x values (seed202612122), at most4096 proposals. Retain for the reference census at most64 values for which f(x) is a nonzero square at both native primes and its canonical value modulo n is not an integer square. These native acceptance tests choose finite positive-control fixtures; they are not an acquired factor-free seed filter. Record every proposed value and its reference status.

Choose the first retained auxiliary seed whose double generates2E at each prime separately. Check that its single CRT cyclic subgroup still has the shared odd index. Search the retained list in the fixed order for the first second seed such that the two doubled points generate the full product2E_p x2E_q for every one of the sixteen independent local root-sign assignments. Save the selected public x and radicands, reference roots, all subgroup sizes, and local orders. If no such pair occurs within the fixed budget, report the failure without changing the stream.

For a successful pair, enumerate scalar coefficients over the known finite reference exponent and verify uniformity of the full product for all sixteen sign assignments. Translate by P0, reject infinity and the three root coordinates, and verify equal multiplicity of every numerical CRT x in the seed's true six-sign class. This explicitly distinguishes local spanning from CRT spanning. The finite exponent is reference data for the law census, not an order supplied to a proposed large-input algorithm.

Optionally replay the same rank-four-to-one algebra restrictions on the two selected formal radicands, grading the surviving embeddings against the all-sign group census. No asymptotic extrapolation or unregistered success claim is permitted. Save deterministic code, exact results and scoped notes in this directory; no Git or manuscript action.
