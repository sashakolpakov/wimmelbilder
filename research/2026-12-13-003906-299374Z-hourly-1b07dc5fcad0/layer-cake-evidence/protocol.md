# Registered layer-cake projection controls

Registered before execution, 2026-12-13 research label. All arithmetic in the regression is exact rational/integer arithmetic. No factor-free construction of a native projection is claimed; native primes are used only in grading the theorem.

1. For p=3,5,7,11,13,17, all prefix lengths 0<=H,H'<=4p+3, starts0,1 and unit strides1,2, construct residue-count vectors directly. Check their centered Gram equals min(H mod p,H' mod p)-(H mod p)(H' mod p)/p and lies between0 and min(H,H').

2. Native moduli are35,45,75,105,143,225,385,1573. These include prime powers inside a modulus with at least two distinct prime bases. Generate seeded monotone nonnegative prefix/suffix profiles on a unit-stride interval, then check the local row-sum bound. For each modulus use fixed partitions into K=1,2,3 intervals along a unit-stride permutation, reversing alternate pieces. Degrees d=0,1,2,3 have the uniform bound M=K*max(1,2d). Compute centered Gram matrices for the entire polynomial basis, local-projection loss matrices, and check the Loewner inequality loss<=M*(sum p/n)*Gram by exact rational LDL elimination. This tests all coefficient combinations in each finite polynomial space, not only random vectors. A zero constant basis direction is retained and handled exactly.

3. Check centered local projections are idempotent and pairwise orthogonal on all basis vectors. Also check explicitly that sum p/n<=2/P0 with P0=min(p)-1. Test large integer coefficients and one genuinely complex profile; the complex bound uses the maximum of the real/imaginary piece bounds.

4. For centered degree-two spaces on n=143 and1573, form the exact two-factor Gram and projected-Gram tensors. Test the operator inequality with product retention factors and evaluate a non-product coefficient tensor with matrix [[1,2],[3,-1]]. All matrices are constructed with exact rationals.

5. Sharpness: on n=pq, f=1_(x=0 mod p) is the sum of q disjoint singleton pieces. Its centered row energy divided by its physical energy is q*(1-1/p). After centering f, the row projection is the whole function, so loss1 persists with at most2q sign-monotone constant pieces. This proves linear dependence on piece count is needed up to absolute factors. Grade p,q=(5,7),(11,13),(17,19).

Freeze the checker and deterministic JSON after two matching runs. The suite is a finite proof regression, not an algorithm for acquiring the hidden projections or a factoring performance test. No main-article edits or Git actions.
