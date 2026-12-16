# An exact relation between the three neighboring curves and a doubled base point

Let \(m=2^h\) and, for the usual tangent-over-vertical Miller functions on a nonsingular Weierstrass model, put \(g_{m,R}(Q)=f_{m,R}(Q)/f_{2,R}(Q)^{m-1}\). Its divisor in \(Q\), for fixed admissible \(R\), is
\[
 (2-m)[R]+(m-1)[2R]-[mR].
\]
Its value at \(Q=O\), after cancelling the poles, is 1. Indeed each monic tangent-over-vertical step has the same leading Laurent coefficient at infinity. The recurrence for \(f_m\) has exactly \(m-1\) such leading factors. [Miller divisor and algorithm](https://ocw.mit.edu/courses/18-783-elliptic-curves-fall-2025/mit18_783_f25_lec23.pdf)

Write \(\phi_K:E\to E/K\) for the separable isogeny with kernel \(K\), where \(K\) ranges over every subgroup of order \(\ell\) of \(E[\ell]\) and \(\ell\ne \operatorname{char}E\) is prime. For each point \(A\),
\[
 \sum_K\phi_K^*[\phi_K A]=\ell[A]+[\ell]^*[[\ell]A].
\]
Indeed the zero translation occurs \(\ell+1\) times and each nonzero \(\ell\)-torsion translation occurs once. Apply the identity to each term of the Miller divisor. The left and right sides in
\[
 \prod_K g_{m,\phi_K R}^{E/K}(\phi_K Q)
       = g_{m,R}^E(Q)^\ell\,g_{m,[\ell]R}^E([\ell]Q)
\]
have the same divisor in \(Q\). Their values at \(O\) determine the constant ratio as one. The formula extends across removable specializations and applies in the experiment on its screened chart. It concerns the full product over geometric kernels. Frobenius can permute the individual factors.

In the linked benchmark with full rational two-torsion, take \(\ell=2\), \(m=2048\), \(R=[i]P\) and \(Q=[69+2i]P\), \(i=1,\ldots,6\), retaining the original public curve and point draws. The old experiment supplies the three neighboring-curve values and the first base value. One more Miller evaluation at \(([2]R,[2]Q)\) supplies the right-hand member of the identity. The check uses only the modulus and all six equalities are tested *before* scalar powering. Its purpose is to see whether these nearby curves can yield a prescribed agreement under a different tensor section. An identity of rational functions survives at every good prime, so its zero difference supplies a full-modulus gcd. A factor would require an additional feature that breaks that agreement at one native prime.

The replay records the chosen attempt, curve-setup gcds and a digest of every raw curve value and both sides of every equality. [Input-only replay](miller-linked-norm-replay.py) · [One receipt per modulus](miller-linked-norm-replay.jsonl) · [The separate divisor test for the initial 24 coordinates](miller-linked-pole-audit.md)

If one kernel is rational and the other two are a conjugate pair, an individual ratio of the two conjugate values has a different local role. At a prime where the quadratic parameter splits, either directed value belongs to \(\mathbb F_r^\times\). Where it is inert, Frobenius carries the ratio to its inverse and the ratio belongs to the norm-one torus. For unit values the corresponding group orders are \(r-1\) and \(r+1\). This identifies a specific model for a partial section and an arithmetic comparator. A native ratio across such conjugates was not measured by the full rational-kernel replay above.

The input-only run returned all 504 exact equalities. The historical solved, corrected hard and matched generated cohorts each contributed 168/168. No proper setup divisor occurred. The separating-factor count for this full-neighbor agreement was 0/28 in each cohort.
