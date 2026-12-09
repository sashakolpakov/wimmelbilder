# Coherent interval banks of one relative generator scale

The [higher common-power relative-scale source](relative-scale-bits-at-higher-common-semiprime-powers.md) admits a joint finite-bank extension. Keep \(M=pq\), \(n=M^a\), \(a\ge2\), the critical common line, two independent generators, the unit assumptions on the quadratic coefficients, and the acquired condition \(K=1\). After seeing the full output pair \((Q_1,Q_2)\), supply one unit-affine master
\[
                         Y=[AT+B]_n,\qquad T=\lambda^2,
\]
and a written list of \(k\) cyclic intervals \(I_1,\ldots,I_k\). There is an exact sampler of the coherent vector \((\mathbf1_{Y\in I_j})_{j=1}^k\), using one physical conditional scale for all bits, in expected bit work polynomial in \(k\) and the written data. The bits are not independent resamples. The sampler may also return the cell of the common endpoint partition that contains \(Y\).

Sort the interval endpoints, adding zero and \(n\), and discard repeated cuts. This gives \(b\le2k+1\) nonempty ordinary cells \(J_1,\ldots,J_b\) in canonical order. Each requested bit is constant on a cell. Let \(e_j\) be the uniform cumulative cell mass through \(J_j\), with \(e_0=0,e_b=1\), and let \(P_j\) be the true conditional cumulative mass. The latter is not supplied numerically.

## One positive score vector

The single-interval proof supplies more than unrelated scores. Given the factors, make one draw of its posterior orientation, one planted line, one nonzero allowed outside slope class, and, when present, one lift of the exceptional zero-slope class. If the outside prime is \(q\), let \(N_q\) be its allowed-class count and \(z_q\in\{0,1\}\) indicate whether the zero class is allowed. For every cell let \(C_i\) be its count on the same regular \(q^{a-1}\)-point coset, and let \(d_i\) be the indicator that the same exceptional output lies in that cell. Put
\[
      W_i=\frac{N_q-z_q}{N_q}\frac{C_i}{q^{a-1}}
                                  +\frac{z_q}{N_q}d_i.
\]
Omit the exceptional term when \(z_q=0\). These scores are nonnegative, sum to one, and satisfy \(\mathbb E W_i=\Pr(Y\in J_i\mid Q_1,Q_2,K=1)\). Writing \(F_j=\sum_{i\le j}W_i\), each prefix is one interval, so the previous lift proof gives the simultaneous bound
\[
             |F_j-e_j|\le9/\min(p,q),\qquad
             \mathbb E F_j=P_j.                              \tag{1}
\]
The same bound holds for \(P_j\). All scores are rational with polynomial bit length. One can compute the whole vector in \(O(b\operatorname{poly}(\log n))\) expected work after factor discovery. A separate draw for each coordinate would not provide the positive, ordered cumulative vector used below.

## Coupling the entire categorical law

Perform the small-prime and output-gcd checks of the previous source. If they give the factors, draw the physical conditional scale and return its cell. Otherwise start with the certified least-prime bound \(R=1024\) and one uniform tape \(V\in[0,1]\). At a current bound \(\min(p,q)>R\), form
\[
 E_R=\bigcup_{1\le j<b}[e_j-16/R,e_j+16/R]\cap[0,1].          \tag{2}
\]
If \(V\notin E_R\), its comparisons with all true boundaries \(P_j\) equal its comparisons with \(e_j\), by (1). Return that known cell. Otherwise trial-divide \(pq\) through \(2R\), stopping at its square root. If no factor is found, double \(R\) and continue with the same tape. The sets \(E_R\) are nested. Their total length is at most \(\min(1,32b/R)\), so the next \(O(R\operatorname{poly}(\log n))\) search contributes only \(O(b\operatorname{poly}(\log n))\) expected work. There are \(O(\log n)\) stages.

When a factor is found, preserve the old set \(E=E_R\). Draw the one common score vector above and a fresh uniform point \(V'\) of \(E\); locate \(V'\) in the random cumulative partition with boundaries \(F_j\). This gives the correct conditional cell. To see this, put \(H_E(x)=|E\cap[0,x]|\). Each \(F_j\) and its mean \(P_j\) lie in the same connected component of \(E\) as \(e_j\). The function \(H_E\) is affine on that whole component. Consequently
\[
                    \mathbb E H_E(F_j)=H_E(P_j).             \tag{3}
\]
The endpoints zero and one satisfy the same identity trivially. Given the random score vector, the chance of returning cell \(i\) is \([H_E(F_i)-H_E(F_{i-1})]/|E|\). By (3) its expectation is exactly the true cell probability conditional on the original uniform tape lying in \(E\). This proves the replacement step, including overlapping strips, empty random cells and strips clipped at the ends. It needs neither a supplied normalizer nor a sign-indefinite categorical score.

Sorting and merging (2), sampling uniformly from its rational components, computing the score counts, and locating the resulting cell all cost polynomial in \(b\) and \(\log n\). Nonempty old sets have polynomial-bit lengths and denominators. Exact rational categorical sampling therefore retains polynomial expected precision. Returning all original bits from the sampled cell proves the theorem.

The same construction applies after an eligible common nonunit multiplier \(A=M^tA_0\), \(t\le a-2\), using the exact output-coset indices from the higher-power source. Empty cells in that coset are discarded. All bits must still use this one common affine master. Several unrelated binary multipliers can create a numerical number of canonical endpoint cuts; the proof does not silently replace them by \(O(k)\) cells.

A written decision tree of interval comparisons is covered by taking the union of all its possible endpoint cuts before sampling the cell. The cost charges that union or the written tree, not merely the depth of a traversed path. After earlier conditional answers, the comparison tape is no longer an unrestricted uniform tape; an adaptive path cannot infer an \(O(\text{depth}/R)\) reach bound from (2). No persistent refinement interface of that cost is supplied. This positive probability-vector proof is separate from the signed-score construction for [listed thresholds of an original critical quadratic value](listed-threshold-banks-for-an-original-critical-quadratic-value.md).

## Sharing a scale across records

One sharing operation is already acquired. From a sampled pair on one critical line choose fresh independent uniform units \(V_j\) and return
\[
                           (V_j^2Q_1,V_j^2Q_2).
\]
Physically this replaces \((z_1,z_2)\) by \((V_jz_1,V_jz_2)\). Conditional on the one line and its actual ratio \(\lambda\), these are independent uniform absolute generator scales with the same ratio. The construction has the correct joint law, and keeps any previously acquired common-scale interval bank. But every determinant between two such output records is zero modulo the entire modulus. The shared scaling cancels both prime components, not just the outside lift.

A distinct sharing operation would give factors. Draw two **independent** critical lines, each conditioned on \(K=1\), but use the same uniform unit \(\lambda\) as the relative generator scale in both records. Each record separately still has the acquired marginal law. Let its outputs be \((Q_1^{(j)},Q_2^{(j)})\), and set
\[
       \Delta=Q_2^{(1)}Q_1^{(2)}-Q_2^{(2)}Q_1^{(1)}.
\]
The orientations of the two independent lines agree with probability at least \(1/2\), whatever their common orientation bias is. Conditional on agreement, reduce at their positive-depth prime: each second output is \(\lambda^2\) times the first modulo that prime, so it divides \(\Delta\). At the other prime \(q\), their independent outside slopes \(s_1,s_2\) are uniform modulo \(q\), and direct expansion gives a unit factor times
\[
                          (c_1-c_2)(s_1^2-s_2^2).
\]
The probability of \(s_1^2=s_2^2\bmod q\) is \((2q-1)/q^2\le2/q\). Hence \(\gcd(M,\Delta)\) is proper with probability at least \(\tfrac12(1-2/\min(p,q))\), bounded below by a positive constant for odd distinct primes. This argument applies to every common exponent, since only prime reductions are used. The known-factor converse is direct. Thus sharing the scale across independent lines is a factor-equivalent joint operation; it is not obtained by publicly rescaling one acquired line record.

The finite-bank coupling and the distinction between these two sharing operations were developed in discussion with ROOT. This source does not establish the all-input quarter-exponent factoring goal.

