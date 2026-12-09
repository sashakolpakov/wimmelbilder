# Complete small-norm listing for nonmonic defining polynomials

The existing [norm-form count](higher-degree-norm-pencils-and-small-value-count-2026-12-05.md), [bounded-box listing](exact-norm-listing-in-coefficient-boxes-2026-12-05.md), and [coefficient-height theorem](coefficient-height-from-real-place-constraints-2026-12-05.md) were stated for monic defining polynomials. The count and listing extend to nonmonic polynomials by retaining the fixed-degree resultant. For linear atoms the resulting norm form is exactly the original binary form, without enlarging its value bound by the \((d-1)\)-st power of the leading coefficient.

This extension concerns an integral, rationally scaled field norm. It does not assert that every represented field element is an algebraic integer, and supplies no lower bound for the number of useful atoms.

## 1. Fixed-degree raw norms

Supply dense polynomials \(f,g\in\mathbb Z[X]\), irreducible over \(\mathbb Q\), of degrees \(d,e\), with nonzero leading coefficients \(A_f,A_g\). Their contents need not be one, and the two polynomials need not be distinct or coprime. Supply
\[
       2\le r\le\min(d,e),\qquad t=r-1,\qquad
       P_c(X)=\sum_{j=0}^{t}c_jX^j.
\]
Define
\[
 \mathcal N_{f,t}(c)=A_f^t
             \prod_{\alpha:f(\alpha)=0}P_c(\alpha),             \tag{1}
\]
and likewise define \(\mathcal N_{g,t}\). We use the resultant convention with \(f\) first:
\[
 \operatorname{Res}(f,P)=A_f^{\deg P}
                         \prod_{f(\alpha)=0}P(\alpha)
                    \quad(P\ne0).                              \tag{2}
\]

Formula (1) is the determinant of the Sylvester matrix with formal degrees \(d,t\), retaining its padded size when specialization makes \(c_t=0\). Equivalently, it is the homogeneous resultant of the degree-\(d\) homogenization of \(f\) and \(\sum_{j=0}^t c_jX^jY^{t-j}\). First verify the identity when \(c_t\ne0\), by (2). Both sides are polynomials in the \(c_j\), so it remains true at every specialization. The determinant has integer coefficients and is homogeneous of degree \(d\) in \(c\), since it has \(d\) rows from the degree-\(t\) entry. Thus \(\mathcal N_{f,t}\) is an integral homogeneous form of degree \(d\).

For a nonzero \(P_c\) of actual degree \(s\le t\), the exact specialization is
\[
 \mathcal N_{f,t}(c)=A_f^{t-s}\operatorname{Res}(f,P_c).          \tag{3}
\]
Its value at \(c=0\) is zero. Irreducibility and \(\deg P_c<d\) imply that every nonzero integral \(c\) gives a nonzero integer value, of absolute value at least one. If \(f=h f_0\), with \(h\) its positive content, then
\[
                   \mathcal N_{f,t}=h^t\mathcal N_{f_0,t}.      \tag{4}
\]
One may retain this factor or divide the raw budget by \(h^t\); no factorization of \(h\) is needed. No primitive-form hypothesis is imposed. A requested value is computed by a padded Sylvester determinant of size \(d+t\); the potentially large multivariate expansion is never needed.

For \(r=2\), let \(F(X,Y)=Y^d f(X/Y)\) be the original binary form. Then
\[
                  \mathcal N_{f,1}(a,-b)=F(a,b).                \tag{5}
\]
This is exact, including sign and content, and holds also at \(b=0\), where both sides are \(A_fa^d\). In contrast, replacing a root \(\alpha\) by the integral generator \(A_f\alpha\) and taking the norm of \(A_fa-bA_f\alpha\) would give \(A_f^{d-1}F(a,b)\). That replacement is not made here.

## 2. Complete listing in a supplied box

Supply an integer \(H\ge1\) and positive rational bounds \(A_0,B_0\). List all nonzero integral \(c\in[-H,H]^r\) satisfying
\[
           |\mathcal N_{f,t}(c)|\le A_0,\qquad
           |\mathcal N_{g,t}(c)|\le B_0.                         \tag{6}
\]
An integral affine lattice condition \(c\in c_*+T\mathbb Z^r\), with a supplied nonsingular integral basis \(T\) and integral shift \(c_*\), may also be imposed. Let \(S\) be the total dense binary input length. Let \(Z\) count the nonzero integral vectors in the full box satisfying the relaxed raw bounds \(16^d A_0,16^e B_0\), without the optional lattice restriction. There is a deterministic complete listing, including all rejected candidates, in
\[
                             S^{O(r)}(1+Z)                      \tag{7}
\]
bit operations. The two supplied polynomials may coincide. The proof below specifies all changes to the existing sign-face algorithm.

### Root evaluation precision

Put \(D=d+e\) and choose
\[
\begin{split}
 R&=2+\max(\|f\|_\infty,\|g\|_\infty),\qquad U=rHR^t,\\
 \ell&=\lceil\log_2U\rceil,\qquad L=\max(1,|A_f|,|A_g|),
       \qquad a=\lceil\log_2L\rceil,\\
 \mu&=2^{-D\ell-ta}.
\end{split}                                                     \tag{8}
\]
Since the leading coefficients are nonzero integers, \(R\) bounds all root moduli by Cauchy's bound. Every root evaluation on the real coefficient box has magnitude at most \(U\). At a nonzero integral vector, integrality of (1) gives
\[
 \prod_{f(\alpha)=0}|P_c(\alpha)|\ge |A_f|^{-t}.
\]
Bounding the other factors by \(U\) therefore gives, for each root,
\[
 |P_c(\alpha)|\ge |A_f|^{-t}U^{-(d-1)}\ge\mu.                   \tag{9}
\]
The same inequality holds for \(g\). Compute dyadic root approximations of error at most
\[
                   \min\{1,\mu/[8Hr^2(R+1)^t]\}.                \tag{10}
\]
The reciprocal precision has polynomial bit length in \(S\). Certified isolation and refinement apply to general squarefree integer polynomials; rational normalization by the leading coefficient for that computation does not change (1) or its budget. The difference-of-powers identity gives
\[
 |P_c(\widetilde\alpha)-P_c(\alpha)|\le\mu/8
\]
throughout the real coefficient box. Thus the real and imaginary parts of each approximate evaluation are exact dyadic linear forms of polynomial written length. This uses the same [root approximation primitive](https://arxiv.org/abs/1301.4870) as the existing listing proof.

Put \(z_\alpha=|P_c(\alpha)|\), and let \(y_\alpha\) be the larger absolute value of the two approximate components. At nonzero integer vectors,
\[
                       z_\alpha/4\le y_\alpha\le2z_\alpha.
\]
Insert the signed thresholds \(\pm2^j\) for each component, with
\[
                      -D\ell-ta-3\le j\le\ell+2,
\]
and include the coefficient-box walls. The number of hyperplanes is polynomial in \(S\). A sign face determines the dyadic bin of each \(y_\alpha\). Discard a face when both components are below the smallest threshold for some root; (9) shows that no nonzero integer vector is discarded. Identically constant component comparisons have fixed signs. A threshold equality is assigned to the bin beginning at that threshold.

Write \(u_\alpha\) for the upper endpoint of the bin. On every nonzero integer point of its face,
\[
                       z_\alpha/4\le u_\alpha\le4z_\alpha.      \tag{11}
\]

### Face tests and integer enumeration

Keep a face exactly when
\[
 |A_f|^t\prod_{f(\alpha)=0}u_\alpha\le4^d A_0,\qquad
 |A_g|^t\prod_{g(\beta)=0}u_\beta\le4^e B_0.                     \tag{12}
\]
These are exact rational comparisons, including the leading-coefficient factors. Every vector satisfying (6) lies on a kept face by (11). Conversely every nonzero integer point on a kept face satisfies the relaxed bounds \(16^dA_0,16^eB_0\). Thus the relaxation factors are unchanged, with no further leading-coefficient factor in the budgets.

The remaining enumeration is the already proved sign-face method. If there are \(m\) hyperplanes, their sign faces in all dimensions number at most \(\sum_{j=0}^r2^j\binom mj\). Generate them incrementally by testing the three extensions of each sign vector. Strict rational feasibility is tested by maximizing a common slack in \([0,1]\); enumeration of sets of \(r+1\) active rows and exact rational solving gives total \(S^{O(r)}\) work. This includes lower-dimensional faces and repeated hyperplanes or root forms.

Clear positive denominators in a face description. At integer vectors a strict positive integral row is equivalent to a weak lower bound of one, and likewise for a negative row. Keep equalities. If the affine lattice was supplied, substitute \(c=c_*+Tz\); the original \(c\)-box keeps the region bounded. Integer feasibility in dimension \(r\) has the previously used \(r^{O(r)}\operatorname{poly}(S)\) bit cost.

Bisect the integer coordinate intervals of the \(c\)-box, expanding only feasible boxes. Their depth is at most \(r\lceil\log_2(2H+1)\rceil\). At each depth every feasible box of a face contains a different candidate, and every failed child is charged to a feasible parent. The sign faces partition all points, including boundaries. Hence the number of feasibility tests is at most the number of kept faces plus \(2Zr\lceil\log_2(2H+1)\rceil\). At each singleton evaluate the two padded Sylvester determinants and test (6) and the lattice condition exactly. Their bit cost is polynomial in the supplied input and \(\log H\). This proves (7), without a dense expansion of the norm form or an integrality assumption on the roots.

## 3. The count retains the raw bounds

Assume now \(d,e\ge2r\). For \(K=\mathbb Q(\alpha)\), equation (1) is \(A_f^t\operatorname{Norm}_{K/\mathbb Q}(c_0+c_1\alpha+\cdots+c_t\alpha^t)\). Evertse's definition permits a nonzero rational prefactor yielding integral coefficients. His Theorem 1 requires an integral nondegenerate norm form, with no content-one requirement or algebraic-integer basis assumption, and counts all integer vectors. It therefore applies directly to (1). [Evertse, definition (1.2) and Theorem 1, pp. 338–340](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

The nondegeneracy verification is the existing degree argument, which does not use monicity. Let \(V=\langle1,\alpha,\ldots,\alpha^{r-1}\rangle_{\mathbb Q}\). These powers are independent. If \(0\ne\xi\in V\) had \(J\xi\subset V\) for a subfield \(J\subset K\) of degree \(h\ge2\), tensor with \(\mathbb C\) and multiply by the idempotent of \(J\otimes\mathbb C\) selecting one embedding of \(J\). The resulting nonzero vector belongs to \(V\otimes\mathbb C\). Among the \(d\) embeddings of \(K\), it has \(d-d/h\ge d/2\ge r\) zero coordinates. It would therefore be a nonzero polynomial of degree at most \(r-1\) vanishing at at least \(r\) distinct conjugates of \(\alpha\), a contradiction. This excludes every nontrivial subfield, which is stronger than the needed condition. The same argument applies to \(g\).

Put
\[
 D=d+e,\qquad M_0=\max(1,A_0B_0),\qquad
 \sigma_r=r+\sum_{j=2}^{r-1}\frac1j,
\]
where the sum is empty for \(r=2\). Every vector in (6) obeys at least one of
\[
 |\mathcal N_{f,t}(c)|\le M_0^{d/D},\qquad
 |\mathcal N_{g,t}(c)|\le M_0^{e/D}.
\]
Otherwise their product exceeds \(M_0\). Applying the cited theorem to these two alternatives bounds the entire integer coefficient set by
\[
 2(16D)^{(r+11)^3/3}
       M_0^{\sigma_r/D}(1+\log M_0)^{r(r-1)/2}.                 \tag{13}
\]
There is no box or primitivity restriction in this bound. No coefficient height, discriminant, content, or power of \(|A_fA_g|\) is inserted into \(M_0\). Duplicating the polynomial is allowed, and an affine lattice restriction can only reduce the count.

For the relaxed population in (7), use
\[
                            M=\max(1,16^D A_0B_0).              \tag{14}
\]
Taking logarithms gives the existing estimate
\[
 \log(1+Z)\ll r^3\log(2D)+r^2\log(2+\log M)
                  +(r+\log r)\frac{\log M}{D},                 \tag{15}
\]
now at the original raw thresholds.

## 4. Quarter-scale cost and one-field application

Put \(n=\log N\) and \(Q_N=n^{1/4}(\log n)^{3/4}\). Suppose the complete written input \(S\) is polynomial in \(n\), the degrees are supplied densely, and
\[
                 \log\max(1,A_0B_0)=O(\sqrt{n\log n}).
\]
For fixed \(r\), it suffices that \(D\ge c n^{1/4}\) for a fixed \(c>0\), retaining \(d,e\ge2r\). More generally take \(r=O(n^\gamma)\), with fixed \(0<\gamma<1/12\), and \(D\ge c n^{\gamma+1/4}\). The input-size assumption bounds \(D\) by a fixed power of \(n\).

The \(D\log16\) in (14) contributes only \(O(r+\log r)\) to the last term of (15). Its three terms are
\[
 O(n^{3\gamma}\log n),\qquad O(n^{2\gamma}\log n),\qquad
 O(n^{1/4}\sqrt{\log n}+n^\gamma),
\]
all \(o(Q_N)\); the fixed-\(r\) case follows directly. The logarithm of the listing overhead is \(O(r\log S)=o(Q_N)\). Thus the complete deterministic listing, including rejected candidates, costs
\[
                                  \exp(o(Q_N)).                 \tag{16}
\]
The numerical box radius can be large; its written length is what is constrained.

For a single supplied field polynomial, take two copies of \(f\) and the same budget. Any additional rational-side condition with a polynomial-bit test can then be checked at each output. The count comes from the field form alone, so no degree condition on that extra test is needed. This says nothing about how many candidates pass it.

In particular, for \(r=2\) and an actual nonmonic polynomial \(f(X)=F(X,1)\), identity (5) lists the integral pairs in a supplied box with \(|F(a,b)|\le A_0\) under exactly that raw bound. The leading coefficient and content remain in \(F\); the enlarged integral-generator norm \(A_f^{d-1}F(a,b)\) is not substituted. This eliminates the monic-presentation budget mismatch for the listing algorithm, without changing a sampled field's law.

## 5. Ordinary resultants with varying actual degree

The factor in (3) must not be omitted on a degree-drop boundary. If the desired inequalities concern ordinary resultants at the actual degree of \(P\), separate the cases \(s=\deg P=0,\ldots,t\).

For \(s\ge1\), work in dimension \(s+1\), use formal degree \(s\), and impose \(c_s\ne0\), by its two integer sign cases. On that stratum the fixed-degree resultant equals the ordinary resultant. Apply the same algorithm and count. For constants \(P=c_0\ne0\), the ordinary resultants are \(c_0^d,c_0^e\), and their complete list follows from exact integer-root bounds. Optional box and lattice restrictions are retained; on a stratum the zero higher coefficients are additional linear equalities in the original lattice variables.

There are at most \(r\) strata, and the extra factor is absorbed in \(S^{O(r)}\). Under \(d,e\ge2r\), the lower-dimensional strata satisfy the same degree condition and their counting bounds are no larger than (13) with dimension \(r\). The constant stratum also has the preceding quarter-scale size bound. Thus the same quarter-scale conclusion holds. This is a degree-stratified formulation, not a silent identification of (1) with the ordinary resultant on all of \(\mathbb Z^r\).

## 6. Optional height-free extension

For this section only, supply pairwise nonassociate irreducible polynomials \(f_1,\ldots,f_k\in\mathbb Z[X]\), so that they are pairwise coprime over \(\mathbb Q\), with degrees \(d_i\ge r\) and leading coefficients \(A_i\). Mere inequality of the coefficient lists is insufficient: scalar multiples have the same roots. Supply positive rational raw bounds \(B_i\) for the fixed-degree forms \(\mathcal N_{f_i,t}\), with \(t=r-1\).

Put \(b_i=1\) when \(f_i\) has a real root and \(b_i=2\) otherwise. The full real coefficient set satisfying
\[
                       |\mathcal N_{f_i,t}(c)|\le B_i
                                  \quad(1\le i\le k)             \tag{17}
\]
is bounded exactly when \(\sum_i b_i\ge r\), as in the monic height theorem. The change is an explicit leading-coefficient factor in the separation bound.

Set
\[
\begin{split}
 D&=\sum_i d_i,\qquad J=D(D-1)/2,\qquad
 R=2+\max_i\|f_i\|_\infty,\qquad L=\prod_i|A_i|,\\
 M&=\max(1,\max_i\lceil B_i\rceil),\qquad
 \delta=L^{-(D-1)}(2R)^{-(J-1)}.
\end{split}                                                     \tag{18}
\]
The product \(\prod_i f_i\) is squarefree of degree \(D\), with leading coefficient of absolute value \(L\). Its discriminant is a nonzero integer. The product of all unordered root distances is therefore at least \(L^{-(D-1)}\). Every distance is at most \(2R\), so each selected distance is at least \(\delta\).

For each \(i\), (17) supplies a root with evaluation of magnitude at most
\[
                         (B_i/|A_i|^t)^{1/d_i}\le M.
\]
When there is no real root, its distinct conjugate has the same evaluation magnitude because \(P_c\) has real coefficients. The root sets of different \(f_i\) are disjoint. If \(\sum_i b_i\ge r\), select \(r\) of these roots and use Lagrange interpolation. Numerator coefficient sums are at most \((1+R)^{r-1}\), and the interpolation denominators have absolute value at least \(\delta^{r-1}\). Thus every coefficient satisfies the explicit integer bound
\[
 H=rM(1+R)^{r-1}
       L^{(D-1)(r-1)}(2R)^{(J-1)(r-1)}.                        \tag{19}
\]
Its bit length is
\[
 O\!\left(1+\log r+\log M
       +rD\sum_i\log|A_i|+rD^2\log(2R)\right),
\]
polynomial in the dense input length. Real-root existence is decidable by certified real-root isolation. No root choices, discriminant factorization, or numerical embedding data are needed to compute (19).

Conversely, if \(s=\sum_i b_i<r\), choose one real root from each polynomial having one, and one conjugate pair from each remaining polynomial. Let \(W\) be the monic real polynomial with these \(s\) distinct roots, put \(D_{\max}=\max_i d_i\), and set
\[
                            P_T=TW+T^{-D_{\max}}.
\]
Its leading coefficient tends to infinity. At the selected roots its evaluation is \(T^{-D_{\max}}\); at the other roots it is nonzero and \(O(T)\) for all sufficiently large \(T\). Consequently
\[
 |\mathcal N_{f_i,t}(P_T)|
          =O\!\left(T^{d_i-b_i(D_{\max}+1)}\right)=O(T^{-1}).
\]
The factors \(|A_i|^t\) are fixed and are included in these constants. All norms are nonzero for large \(T\). Thus (17) is unbounded even after excluding zero norm values. Continuity also gives arbitrarily large rational coefficient vectors with strict inequalities; no unboundedness claim for integer vectors follows.

When (19) applies and the full written input is polynomial in \(n=\log N\), suppose one supplied form \(f_*\) has \(d_*\ge2r\) and raw budget with \(\log\max(1,B_*)=O(\sqrt{n\log n})\). Impose the same degree-growth condition as section 4 on \(d_*\). Compute (19), list using two copies of \(f_*\) and budget \(B_*\), and test every other raw norm exactly on each candidate. Every nonzero integer solution is in the computed box. Its written size is polynomial, so the entire enumeration costs \(\exp(o(Q_N))\). An affine lattice restriction is passed through unchanged. Add the zero vector if it belongs to that lattice, or always when no lattice is imposed.

For one odd-degree polynomial, \(b_1=1\), so this height-free criterion still fails in dimension \(r\ge2\). A supplied finite coefficient cap remains sufficient for sections 2–4.

## 7. Scope

The three prior monic notes supply the sign-face enumeration, integer-feasibility listing, degree-based nondegeneracy argument, and quarter-scale estimates. The extension here retains the exact raw fixed-degree norm, modifies the precision in (9) and the face comparisons in (12), and accounts for the leading coefficient in the optional root-separation bound. These changes remove the need for a monic presentation and its enlarged integral-element norm budget.

Neither the upper count nor the complete listing proves abundance of useful atoms, a joint rational-side acceptance lower bound, a useful marked square kernel, or an all-input factoring algorithm of exponent \(1/4\). No field-source distribution or protected-root law is transferred by this listing theorem.
