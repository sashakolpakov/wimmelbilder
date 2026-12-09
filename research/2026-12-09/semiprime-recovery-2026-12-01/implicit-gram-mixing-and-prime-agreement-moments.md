# Implicit Gram mixing and prime-agreement moments

Fix odd \(N>1\) and \(L=\operatorname{bitlen}(N)\). Let \(\mathcal W\) be a finite legal set of distinct physical operand words, with \(W=|\mathcal W|\) known or acquired by a paid path count. A word encodes positive operands \(X,Y\) of at most \(L\) bits. For proper-factor recovery impose \(2\le X,Y\le N-1\) in the legal guards; without them the formulas recover product-realizing pairs, which may be trivial. Put
\[
 \mathbf J=\mathbf1\mathbf1^{\mathsf T},\quad F=I+\mathbf J,\quad
 D=\operatorname{diag}(d_w),\quad C=FDF.
\tag{1}
\]
Rows and columns of \(F\) have the same word index. Its pair kernel is \(\kappa(w,w')=\mathbf1_{w=w'}+W+2\), supplied by an equality test and a constant without writing \(W^2\) entries. Legal guards retain their actual cost.

For the arithmetic score, take \(t\) distinct odd primes at most \(P\), and set
\[
 Z(w)=\#\{p:XY\equiv N\pmod p\},\qquad d_w=Z(w)/t-\tau,
 \quad0<\tau<1.
\tag{2}
\]
These are actual prime tests, not the exact-product indicator. Below are a trace compiler and a constructive negative-spectrum bound on broad raw boxes. Neither supplies a quarter-cost trace oracle or a general factoring lower bound.

## Spectral and trace compression

Put \(\alpha=W+2\) and \(d=D\mathbf1\). Since \(F^2=I+\alpha\mathbf J\),
\[
 F^{-1}CF=D+\alpha d\mathbf1^{\mathsf T}.
\tag{3}
\]
If \(D\) has \(q\) distinct values, each level's supported zero-sum subspace is an eigenspace of \(C\) with that value. The complementary \(q\)-dimensional space of level-constant vectors is invariant under \(D,F,C\). Hence \(C\) has at most \(2q\) distinct eigenvalues. For (2), \(q\le t+1\); this does not supply the level multiplicities.

Let \(\mu_j=\sum_w d_w^j\) and \(U(z)=\sum_{j\ge1}\mu_jz^j\). The determinant lemma at \(z=0\) gives
\[
 \det(I-zC)=\prod_w(1-zd_w)(1-\alpha U(z)).
\]
Its negative logarithmic derivative is
\[
 \sum_{j\ge1}\operatorname{tr}(C^j)z^j
   =U(z)+\frac{\alpha zU'(z)}{1-\alpha U(z)}.
\tag{4}
\]
Thus traces through degree \(b\) are computable from the first \(b\) score moments by polynomial-work truncated series. Conversely,
\[
 \operatorname{tr}(C^j)=(1+j\alpha)\mu_j+
 R_j(\mu_1,\ldots,\mu_{j-1}).
\tag{5}
\]
Indeed zero rank-one factors in (3) give \(\mu_j\), one gives \(j\alpha\mu_j\), and two or more give products of strictly lower moments. The coefficient \(1+j\alpha\) is nonzero, so the conversion is bidirectional. For rational \(\tau\), bit lengths are polynomial in \(b,\log W,\log t\), and the written rational heights. The compiler removes feature-coordinate cycles; it does not acquire the moments.

## The actual moment invoice

Let \(A_S\) count legal words passing all primes in a subset \(S\). Then
\[
 \sum_w (Z(w))_{\underline{k}}
   =k!\sum_{\substack{S\subseteq\{1,\ldots,t\}\\|S|=k}} A_S.
\tag{6}
\]
Ordinary, falling-factorial and shifted moments convert triangularly. For a supplied legal-word guard of size \(G\), a direct supplier computes \(A_S\) using two residue counters modulo \(M_S=\prod_{p\in S}p\), with \(M_S^2\) states. Physical prefixes use the same construction. Computing moments through degree \(b\) therefore has the explicit bound
\[
 \operatorname{poly}(L,G,b,\log P,\log t,\operatorname{bits}(\tau))
 \sum_{k=0}^{\min(b,t)}\binom tk P^{2k}.
\tag{7}
\]
All subsets and numerical moduli are charged. This is a valid supplier, not a claim of optimality. When the joint prime panel separates all false words, its all-pass histogram bin is exactly the factor count. Knowing the possible score alphabet does not compute that histogram.

Signed prefixes also reduce to score moments. Put \(\mu_j(u)=\sum_{w\succeq u}d_w^j\), \(D_u=\operatorname{diag}(d_w\mathbf1_{w\succeq u})\), and \(B_u=FD_uF\), keeping the original \(F,W,\alpha\) fixed. Under \(D(\varepsilon)=D+\varepsilon D_u\),
\[
 \mu_j(\varepsilon)=\mu_j+((1+\varepsilon)^j-1)\mu_j(u).
\]
Writing \(T_{k+1}(\mu)=\operatorname{tr}(C^{k+1})\), cyclic differentiation gives
\[
 \operatorname{tr}(B_u C^k)=\frac1{k+1}
 \sum_{j=1}^{k+1}j\mu_j(u)
             \frac{\partial T_{k+1}}{\partial\mu_j}.
\tag{8}
\]
Series differentiation prices this polynomially. A fixed degree-\(b\) polynomial \(Q\) therefore has additive signed prefix scores \(\operatorname{tr}(B_uQ(C)^2)\) from moments through order \(2b+1\). When the root score is positive and every false word has negative score, these support deterministic witness descent. For nonnegative prefix masses, replace \(D_u\) by the prefix indicator diagonal; (8) then uses \(\mu_{j-1}(u)\) instead. No mixed-tree contraction is needed.

The [cyclic-kernel receiver](../../morerumor/CYCLIC_KERNEL_TENSOR_STATE.md) succeeds when a positive eigenvalue exists and the test degree is at least the number of distinct negative eigenvalues; this is sufficient, not necessary. Its generic contraction cost is exponential in the number of physical copies. Equations (4)–(8) give a specialized compiler for this kernel, but leave the same-word prime intersections priced. [Implicit marked-operator construction](../finding-factor-pairs-with-implicit-marked-operators.md)

For comparison, replacing (2) by the ideal \(D=P_{\rm true}-\tau I\) gives at most four distinct eigenvalues, regardless of the number \(R\) of true words. Yet already
\[
 \operatorname{tr}(FDF)=(W+3)(R-\tau W).
\]
An exact ideal first-trace supplier would therefore acquire the count. If a promise already supplies \(R\), all unpinned ideal traces for \(I+\mathbf J\) are computable from \(W,R\); no difficulty for those traces is asserted. Witness extraction still needs the localized ideal moments
\[
 \mu_j(u)=(1-\tau)^jR(u)+(-\tau)^j\big(W(u)-R(u)\big),
\]
which contain the prefix count \(R(u)\). More generally, if \(A=FF^{\mathsf T}\) has \(q\) distinct eigenvalues, the ideal rank-\(R\) update acts on the invariant space obtained by projecting its image into those \(q\) eigenspaces. Its dimension is at most \(qR\); the orthogonal complement retains \(-\tau A\). This bounds the distinct spectrum by \(q(R+1)\), without supplying its traces. For \(F=\left[\begin{smallmatrix}1&u\\u&1\end{smallmatrix}\right]^{\otimes n}\) on the full cube, \(q\le n+1\) and the ideal first trace is \((1+u^2)^n(R-\tau2^n)\). Arbitrary deletion of legal columns can destroy this baseline spectral bound.

## Realizing exact agreement levels

Let \(\mathcal J(t)\) be an integer such that every \(\mathcal J(t)\)-site interval of consecutive integers contains a number coprime to any product of at most \(t\) primes. We may take
\[
 \mathcal J(t)=O(t^2\log^2(2t))
\tag{9}
\]
after increasing an absolute constant for small \(t\). Iwaniec defines the maximal covered gap \(C(r)\) on printed p.225 and proves \(C(r)\ll r^2\log^2r\) on printed p.226; use an integer upper bound for \(C(t)+1\). [Iwaniec, *On the problem of Jacobsthal* (1978), p.226](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/pdf?licenseType=open-access#page=2)

Suppose the legal domain contains a Cartesian product of two integer progressions. The second has \(H\) sites and step coprime to every panel prime. Choose a first-coordinate value \(x\) coprime to the panel. If its progression has step coprime to the panel and at least \(\mathcal J(t)\) sites, such an \(x\) is found by scanning its first \(\mathcal J(t)\) sites: CRT translates the forbidden classes into divisibility by the panel primes. Consecutive odd sites have step 2 and meet these step conditions. No coprimality of \(N\) to the panel is needed.

Fix a subset \(S\), with product \(M_S\). Agreement on \(S\) puts the second-coordinate site index into one CRT class modulo \(M_S\), leaving at least \(\lfloor H/M_S\rfloor\) consecutive free indices. Every other prime forbids exactly one class of this new index: \(x\), the physical step, and \(M_S\) are units there. CRT translates these forbidden classes into noncoprimality to the remaining prime product. If
\[
 H/M_S\ge2\mathcal J(t),
\tag{10}
\]
two disjoint \(\mathcal J(t)\)-site blocks give two words agreeing on exactly \(S\).

Assume \(H\ge4\mathcal J(t)\) and put
\[
 g=\min\left(t-1,
 \left\lfloor\frac{\log(H/[4\mathcal J(t)])}{\log P}\right\rfloor\right).
\tag{11}
\]
For every \(k=0,\ldots,g\), choose \(k\) panel primes. Their product is at most \(P^g\), so (10) holds with room for integer endpoints. Each level \(d_k=k/t-\tau\) has multiplicity at least two. The difference of its two word-coordinate vectors is an eigenvector of \(C\) with eigenvalue \(d_k\). Thus the number of distinct negative eigenvalues is at least
\[
 \min\{g+1,\lceil\tau t\rceil\}.
\tag{12}
\]
The strict condition \(k<\tau t\) explains the ceiling, including integral thresholds.

This certificate is constructively acquired. Choose nested subsets of the first \(k\) primes, solve their CRT congruences, and scan at most \(2\mathcal J(t)\) free indices for the two witnesses at each level. Testing all other primes costs
\[
 O\!\left((g+1)\mathcal J(t)t\,
                  \operatorname{poly}(L,\log P)\right),
\tag{13}
\]
including the unit-row search and CRT arithmetic. Searching until witnesses appear needs no numerical best gap constant; the theorem bounds the work. The construction applies to every \(N\) in the stated raw-box regime, even when the box has no true factor.

## Target-scale interpretation and limits

Let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Under the progression and unit-row hypotheses above, suppose
\[
 \log H=\Omega(L),\quad \log P,\log t=O(Q_N),\quad
 t=\Omega(L/Q_N),\quad \tau t=\Omega(L/Q_N).
\tag{14}
\]
Then \(\log\mathcal J(t)=O(Q_N)\), and (11)–(12) give \(\Omega(L/Q_N)\) distinct negative values. Their witnesses cost \(\exp(O(Q_N))\) by (13). Upper bounds on \(P,t\) alone do not imply this conclusion.

For the usual uniformly separating filter, a false \(L\)-bit operand pair passes fewer than \(2L\) primes, since their product divides a nonzero residual of magnitude below \(2^{2L}\). Taking \(t\ge8L/\eta\), \(\tau=3\eta/4\), and \(0<\eta\le1\) makes false scores negative and true scores positive, with \(\tau t\ge6L\). If the panel and its largest prime have the stated quarter-scale upper bounds, these choices meet the threshold hypotheses in (14).

Since \(Q_N^2=o(L)\), this family does not have a bound of \(O(Q_N)\) on its number of distinct negative eigenvalues. That rules out applying a small-distinct-negative-spectrum premise at that scale to this kernel and raw panel. It is not a lower bound on the degree of every successful Hankel filter: a polynomial may give a positive trace without annihilating all negative eigenvalues. Nor is it a lower bound on optimal moment computation, actual runtime inferred from a generic upper bound, another kernel, or factoring. The positive operation here is the complete trace-and-prefix compiler (4)–(8), with the actual moment supplier priced in (7); a cheaper same-word agreement supplier remains open.
