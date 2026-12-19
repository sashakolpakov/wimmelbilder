# A parity relation among retained anchor images

Lean proves existence of the nonempty even-column selection, evenness of
the common exponent, and the square-product identity. The conditional
root law and expected-work argument below are ordinary probability proofs.
[Finite parity theorems](../formalization/Wimmelbilder/RetainedAnchorParity.lean)

The [simultaneous-original-anchor construction](simultaneous-original-anchors.md)
places several independent original tags in one field. Evaluating a nonempty
square relation at every selected node cancels the node differences through
a Vandermonde square. Its remaining global admission probability is also
unproved; the new note records an exact failure of fixed consecutive nodes
and separate constructions that pass the local character tests.

Fix distinct odd primes $p,q$, let $N=pq$, and put $n=\lceil\log_2 N\rceil$. Draw the geometry $g=(Q,r,b,a_1,\ldots,a_m)$ of the original-anchor construction. Write $x_0=r/Q$ and $G_i=rb-Qa_i>0$. A proper gcd terminates the algorithm. For an upper bound using the anchor alone, count these factor exits as misses and give a failed geometry admission probability zero. [Original anchor, §§1–5](original-seed-square-anchor-source.md)

**What does one admission supply?** Draw a fresh uniform unit $h$ modulo $N$, publish $R=h^2$, and use the square-kernel reader on the field $F$ and ordered list $(W_0,\xi_1,\ldots,\xi_m)$ obtained from $R$ and independent public coins. Admission occurs precisely when the kernel has a vector whose first coordinate is one. Some basis vector then has first coordinate one. Choose such a vector $(1,e)$ by a fixed public rule and take its supplied square root $y^2=W_0\prod_i\xi_i^{e_i}$. Computing the kernel basis and its roots costs polynomial bit work in the written field and list. Its analytic input is the uniform Dedekind-zeta half-plane used by the reader. [Supplied square kernel](polynomial-number-field-square-kernel.md) · [Cureton–Thorner, Theorem 1.1](https://hexagonmath.org/pdf/2610.00200v2#page=3)

Put $k=\sum_i e_i$ with $e_i\in\{0,1\}$, and $\epsilon=k\bmod 2$. The trace formula for the integral $y$ gives its legal evaluation at $x_0$. The multiplier $y(x_0)Q^{\lceil k/2\rceil}$ is public and a unit. The private residue $Z=h\,y(x_0)Q^{\lceil k/2\rceil}$ satisfies

$$
 Z^2\equiv U_e:=Q^\epsilon\prod_{i=1}^m(-G_i)^{e_i}\pmod N.
$$

Indeed $W_0(x_0)=R^{-1}$ and $\xi_i(x_0)=-G_i/Q$ modulo $N$. The row $e$ is available even if several vectors give the same residue. Conditional on the prior history and fresh public data, $Z$ is uniform on the four roots of $U_e$. Each choice before the private multiplication is a function of $R$, the geometry and independent public coins. [Original-root transition](original-seed-square-anchor-source.md#5-actual-smaller-states-invoice-and-remaining-stopping-question)

**How many images suffice?** At a retained geometry take a block of $m+1$ fresh admissions. Let row $t$ of a binary matrix be $e^{(t)}$. Compute a nonempty set $D$ of rows whose sum is zero by Gaussian elimination over $\mathbb F_2$. Use a fixed choice depending only on this matrix. Define the integer counts

$$
 c_i=\sum_{t\in D}e_i^{(t)},\qquad c_Q=\sum_{t\in D}\epsilon_t.
$$

Each $c_i$ is even, and $c_Q\equiv\sum_i c_i\equiv0\pmod2$. Thus the exact integer product is a square, including its sign.

$$
 \prod_{t\in D}U_{e^{(t)}}=S^2,\qquad
 S=Q^{c_Q/2}\prod_i G_i^{c_i/2}.
$$

Compute $S\bmod N$ by modular powering using the known bases $Q,G_i$. Put $Z_D=\prod_{t\in D}Z_t\bmod N$. Conditional on the complete public block and all prior history, the fresh admitted roots have independent full fibers. Indeed, condition first on the fresh public squares and coins through the last admission. The admission times and $D$ are then fixed. Multiplication by each public unit transports its independent uniform private root bijectively to the required fiber. Integrating over discarded public trials preserves this product law given the retained public data. Fixing all but one participating root leaves $Z_D$ uniform on the four roots of $S^2$. Two agree with $S$ at just one of $p,q$. Consequently $\gcd(Z_D-S,N)$ splits $N$ with conditional probability $1/2$. The dictionary uses the same four-root calculation on repeated keys. A linear relation across distinct keys already suffices here. [Dictionary comparison](torsion-image-pooling.md#4-dictionary-algorithm-and-conditional-root-law)

**What does a geometry of small admission probability cost?** Let $s_g$ be its admission probability, $w_g$ its weight, and $\Delta_N=\sum_g w_gs_g$. Resample the geometry after each initial miss. At the first admission retain the geometry, discard that admission, and use disjoint blocks as above until a proper gcd occurs. For $\Delta_N>0$ the retained geometry has mass $w_gs_g/\Delta_N$ and hence $s_g>0$. The expected initial count is $1/\Delta_N$. At retained $g$ each block takes $(m+1)/s_g$ trials in expectation, and each completed block splits with conditional probability $1/2$. The expected number of trials with earlier factor exits counted as misses is

$$
 \frac{1+2(m+1)\Pr_g(s_g>0)}{\Delta_N}.
$$

If fresh setup plus one trial has mean cost $b_0$ and each retained trial has conditional mean cost at most $b(g)$ including its share of the polynomial block arithmetic, the expected work is at most

$$
 \frac{b_0+2(m+1)\sum_{g:s_g>0} w_g b(g)}{\Delta_N}.
$$

Conditioning on the history before each reached trial gives this bound even when its duration depends on its outcome. The stopping rule uses no estimate of $s_g$. [First-admission posterior](retaining-an-original-anchor.md)

**Can $m$ grow as a power of $n$?** For the initial square test take $m=\lfloor n^{1/4}\rfloor$, $B=\lceil\sqrt n\rceil$ and $V=n^8$ in the original geometry. Write $b\asymp V$, $\log_2 Q=B+O(1)$, and keep the source's fixed progression exponent $\sigma$. A point slot has $\Omega(V/m)$ candidates. Its coprimality scan takes $O((1+m(B+\log V))^4)=O(n^3)$ candidates. The slots therefore suffice, with separation $1/(64m)$. Each of the $O(m^2)$ nonzero differences has size at most $V$ and can be trial-factored in polynomial work. The bounds $QV<N$, $2V^2<N$ and $V<Q$ hold eventually.

With the original moduli $M_i=32b\prod_{j<i}|b(a_i-a_j)|$, $C=32Q(\prod_iG_i)^2$, $X_i=M_i^{\sigma/2}$ and $S_{\max}=\max_i M_i^\sigma$, one has

$$
 \log S_{\max}=O(m\log n),\quad \log C=\Theta(mB),\quad
 \mathcal L=\sum_i\operatorname{bitlength}(G_i)=O(mB).
$$

Thus $C>S_{\max}$ eventually. For the exclusion guard $384\mathcal L M_i\operatorname{bitlength}(X_i)^2\le X_i$, the left side divided by $M_i$ is $O(mB(m\log n)^2)$, whereas $M_i^{\sigma/2-1}\ge(32b)^{\sigma/2-1}$ with $\sigma/2\ge32$. The original blind one-or-two-prime samplers retain their inverse-polynomial proposal bounds, including the final progression modulo $C$. All $m+1$ samplers run to completion with polynomial total mean work. [Target sampler and guards](original-seed-square-anchor-source.md#2-short-square-values-and-jets-without-an-anchor-constraint)

The least even degree satisfying $Q^d\ge N^2 C^{2\sigma}$ has $d=2n/\log_2 Q+O(m+1)=\Theta(\sqrt n)$. Thus $d\gg m$, $S_{\max}^2\le b^d$ and $96b^{4m-2}\le b^{d-1}$ eventually. These inequalities supply the normalized jet bounds and positive carry degrees. The $2m$ carry updates each add $O((d+m)\log V+\log S_{\max}+\log d)$ bits to the coefficient length. The anchor CRTs and Hermite compression have polynomial written size. The final height satisfies $\log\lVert f_+\rVert_1=O(B+m\log V+m\log m+\log d)=O(\sqrt n)$. In particular the degree and written atom list have polynomial size, and source preparation, square-kernel decision and block arithmetic have polynomial expected bit cost. Guard failures among the finite exceptional sizes use the original trial-division fallback. This initial square test uses no later norm-factorization probes. [Anchor interpolation and height](original-seed-square-anchor-source.md#4-positivity-ideal-certificates-and-legal-original-readout)

**Does the enlarged helper span contain the anchor?** Write $r_2=\dim_{\mathbb F_2}\mathrm{Cl}(\mathcal O_F)[2]$. The source places all $m+1$ characters in the everywhere-unramified Kummer group of dimension $r_2$. If the helper classes attain rank $r_2$, the anchor lies in their span. The inequality $m\ge r_2$ alone permits all helpers in a hyperplane and the anchor outside it. No distribution of independent uniform class labels enters the argument. The remaining arithmetic estimate for the enlarged source is a lower bound on its actual $\Delta_N$. Polynomial trial cost and $m\le n^{1/4}$ would give quasipolynomial expected factorization work if $\Delta_N^{-1}\le\exp((\log n)^{O(1)})$ for every sufficiently large fixed semiprime. The source does not yet give this bound.
