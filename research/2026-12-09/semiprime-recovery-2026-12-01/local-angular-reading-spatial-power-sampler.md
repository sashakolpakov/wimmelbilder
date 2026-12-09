# Exact spatial power sampling from a local angular reading

Let \(N\ge3\) be an integer, put \(H=\lceil\sqrt N\rceil\), and let \(V\ge1\) be rational. We construct an exact sampler for a spatial evaluation label with probability proportional to the squared absolute value of an existing local reading on a public finite grid. This does not sample Fourier indices or factors; no useful factor information is asserted.

The completed [primitive-reading proof](/Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-angular-readings-and-the-factor-coefficient.md) supplies certified absolute \(2^{-b}\) evaluation, in bit work polynomial in numerical \(V\), \(b,\log N\), and written parameter lengths, of
\[
 I_V(z)=\mathbb E_{Y\sim\operatorname{Exp}(H/V)}P_H(Y\bmod1,z),
\]
\[
 P_H(u,z)=\sum_{h\ge1}A(h/H)e(hz+N\lfloor hu\rfloor/h)
                    \mathbf1_{(h,\lfloor hu\rfloor)=1},
\quad A(x)=xW(x),\quad e(t)=e^{2\pi it},
\]
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+x^{-1})}.
\]
Only the center-zero reading is used, with numerator \(N\).

## Effective constants

For \(a\in\{1,3/2,7/2\}\), let \(K_a=6\,2^{2a+4}(2a+3)!\), and put
\[
 B_0=2^{20},\quad A_0=1+B_0 2^{12}K_{3/2},\quad
 E_0=1+2^{15}K_1+B_0 2^{14}K_{7/2},\quad c_*=(288\cdot3^{20})^{-1}.
                                                        \tag{1}
\]
The decidable public guard for the sampler is
\[
                       H\ge(4E_0/c_*)^2V^8.             \tag{2}
\]
All constants are explicit integers or rationals. No claim is needed on inputs failing this guard. Fixed \(V=1\) passes for all sufficiently large \(N\), with the threshold given by (2). Every envelope \(V=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), also eventually passes.

## Progression estimate

Define the weighted variation norm
\[
 \mathcal T(F)=\sum_{j\in\mathbb Z}(1+2^{-j/2}+2^{3j/2})
 \left(\sup_{[2^j,2^{j+1}]}|F|+\int_{2^j}^{2^{j+1}}|F'|\right).
\]
For integers \(d\ge1,r\ne0\) and real \(z\),
\[
 \left|\sum_{\substack{h\ge1\\d\mid h}}F(h/H)e(hz+rN/h)\right|
 \le B_0\sqrt H(\sqrt{|r|}+1)\mathcal T(F).             \tag{3}
\]
We use the classical second-derivative bound for a phase with second derivative of constant sign and absolute value between \(\lambda\) and \(8\lambda\): its sum on \(L\) consecutive integers is bounded by an effective absolute multiple of \(L\sqrt\lambda+\lambda^{-1/2}\). See [Elkies, *Exponential sums III*, statement II and proof, PDF pages 1–2](https://people.math.harvard.edu/~elkies/M259.02/vdc.pdf).

The constant can be made explicit as follows. A monotone first derivative staying between an integer plus \(\delta\) and the next integer minus \(\delta\) gives a bound \(4/\delta\), by summation by parts with \(1/(1-e(t))=1/2+(i/2)\cot(\pi t)\). If \(\lambda<1/256\), remove neighborhoods where the derivative is within \(\sqrt\lambda\) of an integer. There are at most \(8\lambda(L+1)+4\) relevant portions. Each removed portion has length at most \(2/\sqrt\lambda\); apply the first-derivative bound on the complementary portions. Counting endpoints gives the second-derivative bound with constant below \(2^{12}\). For larger \(\lambda\) the trivial bound suffices. Negative second derivative is handled by conjugation.

On a partial block \(Y\le h\le2Y\), write \(h=dt\). The phase has \(|f''(t)|=2|r|N/(dt^3)\), varying by at most a factor eight. For \(d\le2Y\), the resulting bound is
\[
 O\left(\sqrt{|r|N/Y}+Y^{3/2}/(d\sqrt{|r|N})+1\right).
\]
If \(d>2Y\) there is at most one term. Since \(1/4\le N/H^2\le1\), partial summation with \(Y=H2^j\) proves (3); \(B_0=2^{20}\) covers the stated constants, rescaling, and integer endpoints.

## All wraps and effective weight bounds

Put \(k_l(x)=(1-e^{-1/(Vx)})e^{-l/(Vx)}\) and \(F_l(x)=A(x)k_l(x)\). The exact expansion is
\[
 I_V(z)=T_0(z)+\sum_{l\ge1}\sum_{(h,l)=1}F_l(h/H)e(hz+lN/h),
\quad T_0(z)=A(1/H)(1-e^{-H/V})e(z).                   \tag{4}
\]
The unwrapped numerator \(l=\lfloor hY\rfloor\) has probability \(k_l(h/H)\). At \(l=0\), only \(h=1\) passes the primitive gate. All \(l\ge h\) are retained: wrapping changes neither gate nor phase. The complete \(h=1\) coefficient is \(A(1/H)\).

Writing \(\Psi(t)=(1+t)e^{-2\sqrt t}\), the explicit bounds are
\[
 \mathcal T(F_l)\le2^{11}V^{-1}\Psi(l/V),\qquad
 \mathcal T(F_lF_m)\le2^{14}V^{-2}\Psi((l+m)/V).         \tag{5}
\]
To check the constants, averaging on each dyadic interval gives
\[
 \mathcal T(F)\le4\int_0^\infty(1+x^{-1/2}+x^{3/2})(|F|/x+|F'|)dx.
\]
Use \(1-e^{-u}\le u\), \(3<\pi<4\), and differentiate \(A\). For \(t=l/V\), this is at most
\[
 512V^{-1}(1+t)\int_0^\infty(x^{-3}+x^2)e^{-\pi(x+x^{-1})-t/x}dx;
\]
for \(t=(l+m)/V\), the product bound is at most
\[
 2040V^{-2}(1+t)\int_0^\infty(x^{-4}+x^3)e^{-2\pi(x+x^{-1})-t/x}dx.
\]
For example, \(|A'|\le6(x^{-3/2}+x^{-1/2}+x^{1/2}+x^{3/2})e^{-\pi(x+x^{-1})}\) suffices. Extract \(e^{-2\sqrt t}\), leaving \(e^{-x-x^{-1}}\). The remaining integrals are at most \(1!+2!=3\) and \(2!+3!=8\), by substitution \(u=1/x\) for the negative powers. This proves (5).

We also have the effective sum bound
\[
 \sum_{n\ge1}n^a\Psi(n/V)\le K_aV^{a+1},
                 \qquad a=1,3/2,7/2.                  \tag{6}
\]
Group \(n\) by \(j\le\sqrt{n/V}<j+1\). The group has at most \(3V(j+1)\) members and contributes at most \(6V^{a+1}(j+1)^{2a+3}e^{-2j}\). For the integer \(b=2a+3\), use \((j+1)^b\le b!\binom{j+b}{b}\) and \(e^{-2}<1/2\), then sum the binomial series. This gives the constants in (1). All numerator and variation sums used below converge absolutely.

## Supremum and squared norm

Insert the exact identity \(\mathbf1_{(h,l)=1}=\sum_{d\mid(h,l)}\mu(d)\) in (4). This is a proof identity, not a new row-selection operation. Equations (3), (5), (6), \(\tau(l)\le l\), and \(\sqrt l+1\le2\sqrt l\) give
\[
 \sup_z|I_V(z)|\le1+\frac{B_0 2^{12}\sqrt H}{V}
                   \sum_{l\ge1}l^{3/2}\Psi(l/V)
                   \le A_0V^2\sqrt H.                 \tag{7}
\]
Here \(|T_0|\le1\) and \(V^{3/2}\le V^2\).

Parseval first identifies equal row indices. Its diagonal numerator terms \(l=m\) satisfy
\[
 \sum_{(h,l)=1}F_l(h/H)^2
 =H\frac{\varphi(l)}l\int_0^\infty F_l(x)^2dx
                      +O(\tau(l)\mathcal T(F_l^2)).    \tag{8}
\]
The error constant is at most one: summing \(G(dh/H)\) differs from \((H/d)\int G\) by at most \(\int|G'|\), as follows by integrating on successive cells; apply this to each \(d\mid l\). The total diagonal error is at most \(2^{15}K_1\), using \(\Psi(2l/V)\le2\Psi(l/V)\).

Off the diagonal the gate is \((h,lm)=1\) and the reciprocal phase is \((l-m)N/h\). Equations (3) and (5) bound the entire off-diagonal contribution by
\[
 \frac{B_0 2^{14}\sqrt H}{V^2}
 \sum_{l\ne m}\tau(lm)(\sqrt{|l-m|}+1)\Psi((l+m)/V).
\]
For \(s=l+m\),
\[
 \sum_{l=1}^{s-1}l(s-l)(\sqrt{|2l-s|}+1)\le s^{7/2}.
\]
Thus \(\tau(lm)\le lm\) and (6) bound this error by \(B_0 2^{14}K_{7/2}\sqrt H V^{5/2}\). The correction \(T_0\) changes only the squared coefficient at \(h=1\), by at most \(A(1/H)^2\le1\). Consequently
\[
 \left|\|I_V\|_2^2-Hc(V)\right|\le E_0V^3\sqrt H,
 \quad c(V)=\sum_{l\ge1}\frac{\varphi(l)}l\int_0^\infty F_l(x)^2dx.
                                                        \tag{9}
\]
All rearrangements can first be made finite, then justified by (5)–(6). No independence between numerator phases is assumed.

For the upper bound, \(\sum_{l\ge1}k_l(x)^2\le1-e^{-1/(Vx)}\le1/(Vx)\), so
\[
 c(V)\le V^{-1}\int_0^\infty xW(x)^2dx\le5/V,
\]
using the majorant \((1+2x+x^2)e^{-x}\). For an explicit lower bound, take \(1\le x\le2\), \(1\le l\le U=\lfloor V\rfloor\). There
\[
 A(x)\ge2\,3^{-10},\quad 1-e^{-1/(Vx)}\ge1/(4V),
 \quad e^{-l/(Vx)}\ge1/3,
\]
so \(F_l(x)^2\ge3^{-20}/(36V^2)\). Moreover
\[
 \sum_{l\le U}\varphi(l)/l
 \ge U\left(1-\sum_{p\text{ prime}}p^{-2}\right)\ge U/4\ge V/8.
\]
Use \(\prod_{p\mid l}(1-1/p)\ge1-\sum_{p\mid l}1/p\) for the first inequality, and \(\sum_{n\ge2}n^{-2}\le1/4+\int_2^\infty t^{-2}dt=3/4\) for the second. Thus
\[
                         c_*/V\le c(V)\le5/V.          \tag{10}
\]

## The public grid and its normalization

Choose the least integer \(L\ge1\) with \(2^L\ge128HV/c_*\), put \(T=\lceil HL\rceil\), and let \(M\) be the least power of two strictly exceeding \(\max(N^2,2T)\). These are exact rational comparisons; the parameters have \(O(\log N+\operatorname{bits}(V))\) bits, with fixed constants from (1).

Let \(I^{(T)}\) retain only rows \(h\le T\). Each spatial coefficient of \(I_V\) has magnitude at most \(A(h/H)\). The elementary inequality \(A(x)\le2e^{-x}\) for all \(x>0\) gives
\[
 \|I_V\|_\infty,\|I^{(T)}\|_\infty\le2H,\qquad
 \|I_V-I^{(T)}\|_\infty\le4H2^{-L}.                   \tag{11}
\]
The squared truncated polynomial has frequencies of magnitude at most \(T\), so its uniform average on \(j/M\) equals its circle integral exactly. Applying (11) to both averages gives
\[
 \left|\frac1M\sum_{j=0}^{M-1}|I_V(j/M)|^2-\|I_V\|_2^2\right|
       \le32H^2 2^{-L}\le c_*H/(4V).                  \tag{12}
\]
Under guard (2), (9)–(12) imply the explicit positive bound
\[
             Z_M:=M^{-1}\sum_j|I_V(j/M)|^2\ge c_*H/(2V).
                                                        \tag{13}
\]
No grid enumeration is used by the sampler.

## Exact rejection and all failed work

Set the rational envelope \(R=2A_0^2V^4H\). In one proposal, draw \(j\) uniformly from \(0,\ldots,M-1\), using exactly \(\log_2 M\) fair bits, and accept with probability
\[
                         p_j=|I_V(j/M)|^2/R.            \tag{14}
\]
Equation (7) ensures \(0\le p_j\le1/2\). Exact knowledge of this real probability is not assumed.

To implement (14), draw an independent uniform real \(U\in[0,1]\) through successive fair binary digits. At stage \(b\ge1\), its prefix gives an interval of length \(2^{-b}\). Evaluate \(I_V(j/M)\) to absolute error \(2^{-b-5}\), and form a rational enclosure of \(p_j\) of length at most \(2^{-b-2}\). This follows from \(R\ge1\), \(|I_V|\le\sqrt R\), and
\[
 \bigl||\widetilde I|^2-|I_V|^2\bigr|/R
       \le3|\widetilde I-I_V|+|\widetilde I-I_V|^2.
\]
Intersect the enclosure with \([0,1]\). When it is disjoint from the \(U\)-interval, accept if the \(U\)-interval is below it and reject if above it; otherwise refine. The undecided event at stage \(b\) has probability at most \(3\cdot2^{-b}\), uniformly in \(j\), since it confines \(U\) to an interval of that length about \(p_j\). Equality \(U=p_j\) is a null event, also when \(p_j=0\). Thus the comparison terminates almost surely and gives exactly probability (14).

At stage \(b\), the evaluator and rational calculations cost polynomial work in \(V,\log N,\operatorname{bits}(V),b\). The grid labels have the bounded written length established above. Summing these costs against the exponentially decreasing undecided probabilities proves a polynomial expected cost per proposal, including every refinement. The exact sampler has almost-sure finite randomness and polynomial expected bit cost; it has no fixed worst-case coin bound.

By (13), one proposal accepts with probability
\[
                   \alpha=Z_M/R\ge c_*/(4A_0^2V^5).   \tag{15}
\]
Repeat with fresh independent coins until acceptance. The output law is exactly
\[
 \Pr\{\text{output }j/M\}
       =\frac{|I_V(j/M)|^2}{\sum_{t=0}^{M-1}|I_V(t/M)|^2}. \tag{16}
\]
The expected number of proposals is at most \(4A_0^2V^5/c_*\). A proposal's cost can be correlated with its outcome: this causes no missing charge. The event of reaching proposal \(i\) depends only on earlier proposals, hence is independent of the fresh cost of proposal \(i\). Summing expected costs gives expected proposal cost divided by \(\alpha\). Every rejected proposal is included.

Therefore (16) is sampled in expected bit work polynomial in \(V,\log N,\operatorname{bits}(V)\) on the explicit domain (2). For \(V=1\), this is polynomial in \(\log N\) beyond the stated finite threshold. Numerical quarter-sized \(V\) with polynomial written length gives expected \(\exp(O(Q_N))\) work.

## Scope and completed inputs

This is a positive spatial-label sampling operation for one already acquired local reading. It needs no factorization of \(N\), no hidden Fourier-index sample, no infinite-uniform multiplier, and no enumeration of the spatial grid. It does not establish a retained divisor coefficient, factor recovery, or approximation to the spatial power law of the unknown uniform-angular mean. The rejection proof uses an effective envelope and a finite-grid normalization bound, not a variance heuristic.

Completed input bindings:

- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/primitive-angular-readings-and-the-factor-coefficient.md`: 9,525 bytes; SHA-256 `47fe1504ec4a7a26e4957442bc2a98ce06594b3dfc4f7615ebcd883dda84a2c0`. This is the actual reading and arbitrary-precision bit-cost interface.
- `/Users/sasha/rumor/semiprime-recovery-2026-12-01/integer-quotient-phases-and-optimal-signed-filter.md`: 7,389 bytes; SHA-256 `c9bf182e994374437da9437f055bd9cd92e7f607a1a5840ec46d8ef1204229d5`. This gives the completed reciprocal-phase evaluator and weighted-sum provenance.
- Elkies's cited statement II and proof on PDF pages 1–2 provide the classical derivative estimate. Its application, effective variation constants, finite-grid bound, and exact rejection invoice are specified above. No new classical exponential-sum theorem is claimed.

This is an ordinary mathematical proof. No source or factoring instance, numerical experiment, compiler, or formal build was run to establish it.
