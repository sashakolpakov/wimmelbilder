# A triangular coordinate for two common-quantile divisor-gap sites

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be composite and coprime to 6, let \(p\) be its least prime, and put \(q=n/p,\ s=(p-1)/2\). At the address \(n-1\) on moduli \(n,3n\), the neighboring divisor intervals are \([q,n)\) and \([3q,n)\). One common uniform \(U\in[0,1)\) produces \(X_a=aq+\lfloor(n-aq)U\rfloor\) for \(a=1,3\). We give an exact joint representation of the integer sites, before making any modular observation. It improves the rare-factorization sampling bound on unbalanced inputs, and supplies an unbiased estimate for a stated family of cell probabilities at moduli of order \(\sqrt n\). [Earlier exact modular sampler](https://github.com/sashakolpakov/wimmelbilder/blob/ef7d6318720ca8a8f4f94c015180099ab97dd62e/research/2026-12-12-152125-901435Z-hourly-ab2df0cdd051/exact-residues-of-two-divisor-gap-sites-at-a-common-quantile.md).

## The integer joint law

Write \(D=X_3-X_1\) and \(W=X_1+sD-n\). Take independent \(I\) uniform in \(\{0,\ldots,s-2\}\) and \(B\) uniform in \(\{0,\ldots,s-1\}\). The exact construction is
\[
 W=I-B,\qquad
 D\mid W\ \sim\
 \begin{cases}
  \mathrm{Unif}\{1,\ldots,2q\},& W\ge0,\\
  \mathrm{Unif}\{0,\ldots,2q-1\},& W<0,
 \end{cases}
 \qquad X_1=n+W-sD,\quad X_3=X_1+D.                         \tag{1}
\]
In particular every interior difference \(1\le d<2q\) has mass \(1/(2q)\) and conditioning on such a difference preserves the complete law of \(W\). The parallel prime-pivot analysis also gives the triangular marginal of \(W\), and the separate difference analysis identifies the equal interior masses. Formula (1) specifies their dependence at both endpoints.

To prove it, write \(U=(J+(k+v)/(2s))/q\) with independent uniform \(0\le J<q,\ 0\le k<2s\) integral and \(0\le v<1\) real. Substitution gives
\[
 D=2(q-J)+d,\qquad W=k+sd,\qquad
 d=\left\lfloor\frac{(s-1)v-k}{s}\right\rfloor .
\]
Let \(I=\lfloor(s-1)v\rfloor\). For each fixed \(I\), \(W\) is the unique integer congruent to \(k\bmod s\) in \([I-s+1,I]\). Thus \(B=I-W\) is uniform on its \(s\) values independently of \(I\). The two equally likely lifts of \(k\bmod s\) change \(d\) by one. Their \(d\)'s are \(0,-1\) when \(W\ge0\), and \(-1,-2\) when \(W<0\). Combining either fair pair with the independent \(q-J\) gives precisely (1).

If \(m\mid 2q\), the residue \(D\bmod m\) is uniform and independent of the whole \(W\). In particular for a prime \(m>\sqrt n\), multiplying the native input by \(m\) keeps the least prime \(p\) and replaces \(q\) by \(mq\). The padded modular law then consists of an independent uniform \(D\bmod m\), the original triangular \(W\bmod m\), and the specified shear (1), with \(n\) there replaced by \(nm\). This describes a factor-dependent law; by itself it does not acquire the hidden shear.

## Quantitative full-pair sampling

Let \(\pi\) be the joint residue table modulo any \(m\ge1\). The map in (1) from \((W,D)\) to \((X_1,X_3)\) is an affine bijection modulo \(m\), also for even \(m\). A uniform interval of integer length \(a\) has residue masses differing from \(1/m\) by at most \(1/a\). Write the two interval marginals in \(I-B\) as uniform mass plus zero-sum errors. In their cyclic convolution the linear error terms vanish. Each of the \(m\) summands of the remaining convolution has magnitude at most \(1/(s(s-1))\). Hence with \(E=m^2/[s(s-1)]\),
\[
 |m\Pr(W\equiv w)-1|\le E,\qquad
 |m^2\pi(c_1,c_3)-1|\le E+(1+E)\frac{m}{2q}.               \tag{2}
\]
The second inequality follows pointwise from the length-\(2q\) conditional intervals in (1), including when several signed values of \(W\) share a residue. At a padded modulus satisfying \(m\mid2q\), the last error term disappears.

Suppose public bounds \(P_0\le p,\ Q_0\le q\) are available and \(P_0\ge5\). Put \(E_0=4m^2/((P_0-1)(P_0-3))\) and \(\eta=E_0+(1+E_0)m/(2Q_0)\). When \(\eta\le1\), propose the residue pair uniformly and accept with probability \(m^2\pi/2\). Each coin differs from \(1/2\) by at most \(\eta/2\). Only a uniform ticket in that public interval requires acquisition of the least prime. A verified factorization then permits the exact clipped progression formula in the earlier sampler, tested against the same retained ticket. Rational endpoints allow the gate to be implemented exactly. Acceptance per proposal is \(1/2\), since the true table sums to one. For complete factorization cost \(F(n)\), the expected work is
\[
              O((1+\eta F(n))\operatorname{poly}(\log(2nm))).           \tag{3}
\]
In particular this is polynomial when \(m=O(P_0/\sqrt{F(n)})\) and \(m=O(Q_0/F(n))\), with the guard \(\eta\le1\). On sufficiently unbalanced native inputs this improves the earlier factor \(m/P_0\) in the coin error to order \((m/P_0)^2\). In the absence of supplied bounds the earlier unconditional \(O((1+m)\operatorname{poly}(\log(2nm)))\) algorithm still applies. A rigorous verified full-factorization algorithm has \(F(n)=\exp((1+o(1))\sqrt{\log n\log\log n})\). [Lenstra and Pomerance](https://doi.org/10.1090/S0894-0347-1992-1137100-0).

There is an exact repair without full factorization under the arithmetic promise \(2m\mid p-1\) or \(2m\mid p-3\). Then one of the two interval lengths in \(W\) is divisible by \(m\), and \(W\bmod m\) is exactly uniform. The proposal coin differs from \(1/2\) by at most \(m/(4q)\). Open a public interval of radius \(m/(4\lfloor\sqrt n\rfloor)\) about \(1/2\). On opening, scan integers congruent to 1 or 3 modulo \(2m\), in increasing order starting at 2, for divisibility into \(n\). By the promise the first divisor found is \(p\), after \(O(1+p/m)\) tests. Use it to decide the same coin. Since \(m\le p\le\sqrt n\), the mean number of trial divisions is \(O(1)\), even though an individual scan can be long. This gives polynomial expected bit work under the stated promise for any binary \(m\). The method covers native ratios \(p/m\) of subpower size; when the ratio is bounded, searching those progressions alone already finds \(p\) in a bounded number of tests.

At an unrestricted critical modulus the uniform table can genuinely differ. Its nontrivial Fourier mode on \(W=X_1+s(X_3-X_1)-n\) has zero mean for a uniform residue pair. Under (1), for \(m>1\) its magnitude is
\[
 \frac{|\sin(\pi(s-1)/m)\sin(\pi s/m)|}
      {s(s-1)\sin^2(\pi/m)} .
\]
When \(p\to\infty\) and \(m/p\to1\) this tends to \(4/\pi^2\), so total variation from a uniform pair is at least \(2/\pi^2-o(1)\), independently of \(q/p\). This comparison uses the actual \(s\) to name the Fourier mode. The estimate (3) does not give a general critical-modulus algorithm at the all-input quarter-time target.

## An addressed panel at the critical scale

Suppose \(n=pq\) with \(p\le q\le2p\), and choose a written integer \(\sqrt{2n}<m\le2\sqrt n\). Then \(p<m\) and \(q<m\le2q\). For \(0\le w\le s-2\), consider the diagonal cell with both entries \(c=[n+w]_m\). Here \(D\equiv0\) and \(W\equiv w\bmod m\). The latter uniquely specifies \(W=w\) in its support, and \(D=m\) is the only allowed multiple of \(m\) in its conditional interval. Thus
\[
                n\pi(c,c)=\frac{p}{p-1}
                     \left(1-\frac{2w}{p-3}\right).                  \tag{4}
\]
At \(w=0\), the unnormalized probability is \(1/(n-q)\), exactly the probability that a uniform integer of \([q,n)\) is \(n-1\).

An unbiased estimate of (4) over the whole panel uses just two independent random variables. Let \(G\) count the number of ambient uniform proposals \(x\in[0,n)\) through the first \(x\ge q\). Separately draw \(x'\) uniformly from \([3q,n)\) by rejection and set \(H=\mathbf1\{x'<4q\}\). Neither algorithm requires \(q\): for \(a=1,3,4\) reject zero in a test of \(x\ge aq\); at positive \(x\) the test succeeds exactly when no \(u\mid n\) lies in \(2\le u\le\lfloor(an-1)/x\rfloor\). Clip the scan at \(n\). The harmonic sum bounds the mean number of divisions per ambient proposal by \(O(\log n)\), and the two needed acceptance probabilities are at least \(2/5\). The final test on the already accepted \(x'\) has the same order of expected work by conditioning on an event of probability at least \(2/5\).

Set \(\alpha=1-1/p,\ b=1/(p-3)\). Then \(G\) is geometric on positive integers with success probability \(\alpha\), and \(H\) is Bernoulli with mean \(b\). The single sampled affine function \(G(1-2wH)\) gives unbiased values simultaneously at every admissible \(w\). Its variance there is
\[
 \frac{1-\alpha}{\alpha^2}(1-2wb)^2+
 \frac{2-\alpha}{\alpha^2}4w^2 b(1-b)
 =O((1+w^2)/p).
\]
Consequently the normalized cell estimator has bounded variance uniformly through \(w=O(\sqrt p)\) within the stated range. It can take negative values. The factor-dependent correction at a nonzero \(w\) is supported by the rare \(H\)-branch in this estimator; measuring that correction to constant relative error costs order \(p\) independent draws, even when the whole mean has small variance.

## Finite controls

A registered integer check compared (1) directly with all constant-rank intervals on 15 native composites. All 22,564 integer masses and 7,950 modular cell bounds matched; ordinary floating evaluation of the indicated harmonic at \(m=p=101,1009\) gave 0.42149 and 0.40689. A separately registered check compared 302 centered-cell formulas and variances, 548 arithmetic-promise cell bounds, 989 padded product cells and 4,356 ambient acceptance decisions. These exact finite controls use known native factors for grading. They do not execute the factorization backend in (3).

## Coverage of polynomially specified row frames

Here \(X\) is a size parameter. Range over ordered-by-size prime pairs \(X\le p\le q\le2X\) and set \(n=pq\). Fix a public prime \(m>2X\) for the band and pad to \(nm\). In coordinates \((D,X_1)\bmod m\), the uniform \(D\) and independent triangular \(W\) from (1) imply that a nonzero Fourier frequency \((u,v)\) can occur only if \(u=sv\bmod m\). Let a reported rectangle be specified in affine coordinates whose invertible matrix is \(B\), using the convention \((u,v)=rB\) for its Fourier index \(r\). Offsets and rectangle endpoints can be arbitrary. For any nonzero \(r\) with \(v\ne0\) on the true line, testing the integer \(2[u/v]_m+1\) reveals \(p\), since \(s=(p-1)/2<m\).

Suppose each of the four entries of \(B(z)\) is a polynomial of degree at most \(d\) over \(\mathbb F_m\), where \(z=[n]_m\). Its coefficients must be fixed independently of the particular native prime pair. Require invertibility wherever the frame is used. For fixed nonzero \(r\), write \(rB(z)=(u(z),v(z))\). A polynomial \(2u(z)-(p-1)v(z)\) can vanish identically for at most one band prime \(p\). Indeed, two such \(p\)'s force both polynomials to vanish identically, contrary to invertibility at a used input. For every other \(p\), this polynomial has at most \(d\) roots. Multiplication by \(p\) permutes \(\mathbb F_m\), and the band has length less than \(m\). Consequently there are at most \(d\) possible \(q\)'s for that \(p\). If the band contains \(J\) primes, at most \((d+1)J\) of its \(J(J+1)/2\) prime pairs hit the line for this \(r,B\).

For \(H\ge1\), take the centered nonzero frequency indices with \(\max(1,|r_1|)\max(1,|r_2|)\le H\). There are \(O(H\log(2H))\) such indices by the harmonic sum, including axes. For a menu of \(K\) prewritten frames the fraction of prime pairs with any hit is therefore
\[
  O\!\left(\frac{K(d+1)H\log(2H)}{J}\right)
     =O\!\left(\frac{K(d+1)H\log(2H)\log X}{X}\right),               \tag{5}
\]
using the prime number theorem on \([X,2X]\). An arbitrary input-dependent selector may choose the frame, including choosing a polynomial piece using other public residues. Count every available piece in the menu. For several public primes fixed on the band, sum the first bound in (5) over the primes using their respective menu sizes, degrees and cutoffs. Independence across their residues is unnecessary.

To relate this count to the observation, an interval's normalized Fourier coefficient is at most \(1/\max(1,|r_i|)\) at a centered coordinate, by the finite geometric series. If the true line has no nonzero index in the checked cross, its contribution for a rectangle is \(O(\log^2(2m)/H)\). Indeed, bin coordinates by sign and dyadic magnitude with zero separate. A surviving box has dyadic width product exceeding \(H/4\), giving its coefficient size \(O(1/(w_1w_2))\). Partition it into \(O(1+w_1w_2/H)\) boxes whose integer side lengths have product at most \(H\), by choosing dyadic side lengths up to the original widths. A subbox contains at most one point of the line, since a difference of two such points would yield a checked index. Taking width one on each zero axis includes the degenerate boxes. Summing proves the estimate. For a written disjoint union, sum the rectangle errors. Thus at a subpower number of pieces, public primes and inverse-bias scale, with \(\log m=O(\operatorname{polylog}X)\) and subpower degree, these particular rules miss the short frequencies on a fraction \(1-X^{-1+o(1)}\) or greater. The count has no corresponding assertion for unrestricted arithmetic functions of the entire input or for unlisted input-dependent moduli.

A third registered control tested five degree-zero, one or two determinant-one frames at two public primes for each band, using \(H=4,8\). At \(X=4096,\ H=8\), the union contained 1,957 of 107,880 prime pairs; the public selector using \(n\bmod5\) and \(n\bmod4\) contained 263. Across all bands and heights, 2,400 direct candidate extractions agreed with independent line-membership tests. The counts measure short-frequency hits. A hit alone does not specify the bias of any given rectangle.
