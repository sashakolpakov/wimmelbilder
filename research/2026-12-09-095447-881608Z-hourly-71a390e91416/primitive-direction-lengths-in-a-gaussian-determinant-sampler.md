# Primitive direction lengths in a Gaussian determinant sampler

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed known \(R\). Put \(H=n^{1/4}\) and \(L=\lceil\log_2(n+1)\rceil\). For a nonzero integer vector \(v\) write
\[
      P(v)=\frac{|v|}{\gcd(|v_1|,|v_2|)} .
\]
This is the Euclidean length of the primitive vector on its ray. Give a pair \((v,w)\in(\mathbb Z^2)^2\) mark \(P(v)\) when both vectors are nonzero and mark one on the two physical axes \(v=0\) or \(w=0\). Multiply the Gaussian weight below by this mark. There is an exact sampler, in expected \(\operatorname{poly}_R(L)\) bit operations without supplied factors, for either constraint
\[
             n\mid\det(Tv,w), \qquad\text{or}\qquad \det(Tv,w)=0 .
\]
The chance of observing **complementary proper gcds** is \(\asymp_R 1/\lambda\), where \(\lambda\) is the shortest prime-lattice length defined below. The original unmarked laws give this event probability \(\asymp_R 1/\lambda^2\). Removing either one of the two axes also permits exact sampling at the stated cost. The cost and probability claims concern the laws with at least one full axis available. [Unmarked determinant sampler and the effect of deleting both axes](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

## Lattice geometry and finding a short direction

Use \(M=4\lceil\sqrt n/4\rceil\), \(\ell(v)=v_1+Mv_2\), and
\[
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\quad
 B_0=I+T^{\mathsf T}T/n,\quad B=B_0/\sqrt{\det B_0},\quad
 W_h(v)=\exp(-\pi v^{\mathsf T}Bv/h^2).
\]
The raw weight is \(W_H(v)W_H(w)\) times the mark. Since \(T^2=nI\) and \(\|T\|\le C\sqrt n\), both singular values of \(T\) are \(\asymp\sqrt n\), and \(B\) and \(B^{-1}\) are uniformly bounded. Write \(\Lambda_d=\{v:d\mid\ell(v)\}\), \(E_d(h)=\sum_{\Lambda_d}W_h(v)\). The index of \(\Lambda_d\) is \(d\), and \(\Lambda_n=T\mathbb Z^2\) by inclusion and index. The identity \(\det(Tv,w)=nv_2w_2-\ell(v)\ell(w)\) divides the modular event into two disjoint parts. Either at least one endpoint lies in \(\Lambda_n\), or the gcds of \(\ell(v),\ell(w)\) with \(n\) are \(p,q\) in one of the two orders. The latter event supplies a factor from the output by a gcd.

For \(r=p,q\) let \(\lambda_r=\min_{0\ne v\in\Lambda_r}|v|\) and \(\lambda=\min_r\lambda_r\). Gauss reduction gives \(\lambda_r^2\le2r\), while \(\Lambda_n\) has minimum length \(\gg\sqrt n\). For the geometric estimates assume \(n\) exceeds a fixed effective bound depending on \(R\). For a shortest \(v_0\) attaining \(\lambda\), say in \(\Lambda_r\), \(\gcd(\ell(v_0),n)=r\). Also \(v_0\) is primitive in \(\mathbb Z^2\), since its coordinate gcd is less than \(r\) and can be divided out within \(\Lambda_r\). Write \(s=n/r\). The vector \(w_0=Tv_0/r\) is integral by the formula for \(T\), has length \(\asymp_R\lambda\), and satisfies \(\ell(w_0)=s(v_0)_2\). A shortest \(v_0\) cannot be horizontal since its length is less than \(r\). Thus \(0<|(v_0)_2|<r\), giving the complementary label \(s\). In particular both \(\lambda_p,\lambda_q\asymp_R\lambda\).

For dyadic \(D\ge1\) up to \(C_RH\), one can find a factor whenever \(\lambda<2D\) in \(O_R((1+D)\operatorname{poly}(L))\) bit operations. For each integer row \(|y|<2D\), search for proper prime contacts of \(My+x\) across \(|x|<2D\). Each row needs \(O_R(1)\) tiles of radius \(\lfloor H/(32\sqrt R)\rfloor\). The translated linear approximate-divisor algorithm lists all roots in such a tile at polynomial bit cost, for either prime and an arbitrary multiplier of that prime. The tile center can be reduced modulo \(n\), so the argument also applies across zero. Test candidate gcds and discard \(1,n\). If the bin contains the true shortest length, at least one test splits \(n\). Once split, both exact squared shortest lengths follow by Gauss reduction. Doubling this search on its own gives an \(O_R((1+\lambda)\operatorname{poly}(L))\) deterministic factoring bound for the given input. [Translated monic lattice and its tile-width bound](translated-progressions-of-reflected-binomial-product-failures.md)

## A positive proposal for the marked endpoint

Given \(r\), the following bounded proposal, including its possible rejection, outputs each \(v\in\Lambda_r\setminus\{0\}\) with probability
\[
                      \frac{P(v)W_H(v)}{A},\qquad A\asymp_R H.          \tag{1}
\]
In particular it supplies the marked row without computing a theta series weighted by a coordinate gcd. Take a Euclidean reduced basis \(e,f\), with \(|e|=\lambda_r\), \(|\mu|=|\langle f,e\rangle|/|e|^2\le1/2\), and perpendicular spacing \(\Delta=r/\lambda_r\). The same coordinate-gcd argument makes \(e\) primitive. Set \(K=\max(1,\lceil H/\lambda_r\rceil)\), so \(K\lambda_r\asymp_R H\) and \(\Delta/H\gg_R K\). On the integers use
\[
         h_K(m)=2^{-\lfloor |m|/K\rfloor},\qquad \sum_m h_K(m)=4K-1 .
\]
It is sampled exactly by a choice of the central block or a geometric block followed by a uniform site. Choose each of the following two branches with probability \(1/2\).

* On the central line draw \(m\) from \(h_K/(4K-1)\) and put \(v=me\), rejecting \(m=0\). For \(m\ne0\), \(P(v)=\lambda_r\), and \(P(v)W_H(v)/H\le C_R h_K(m)/K\).
* Off the central line draw \(j\ne0\) with probability \(2^{-|j|-1}\) and an independent \(m\) from the same block law. Put \(v=(m-\operatorname{round}(\mu j))e+jf\), using a fixed tie rule. This parameterizes each remaining site once. With \(\delta=\mu j-\operatorname{round}(\mu j)\), its squared length is \(\lambda_r^2(m+\delta)^2+j^2\Delta^2\). Using \(P(v)\le|v|\) and absorbing \(|v|/H\) into half the Gaussian exponent gives
  \[
    \frac{P(v)W_H(v)}H
        \le C_R e^{-c_R((m+\delta)^2/K^2+j^2K^2)}
        \le C'_R K^{-1}2^{-|j|}h_K(m).
  \]
  For the last bound use \(|\delta|\le1/2\), \(K\ge1\), and \(|j|\ge1\). Part of the transverse exponential bounds \(K^{-1}\) and the remainder bounds \(2^{-|j|}\).

If \(q(v)\) is the resulting pre-rejection site probability, accept with probability \(P(v)W_H(v)/(Aq(v))\) for nonzero \(v\). The displayed bounds allow a public choice \(A=2^{\lceil\log_2(C_RH)\rceil}\) with a sufficiently large integer \(C_R\). Constants are effective from \(r/H^2\in[R^{-1/2},R^{1/2}]\), \(\lambda_r^2\le2r\), and the eigenvalue bounds for \(B\). This proves (1), in particular \(\sum_{0\ne v\in\Lambda_r}P(v)W_H(v)\le A\). The unmarked companion bound is \(E_s(H)\ll_R H/\lambda\). Indeed summation along reduced-basis lines gives \(E_s(H)\ll(1+H/\lambda_s)(1+H\lambda_s/s)\), and \(\lambda_s\le C_R H,\ s\asymp_R H^2\).

## The two constraints and their normalizers

Write \(D\le\lambda<2D\) for the unique dyadic bin. In each orientation the raw mass of the marked proper pairs is \(\ll_R H^2/D\), by (1) and the companion bound. For a matching lower bound even under integer equality, use \(v=i v_0,\ w=j w_0\) independently for \(1\le i,j\le\max(1,\lfloor H/\lambda\rfloor)\). These are distinct complementary proper pairs with \(\det(Tv,w)=0\), Gaussian weight \(\gg_R1\), and \(P(v)=\lambda\). The multipliers are smaller than both primes for sufficiently large \(n\). Thus both constraints have raw marked proper mass \(\asymp_R H^2/\lambda\).

The nonproper part for either constraint has raw mass \(\asymp_R H^2\). A single axis alone gives \(E_1(H)\asymp H^2\). For the upper bound and the exact generator, first use mark one on the full nonproper part. Two programs for \(\Lambda_n\times\mathbb Z^2\) and its reversal cover it. Draw the known lattice Gaussians, and halve the retention probability on their overlap. Their raw bounds are \(O(H^2)\) since \(E_n(H)=O(1)\). This already handles the variant which marks only proper pairs.

To implement the stated public mark on **every pair off the axes**, add the nonnegative extra weight \(P(v)-1\) on nonproper pairs with both endpoints nonzero. At least one such endpoint belongs to \(\Lambda_n\setminus\{0\}\) and has length \(\gg\sqrt n\). Therefore on this set
\[
 (P(v)-1)W_H(v)W_H(w)
      \le C W_{\sqrt2H}(v)W_{\sqrt2H}(w).
\]
Indeed the ratio is bounded by \(C H\exp(-c n/H^2)\), using half the available Gaussian decay to absorb \(|v|/H\). On the same two product lattices use the widened Gaussians, whose known masses satisfy \(E_n(\sqrt2H)E_1(\sqrt2H)=O(H^2)\). Reject sites outside the stated set and thin by the displayed weight ratio divided by \(C\), with the same half-overlap rule. Hence the complete normalizer is \(\asymp_R H^2\). The definition assigns weight one on \(w=0\), including when \(v\ne0\). Applying \(P(v)\) on that axis as well defines a different law.

Give each nonproper program a dyadic raw bound \(O_R(H^2)\) and use known theta masses divided by that bound as retention factors, including the envelope constant for the widened programs. For each dyadic bin and each orientation assign a bound \(A A_D\), where \(A\) is from (1) and \(A_D\asymp_R H/D\) is an upward bound on \(E_s(H)\) **when the bin is correct**. Choose a program proportionally to its raw bound. On a bin program run the row search, reject a miss, and on a split compute \(\lambda\) and reject a wrong bin. Only then run (1) and independently sample \(w\) with mass \(W_H(w)/E_s(H)\), retaining it with probability \(E_s(H)/A_D\). Reject if either site belongs to \(\Lambda_n\). This gives the desired raw mass divided by \(A A_D\) per ordered site in the bin program. For integer equality also test the actual determinant on every output. The sum of all allocated bounds is \(O_R(H^2)\) by \(\sum_D D^{-1}\le2\). The axis lower bound then gives constant overall success. Each bin search costs \(O_R((1+D)\operatorname{poly}(L))\) and is invoked with probability \(O_R(1/D)\). The \(O_R(1+L)\) bins therefore cost polynomial expected work. Conditioning further on \(v\ne0\), or alternatively on \(w\ne0\), retains an entire axis apart from its origin, so the same bound holds.

All squared-length, determinant, bin and gcd tests are exact integer or rational comparisons. The known-lattice Gaussians and theta masses at the two widths have polynomial expected sampling cost and polynomial cost in \(b+L\) for absolute error \(2^{-b}\). The coordinates in the block proposals have polynomial bit-length moments because block numbers beyond the central block have geometric tails, and \(K=O_R(H)\). In (1) a proposal probability has reciprocal with \(O_R(L+|j|+\lfloor|m|/K\rfloor)\) bits before the binary point. Certified square roots and exponentials hence give arbitrary-bit acceptance probabilities with polynomial work in \(L\), the block numbers and the requested precision. A Gaussian weight already below the absolute error can be bounded directly. Lazy comparison with independent fair bits is exact and adds polynomial expected work. For the bounded exceptional inputs one may instead use their known factors and an ordinary widened-Gaussian envelope for \((1+|v|)W_H(v)W_H(w)\), at bounded cost depending on \(R\). [Fixed-rank theta evaluation and exact Gaussian draws](gaussian-determinant-frequencies-and-the-semiprime-projection.md)

## Fractional marks

For any fixed rational \(0\le\alpha\le1\) the same result holds with mark \(P(v)^\alpha\) off the axes and proper-event probability \(\asymp_R\lambda^{\alpha-2}\). On a draw with exponent one, retain with probability \(P(v)^{\alpha-1}\) off the axes and one on them. A full axis still contributes constant probability. On a prime lattice Hölder's inequality bounds the nonzero marked endpoint mass by
\[
       \left(\sum P(v)W_H(v)\right)^\alpha E_r(H)^{1-\alpha}
                 \ll_R H\lambda^{\alpha-1}.
\]
Multiplication by the companion mass proves the proper upper bound. The same short-ray pairs each carry the mark \(\lambda^\alpha\), giving the lower bound. The gain at \(\alpha=1\) comes with the explicit \(O_R(1+D)\) row search whenever a dyadic proposal requires short-direction discovery.
