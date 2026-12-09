# Two long blocks from the same factor harmonic

Write \(N=pq\) with distinct odd primes in ratio less than two, \(n=\lceil\log_2 N\rceil\), and let \(D\) be a power of two with \(D\gg\sqrt N\) and \(D/\sqrt N=N^{o(1)}\). The reference chooses one uniform odd \(j\in[1,p-1]\) and retains \(m=[qj]_D\). For a dyadic \(L\mid D,\ L\ge2\), and a positive integer \(A\), consider
\[
       m\bmod L,\qquad \lfloor A[um]_D/D\rfloor .
\]
The public lag \(u\) may be chosen after receiving the low residue. The second reading may also be requested conditional on a prescribed odd residue. A classical algorithm gives a verified proper divisor or approximates these readings within total variation \(\delta\). It runs in polynomial time in the **bit lengths** of the inputs, including \(\log A\) and the precision, under the public bounds below. In particular it supports \(LA\le c\delta^2 N^{1/4}\) for a sufficiently small absolute constant \(c\), with \(0<\delta\le1/2,\ \delta^{-1}=N^{o(1)}\), for all sufficiently large inputs in the stated regime. For dyadic \(A\), any higher contiguous block of \(\log_2 A\) bits is obtained by choosing a power-of-two lag. For example, the low and high blocks may each have \((1/8)\log_2N-O(1)\) bits at fixed error. Arbitrarily many questions that use only these two returned blocks preserve the common address. Extending the transcript outside the selected blocks requires a further argument.

The earlier proof examines the Fourier coefficients of the rounded observation. Here a single rational approximation controls all \(A\) bins simultaneously. The primitive-direction lattice procedure is the earlier one. [Previous two-block proof](classical-fresh-harmonic-bin-on-balanced-inputs.md) · [Primitive-direction search](zero-bin-distance-and-rectangular-lag-search.md#a-polynomial-work-search-over-a-rectangle-of-lags)

## A finite orbit estimate

Consider a rotation of reduced rational step \(\alpha=c_1/G\) on the circle, for any starting point on a specified translate of the \(G\)-grid. Let \(\mu\) be the empirical measure of its first \(P\) points. Let \(\nu\) be uniform on this full translated grid. Both measures are reported on the same \(A\) equal half-open bins.

For \(1\le T<G\), the pigeonhole principle gives integers \(1\le h\le T,k\) with \(|h\alpha-k|\le 1/T\). Divide \(h,k\) by their common divisor to take \(\gcd(h,k)=1\); the inequality persists. A complete block of \(h\) observations starts at some \(\theta\). Compare it to the \(h\)-grid \(\theta+i k/h,\ 0\le i<h\). Corresponding points are at circle distance at most \(1/T\). At most an \(A(2/T+2/h)\) fraction of this grid lies within \(1/T\) of a bin boundary, counting a point on the boundary on the side giving the larger error. Only these points can move between bins. The \(h\)-grid differs from uniform continuous bin probabilities by at most \(A/h\) in total variation, by elementary point counting on each bin. This comparison holds for every successive starting point. Charge the incomplete last block its entire mass, at most \(h/P\). The full \(G\)-grid itself gives bin probabilities within \(A/G\) of continuous uniform. Hence
\[
  d_{\rm TV}(\mu_{\rm bins},\nu_{\rm bins})\le
       3A/h+2A/T+A/G+h/P.                         \tag{1}
\]
For \(G\le T\) one can use the exact unbinned orbit estimate \(G/(4P)\), since each grid point is traversed either \(\lfloor P/G\rfloor\) or \(\lceil P/G\rceil\) times.

## Testing for the short denominator

Draw a uniformly random odd \(r\bmod L\) for the low residue, or take the prescribed \(r\). Conditional on \(m=r\bmod L\), the possible \(j\)'s form one arithmetic progression of step \(L\) in \([1,p-1]\), with length \(P\ge P_*=\lfloor \sqrt{N/2}/(2L)\rfloor\). Its offset depends on the factors. On the circle the observed points have step \(\alpha=u' q/G\), where \(g=\gcd(Lu,D)\), \(G=D/g\), \(u'=Lu/g\), with the step understood modulo one. Their full grid is exactly the public orbit obtained by taking \(z\) uniform modulo \(D\) conditional on \(z=r\bmod L\), and mapping it to \([uz]_D/D\). This follows because \(q\) is odd, and some point of the target progression has the prescribed residue.

Take the public bounds
\[
 K=\lceil\sqrt{2N}\rceil,\quad T=\lfloor\delta P_*/8\rfloor,\quad
 H_0=\lceil32 A/\delta\rceil .
\]
Assume \(1\le H_0\le T\). When \(G\le T\), emit a public grid sample with conditional error at most \(\delta/32\). Otherwise compute \(b\), a least-absolute representative of \((u')^{-1}\bmod G\), and take
\[
 E=\lfloor G/T\rfloor,\qquad
 Y=E+1,\qquad X=1+\left\lfloor\frac{KH_0+|b|E}{G}\right\rfloor .
\]
If a Dirichlet approximation above has \(h<H_0\), there is a signed integer \(0<|e|\le E\) with \(u' qh=e\bmod G\). The strict inequality \(h\le T<G\) and coprimality of \(u'q,G\) exclude \(e=0\). Consequently \(qh=b e+Gz\) with \(|z|<X, |e|<Y\).

Provided \(XY\le N^{1/4}/16\), the earlier polynomial-work rectangle theorem applies to the known slope \(bG^{-1}\bmod N\). Indeed \(G\) is a power of two, \(h\le T<p\), and
\[
        \gcd\bigl(z+(bG^{-1}\bmod N)e,\ N\bigr)=q.
\]
Both bounds lie below either balanced prime. The pair may have content greater than one; its content is coprime to \(N\) and dividing by it preserves the proper gcd. Thus one invocation on the one rectangle finds a verified proper divisor whenever the bad approximation exists. No height-\(H_0\) list is constructed. The rectangular theorem uses the usual LLL length bound and exact rational polynomial factorization, with its balanced area constant as stated in the cited proof.

If the search returns no divisor, apply (1) with \(h\ge H_0,\ G>T\ge H_0\) and \(h/P\le T/P\le\delta/8\). The conditional distance is at most \(6A/H_0+\delta/8\le5\delta/16\). Emit the public grid sample. In particular the conclusion holds at an individual prescribed odd \(r\). If \(G=1\) the small-orbit case already handles it.

## Uniform price, low-residue error and scope

For \(E\ge1\) we have \(XY\le 2KH_0/T+3(G/T)^2\). A simple sufficient public check, uniform in \(u\), is
\[
     T\ge H_0,\qquad
     \frac{2KH_0}{T}+3\left(\frac{D}{LT}\right)^2
                  \le N^{1/4}/16 .                       \tag{2}
\]
For the parameter range in the first paragraph, \(P_*\asymp K/L\), and the left side of the second inequality is \(O(LA/\delta^2+(D/(K\delta))^2)\). The second term is \(N^{o(1)}\). The first fits the specified area on choosing \(c\) sufficiently small, and \(T/H_0\to\infty\). This also handles the integer roundings.

The target low residue has distance at most \(L/(8P_{\rm all})\) from uniform on odd residues, where \(P_{\rm all}=(p-1)/2\), by the exact orbit count. This is \(o(\delta)\) in the stated range. First couple the low residue, then use the preceding conditional bound at the chosen lag. Against a reference equipped with the identical public early factor test, this proves the claimed stopped-transcript distance. Against the original reference, the simulator finds a verified divisor or matches both answers with probability at least \(1-\delta\). This distinction matters when a later lag depends on the first answer.

Sampling \(z=r+Lv\) takes \(\log_2(D/L)\) random bits, and rounding the angular label is exact integer arithmetic. The rectangle theorem's cost is polynomial in \(n\) and the bit lengths of its coefficients and bounds, even when \(A\) is a polynomial power of \(N\). This proof acquires two long blocks for one harmonic. The [full folded-label decoder](folded-random-factor-harmonics-and-shared-readout.md) uses roughly \((1/2)\log_2N+O(\sqrt{\log N})\) joint bits per sample.
