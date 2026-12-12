# Exact hidden-index words at shorter averaging lengths

Alexander Kolpakov — Thanksgiving 2026

A finite average over a hidden integer index need not be replaced by its limiting rational probabilities. The correction can be sampled exactly by searching the rational log-resonances that could make it large. Using the unknown-divisor small-root method for those searches gives an expected cost proportional to \(N^{1/4}/M\), up to the stated spectrum and polynomial factors, when \(M\) is the number of eligible indices. Large public offsets affect precision but not the number of resonance windows. Numerical public slopes remain charged.

The accompanying `check.py` and `word.py` are reference implementations of the earlier literal-scan version, with its longer-index guard. They are retained unchanged. They do not implement the lattice search proved here; their existing finite controls do not test the new shorter-index complexity claim.

## The finite law and its written spectrum

Let \(N=pq\) be a product of distinct odd primes, \(p<q\), \(L=\operatorname{bitlen}(N)\), and \(\alpha=\log p/\log N\). Draw one hidden integer \(J=J_0+\ell j\), \(0\le j<M\), uniformly, where \(M,\ell\ge1\) and \(J_0\) are written integers. At a fixed written list of affine addresses \(a_iJ+b_i\), draw conditionally independent bits with success probability
\[
 h((a_iJ+b_i)\alpha),\qquad h(x)=\left(\frac{1+\cos(2\pi x)}2\right)^2.
\]
Only the resulting word is reported. Each call draws a fresh hidden index. More generally, supply a finite output law whose cumulative probabilities have the explicit representation
\[
 P_c(\alpha)=b_c+\sum_{v\ne0,o}c_{c,v,o}
   e^{2\pi i(vJ_0+o)\alpha}D_M(v\ell\alpha),\qquad
 D_M(x)=\frac1M\sum_{j=0}^{M-1}e^{2\pi ijx}.                    \tag{1}
\]
Conjugate terms make these values real. The rational \(b_c\) are themselves the cumulative probabilities of a known output law. Every zero-slope term must have zero offset, or must already have a separately paid exact evaluation. Reading or constructing the representation is charged. Rational real and imaginary parts of its coefficients suffice.

Merge equal terms. Let \(\Gamma\) contain the distinct nonzero slopes, and choose rational bounds
\[
 w_v\ge\max_c\sum_o|c_{c,v,o}|,\qquad
 D=\sum_{v\in\Gamma}|v|\ell.
\]
Discard zero weights. For each remaining \(v\), acquire a positive dyadic \(q_v\in[\sqrt{w_v},2\sqrt{w_v}]\) by integer bit comparisons, and put \(R=\sum_vq_v\). Write \(m\) for the number of cumulative boundaries and \(B\) for the total binary input size, including coefficient heights, \(J_0,M,\ell\) and all addresses. If there are no nonzero weights, return the rational baseline directly; no division by \(R\) is used.

There is an exact sampler with expected bit work
\[
       \operatorname{poly}(B,L,m)
              \left(1+D+R^2\frac{N^{1/4}}M\right).              \tag{2}
\]
The polynomial absorbs logarithmic threshold tails. The quantities \(D,R^2\) are numerical: this is not a bit-length-only bound for arbitrary large slopes or coefficient norms. It charges the actual nonzero spectrum, not every integer up to its largest slope. Offsets and \(J_0\) enter through their binary lengths.

For the two-reading pair \(J,3J+s\), the baseline marginals are \(3/8\) and joint success is \(9/64\), for every integer \(s\). For \(J,2J\), joint success is \(11/64\). Both have constant spectrum size and coefficient norm. For fixed \(\ell\), their cost is
\[
 \left(1+\frac{N^{1/4}}M\right)
        \operatorname{poly}(L,\log M,\log(2+|s|)).              \tag{3}
\]
Thus \(M\ge N^{1/4}\exp(-O(Q_N))\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), permits expected \(\exp(O(Q_N))\) work. In the reference code, \(M=1+\lfloor(K-1-r)/\ell\rfloor\ge K/(2\ell)\) when \(0\le r<\ell\le K/2\). Its literal-scan guard is instead \(K\ge(\lfloor\sqrt N\rfloor+1)L\).

## Finding every potentially large correction

The elementary geometric-sum bound is
\[
             |D_M(x)|\le\min\left(1,\frac1{2M\|x\|}\right).    \tag{4}
\]
Fix \(0<\eta<1\) and \(v\ne0\). If its magnitude exceeds \(\eta\), then \(\alpha\) lies in one of the rational intervals
\[
 \left|\alpha-\frac{k}{d}\right|\le\frac1{2M\eta d},
                  \qquad d=|v|\ell,                            \tag{5}
\]
meeting \([0,1/2]\). If \(1/(2M\eta)\ge1/2\), use that entire interval. Otherwise there are \(O(1+d)\) intervals with disjoint interiors. Intervals from different modes may be merged before arithmetic search; the bound does not require this saving.

Intersect these intervals with each exact smaller-factor bit band \(2^h\le p<2^{h+1}\), \(1\le h\le\lfloor L/2\rfloor\), and with \(p\le\sqrt N\). Compute outward integer enclosures under \(p=N^\alpha\). Certified log/exp arithmetic to absolute endpoint error below \(1/4\) adds only \(O(1)\) integer positions. This has polynomial cost in the written binary lengths and \(L\). In particular one does not expand \(N\) to a rational-exponent numerator involving the numerical \(M\) or tolerance denominator.

Cover each resulting integer interval by aligned blocks of length
\[
                         X_h=2^{\lfloor h^2/L\rfloor}.
\]
The bits above that low-bit window are fixed. The uniform unknown-divisor small-root construction lists every divisor of \(N\) in such a block in polynomial bit work, including unsuccessful blocks. It is uniform in \(h\): its lattice has dimension \(4L\), entries of \(O(L^2)\) bits, and, when needed, branches over the eight low-three-bit residues \(t=z+8u\). Small windows are enumerated directly. This includes composite divisors. [Uniform proof, Sections 1–3](https://github.com/sashakolpakov/wimmelbilder/blob/66296d45113aa73cc1b437d607941f6658d3561a/research/2026-12-09/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md) · [May, Theorem 7, printed p. 37](https://digital.ub.uni-paderborn.de/hsmig/download/pdf/3235#page=38).

Inside the bit band, \(dp/d\alpha\le2^{h+1}\log N\). The width from one interval in (5), before the bounded rounding enlargement, is at most
\[
              \min\left(2^h,\frac{C2^hL}{M\eta d}\right),       \tag{6}
\]
and
\[
 \frac{2^h}{X_h}\le2^{1+h-h^2/L}\le2^{1+L/4}=O(N^{1/4}).        \tag{7}
\]
There are \(O(L+d)\) intersections over the disjoint resonance intervals and all bands. Equations (6)–(7), with the ceilings of block counts, give per-mode work
\[
           \operatorname{poly}(L)
              \left(1+d+\frac{N^{1/4}}{M\eta}\right).           \tag{8}
\]
Wide intervals are clipped within their bit bands, or covered completely, with the same bound. A full cover of all smaller-factor bands costs \(O(N^{1/4}\operatorname{poly}(L))\), giving a deterministic fallback from this same construction. Every returned divisor is verified. A search miss certifies that the mode has magnitude at most \(\eta\), independently of its offset phase.

This is a discovery algorithm, not an inference that some resonance exists. It tests every interval that could contain the actual smaller prime. It needs neither balance nor prior knowledge of the prime's length; small length bands use their own \(X_h\).

## Keeping the same threshold through the correction

Use a uniform \(U\in[0,1]\) to select the output by its cumulative probabilities. Expose bits until the dyadic cell containing \(U\) has width at most its positive distance \(\delta_0\) from every baseline boundary \(b_c\). For \(\delta=\min_c|U-b_c|\), this gives \(\delta/2\le\delta_0\le\delta\). Failure at width \(2^{-b}\) implies that \(U\) is within \(2^{1-b}\) of a boundary, so the bit depth has a geometric tail. Equality events are null.

For each mode set
\[
                  \eta_v=\min\left(1,\frac{\delta_0}{2Rq_v}\right). \tag{9}
\]
A mode with \(\eta_v=1\) needs no search. If every search misses, then
\[
 \max_c|P_c(\alpha)-b_c|\le\sum_vw_v\eta_v\le\delta_0/2.
\]
Thus the baseline output is exactly the true output for this same \(U\). If a search finds a factor, compute the true boundaries and compare them with the retained \(U\). Discarding \(U\) and drawing an independent physical word on this conditional branch would not be justified.

With factors known, binary geometric-sum composition evaluates the nonconstant moments in \(O(\log M)\) stages, avoiding a small sine denominator. Argument reduction and precision guards charge the binary lengths of all public slopes, offsets and \(M\). Lazy comparison with the fixed true CDF has a geometric precision tail under the original uniform \(U\), even though the decision to acquire factors used a prefix of \(U\).

The searches at tolerance \(\delta_0\) cost at most
\[
 \operatorname{poly}(B,L)
      \left(1+D+\frac{R^2N^{1/4}}{M\delta_0}\right).              \tag{10}
\]
Use the full-factor cover once its bound is smaller. Write \(F=O(N^{1/4}\operatorname{poly}(L))\) and \(A=\operatorname{poly}(B,L)R^2N^{1/4}/M\). The variable cost is at most \(\min(F,A/\delta_0)\), while \(\Pr(\delta\le x)\le2mx\). Dyadic summation gives expected variable work \(O(mA(1+\log_+(F/A)))\), or the smaller cap when \(A\ge F\). This proves (2). Rare full-factor branches are included; individual branches can cost much more than the expectation.

The same certificate replaces `WordSampler.find_factor` in the reference compatible-grid full-word sampler. That construction uses a public synthetic grid with a binary-sized denominator, a half-baseline acceptance coin, and a positive Fourier density whose nonconstant coefficients are the finite moments above. A preliminary moment bound places acceptance in \([3/8,5/8]\), and its grid average is \(1/2\). It therefore uses two proposals on average without writing a CDF table with one entry per bit word. The written Fourier modes, grid construction and coefficient bounds remain charged. This replacement does not extend the sampler to incompatible grids.

One may start with a coarse tolerance, cache searched blocks, and refine only modes whose required tolerances decrease. Reached searches can also use their actual merged intervals. The bound remains controlled by the final searches up to polynomial factors. Once factors are known, reuse them. Adaptive choices of new public parameters are allowed with fresh hidden indices and thresholds; charge (2) conditionally on each reached call.

## The term this method does not evaluate

For the shifted pair \(J,2J+s\), the same expansion gives
\[
 \Pr(11)=\frac9{64}+\frac1{32}\cos(2\pi s\alpha)
                  +\text{finite nonzero-slope terms}.           \tag{11}
\]
For \(s\ne0\), the leading term is hidden arithmetic. Increasing \(M\) does not suppress it, and the resonance search does not evaluate it. The zero-shift pair and the \(3J+s\) pair have the public baselines stated above. Their finite laws nevertheless require the certified correction; their rational cutoffs alone are not exact.

For a supplied precision \(\epsilon\), the weighted searches either produce a verified factor or certify that every cumulative probability is within \(\epsilon\) of its baseline. This is a constructive diagnostic. It is not a lower bound for other algorithms and gives no all-input guarantee that a searched resonance window contains a factor at a quarter-time cap. Shortening \(M\) further, choosing a thinner progression, introducing huge numerical slopes, or introducing a nonpublic zero-slope offset requires its own invoice or algorithm.

The new operation is the inverse-log resonance cover using the existing exact-length small-root theorem. The reference programs and their original finite tests remain the long-index implementations; no new shorter-index implementation or numerical factoring experiment is claimed here.
