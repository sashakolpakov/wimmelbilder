# Divisor recovery from negative-binomial prefixes and moments

On the proper ordered box a constant-factor estimate of a cumulative index weight determines whether a divisor lies above a specified threshold. One global first moment with an affine operand mark determines the sum of all divisors. Both statements use the same positive series, with different accuracy requirements.

Let \(N\ge4\) be an integer, \(L=\lfloor\log_2 N\rfloor+1\), \(E=100NL\), and
\[
 \Omega=\{(x,y)\in\mathbb Z^2:2\le x\le y\le N-1,\ xy\ge N\}.
\]
Write \(W_{xy}=(N/(xy))^E\), \(\theta=x/y\), and \(Z=\sum_\Omega W_{xy}\). Given a site, draw an index \(J\ge0\) with probabilities
\[
 \Pr_\theta(J=j)=\frac{(E)_j}{j!}\theta^E(1-\theta)^j.
\]
At \(\theta=1\) the index is zero. For \(v=1\) or \(v=x\), define \(B_j^{(v)}=\sum_\Omega v W_{xy}\Pr_\theta(J=j)\). Each individual \(B_j^{(v)}/N^E\) has a relative evaluator polynomial in the written sizes of \(N,E,j\) and in the reciprocal relative tolerance. Its lattice weight up to a known scalar is \(v(y-x)^j y^{-(2E+j)}\). All scales below include \(N^E\). In scientific notation \(\log_2(N^E)=E\log_2 N\) can be computed to \(b\) fractional bits with polynomial work in \(L+\log E+b\). [Binary-order evaluation, equations (13) and (14)](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md)

## A prefix test for a proper divisor

For \(1\le k<\lfloor\sqrt N\rfloor\) put
\[
 t_k=\left\lceil E\left(\frac{4N}{(2k+1)^2}-1\right)\right\rceil,\qquad
 B(k)=\sum_{0\le j<t_k} B_j^{(1)} .
\]
Let \(D(k)\) count divisors \(x\mid N\) with \(k<x\le\sqrt N\). Then
\[
 |B(k)-D(k)|<N^{-6}.
\]

To prove this, write \(J+E\) as a sum of \(E\) independent geometric waiting times \(G\) supported on the positive integers with success probability \(\theta\). For \(\lambda<1\),
\[
 \mathbb E e^{\lambda\theta G}
 =\frac{\theta}{e^{-\lambda\theta}-1+\theta}\le (1-\lambda)^{-1}.
\]
The inequality uses \(e^{-\lambda\theta}\ge1-\lambda\theta\). For \(V=\theta(J+E)/E\) the upper tail at \(v>1\) and the lower tail at \(0<v<1\) are each bounded by \(\exp[-E(v-1-\log v)]\), using \(\lambda=1-1/v\). For \(0<a\le1\), the two exponents at \(v=e^{\pm a}\) are at least \(Ea^2/3\), by the Taylor bounds for \(e^{\pm a}\).

At a true site \(xy=N\), \(\log(1+J/E)=\log(N/x^2)+\log V\). The exact angle is separated from \(\log(4N/(2k+1)^2)\) by at least \(1/(\sqrt N+1/2)\), since \(|x-k-1/2|\ge1/2\). The strict inequality placing the observed angle below the threshold is exactly \(J<t_k\), including equality cases at integer thresholds. With \(a=1/(2\sqrt N)\), a true site is misclassified with probability at most \(2e^{-E/(12N)}\le2N^{-25/3}\). Every false site has \(xy\ge N+1\), so its weight is at most \(e^{-E/(2N)}\). Summing at most \(\sqrt N\) true-site errors and at most \(N^2\) false weights gives the claim.

A factor-two reading of \(B(k)\) is above \(1/4\) exactly when \(D(k)>0\). For the unscaled sum \(B(k)/N^E\), scale the decision threshold by the same \(N^{-E}\). On a composite input the normalized index CDF \(B(k)/Z\) also suffices at factor-two accuracy. Indeed \(1\le Z\le\sqrt N+N^{-48}\). A positive test has probability greater than \(0.9/\sqrt N\), and a negative test has probability below \(N^{-6}\). Compare the returned estimate with \(1/(4\sqrt N)\). A polynomial-time primality test handles primes before this normalized version. These thresholds have slack for numerical comparisons.

The test at \(k=1\) detects a composite for the unnormalized version. Given a composite input, bisection with the known false endpoint \(k=\lfloor\sqrt N\rfloor\) recovers the largest divisor \(x\le\sqrt N\) in \(O(L)\) queries. Verify by division. An oracle with the same guarantees at each input also permits recursive splitting. No physical box other than \(\Omega\) or prior divisor count enters these tests. A randomized prefix evaluator can be used with fresh repetitions whenever its fixed-query success probability exceeds \(1/2\) by a supplied margin. Conditional amplification and a union bound cover the adaptive bisection.

## A single global index moment with a linear operand mark

The negative-binomial conditional mean is \(E(y/x-1)\). Consequently the scaled moment
\[
 M=\sum_{j\ge0}(2+j/E) B_j^{(x)}
   =\sum_{(x,y)\in\Omega}(x+y)W_{xy}
\]
has true-site contribution \(D=\sigma(N)-1-N+\mathbf1_{\{N\text{ square}\}}\sqrt N\). Each proper divisor occurs once in the paired sum, with the square root counted twice when there is a diagonal. The false contribution satisfies \(0\le M-D\le2N^3e^{-E/(2N)}<1/16\). An estimate of \(M\) within absolute error \(1/4\) recovers \(D\) by rounding, and hence \(\sigma(N)\). For an unscaled moment the corresponding absolute tolerance is \(N^{-E}/4\). Since \(\sigma(N)\le N(1+\log N)\), only \(O(L+\log L)\) integer-part bits are required at the scaled precision. The single value \(\sigma(N)\) gives complete verified factorization in expected polynomial additional bit work, including repeated prime factors. [Bach, Miller and Shallit, Theorem 2 and §4](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf) · [Earlier receiver using a global sum with a linear operand mark](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md)

The finite sum over \(0\le j<EN\) suffices with the same absolute tolerance. Every site has \(\theta\ge2/N\), so \(J\ge EN\) implies \(V\ge2\) and has probability at most \(e^{-E/4}\). Also \(\mathbb E V^2=1+(1-\theta)/E\le2\), and \(x(2+J/E)=x+yV\) has root mean square at most \(3N\). Cauchy–Schwarz bounds the discarded scaled sum by \(3N^3e^{-E/8}<1/16\). Both finite endpoints \(t_k,EN\) have \(O(L)\) bits. Directly adding the addressed terms incurs the numerical number of indices as well as their evaluation costs. The prefix and the weighted global moment require aggregate evaluations. The individual-order theorem alone supplies neither aggregate at binary-index cost.

## One weighted sum of the unmarked index terms

Put \(c_j(s)=(s)_j/j!\). For every \(a>-E\) the binomial series gives
\[
 \mathbb E_\theta\frac{c_J(E+a)}{c_J(E)}
 =\theta^E\sum_{j\ge0}c_j(E+a)(1-\theta)^j=\theta^{-a}.
\]
In particular the positive rational coefficient
\[
 h_j=1+j/E+(E-1)/(E+j-1)
\]
from \(a=1,-1\) has mean \(\theta^{-1}+\theta\). At a true site \(N(\theta^{-1}+\theta)=x^2+y^2\). Thus the single scalar
\[
 M_2=N\sum_{0\le j<EN}h_j B_j^{(1)}
\]
is within \(1/8\) of \(\sigma_2(N)-1-N^2+\mathbf1_{\{N\text{ square}\}}N\), where \(\sigma_2(N)=\sum_{d\mid N}d^2\). Indeed the full false contribution is at most \(N^4 e^{-E/(2N)}<1/16\). Also \(h_J\le1+V/\theta\), so the root mean square of \(Nh_J\) is at most \(N(1+\sqrt2/\theta)\le2N^2\). Summing the previous tail bound by Cauchy–Schwarz gives at most \(2N^4e^{-E/8}<1/16\) beyond the finite cutoff. The coefficients \(Nh_j\) on this prefix have \(O(L)\)-bit numerators and denominators. A scaled absolute estimate within \(1/4\) therefore recovers \(\sigma_2(N)\) exactly by rounding and applying the known correction. The unscaled tolerance is \(N^{-E}/4\).

Bach, Miller and Shallit's Theorem 6 covers each fixed nonzero integer \(k\), in particular \(k=2\). For the single-value conclusion, Algorithm C in §5 splits using the supplied exponent \(M=\sigma_2(N)\). Its field-power step C5 prints \(\sigma(N)\); the map specified just above Algorithm C uses \(\sigma_k(N)\). On a residual piece \(n\) coprime to \(N/n\), multiplicativity gives \(\sigma_2(n)\mid M\). For \(p^a\Vert n\), the exponent \((p^{2(a+1)}-1)/(p^2-1)\) divides \(M\), so powering by \(M\) still maps the nonzero elements of the larger field into the subfield. The ordinary splitting step C1 handles \(p-1\mid M\) as in §4. The same coprime refinement can therefore reuse \(M\) on the full powered pieces. This gives verified complete factorization in expected polynomial additional bit work. [Bach, Miller and Shallit, §§4–5, pp. 1149–1151](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7)

Alternatively take \(a=1/2,-1/2\) and multiply their summed coefficient ratios by \(\sqrt N\). The conditional mean at a true site is \(x+y\), so this unmarked version recovers \(\sigma(N)\) itself with the same rounding and cutoff. Monotonicity of \(c_j(s)\) in \(s>0\) bounds the sum of the two ratios by \(1+V/\theta\) at \(j=J\), giving the same absolute false and tail bounds as above with the prefactor \(\sqrt N\le N\). At an addressed \(j\), the half-integer gamma formula reduces each log ratio to logarithms of integer factorials, powers of two and constants. The binary-order evaluator cited above prices these to \(b\) bits of absolute log accuracy in polynomial work in \(L+\log(j+1)+b\). In either construction only the public index coefficient changes. Acquiring its finite weighted sum with the prescribed absolute accuracy is the required source.
