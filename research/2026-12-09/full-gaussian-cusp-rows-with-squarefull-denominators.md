# Evaluating Gaussian cusp rows with large repeated prime factors

Let \(N,q\) be integers with \(q\) even, \(m=\lceil\log_2 q\rceil\ge12,\ 0<N\le q/(64m),\ W=8\sqrt m,\ 8m\le V\le16m\), and \(t=2\pi V/q\). Take \(V\) rational or the specified native value \(2\pi m/\log 2\). Write \(e(z)=\exp(2\pi i z)\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). At an odd, fully factored denominator \(c\le\sqrt{q/m}\) coprime to \(q\), consider the full Gaussian row
\[
 Z_c=\sum_{h\bmod c}^{*}\;\sum_{a\in 1+2\mathbb Z}
 e(-Na/q)\exp[-(a-qh/c)^2/(2W^2)]\,A((a+iV)/q).
 \tag{1}
\]
For supplied \(c\), (1) can be computed with certified absolute error \(2^{-b}\) in expected bit work polynomial in \(m,b+1\), the encoding of \(V,c\), and the largest prime occurring to **exponent one** in \(c\) (use one if there are none). In particular all odd squarefull denominators have a per-row price polynomial in the bit lengths and \(b+1\), including arbitrarily large repeated prime factors. Here squarefull means that each prime factor occurs with exponent at least two. With a verified quadratic nonresidue for each odd prime requiring root extraction, the same bound holds deterministically. A supplied list incurs its number of row calls.

The underlying prime-power evaluation is classical. The point for (1) is that reduction to a prime modulus by a common valuation can occur even at a repeated prime factor. The retained positive Fourier index bounds the numerical price of exactly those cases. [Williams, *Note on the Kloosterman Sum*](https://people.math.carleton.ca/~williams/papers/pdf/040.pdf) · [Earlier squarefull calculation with one unit parameter](semiprime-recovery-2026-12-01/squarefull-denominators-for-the-factor-cosine-reading.md#the-cost-of-a-complete-sum-at-one-denominator) · [Full Gaussian transform, truncation and absolute precision](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md)

## Local sums and the positive-mode bound

Use the Gaussian row formula of the last reference. It requires Ramanujan sums \(c_c(n_j)\) and Kloosterman sums \({\rm Kl}_c(n_j,\ell)=\sum_{x\bmod c}^{*}e((n_jx+\ell\bar x)/c)\), with
\[
 n_j=N+jq/2,\qquad |j|\le O(1+b/m),\qquad
       1\le\ell\le T=O((b+m+1)^2/m).
\]
The infinite tails have already been bounded in absolute value for these parameters; the cutoffs allow a constant number of extra guard bits. The elementary mode uses exact Ramanujan sums even for \(n_j=0\). For a factor \(p^a\parallel c\), CRT multiplies both local arguments by the same unit modulo \(p^a\). Call the resulting arguments \(A_1,B_1\). Remove their common \(p\)-valuation \(v=\min(a,v_p(A_1),v_p(B_1))\). If \(v=a\), the value is \(\varphi(p^a)\). Otherwise divide both by \(p^v\), multiply the answer by \(p^v\), and work modulo \(p^f,\ f=a-v\), with reduced arguments \(A_0,B_0\).

For \(f\ge2\), mixed divisibility gives zero. For two unit arguments the stationary congruence is \(A_0 z^2=B_0\bmod p^{\lfloor f/2\rfloor}\). It follows by summing the final \(\lfloor f/2\rfloor\) digits of the unit variable by character orthogonality. Each of its at most two roots modulo \(p\) lifts uniquely to a root \(z\bmod p^f\), because \(2A_0z\) is a unit. For \(f=2h\), each root contributes \(p^h e((A_0z+B_0\bar z)/p^f)\). For \(f=2h+1,\ h\ge1\), the remaining digits are \(z+p^h a'\), \(a'\bmod p\). Expand the inverse modulo \(p^{2h+1}\). The linear term in the phase vanishes by the lifted equation. The terms from order three onward vanish since \(3h\ge2h+1\). The contribution of this root is
\[
 p^h e((A_0z+B_0\bar z)/p^f)
      \epsilon_p \left(\frac{B_0\bar z^3}{p}\right)\sqrt p,
 \qquad
 \epsilon_p=\begin{cases}1&p\equiv1\pmod4,\\ i&p\equiv3\pmod4.\end{cases}
\]
This is the usual quadratic Gauss sum with the positive-exponent convention in (1). Thus no loop of length \(p\) is needed at odd reduced exponents \(f\ge3\). Modular square roots cost expected polynomial bit work by finite-field root extraction and Hensel lifting. For example, a nonzero square has a root by Tonelli–Shanks with a supplied nonresidue. Uniform nonzero trials and Euler's criterion find such a nonresidue in expected two trials. All modular tests and final roots are verified exactly. [Prime-square Gaussian row and an alternative randomized root extraction](gaussian-cusp-rows-with-prime-square-denominators.md#per-row-bit-cost)

For \(f=1\) direct summation of \(p-1\) terms suffices. When \(a\ge2\) this case requires \(v=a-1\), so \(p^{a-1}\mid\ell\) and \(p\le T\). The divisibility survives the CRT unit. When \(a=1\) the theorem charges the numerical prime base. Finally multiply the local factors by CRT. Computing their normalized values \({\rm Kl}_{p^a}/p^a\), of modulus at most one, allows \(b_K+\lceil\log_2c\rceil+\lceil\log_2(\omega(c)+1)\rceil+O(1)\) bits per factor for absolute error \(2^{-b_K}\) in the product after rescaling. The Gaussian transform uses only polynomially many such calls and its analytic prefactors have \(O(m+\log(b+2))\) bits of magnitude. This proves the per-row claim and accounts for cancellation in the complete sums.

## Total size on balanced prime pairs

Take \(U<N\le2U,\ X=\sqrt U\), and draw \(N=pr\) for independent uniform primes in intervals of lengths and endpoints comparable to \(X\), with all products in the band. Condition on \(p\ne r\). At each input permit **any** admissible even \(q\asymp U\log U\) and height \(V\) as above, with fixed comparison constants. For odd \(c\le\sqrt{q/m}\), let \(d(c)\) be the product of its primes of exponent one, with empty product one. For \(1\le Y\le X^{1-\delta}\), \(\delta>0\) fixed, restrict to \(d(c)\le Y\) and \((c,q)=1\). Subtract the central elementary term \(P_c=\tfrac12 c_c(N)\widehat f_0(N/q)\) of the Gaussian Poisson formula, in its unnormalized conventions. Then
\[
 \mathbb E\!\left[\sum_{c}
        \frac{2e^{tN}}q\,|Z_c-P_c|\right]
       \ll_\delta \sqrt{UY/\log U}.
 \tag{2}
\]
The bound permits \(q,V\) chosen after observing \(N\). It bounds the modulus of every signed combination with coefficients of modulus at most one per denominator. All \(P_c\) vanish at \(c>1\) with a repeated prime factor, since \(c\) is coprime to \(N\) in this population. For squarefree \(c\), including \(1\), the known central elementary contribution must be retained separately when comparing a full sum to (2).

To prove (2), first fix \(c=d a\) with \(d=d(c)\) and \(a\) squarefull, \((a,d)=1\), allowing \(a=1\). Every prime of \(a\) is \(O(\sqrt X)\) and every prime of \(d\) is at most \(Y=o(X)\). Thus \(N\) is a unit modulo \(c\) for large \(X\). For the central positive modes, at a repeated prime \(s^e\parallel a\), a nonunit \(\ell\bmod s\) gives zero. Otherwise the absolute local sum is at most \(2\sqrt{s^e}\), and vanishes unless \(\ell/N\) is a square modulo \(s\). This condition is independent of the CRT unit and depends only on \(N\bmod s\).

For a prime \(s\mid d\), averaging over the nonzero first argument gives mean absolute value at most \(\sqrt{s}\), uniformly in the second argument. Indeed for nonzero second argument \(B\), additive orthogonality gives \(\sum_{A\bmod s}|{\rm Kl}_s(A,B)|^2=s(s-1)\), and \(|{\rm Kl}_s(0,B)|=1\). Apply Cauchy after removing \(A=0\). For \(B=0\) each unit first argument gives \(-1\). Thus a positive majorant for the central Kloosterman magnitude can use each exact local absolute value at \(s\mid d\) and the two-root upper bound with its indicator at the prime powers of \(a\). It depends on \(N\) only modulo
\[
        R=d\,\operatorname{rad}(a)\le\sqrt{cd}
                   \ll X^{1-\delta/2}.
\]
Under a uniform unit \(N\bmod R\), its mean is at most \(\sqrt c\). The local coordinates are independent by CRT, and each required square test has probability one half. Fixing the prime \(p\) in the actual population, multiplication by \(p\) permutes the units modulo \(R\). Brun–Titchmarsh bounds the number of possible primes \(r\) in each class by \(O_\delta(X/(\varphi(R)\log X))\). Dividing by their population \(\asymp X/\log X\) allows the same average upper bound up to one constant for the whole modulus, uniformly in \(p,c,\ell\). Omitting \(r=p\) costs at most a bounded factor; \(R=1\) uses the trivial class. In particular \(\mathbb E|{\rm Kl}_c(N,\ell)|\ll_\delta\sqrt c\). [Montgomery and Vaughan, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

For completeness, the analytic estimate must precede averaging whenever the modulus or height uses the input. In the row formula separate \(j=0\) and \(|s|\le128m\), with \(s\) the real offset integration variable. The strip estimate and Gaussian tails in the prime-square proof use \(|{\rm Kl}_c|\le c\) and \(|c_c|\le c\) for these truncations. They give a total error \(o(1)\) in normalized absolute mass, even over all integer \(c\le\sqrt{q/m}\). In detail the \(j\ne0\) bound contains \(\exp(m/2-4\pi m|j|+O(1))\) times \(O(\operatorname{poly}(m)q^3)\) summed over \(c\). For the offset tails the whole mode sum is bounded by a polynomial in \(s/m\) times the Gaussian and \(O(q^2)\) in the integrand, and retaining half the Gaussian for \(|s|>128m\) saves \(e^{-64m}\). These estimates are uniform for even \(q\) in the stated range. [Strip and real-tail bounds](gaussian-cusp-rows-with-prime-square-denominators.md#signed-weight-available-to-coprime-prime-squares)

On the core the transformed height is \(qV/(c^2(s^2+V^2))\gg U/c^2\). Bounding the Gaussian integral by \(O(\sqrt m)\) and the normalized denominator prefactor by \(O(q/(c^2m^2))\) bounds a central positive-mode contribution by
\[
       \frac{C U}{c^2\sqrt{\log U}}\,
       \sigma_1(\ell)e^{-\kappa\ell U/c^2}
       |{\rm Kl}_c(N,\ell)|
\]
for fixed \(C,\kappa>0\). All factors outside the complete sum are now deterministic upper bounds on the entire allowed \(q,V\) range. Extend the sum to all eligible denominator shapes \(c\le C_0 X\) for fixed \(C_0\), dropping any input-dependent selection. Summing in \(\ell\) with \(\sigma_1(\ell)\le\ell^2\) costs \(O(e^{-\kappa' U/c^2})\), since \(U/c^2\gg1\). Applying the preceding mean bound gives \(O_\delta(U e^{-\kappa' U/c^2}/(c^{3/2}\sqrt{\log U}))\) per denominator.

The number of squarefull integers up to \(T\) is \(O(\sqrt T)\), by the unique representation \(v^3w^2\) with \(v\) squarefree and the convergence of \(\sum_v v^{-3/2}\). Hence the number of \(c\le T\) with \(d(c)\le Y\) is \(O(\sqrt T\sum_{d\le Y}d^{-1/2})=O(\sqrt{TY})\). On \(c\asymp 2^{-i}C_0X\) this count gives a contribution \(O_\delta(\sqrt{UY/\log U}\,2^i e^{-\kappa''4^i})\). Summing the convergent series proves (2).

For example, on the full set of odd squarefull \(c>1\), (2) has \(Y=1\) and \(P_c=0\). A weighted sum of these rows has normalized modulus at least \(\sqrt U\) on probability at most \(O(1/\sqrt{\log U})\), by Markov's inequality. But \(\sigma_1(N)-N-1=p+r\ge2\sqrt U\). Thus even choosing the denominators, their bounded weights and the allowed even modulus using the whole input leaves an additive discrepancy at least \(\sqrt U\) on a fraction \(1-O(1/\sqrt{\log U})\) for this direct correction to \(N+1\). More generally (2) is \(o(\sqrt U)\) for \(Y=o(\log U)\) after the stated central-elementary subtraction. Other calibrations, weights on individual numerators, and the signed contribution of the complementary denominators have different arithmetic content.
