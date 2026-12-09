# Interval observations of products of quadratic-character laws

Let \(N\ge3\) be odd, and put \(L=\lceil\log_2(2N)\rceil\). At each base \(p\mid N\) let \(-1\le\beta_p\le1\). Suppose that, given \(p\) and its exponent, the input rule approximates \(\beta_p\) to absolute error \(2^{-s}\) in time polynomial in the input length and \(s\). The probability measure on residues
\[
 \mu(y)=\frac{\mathbf1_{(y,N)=1}}{\phi(N)}
            \prod_{p\mid N}\bigl(1+\beta_p\chi_p(y)\bigr)
\]
is normalized by independence of the components and cancellation of each Legendre symbol on units. Given the factors one draws local signs with means \(\beta_p\), then uniform units of those signs, including all higher digits. A uniform unit square, multiplied by any unit of the specified sign, is one such local draw.

Write \(Z=[aY+b]_N\) for the canonical residue with \(Y\sim\mu\) and \(a\) a written unit. The following observations have exact samplers without a prime list or prime count.

* For any written cyclic interval \(I\), the bit \(\mathbf1_{Z\in I}\) costs polynomial expected bit time, including for singletons.
* On a prescribed cyclic interval \(J\) of length \(H\), partition its positions in order into \(B\) bins of lengths \(\lfloor H/B\rfloor\) or \(\lceil H/B\rceil\), using cuts \(\lfloor jH/B\rfloor\). The bin of \(Z\) **conditional on \(Z\in J\)** costs polynomial expected bit time whenever \(H/B\ge\sqrt N\exp(C\sqrt{L\log(2L)})\) for a sufficiently large absolute \(C\). The algorithm samples a bin without listing the bins. In particular every fixed power \(H/B\ge N^{1/2+\varepsilon}\) suffices asymptotically.

## One random Fourier term for an interval discrepancy

Let \(I\) have length \(h\), and set \(\Delta_I=\mu(Z\in I)-h/N\). Once \(N\) is factored there is a polynomial-bit sampler for a real score with expectation \(\Delta_I\) and a public, factor-free absolute bound \(g=N^{-1/2}\exp(O(\sqrt L))\operatorname{poly}(L)\). Score values are evaluated to requested absolute precision.

Use a consecutive lift of \(I\) to the integers, including for a wrapping interval. Expand the sign product over squarefree \(d\mid N\), with coefficient \(\beta_d=\prod_{p\mid d}\beta_p\). The factor \(\chi_d\) already vanishes on nonunits at its own primes. Inclusion-exclusion at all other bases gives a second squarefree divisor \(t\mid N\) coprime to \(d\), with sign \((-1)^{\omega(t)}\) and the condition \(t\mid y\). For a term with \(d>1\), write each allowed value in the lifted interval as \(b+tk\). Its unnormalized sum, apart from its expansion coefficient, is
\[
                  \chi_d(at)\sum_{k\in K}\chi_d(k),
\]
where \(K\) is a consecutive integer interval found by division. Here and below \(\chi_d\) is the Jacobi symbol with odd squarefree denominator \(d\). For \(d=1\) use the score \(|K|-h/t\), of magnitude at most one. The subtracted terms sum after signs to \(h\phi(N)/N\). Thus after division by \(\phi(N)\) these are exactly the terms of the discrepancy.

For \(d>1\) the primitive quadratic Gauss sum \(\tau_d\) is \(\sqrt d\) or \(i\sqrt d\) according as \(d\) is 1 or 3 modulo 4. The Fourier transform with positive exponential at frequency \(v\) is \(\chi_d(v)\tau_d\), including nonunit frequencies. Consequently an unbiased score for the inner sum is obtained by sampling one signed frequency. Set \(l=\lceil\log_2 d\rceil\), choose \(j\) uniformly from \(0,\ldots,l-1\), choose \(m\) uniformly from \([2^j,2^{j+1})\cap\mathbb Z\), and take \(v=\pm m\) with fair sign. Return zero for \(m>(d-1)/2\). Otherwise take the real part of
\[
          2l\,2^j\,\frac{\tau_d}{d}\chi_d(v)\sum_{k\in K}e^{-2\pi i vk/d}.
\]
The geometric sum has absolute value at most \(d/(2m)\) by the sine bound on \([0,\pi/2]\). Each score therefore has magnitude at most \(l\sqrt d\). Its evaluation uses a geometric sum with denominator of magnitude at least \(4/d\). Algebraic square roots and trigonometric values at rational turns can be enclosed by bisection and convergent series using polynomial bit work per precision level. [Montgomery and Vaughan, Theorem 9.17 and the primitive Gauss transform](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf#page=19)

Choose each prime independently for \(d\), for \(t\), or for neither, with relative probabilities \(\sqrt p,1,1\). With \(W=\prod_{p\mid N}(2+\sqrt p)\), the probability of the selected term is \(\sqrt d/W\). Multiply its score, including its real coefficient and signs, by \(W/(\phi(N)\sqrt d)\). The resulting score \(S_I\) has expectation \(\Delta_I\) and magnitude at most \(LW/\phi(N)\), also for \(d=1\). In particular, the algorithm does not enumerate pairs of divisors.

In ascending order the \(i\)-th prime is at least \(i+1\). Thus \(N/\phi(N)\le L+1\), and
\[
    W\le\sqrt N \exp\left(2\sum_{i\le L}1/\sqrt i\right)
       \le \sqrt N\exp(4\sqrt L).
\]
A rational public bound is \(g=L(L+1)2^{6\lceil\sqrt L\rceil}/\lfloor\sqrt N\rfloor\). The factor gates below use this explicit value. The normalizers in the arithmetic for a factored score have at most \(O(L+\log(2L))\) bits of absolute precision loss, with further polynomial guard bits for the input rule. Sampling a finite categorical law, or flipping a coin with the resulting computable real parameter, uses uniform random bits and successively refined enclosures. A comparison undecided at precision \(s\) has probability \(O(2^{-s})\) when the comparison tape is independent.

## The interval bit and the conditioned bin

Let \(F(N)\) denote the expected bit cost of complete factorization. One may use \(F(N)\le\exp(O(\sqrt{L\log(2L)}))\) unconditionally. Every factorization below starts with fresh randomness after the gate opens. [Lenstra and Pomerance, complete factorization in §10](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf#page=28)

For a bit, put \(s=h/N\). The empty and full intervals need no sampling. If both \(s\) and \(1-s\) are at least \(g\), choose three alternatives of respective masses \(s-g\), \(1-s-g\), and \(2g\). The first two return one and zero. On the third, factor \(N\) and return a Bernoulli draw of parameter \((g+S_I)/(2g)\). The final mean is \(s+\Delta_I\).

Otherwise let \(I'\) be the shorter of the interval and its cyclic complement, of relative length \(s'<g\). Let \(k\) be the largest integer with \((k+1)!\le N\); this bounds \(\omega(N)\) from above. Set \(D=(L+1)2^k\), so \(N\mu(y)\le D\), and \(D=\exp(O(L/\log(2L)))\). Open with probability \(T=\min(1,Ds')\). On closure return zero for \(I'\). On opening factor \(N\). If \(T=1\), sample the full local product and test \(I'\) directly. Otherwise choose a uniform position \(j\in I'\), set \(y=a^{-1}(j-b)\bmod N\), and return a coin of parameter \(s'N\mu(y)/T\). This is at most one by construction and gives the required marginal. Complement the result if needed. The expected cost is bounded by a polynomial plus \(O((2+D)g)F(N)\), including polynomial work for each opened gate. Since \(D=N^{o(1)}\) and \(g=N^{-1/2+o(1)}\), this is polynomial, including for intervals of true mass zero.

For the normalized bin let \(s=H/N\), \(u_i=|I_i|/H\). Draw a uniform position in \(J\) and find its bin by integer division or binary search, giving \(i\) probability \(u_i\). We will accept it with probability
\[
               \frac12+\frac{\Delta_{I_i}}{2su_i}.
\]
Take \(R=2Bg/s\). When \(R\le1/2\), open a gate with probability \(R\). On closure flip a fair acceptance coin. On opening factor \(N\) and use acceptance probability \(1/2+S_{I_i}/(2Rsu_i)\). The bin sizes give \(u_i\ge1/(2B)\), so the latter is a valid probability. The accepted output has weights proportional to \(\mu(Z\in I_i)\); the overall acceptance is \(\mu(Z\in J)/(2s)\ge (1-g/s)/2\ge1/4\). Repeat independent proposals until acceptance. This gives polynomial overhead plus \(O(BNg/H)F(N)\) expected work. The stated width hypothesis with a sufficiently large absolute constant pays this invoice and ensures \(R\le1/2\). The Fourier work on an opening uses only the proposed bin.

## One full ideal coordinate and a threshold on its masked companion

Over an odd modulus \(b_0\) draw a projective line with weight \(\sqrt{D_0D_1}\) for two supplied references \(v_0,v_1\), then a uniform primitive generator \(z\). Put \(X=l_0(z)\) and \(Y=u^2 l_1(z)\), where the two forms have unit determinant and take unit values on both references, and \(u\) is an independent uniform unit. On every such odd input the pair consisting of **the full \(X\)** and **one affine interval bit of \(Y\)** has an exact sampler in polynomial expected bit time. The multiplier, offset and interval for the bit can be chosen after seeing \(X\). [Single transverse coordinate](linear-observations-of-critical-two-reference-ideal-depths.md) · [Local law of the square-masked companion](two-ideal-coordinates-with-one-random-square-multiplier.md)

Separate the whole prime powers where the references differ modulo the base prime by saturated gcd. There the full line, generator, and masked pair are available. On the common-reduction component take \(X\) from its exact transverse scalar law and assemble its full value by CRT. For a local description normalize the unmasked second form by \(l_0(v_0)/l_1(v_0)\), so its ratio to the first is one at \(v_0\).

At \(p^e\) on this component let \(Z_p\) denote the local sum of line weights divided by \(p^e\). Among the \(p+1\) reduced directions the two coordinate kernels are distinct, both off the reference, each of mass \(1/(p Z_p)\). Conditional on either kernel, its coordinate is uniform among multiples of \(p\) and the other is an independent uniform unit. When both coordinates are units, \(X\) is uniform independently of the slope. Thus, conditional on the drawn \(X\), primes dividing \(X\) require just a uniform second unit on their entire whole-power support. On the remaining primes the second value is a nonunit with probability \(1/(pZ_p-1)\le1/p\), since every line has weight at least one and \(Z_p\ge1+1/p\). The flags are independent. One uniform gcd ticket on this component, trial-factored and thinned at its exposed primes, supplies them exactly. The expected sum of bases in the ticket is \(\sum_{p\mid \text{component}}p/p\le\log_2 b_0\). At retained primes sample a uniform multiple of \(p\); the square mask preserves that law.

On the still unassigned modulus \(V\) both coordinates are units. After the known normalization and division by \(X\), the masked ratio has exactly the sign-product law above: the probability of a negative sign is \((1-1/p)/(2(Z_p-2/p))\) at \(p\). The remaining digits are uniform in each square class by odd-prime lifting. The local depth formula computes \(Z_p\) at a supplied prime in polynomial bit time. Hence the physical second coordinate modulo \(V\) is a known unit multiple of a hidden sign-product variable. All complementary powers \(K=b_0/V\) already have a sampled second residue \(y_K\). These components stay conditionally independent.

Write the full second value as \(y_K+K j\), with \(j\) a known unit-affine function of that hidden variable modulo \(V\). For multiplier \(c\) and offset \(d\), set \(h=\gcd(c,V)\). Every canonical value of \(cY+d\bmod b_0\) is in one known coset modulo \(Kh\). Number its positions starting at zero and in increasing order. Their indices modulo \(V/h\) are a unit-affine function of the projection of the sign-product variable, because \(c/h\) is a unit modulo \(V/h\). The projection retains exactly the local sign parameters at bases still present and integrates out the others. At a supplied remaining base its original exponent is recovered by division of \(b_0\). Intersect the requested cyclic interval with the coset to obtain a cyclic interval of indices using integer divisions. Apply the bit algorithm on this reduced modulus, treating modulus one directly. Its running time is uniform over the drawn \(X\), the visible CRT components and the chosen interval.
