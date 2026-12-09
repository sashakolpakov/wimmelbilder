# What size weighting buys in a balanced Fourier reading

Let \(N=pq\) with distinct primes \(5\le p<q\) and \((2/N)=-1\). The test for \(3\mid N\) can be performed separately. Write \(g=q-p\), \(H=\lfloor\sqrt N\rfloor\), and \(\chi=\chi_8=(2/\cdot)\). Each sign of \(\chi\) names exactly one prime row. A draw from the angular bin \(k\bmod4\) of either named row is already available in expected \(\operatorname{poly}(\log N)\) bit operations. This is the prime-row proposal before adding nondivisor rows. [Exact named-row law](two-prime-angular-readings-modulo-four.md#drawing-the-prime-row-contribution)

For any public integer \(1\le D\le H\), consider this modified measurement. If \(g\le D\), give prime row \(h\) probability \(h/(p+q)\). If \(g>D\), use equal probabilities. Return its angular bin. **An exact draw costs**
\[
  \operatorname{poly}(\log N)\bigl(1+D^3/N\bigr)
\]
**in expectation on every input in the stated domain.** The algorithm only receives \(N,D\). It requires no promise that the hidden gap is inside the window.

## An exact mixture

Put \(\lambda=D/(2H)\). With probability \(1-\lambda\), choose the row sign by a fair coin. On the remaining branch test integers \(a\) from \(\lceil\sqrt N\rceil\) while \(4a^2\le 4N+D^2\) for whether \(a^2-N\) is a square. If there is no such square, choose the sign fairly. A square gives the pair \(a\pm\sqrt{a^2-N}\). The trivial pair has gap \(N-1>D\), so this test succeeds exactly when \(g\le D\), including equality.

On success let \(r\) be the \(\chi\)-positive prime and \(t\) the other prime. Choose the positive sign with probability
\[
  \frac12+\frac{r-t}{2\lambda(r+t)} .
\]
This is a rational probability since \(|r-t|\le D\le \lambda(r+t)\). Averaging over the two branches gives \(r/(r+t)\) for the positive sign inside the window, and \(1/2\) outside. Finally use fresh randomness for the existing exact angular sampler for the chosen sign. This independence gives the specified weighted mixture even when earlier decisions reveal the factorization.

The scan tests at most
\[
  1+\sqrt{N+D^2/4}-\sqrt N
  \le 1+\frac{D^2}{8\sqrt N}
\]
integers. The square tests and exact rational coins cost polynomially many bit operations in \(\log N\) per test or coin in expectation. Multiplication of the scan cost by \(\lambda\) proves the displayed cost per draw. Taking \(D=\lfloor N^{1/3}\rfloor\) gives a polynomial-logarithmic expected cost per draw.

## How much ordering information comes back

Read \(Z=\chi(2k+1)\) from the returned bin. On a prime row \(h\ge5\), its mean is \(\chi(h)\kappa(h)\), where \(\kappa\) is bounded above and below by positive absolute constants and \(1/(3x^2)<\kappa'(x)<2/x^2\) on \(x\ge5\). [Exact four-bin calculation](exact-ordering-signal-in-the-two-prime-reading.md)

Inside the window,
\[
 \mathbb E Z
   =\chi(q)\frac{q\kappa(q)-p\kappa(p)}{p+q}.
\]
The derivative of \(x\kappa(x)\) is bounded above and below by positive constants. Since \(p+q=\sqrt{4N+g^2}\) and \(g\le D\le H\), the magnitude of this mean is \(\Theta(g/\sqrt N)\). The equal mixture has the same sign with magnitude \(\Theta(g/N)\). Outside the window the law is exactly the equal mixture.

Inside the window, with \(g\le D\) and \(g\asymp D\asymp N^{1/3}\), the change increases the contrast from order \(N^{-2/3}\) to order \(N^{-1/6}\). Ordinary sign estimation from independent returned signs consequently has sample scale \(N^{1/3}\) for constant error. The upper bound is Hoeffding's inequality. The corresponding lower bound applies to the experiment of distinguishing Bernoulli means \(+b\) and \(-b\) from independent signs alone, where one draw has relative entropy \(O(b^2)\). An algorithm with the public integer or access to the scan has additional information. In particular, on this gap range one full scan already finds the factors in \(O(N^{1/6})\) square tests. The inexpensive single draw comes from invoking that search rarely.

## Which input split the elementary estimates justify

Write \(W=\lceil\exp(C(\log N)^{1/4}(\log\log N)^{3/4})\rceil\) for a fixed \(C>0\) and sufficiently large \(N\). Trial division through \(W\) covers \(p\le W\). The square-test count above covers \(g\le N^{1/4}\sqrt W\) in \(O(W)\) tests. Both tests have public budgets and any factor found is directly verifiable, so there is no need to know which range holds before running them.

The residual includes both balanced pairs with \(3/2\le q/p\le2\) and unequal-size pairs such as \(p=N^{1/3+o(1)}\). A two-way split by factor ratio alone does not discharge either residual case. The Fourier reduction has a separate use of balance, between a period and its cofactor after public padding. It extends the conditional measurement problem across factor ratios. [Factor-size bands](factor-size-bands-for-folded-fourier-readings.md#consequences-for-the-split) · [Balanced-period reduction](one-balanced-fourier-reading-for-general-inputs.md)

## An analytic comparison for factors a constant ratio apart

On the balanced subfamily \(3/2\le q/p\le2\), the gap is \(\Theta(\sqrt N)\). A different question is whether a signed expectation for this subfamily can be evaluated directly. Define the imprimitive character \(\eta_N(a)=\chi(a)\mathbf1_{(a,N)=1}\). Its coefficients are public. For real \(s>0\) one has
\[
 C_N(s)=\frac{L(s,\eta_N)}{L(s,\chi)}-(1-N^{-s})
       =t^{-s}-r^{-s}
       =2N^{-s/2}\sinh\!\left(\tfrac{s}{2}\log(r/t)\right)
\]
where the quotient is taken at nonzeros of \(L(s,\chi)\) or by continuous extension. This follows by removing the two Euler factors. Thus \(C_N(1)=(r-t)/N\) has size \(\Theta(N^{-1/2})\) on this subfamily, while \(C_N(1/\log N)\) has size \(\Theta(1/\log N)\). The latter centered *unnormalized* value has size \(\Theta(1/\log^2 N)\), since \(L(0,\chi)=0\) and \(L'(0,\chi)=\log(1+\sqrt2)\). For the derivative, expand the four Hurwitz zeta functions with signs \(+,-,-,+\) at \(1/8,3/8,5/8,7/8\). Gamma reflection gives \(\log(\sin(3\pi/8)/\sin(\pi/8))\). [Hurwitz zeta derivative](https://dlmf.nist.gov/25.11.E18) · [Gamma reflection](https://dlmf.nist.gov/5.5.E3)

There is a specific cost gap. The primitive prefix sum has absolute value at most one. Inclusion and exclusion give four shifted prefix sums for \(\eta_N\), with absolute sum at most four after combining them. Abel summation therefore bounds the direct-series tail after \(T\) terms by \(8T^{-s}\). At \(s=1/\log N\), using this bound to certify the required raw accuracy takes a cutoff \((C\log^2 N)^{\log N}\) for a sufficiently large constant \(C\). This is only a sufficient cutoff for direct summation. The fast high-precision theorem for a fixed character has a different hypothesis. Here \(\eta_N\) varies with \(N\), and reduction to its fixed inducing character uses the two Euler factors that contain the unknown ordering. [Johansson, Theorem 1 and the discussion following equation (2)](https://arxiv.org/pdf/2110.10583#page=2)

The gap-window mixture prices an actual individual reading. The analytic identity identifies a larger signed contrast for factors a constant ratio apart. Evaluating that contrast from \(N\) within \(L_N[1/4,O(1)]\), or obtaining a complete factorization at that cost by these readings, remains open.
