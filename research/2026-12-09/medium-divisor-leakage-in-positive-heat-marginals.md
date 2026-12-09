# Medium divisors in the positive heat marginals

Let \(N,H,D\) be positive integers. For a positive integer \(n\), let \(r_D(n)\) be the part of \(\sigma_1(n)\) contributed by its unordered factor pairs with both operands greater than \(D\). A pair \(x<y\) contributes \(x+y\), and the diagonal pair contributes \(x\). This is the residual after the physical small-divisor subtraction. [Divisor-pair convention and subtraction](physical-divisor-subtraction-and-squared-cusp-readings.md#an-exact-correction-from-small-divisors)

For a real heat time \(t>0\), put \(W=\lfloor 1/(tH)\rfloor\). The common normalization by \(e^{tN}\) gives aliases \(n=N+jH\) with multiplier \(e^{-tjH}\). In particular \(e^{-tjH}\ge e^{-1}\) throughout \(1\le j\le W\). For a supplied integer \(d\ge1\), the ordinary marginal with shift \(j\) divisible by \(d\) equals
\[
 \sum_{\substack{j\in\mathbb Z,\ d\mid j\\N+jH>0}}
                        r_D(N+jH)e^{-tjH}.
\]
Its central term is \(r_D(N)\). The bounds below count named divisors of other positive integers in this actual progression.

## Nonnegative mixtures

Take \(d\le Y\). Choose an integer \(K>D\) with \(2K<\sqrt N\), \(K\ge C\log(2YH)\), and \(4YK\le W\), with a sufficiently large absolute \(C\). For each \(d\), there are \(\gg K/\log K\) primes \(\ell\in[K,2K]\) coprime to \(dH\). Indeed the prime number theorem gives \(\gg K/\log K\) primes here, and at most \(\log(dH)/\log K\) can divide \(dH\). The constant can cover all bounded \(K\) by imposing a fixed absolute minimum.

For each such \(\ell\), the condition \(\ell\mid N+dHv\) specifies one residue \(v\bmod\ell\). There are at least \(\lfloor W/(d\ell)\rfloor\ge W/(2d\ell)\) hits with \(1\le dv\le W\). Each contributes a surviving pair \((\ell,(N+dHv)/\ell)\) of weight at least \(N/\ell\), since \(D<\ell<\sqrt{N+dHv}\). If two primes hit the same integer, they are distinct smaller factors, and both pairs contribute. Consequently
\[
  \sum_{\substack{1\le j\le W\\ d\mid j}}r_D(N+jH)e^{-tjH}
                         \gg \frac{NW}{dK\log K}.                         \tag{1}
\]
For any nonnegative coefficients \(\lambda_d\) with \(\sum_{d\le Y}\lambda_d=1\), the positive off-center terms of the mixture therefore total at least a constant times \(NW/(YK\log K)\). The minimum over these \(d\) obeys the same lower bound. Both statements allow choices depending arbitrarily on \(N\). Truncating the heat series preserves (1) whenever the retained positive shifts include \(1\le j\le W\).

## Filters with signed coefficients and polynomial marks

Keep a base condition \(d\mid j\) and use \(v=j/d\), \(W'=\lfloor W/d\rfloor\). Consider the pointwise filter
\[
 f(v)=\sum_{\alpha\in\mathcal F} P_\alpha(v)e(\alpha v),\qquad
 e(u)=\exp(2\pi i u),\qquad f(0)=1,
\]
where \(\mathcal F\) has \(S\) distinct frequencies modulo one of reduced denominator at most \(Y\), and the complex polynomials have degree at most \(r\). One may specialize a filter in \(j\) to \(j=dv\), merging equal frequencies first. Assume \(K>D,\ K>Y,\ 2K<\sqrt N\), and \(K\ge C\log(2dH)\). For an absolute constant \(C'\), suppose
\[
                 W'\ge C' K(r+1)^2Y^2\log(2S).                         \tag{2}
\]
Then the genuine absolute off-center mass satisfies
\[
 \sum_{v=1}^{W'}r_D(N+dHv)e^{-tdHv}|f(v)|
                      \gg \frac{NW'}{S(r+1)^2K\log K}.                \tag{3}
\]
When \(f(v)\ge0\) on these sites, (3) directly bounds their positive contribution to the filtered scalar. If the filter has negative or complex values elsewhere, the signed total can cancel.

To prove (3), set \(A=\max_{\alpha,\,[0,W']}|P_\alpha|\), so \(A\ge1/S\). Choose \(\alpha_*\) attaining the maximum at \(v_0\). Markov's inequality on the real interval gives \(\max|P'_\alpha|\le2r^2 A/W'\), including for complex polynomials by projecting a derivative onto its own direction. Choose a one-sided interval \(I\subset[0,W']\) with endpoint \(v_0\) and length \(W'/(16(r+1)^2)\). Throughout \(I\), \(P_{\alpha_*}\) stays within \(A/8\) of its peak value. Each \(P_\alpha\) has variation at most \(A/8\) there.

For a prime \(\ell\in[K,2K]\) coprime to \(dH\), restrict to \(v\in I\cap[1,W']\) in the class \(\ell\mid N+dHv\). Demodulate by \(e(-\alpha_*v)\). The matched summand has real part at least \(7A/8\) per site after a common unit rotation. For another \(\alpha\), geometric summation on this progression followed by summation by parts bounds its absolute contribution by \(C_1 A/\|\ell(\alpha-\alpha_*)\|\), with \(\|\cdot\|\) the distance to the nearest integer. Since \(\ell>Y\) is prime, multiplication by \(\ell\) preserves distinctness of all the frequencies modulo one. The resulting rational points still have denominators at most \(Y\) and mutual spacing at least \(1/Y^2\) around the circle. Ordering them by distance to the matched frequency bounds the sum of these reciprocals by \(O(Y^2\log(2S))\). Condition (2) ensures there are \(\gg W'/(\ell(r+1)^2)\) sites and the matched contribution dominates all others by at least a factor of two. The triangle inequality now gives
\[
 \sum_{\substack{v\in I\cap[1,W']\\ \ell\mid N+dHv}}|f(v)|
                      \gg \frac{W'}{\ell S(r+1)^2}.
\]
Multiply by \(e^{-1}N/\ell\) for the actual retained divisor pair and sum over the eligible primes, as in (1). No bound on the coefficients, on cancellations within a single value of the filter, or on the joint period was used.

## The divisor-sum scale

In the heat application let \(H\asymp\sqrt N\) be a power of three, \(m\asymp\log N\), and \(t\asymp m/H^2\). Thus \(W\asymp H/m=N^{1/2+o(1)}\). For \(D,Y,d,r+1=N^{o(1)}\), one has \(S\le O(Y^2)\). Taking \(K\) just above a sufficiently large constant times \(D+Y+\log(2dH)+1\) meets all numerical cutoffs for sufficiently large \(N\). Both lower bounds are then \(N^{3/2-o(1)}\), while the entire uncorrected center has \(\sigma_1(N)\le N\tau(N)=N^{1+o(1)}\). Even the window of positive shifts alone dominates the center for target-retaining nonnegative filters of this form. The argument certifies the size of the background. Extracting the center by an independently computed subtraction, or by cancellation of genuinely signed contributions, requires a separate estimate.
