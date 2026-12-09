# Divisor sums from polynomial-power guarded profile values

On the full dyadic product guard, fine relative values of a positive profile at \(O(L^2)\) rational poles determine the exact sum of squared divisors of \(N\), where \(L=\operatorname{bitlen}(N)\). The numerical exponent is \(32L\), and the requested relative precision is \(8L+8\) bits. The receiver uses the same global values for two moments and takes a ratio of positive rational sums. Its additional bit work is polynomial. The cost of evaluating the globally guarded profile at each pole remains a source requirement. The earlier global receiver uses \(O(L)\) factor-two readings and an exponent of order \(NL\). [Earlier global-value receiver](semiprime-recovery-2026-12-01/factor-recovery-from-global-guarded-profile-values.md)

## The source and its two moments

Handle small inputs, even factors, prime inputs and perfect squares directly or by reduction to the square root. For the scalar calculation assume \(N\ge64\) is an odd nonsquare composite. Write \(M=2^{L-1}\), so \(N/2<M<N\), and keep the same set of integer words at all poles,
\[
  \Omega=\{(x,y):2\le x<y<N,\quad n=xy\ge N,\quad xy\equiv N\bmod M\}.
\]
Both coordinates are odd. At a positive rational parameter \(\delta\), request the single value
\[
       S_\delta=\sum_{\Omega}\left(\frac{y-x}{4xy+\delta(y-x)^2}\right)^{2E},
       \qquad E=32L ,
\]
within multiplicative error \(1\pm\epsilon,\ \epsilon=2^{-8L-8}\). The corresponding pole is \(1-\delta\). The contract is for the actual sum on all classes of \(\Omega\). Its construction and all preprocessing are charged. Every sum is positive because \(\Omega\) contains a proper factor pair. The exact profile identity holds at this numerical exponent. [Guarded profile and kernel identity](semiprime-recovery-2026-12-01/explicit-visible-profiles-on-a-dyadic-product-guard.md)

Put \(\alpha=4n/(y-x)^2,\ v=\log\alpha,\ K(s)=\operatorname{sech}^{2E}(s/2)\), using natural logarithms. The rescaled reading satisfies
\[
       h(t)=(16Ne^t)^E S_{e^t}
         =\sum_{\Omega}(N/n)^E K(t-v).
\]
For \(q=0,1\), let \(K_q(s)=e^{-qs}K(s)\) and \(c_q=\int_{\mathbb R}K_q(s)\,ds\). Substitution \(u=e^s\) gives \(c_q=4^E\operatorname{Beta}(E-q,E+q)>0\). Translation yields
\[
       A_q=c_q^{-1}\int_{\mathbb R}e^{-qt}h(t)\,dt
           =\sum_{\Omega}(N/n)^E\alpha^{-q}.                         \tag{1}
\]
The positive combination \(D=2N A_0+4N A_1\) assigns each word the mark \(2N+N(y-x)^2/n\). At a true pair \(n=N\), this equals \(x^2+y^2\). Every proper divisor other than \(1,N\) occurs exactly once among the two coordinates of the ordered true pairs, since \(N\) is nonsquare. Their total is \(\sigma_2(N)-1-N^2\), where \(\sigma_2(N)=\sum_{d\mid N}d^2\).

Every mark is less than \(2N^2\), and there are fewer than \(N^2\) words. A false word has \(n\ge N+M>3N/2\). In particular
\[
  0<D\le2N^4,\qquad
  0\le D-(\sigma_2(N)-1-N^2)\le2N^4(2/3)^E<1/16 .                 \tag{2}
\]
The last bound follows from \(N<2^L\), \(E=32L\), and \((2/3)^2<1/2\).

## One rational grid for both moments

Choose \(J=32L,\ \eta=\log(1+1/J),\ I=32LJ\), and \(\delta_i=(1+1/J)^i\) for \(-I\le i\le I\). For a center \(v\), define the translated trapezoid
\[
             T_q(v)=\eta\sum_{i=-I}^I K_q(i\eta-v).
\]
For every word and also for the reference center \(v=0\), we have
\[
                    |T_q(v)/c_q-1|\le\epsilon .                      \tag{3}
\]
Here \(4/N<\alpha\le4N^2\) even at false words, so \(|v|\le2L\).

To prove (3), take the Fourier transform with phase \(e^{-i\omega s}\). On each line of imaginary part \(\pm1\),
\[
       |K_q(s\pm i)|\le \cos(1/2)^{-2E}K_q(s).
\]
This follows from \(|\cosh((s+i)/2)|^2=\cosh^2(s/2)-\sin^2(1/2)\). The kernel is holomorphic in this strip and decays exponentially at each real end, uniformly in the strip. Contour shifting therefore gives \(|\widehat K_q(\omega)|\le c_q\cos(1/2)^{-2E}e^{-|\omega|}\). Periodizing \(K_q\) at spacing \(\eta\) gives Fourier coefficients \(\widehat K_q(2\pi j/\eta)/\eta\). Both sums converge absolutely, and translation only changes the phase of each coefficient. The infinite trapezoid thus has relative error at most
\[
         \frac{2\cos(1/2)^{-2E}}{e^{2\pi/\eta}-1}<\epsilon/2 ,
\]
using \(\eta\le1/J,\ J=E\), and \(\cos(1/2)^{-2}<2\). A related log-coordinate trapezoid is available for the asymmetric beta kernel. [Fine asymmetric beta quadrature, uniform strip estimates and trapezoid](semiprime-recovery-2026-12-01/fine-asymmetric-beta-quadrature.md)

For truncation, \(K_q(s)\le4^E e^{-(E-1)|s|}\). Also \(c_q\ge1/(2\sqrt E)\) by integrating on \(|s|\le1/\sqrt E\), using \(\cosh(s/2)\le e^{s^2/8}\). Since \(1/(2J)\le\eta\le1/J\), we have \(I\eta-|v|\ge14L\). Summing the omitted geometric tails gives relative error at most
\[
       \frac{4\sqrt E\,\eta\,4^E e^{-14L(E-1)}}
            {1-e^{-(E-1)\eta}} <\epsilon/2 .
\]
Indeed \((E-1)\eta\ge1/4\) and \(L\ge7\). This proves (3).

## Rational normalization, rounding and cost

For each \(q\), use the exact positive rational reference denominator
\[
             B_q=\sum_{i=-I}^I\delta_i^{-q}
                      \left(\frac{4\delta_i}{(1+\delta_i)^2}\right)^E .
\]
It equals \(T_q(0)/\eta\). With the supplied readings form
\[
      \widetilde A_q=
         \frac{\sum_{i=-I}^I\delta_i^{-q}(16N\delta_i)^E
                                    \widetilde S_{\delta_i}}{B_q}.
\]
For each word the exact numerator contribution is \((N/n)^E\alpha^{-q}T_q(v)/\eta\). By (3), positivity, and the relative source contract, the ratio \(\widetilde A_q/A_q\) lies between \((1-\epsilon)^2/(1+\epsilon)\) and \((1+\epsilon)^2/(1-\epsilon)\). Thus both moments have relative error at most \(4\epsilon\). The implementation uses rational nodes and weights throughout, including the reference sum.

By (2), \(2N\widetilde A_0+4N\widetilde A_1\) is within \(8\epsilon N^4+1/16<1/2\) of the true integer contribution. Round to the nearest integer and add \(1+N^2\) to obtain \(\sigma_2(N)\). Bach, Miller and Shallit give expected polynomial additional work for complete factorization from this one exact value for fixed \(k=2\), including repeated prime factors. The earlier negative-binomial moment receiver gives the same divisor statistic using a different aggregate. [Bach, Miller and Shallit, §§4–5, Theorem 6](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7) · [Negative-binomial moment receiver and single-value justification](divisor-recovery-from-negative-binomial-prefixes-and-moments.md)

There are \(2I+1=O(L^2)\) distinct global queries. Each rational \(\delta_i\) has \(O(L^2\log(L+1))\)-bit numerator and denominator, and \(|\log\delta_i|\le32L\). The numerical powers in the reconstruction have degree \(O(L)\). A dyadic mantissa and a signed binary exponent suffice for each reading. Every positive summand has log magnitude \(O(EL)\), so an accurate reading has scientific exponent of absolute size \(O(L^2)\). With a polynomial-length mantissa, it can be expanded for the outer rational arithmetic. Exact sums and quotients of the polynomially many polynomial-height returned or computed rationals have polynomial bit length. The complete invoice is the cost of the actual global queries, including their outputs, plus polynomial bit work for the receiver and expected polynomial work for verified factoring. A Las Vegas supplier with certified relative answers can be charged by its expected work. A supplier with possible incorrect answers needs a separate simultaneous accuracy guarantee.
