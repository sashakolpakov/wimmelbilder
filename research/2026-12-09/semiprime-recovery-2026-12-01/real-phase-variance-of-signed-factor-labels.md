# Real-phase variance of signed factor labels

Fix \(D>0\), an integer \(N\), and an odd prime \(\ell\le D\log(2N)\) with \(\ell\nmid N\). Let \(H:\mathbb F_\ell^2\to\mathbb R\) be any table even in each argument separately. It can depend on \(N\) and \(\ell\). Define its part symmetric under interchange and its mean square on unit pairs by
\[
 H_s(a,b)=\frac{H(a,b)+H(b,a)}2,\qquad
 S^2=\frac{1}{(\ell-1)^2}\sum_{a,b\in\mathbb F_\ell^\times}H_s(a,b)^2.
\]
Use the plain bilateral Gaussian at \(T=1\), with the axes removed in the series itself. In terms of \(e(x)=\exp(2\pi i x)\), the reading and its real uniform-phase estimator are
\[
 B_H(\alpha)=\frac{e^{2\pi}}2
 \sum_{\substack{m,j\in\mathbb Z\\ |m|,|j|\ge2}}
        H(m,j)e^{-\pi(m^2+j^2)/N}e(mj\alpha),
 \qquad
 G(\alpha)=\Re\{e(-N\alpha)B_H(\alpha)\},\qquad \alpha\sim U[0,1].
\]
The table arguments are residues modulo \(\ell\). For all sufficiently large \(N\) depending only on \(D\),
\[
       \operatorname{Var}G\ \gg_D\
       \frac{NS^2}{(\log N)^2\log\log N}.                                      \tag{1}
\]
This includes every fixed odd prime grid. A bound in terms of the largest absolute unit-pair entry of \(H_s\) follows by using \(S^2\ge\|H_s\|_{\infty,\times}^2/(\ell-1)^2\). Values on either zero coordinate are unrestricted. Swapping \(m,j\) leaves the Gaussian and its phase fixed, so the antisymmetric part sums to zero identically.

When \(N=pq\) with distinct primes, the mean is \(2e^{-\pi(q-p)^2/N}H_s(p,q)\). For a signed one-index contrast \(H(a,b)=h(b)\), with \(h\) real and even, the squared norm is \(\tfrac12[\operatorname{mean}_{a\ne0}h(a)^2+(\operatorname{mean}_{a\ne0}h(a))^2]\). The underlying Gaussian and its individual nonnegative label projections were analyzed previously. Here the real variance bound allows signed joint contrasts at the same phase. [Plain Gaussian reading and previous variance bounds](equal-strength-fourier-labels-at-every-factor-ratio.md)

## Prime products give energy before taking the real part

Write \(a_r=\int_0^1 B_H(\alpha)e(-r\alpha)\,d\alpha\). The series converges absolutely. We may replace \(H\) everywhere by \(H_s\). Folding signs shows \(a_{-r}=a_r\in\mathbb R\), hence \(B_H\) is real and even. Take primes
\[
 u\in[11/10,9/8]\sqrt N,\qquad v\in[7/6,6/5]\sqrt N.
\]
These intervals are disjoint. Each \(r=uv\) lies in \(I=[6N/5,3N/2]\), and no two choices give the same integer \(r\). At \(r\) the only surviving positive divisor pairs are \((u,v)\) and \((v,u)\). Their two negative counterparts give
\[
        a_r=2e^{2\pi}e^{-\pi(u^2+v^2)/N}H_s(u,v).
\]
The prefactor of \(H_s\) is bounded below by a positive constant throughout these intervals.

For every unit residue \(a\bmod\ell\), each interval contains \(\gg_D\sqrt N/((\ell-1)\log N)\) primes of that residue. Indeed, at the endpoints \(x\asymp\sqrt N\) one has \(\ell\le(\log x)^2\) for large \(N\). The Siegel–Walfisz prime-count estimate has error \(O(xe^{-c\sqrt{\log x}})\), smaller than the difference of the two main terms for either fixed relative interval, uniformly in \(\ell,a\). Multiplying the two counts for each ordered residue pair gives
\[
                  \sum_{r\in I\cap\mathbb Z}|a_r|^2
                       \gg_D \frac{NS^2}{(\log N)^2}.                        \tag{2}
\]
The uniform threshold in \(N\) may be ineffective. [Walfisz, *Zur additiven Zahlentheorie II*](https://doi.org/10.1007/BF01218882) · [Montgomery–Vaughan, Corollary 11.21, equation (11.37)](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=25)

## Controlling cancellation with the reflected frequencies

Since \(G=B_H\cos(2\pi N\alpha)\), its real Fourier coefficients satisfy \(2\widehat G(k)=a_{k-N}+a_{k+N}\). Coefficients on the other side of \(N\) can have either sign. Iterate the identity upwards. Put \(J=\lceil\log(2+\log N)\rceil\). For each integer \(r\in I\), use \(J_r=J\) unless \(\ell\mid r+2JN\), in which case use \(J+1\). Since \(\ell\nmid 2N\), the final index \(s_r=r+2J_rN\) is always a unit modulo \(\ell\). Telescoping gives
\[
   a_r=2\sum_{j=0}^{J_r-1}(-1)^j\widehat G(r+(2j+1)N)+(-1)^{J_r}a_{s_r}.
\]
The bands \(I+(2j+1)N\) are disjoint and avoid frequency zero. Cauchy–Schwarz and Parseval for the centered real estimator now give
\[
   \sum_{r\in I\cap\mathbb Z}|a_r|^2
      \le 8(J+1)\operatorname{Var}G
        +2\sum_{r\in I\cap\mathbb Z}|a_{s_r}|^2.                            \tag{3}
\]

At a positive unit frequency \(s\), every divisor pair consists of units modulo \(\ell\). Its coefficient satisfies
\[
     |a_s|\le e^{2\pi}\tau(s)(\ell-1) S\,e^{-2\pi s/N},
\]
by \(m^2+j^2\ge2|mj|\) and the unit-pair supremum bound. The \(s_r\) are distinct and lie between \(2JN\) and \((2J+4)N\). Also \(\sum_{s\le x}\tau(s)^2\le x(1+\log x)^3\), since at a prime power \(p^k\) one has \((k+1)^2\le\binom{k+3}{3}\), and the mean bound for the ordered four-divisor function follows by summing over three factors. Consequently the final sum in (3) is
\[
      O\!\left((\ell-1)^2 S^2\,N(J+1)
                 (1+\log((2J+4)N))^3e^{-8\pi J}\right)
       =o_D\!\left(\frac{NS^2}{(\log N)^2}\right)
\]
for \(S>0\). This choice of final indices avoids any norm bound on the zero-coordinate entries. Combining (2) and (3) proves (1). If \(S=0\) the inequality is immediate.

For independent averages of this literal real reading, the mean-square error equals its variance divided by the number of samples. The theorem gives a lower bound for that error, including for signed combinations chosen for a fixed input. A probability-of-error bound or a lower bound for a different integration rule would require additional information.
