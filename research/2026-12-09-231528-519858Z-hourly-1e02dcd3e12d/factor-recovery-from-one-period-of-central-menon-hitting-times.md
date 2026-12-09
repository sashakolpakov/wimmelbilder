# Factor recovery from one period of central Menon hitting times

Suppose \(n=pq\) for unknown distinct odd primes \(p<q\). On each trial, choose a fresh uniform divisor of \(n\) and draw independent words from its Menon grid. The four zero probabilities are \(1/B\) for \(B=1,p-1,q-1,(p-1)(q-1)\). The observation is the residue of the \(k\)-th zero time \(T_k\) modulo a single period \(M\) if \(T_k\le J\), and a miss symbol otherwise. [Hitting times and grids](a-fixed-binary-digit-of-a-central-menon-hitting-time.md)

Write \(L=\lceil\log_2 n\rceil\) and take an integer \(1\le D\le L\). Use the smallest power of two \(M\) with \(DM^2\ge n^2\), so
\[
                         n/\sqrt D\le M<2n/\sqrt D .
\]
There is a written menu of \(O(L)\) quotas \(k\asymp n\), all at the same \(M\) and at horizon \(J=k\lceil\sqrt n\rceil\). Independent samples at these entries give a verified proper factor in \(\exp(O(D))\operatorname{poly}(L)\) expected calls and other bit work outside the supplier. Thus \(D=O(\log(2L))\) gives polynomial overhead. For \(D=O((\log n)^{1/4}(\log\log n)^{3/4})\) the overhead is \(L_n[1/4,O(1)]\). This prices the receiver for the stated observation. The [exact residue sampler](periodic-residues-of-a-central-menon-hitting-time.md) has its own acquisition cost at these parameters.

## Separating the smaller grid

Put \(s=\lceil\sqrt n\rceil\) and \(u=40\lceil\sqrt D\rceil+20\). Test divisibility of \(n\) by the integers in \([s-u,s+u]\cap[2,n-1]\), returning any proper divisor. A miss implies \(s>u\), \(p-1\le s-u\) and \(q-1\ge s+u\). We can also factor directly by trial division if \(\sqrt n\le720000D^{3/2}\); this guard costs polynomial work in \(D,L\) whenever used. Squaring gives integer comparisons for all these guards.

Let \(K_0=M\lceil1024n/M\rceil\) and \(m=\lceil\log_2 s\rceil\). For \(i=0,\ldots,m-1\) set
\[
               k_i=K_0+M/2^{i+1},\qquad J_i=k_i s .
\]
Outside the trial-division guard, \(M\ge2^m\), since \(2^m\le2s\le4\sqrt n\le n/\sqrt D\). Each \(k_i\) is integral and lies between \(1024n\) and \(1028n\). Every entry has \(O(L)\) written bits.

Write \(k=k_i\), \(J=ks\). On grid \(B\) the number of zeros through \(J\) is binomial of mean \(\mu=ks/B\). For \(B=p-1\), a lower Chernoff bound gives
\[
             \Pr(T_k>J)\le \exp[-k(s-B)^2/(2sB)].
\]
On either larger grid, \(B\ge s+u\). The upper-tail bound gives \(\Pr(T_k\le J)\le\exp[-(k-\mu)^2/(2k)]\). Here \((B-s)/B\ge u/(s+u)\ge u/(2s)\). Since \(s\le2\sqrt n\), all three error probabilities are at most \(e^{-32u^2}\). The deterministic grid has \(T_k=k\) and always hits.

Let \(e_M(x)=\exp(2\pi\mathrm{i} x/M)\). Give an observation the complex score \(Z_i=e_M(T_k)\) on a hit and zero on a miss. Subtracting the known deterministic contribution gives
\[
  \left|4\mathbb E Z_i-e_M(k_i)-\mathbb E_{B=p-1} e_M(T_{k_i})\right|
                      \le3e^{-32u^2}.                                \tag{1}
\]
The expectation on the right inside the absolute value is over the entire infinite-sequence hitting time at the smaller prime.

## Reading successive bits at the same period

Set \(B=p-1\), \(r=1-1/B\), and \(\theta=2\pi/M\). The characteristic function of one positive geometric waiting time is \(\phi(\theta)=(1-r)e^{\mathrm{i}\theta}/(1-r e^{\mathrm{i}\theta})\). The full time is the sum of \(k_i\) independent waiting times, so its characteristic function is \(\phi(\theta)^{k_i}\). Write \(A_i=|\phi(\theta)|^{k_i}\). Its explicit modulus gives
\[
 \log A_i=-\tfrac{k_i}{2}\log(1+4B(B-1)\sin^2(\theta/2))
       \ge -k_i B^2\theta^2/2\ge-21000D .
\]
Use the continuous argument starting at \(\theta=0\). The series for \(-\log(1-r e^{\mathrm{i}\theta})\) gives \(\arg\phi(\theta)=\theta+\sum_{j\ge1}r^j\sin(j\theta)/j\). Replacing each sine by its linear part gives \(B\theta\); the error is bounded by \(|\theta|^3\sum j^2r^j/6\le B^3|\theta|^3/3\). At our quotas this yields
\[
   \mathbb E_B e_M(T_{k_i}) =
     A_i\exp\left(2\pi\mathrm{i}\frac{B}{2^{i+1}}+\mathrm{i}\delta_i\right),
       \qquad |\delta_i|\le 90000D^{3/2}/\sqrt n\le1/8 .             \tag{2}
\]
The term \(K_0B/M\) is an integer. This choice of quota keeps the period fixed while exposing a different bit of the same grid size.

Use the public lower bound \(g=2^{-32000D}\le A_i\). Equation (1) has error less than \(g/16\). From independent records estimate each complex number \(4\mathbb E Z_i-e_M(k_i)\) with absolute error at most \(g/8\). Separate real and imaginary Hoeffding estimates use \(O(g^{-2}\log(2L))\) trials per entry for simultaneous success probability at least \(9/10\). Evaluating the public roots of unity and accumulating the averages to \(O(D+L)\) fractional bits suffices, with an absolute enlargement of the sampling constant to leave a rounding margin.

Starting with \(b_0=0\), maintain \(b_i=B\bmod 2^i\). Multiply the estimate at entry \(i\) by \(\exp(-2\pi\mathrm{i} b_i/2^{i+1})\). In (2) the resulting real part is \((-1)^{\operatorname{bit}_i(B)} A_i\cos\delta_i\). Its magnitude before the errors exceeds \(0.99g\), so its sign gives bit \(i\). Adjoin that bit and proceed. Since \(B<s\le2^m\), the menu covers all possible nonzero bits. Test whether the resulting \(B+1\) divides \(n\) properly and restart with fresh samples on failure. This verifies every returned factor and gives the expected bounds.

Given the factors, one can draw each marked observation in polynomial expected bit work by sampling the grid and its terminal binomial count, then locating the \(k\)-th success by hypergeometric bisection on a hit. The unmarked central hit also has a polynomial expected sampler on this menu with only \(n\) supplied. [Central-hit construction](a-fixed-binary-digit-of-a-central-menon-hitting-time.md#sampling-the-unmarked-event)

The phase choice and truncation estimates were developed in discussion.
