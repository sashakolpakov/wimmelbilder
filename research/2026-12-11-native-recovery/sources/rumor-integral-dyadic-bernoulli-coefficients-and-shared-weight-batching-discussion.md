# Integral dyadic Bernoulli coefficients and shared-weight batching

LOCAL discussion only. In the squarefree cyclic CM family, the relevant generalized Bernoulli coefficients are integral. Their norm gives the exact order of the maximal odd anti-class image. This removes extraneous factors from a scalar annihilator and permits constant absolute accuracy before coefficient rounding. A shared-weight algorithm acquires all conjugates from one character inventory. Its proved cost still contains a numerical square root of the conductor; this is no all-input quarter-time result.

The field and its units are supplied by [the external dyadic CM source](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md), 23742 bytes, SHA-256 1eda693ee0b20d5176aee96921db96181dae14dfaa2c04f07e37aaead771ccb2. The primitive characters, Gauss repair and analytic identity are in [the independently reviewed coefficient source](/tmp/rumor-dyadic-cm-stickelberger-acquisition-and-gauss-repair-discussion.md), final 12727 bytes, SHA-256 b359778bdc861abbc309369ba7623fd2815922ee0bc096cc043e686aa381959f. Both remain unchanged. The integrality refinement arose in paired discussion with ROOT; the writer checked the two-weight batching convention, and the fresh auditor independently checked the relative-class-number constant.

## 1. An elementary integrality proof

Let \(N>1\) be odd and squarefree, with \(3\nmid N\). Squarefreeness is a promise. Put
\[
 h=2^{t-2},\quad t\ge3,\quad m=8h,\quad f=mN,\quad
 \zeta=\zeta_{2h},\quad \mathcal A=\mathbb Z[\zeta].
\]
Let \(\omega\) modulo \(m\) satisfy \(\omega(-1)=1,\ \omega(5)=\zeta\). Set
\[
 \epsilon=\begin{cases}1&N\equiv1\pmod4,\\0&N\equiv3\pmod4,\end{cases}
 \qquad \nu=\omega\chi_4^\epsilon,\qquad
 \psi=\nu\chi_N,\qquad \chi_N(a)=\left(\frac aN\right).
\]
The \(h\) odd powers of \(\psi\) are primitive odd characters of conductor \(f\). The Jacobi algorithm and a table of \(O(h)\) powers of 5 evaluate them without factoring \(N\).

For every odd \(j\) we claim
\[
 B_{1,\psi^j}=\frac1f\sum_{a=1}^{f}a\psi^j(a)\in\mathcal A.       \tag{1}
\]
Write \(a=b+mk\), with \(1\le b\le m,\ 0\le k<N\). Since \(m\) is invertible modulo \(N\) and the squarefree \(N>1\) has a nontrivial Jacobi character, \(\sum_k\chi_N(b+mk)=0\). The terms involving \(b\) cancel, so
\[
 N B_{1,\psi^j}
   =\sum_{b=1}^{m}\nu^j(b)\sum_{k=0}^{N-1}
                            k\chi_N(b+mk)\in\mathcal A.         \tag{2}
\]
Oddness of \(j\) gives \(\chi_N^j=\chi_N\), including at nonunits.

Choose \(c\) by \(c\equiv5\pmod m,\ c\equiv1\pmod N\). Then \(\psi^j(c)=\zeta^j\). Permuting \(a\) by multiplication by \(c\) modulo \(f\) and subtracting the integral carry terms gives
\[
                      (c\zeta^j-1)B_{1,\psi^j}\in\mathcal A.    \tag{3}
\]
Modulo \(N\), the multiplier is \(\zeta^j-1\), whose cyclotomic norm is 2. It is therefore a unit of \(\mathcal A/N\mathcal A\). Equations (2)-(3) imply \(N B_{1,\psi^j}\in N\mathcal A\), proving (1). For \(b=B_{1,\psi^{-1}}\), the multiplier is \(c\zeta^{-1}-1\).

The ring \(\mathcal A\) is the full cyclotomic integer ring, with integral basis \(1,\zeta,\ldots,\zeta^{h-1}\). Thus the coefficients \(b_r\) in \(b=\sum_{r<h}b_r\zeta^r\) are rational integers. The general denominator theorem also gives integrality for a primitive conductor having two distinct prime factors; here (2)-(3) prove it without finding those factors. [Stein, Theorem 5.7, printed p. 87](https://wstein.org/books/modform/stein-modform.pdf#page=101).

## 2. Exact odd anti-order and the smaller smoothed scalar

In the supplied family
\[
 F=\mathbb Q(\zeta_{2^t}+\zeta_{2^t}^{-1}),\qquad
 K=F\bigl(\sqrt{-N(2-\theta)}\bigr),\qquad [K:\mathbb Q]=2h.
\]
The source proves \(\mu(K)=\{\pm1\}\) and \(\mathcal O_K^\times=\mathcal O_F^\times\). Hence the Hasse unit index \(Q_K=[\mathcal O_K^\times:\mu(K)\mathcal O_F^\times]\) equals one. The ordinary relative class-number formula is
\[
 \frac{h_K}{h_F}=Q_K|\mu(K)|
       \prod_{\chi\ {\rm odd}}\left(-\frac{B_{1,\chi}}2\right)
       =2^{1-h}\operatorname{Norm}_{\mathbb Q(\zeta)/\mathbb Q}(b). \tag{4}
\]
Here \(h\) is even and the odd characters are precisely the conjugates of \(\psi^{-1}\). The norm is positive by complex-conjugate pairing and is nonzero. The general formula, not a prime-conductor specialization, appears in [Kučera, proof of Theorem 1, printed p. 177](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf#page=11). The same constant follows from \(R_K=2^{h-1}R_F\), \(\Delta_K/\Delta_F=f^h\), and paired functional equations.

Write \(G_K=\operatorname{Cl}(\mathcal O_K)_{\rm odd}\), and let \(\tau\) be complex conjugation. On odd groups, norm and base extension identify \(G_K^+\) with \(\operatorname{Cl}(\mathcal O_F)_{\rm odd}\): their compositions are multiplication by 2 on the base and \(1+\tau\) upstairs. Both are invertible on the respective plus groups. Therefore
\[
 e_{\rm exact}=\operatorname{oddpart}\operatorname{Norm}(b)
                         =|(1-\tau)G_K|.                        \tag{5}
\]
This is an exact group order, not just an annihilator. It concerns maximal classes. An original-order conductor kernel is a separate issue.

For comparison with the frozen smoothed construction, let \(\psi(3)=\zeta^{k_3}\), let \(G=\langle\sigma\rangle\) have order \(2h\), and form
\[
 Q_0(X)=-(1-3X^{-k_3})\sum_{r<h}b_rX^r\bmod X^h+1,\qquad
 P_0(X)=(1-X^h)Q_0(X),                                         \tag{6}
\]
using the degree-below-\(h\) representative of \(Q_0\). These polynomials are integral. Their odd evaluations are twice those of the smoothed Stickelberger element, and their even evaluations vanish. Thus \(P_0(\sigma)=2\Theta^-\) annihilates the same odd anti-image. This follows from the character identity, not by dividing an arbitrary annihilator by \(f\). The resultant Bezout identity gives the nonzero odd annihilator
\[
 e_0=\operatorname{oddpart}|\operatorname{Res}(X^h+1,P_0)|.
\]
The frozen source used \(fP_0\); its odd resultant is exactly \(N^h e_0\). Formula (5) also removes the smoothing factor:
\[
                         e_0=\frac{3^h+1}{2}e_{\rm exact}.      \tag{7}
\]
Indeed \(k_3\) is odd: \(3\equiv-5\pmod8\) makes its real dyadic exponent odd, and the quadratic sign adds at most the even number \(h\). Thus \(\operatorname{Norm}(1-3\zeta^{-k_3})=3^h+1\). Since \(h\) is even, this integer is \(2\pmod8\), so its odd part is \((3^h+1)/2\). The remaining factor \(1-X^h\) contributes only a power of 2.

All these scalars are odd and preserve order-two classes. A proper gcd of an acquired scalar with \(N\) is a verified factor, but no incidence estimate is asserted. The bound \(|B_{1,\psi^j}|\le(f+1)/2\), followed by Fourier inversion, gives \(|b_r|\le(f+1)/2\). Integer norm or resultant arithmetic therefore uses polynomial bit time in \(h,\log f\), and its scalar output has \(O(h(\log f+\log(2h)))\) bits.

## 3. Common weights and constant-accuracy rounding

For odd \(n\), obtain \(k(n)\) with \(\omega(n)=\zeta^{k(n)}\), and put \(\delta(n)=\chi_N(n)\chi_4(n)^\epsilon\). Even \(n\) and nonunits contribute zero. For every odd \(j\),
\[
                          \psi^j(n)=\delta(n)\zeta^{j k(n)}.     \tag{8}
\]
Only one Jacobi evaluation is needed per \(n\). The reviewed primitive-character identity is
\[
 B_{1,\chi}=-\frac{\sqrt f}{\pi}
 \left(W_\chi\sum_{n\ge1}\frac{\bar\chi(n)}n e^{-\pi n^2/f}
       +\sum_{n\ge1}\frac{\chi(n)}n\mathcal F(\pi n^2/f)\right),
 \quad \mathcal F(x)=\sqrt{\pi x}\operatorname{erfc}(\sqrt x)\le e^{-x}.
                                                                    \tag{9}
\]
All our characters have the same conductor and parity, so both real weights are common. [Louboutin, §2, formula (6)](https://www.researchgate.net/publication/221451498_Computation_of_relative_class_numbers_of_imaginary_cyclic_fields_of_2-power_degrees).

Take
\[
 L=\left\lceil\sqrt{\frac f\pi(2\log(2f)+10)}\right\rceil,\qquad
 A=\pi L^2/f.
\]
Integrating the decreasing majorant \(e^{-\pi x^2/f}/x\) bounds the two omitted tails together by \(\sqrt f\,e^{-A}/(\pi A)<1/64\). During a single pass through \(n\le L\), accumulate
\[
 E(X)=\sum_{n\le L}\frac{\delta(n)}n e^{-\pi n^2/f}X^{k(n)},\qquad
 H(X)=\sum_{n\le L}\frac{\delta(n)}n\mathcal F(\pi n^2/f)X^{k(n)}
                         \quad\bmod X^h+1.                     \tag{10}
\]
For \(k\ge h\), subtract the contribution in bucket \(k-h\). Two length-\(h\) Fourier transforms, with the \(\zeta^r\) modulation for the odd evaluation points, supply
\[
 C_j=-\frac{\sqrt f}{\pi}
            \bigl(W_j E(\zeta^{-j})+H(\zeta^j)\bigr)
                          \qquad(j\text{ odd}).                \tag{11}
\]
Both weight arrays are necessary. The conjugate-character array is combined with its own acquired root number \(W_j\).

The Gauss repair can also share its short inventory: bucket \(\chi_4(a)^\epsilon e^{2\pi ia/m}\) by \(k(a)\) over the \(O(h)\) units modulo \(m\), and transform to get every \(\tau(\nu^j)\). Then
\[
 W_j=\nu^j(N)\left(\frac mN\right)\epsilon_N
                    \frac{\tau(\nu^j)}{i\sqrt m},\qquad
 \epsilon_N=\begin{cases}1&N\equiv1\pmod4,\\i&N\equiv3\pmod4.\end{cases}
                                                                    \tag{12}
\]
Every ingredient is known without factoring \(N\).

Working precision \(O(\log f+\log(2h))\), with a sufficiently large absolute constant, makes each \(C_j\) accurate within \(1/8\), including tails. This pays summation, Fourier and root-number errors: operation counts and magnitudes are polynomial in \(f\), while the elementary-function arguments are \(O(\log f)\). Power series with certified remainders evaluate the exponential and error functions at this precision in polynomial bit time.

Recover
\[
 b_r=\frac1h\sum_{j\ {\rm odd}}\zeta^{-jr}B_{1,\psi^{-j}}         \tag{13}
\]
using \(C_{-j}\). Certify absolute error below \(1/4\), including root-of-unity errors charged with \(|B_1|\le(f+1)/2\), and round to the unique nearest integer. No denominator-\(f\) accuracy is necessary.

Acquiring all coefficients has bit cost
\[
 \bigl(\sqrt{hN\log(2hN)}+h\log(2h)\bigr)
                              \operatorname{poly}(\log(2hN)),  \tag{14}
\]
with \(O(h)\) numerical buckets, followed by polynomial-time integer norm arithmetic. A dense transform gives the weaker sufficient bound \(L\operatorname{poly}(\log f)+\operatorname{poly}(h,\log f)\). The shared pass removes repeated character inventories; it does not change the power of \(N\).

## 4. Scope

When \(h=\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), output and Fourier postprocessing fit the intended scale, but the verified numerical conductor term does not. It is not a lower bound for other algorithms.

This proof does not repair the squareful written-modulus zero in the reviewed source. A supplied decomposition \(N=S^2M\) with squarefree \(M\) identifies the field by \(w_N=S w_M\), permitting the maximal-field computation at conductor \(8hM\). The original-order conductor remains separate, and a supplied \(S>1\) is already a proper factor in nontrivial factoring cases.

The exact odd order is a useful output once acquired. No quarter-scale acquisition, factor incidence, or new primitive-conductor test follows from its shorter expression or from the Fourier batching.
