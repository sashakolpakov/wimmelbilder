# Prime and composite denominators in the mixed Pell class

Write \(Q_X=(\log X)^{1/4}(\log\log X)^{3/4}\). Take distinct primes \(p,q\in[\sqrt X,\sqrt{2X}]\), \(N=pq\), and put \(F=\mathbb Q(\sqrt N)\). The main result treats \(p,q\equiv1\bmod8\) and \((p/q)=-1\). Write \(C=\mathrm{Cl}(F)\) for the ordinary class group, \(h=|C|\), and \(P=[\mathfrak p]\) for the class of the ramified prime over \(p\). A mixed witness is a primitive solution of \(x^2-Ny^2=z^2\) with opposite scalar signs \(x/z\) at \(p,q\). All counts of witnesses below allow arbitrary \(y\).

On this branch \(P\) has order two, the 2-primary part of \(C\) has order two, and the only real characters are the trivial character and the genus character \(g\), with \(g(P)=-1\). An odd unramified split prime \(\ell\) is itself a mixed denominator precisely when the class of either prime ideal above it equals \(P\). Both orientations then count. These facts, their versions for general denominators and helpers, and the exact phase separation used below are proved in the [ordinary class correspondence](prime-power-mixed-pell-witnesses.md).

## A prime in the productive class

Fix \(\delta=1/100\). Outside at most \(X^{1/2+o(1)}\) ordered input pairs, simultaneously for all powers of two \(e^{Q_X}/2\le Y\le X^{1/16}\), let \(m\) be the number of primes in \((Y,2Y]\). The count of prime ideals above these rational primes in class \(P\) satisfies
\[
 A_P(Y)=\frac{m}{h}\big(1+O(1/\log X)\big)+O(mY^{-\delta}).
\]
Thus if \(h\le Y^{\delta/2}\), drawing a uniform rational prime of the interval produces a mixed denominator with probability \((1+o(1))/(2h)\). For any fixed \(K\), if \(h\le e^{KQ_X}\), a public dyadic scale \(Y=e^{O_K(Q_X)}\) suffices. Sieving the interval, sampling a prime, and even enumerating its two possible ideal orientations by testing roots modulo \(\ell\) fit the same time bound. The probability measures the arithmetic event before a generator of the ideal square is found. In particular this result supplies no short generator.

**Nonreal characters.** For each nonreal ordinary class character \(\psi\), its conjugate by the nontrivial field automorphism is \(\psi^{-1}\), since \(\mathfrak a\bar{\mathfrak a}\) is principal. Automorphic induction gives a cuspidal dihedral representation \(\pi_\psi\) of \(\mathrm{GL}_2/\mathbb Q\). Its arithmetic conductor is \(N\), its archimedean parameters are bounded (the character is trivial at both real places), and its central character is \(\chi_N\). Its analytic conductor is \(O(X)\). At split primes its coefficient is \(\psi(\mathfrak l)+\psi(\bar{\mathfrak l})\), and at inert primes it is zero. These are real numbers of absolute value at most two. An exceptional representation arising this way determines its discriminant by its conductor. This avoids an extra class-number factor in counting exceptional fields. [Humphries, Theorem 4.1 and Lemma 4.2](https://arxiv.org/pdf/1502.06885#page=15)

Use \(k=\lceil16\log X/\log(2Y)\rceil\), \(V=(2Y)^k\), so \(X^{16}\le V\le 2X^{16+1/16}\). In the \(\mathrm{GL}_2\) large sieve take coefficients one on the squarefree products of \(k\) different primes of the interval, zero elsewhere. Their squared norm is \(\binom{m}{k}\). The sieve sum on a representation is the degree-\(k\) elementary symmetric polynomial \(e_k\) in its prime coefficients after zeroing primes dividing its conductor. Coprimality in the large sieve is thereby respected. At every field of interest \(2Y<\min(p,q)\). Multiplicativity suffices at squarefree products. For analytic conductor at most \(C_0 X\), the family term in Theorem 1.1 is \(O_\epsilon(X^{10+\epsilon})\) by (1.3), hence the bound for the sum of \(|e_k|^2\) over the entire family is \(O_\epsilon((VX)^\epsilon V\binom{m}{k})\). [Thorner and Zaman, Theorem 1.1 and (1.3)](https://arxiv.org/pdf/1906.07717#page=2)

Here is a lower bound for a biased prime sum which also applies to growing \(k\). For real entries \(|u_i|\le2\), flip their signs together so \(s=\sum u_i>0\). If \(k\le s^2/(64m)\), then \(e_j/e_{j-1}\ge s/(2j)\) for \(1\le j\le k\), with \(e_0=1\). Indeed Newton's identities have leading term \(s e_{j-1}\) in \(j e_j\). Under the induction hypothesis the absolute sum of the remaining terms divided by \(e_{j-1}\) is at most
\[
 m\sum_{r=2}^j 2^r(2j/s)^{r-1}
 \le \frac{8mj/s}{1-4j/s}\le s/2 .
\]
The last inequality uses \(s\le2m\) and the bound on \(j\). Taking \(\theta=Y^{-\delta}\), we have \(k\le \theta^2m/64\) for all the indicated \(Y\) and sufficiently large \(X\). Whenever the original sum has absolute value greater than \(\theta m\), it follows that \(|e_k|\ge(\theta m/2)^k/k!\).

The number of exceptional dihedral representations at one scale is consequently
\[
 \ll_\epsilon (VX)^\epsilon V\, k!\left(\frac{4}{m\theta^2}\right)^k
 \le X^{(32+1/8)\delta+o(1)}
\]
in the exponent bound obtained by taking arbitrarily small fixed sieve \(\epsilon>0\). Indeed \(V/m^k\le (C\log(2Y))^k\), \(k\log\log X=o(\log X)\), \(\log(k!)=o(\log X)\), and \(Y^{2\delta k}\le V^{2\delta}\). Constants implicit in the sieve are independent of \(Y,k\). Summing over \(O(\log X)\) scales leaves fewer than \(X^{0.4}\) exceptional discriminants for sufficiently large \(X\). Off this set every nonreal character obeys the stated \(mY^{-\delta}\) error at every scale.

**Real characters.** For each scale we need \(H_{--}\), the number of primes \(\ell\) with \((\ell/p)=(\ell/q)=-1\). The quadratic sieve also allows all the scales above. For \(U\asymp X\) or \(U\asymp\sqrt X\), take \(k'=\lceil\log U/\log(2Y)\rceil\), \(V'=(2Y)^{k'}\ge U\). The quadratic large sieve for odd squarefree indices gives \(O_\epsilon((UV')^\epsilon V'\binom{m}{k'})\) for the squared sums of degree \(k'\) products of Legendre or Jacobi symbols. Apply the preceding elementary symmetric bound with \(\theta'=1/\log X\). Since \(V'/m^{k'}\le(C\log(2Y))^{k'}\) and \(k'\log\log X=o(\log X)\), at most \(X^{o(1)}\) odd squarefree moduli through \(U\) have bias \(>\theta'm\), simultaneously over the scales. The zeroed entries at primes dividing a modulus cause no change to the argument. A bad individual input prime occurs in at most \(O(\sqrt X)\) ordered pairs. A bad product occurs in at most two. Expanding the sign indicator at \(p,q,pq\) now gives \(4H_{--}=m(1+O(1/\log X))\) with the advertised exceptions. [Heath-Brown, Theorem 1](https://doi.org/10.4064/aa-72-3-235-275)

At split primes \(g(\mathfrak l)=(\ell/p)=(\ell/q)\). Class orthogonality on the two orientations gives the exact identity
\[
 A_P(Y)=\frac{4H_{--}}h+
 \frac1h\sum_{\psi\ne1,g}\overline{\psi(P)}
       \sum_{Y<\ell\le2Y}\lambda_{\pi_\psi}(\ell).
\]
All sums here are over rational primes in the indicated interval, with both orientations accounted for by the coefficient. The nonreal-character error after summation is \(O(mY^{-\delta})\). This proves the prime count and the rational-prime probability, including its factor of two.

## From one denominator to squarefree composite denominators

There is a general finite counting step. Let \(c\) be squarefree, prime to \(N\), with \(D'=cN\equiv1\bmod8\). Let \(H_c\) be the subgroup of the ordinary class group generated by the ramified helper primes, let \(b=[C':H_c]\), and let \(P'\) be the ramified class at \(p\). Suppose one oriented primitive split ideal \(I_0\) in \(P'H_c\) has norm \(a_0\). Put \(W=\lfloor\sqrt{Z/(2a_0)}\rfloor\). Fix one orientation per odd unramified split prime in a chosen list of \(m_0\) primes in \((Y,2Y]\). With \(j=\lfloor\log W/\log(2Y)\rfloor\), use the \(M=\binom{m_0}{j}\) products of \(j\) distinct primes and the corresponding oriented ideals. We assume \(1\le j\le m_0\).

By Cauchy–Schwarz at least \(M^2/b\) ordered pairs have equal image in \(C'/H_c\). Among all integers \(a,a'\le W\), the number of pairs with \(\gcd(a,a')\ge G\) is at most \(W^2/(G-1)\), by summing \(\lfloor W/d\rfloor^2\) for \(d\ge G\). Take \(G=2+\lceil2bW^2/M^2\rceil\). At least \(M^2/(2b)\) equal-class pairs survive. Form the primitive part of the first ideal times the conjugate of the second. Its signed split-prime valuation vector determines both \(a/\gcd(a,a')\) and \(a'/\gcd(a,a')\), because the orientations were fixed before the pairs were chosen. Each vector has fewer than \(G\) preimages among surviving pairs. Translating these vectors by that of \(I_0\), then removing rational content, is injective on vectors. It yields ideals in \(P'H_c\) with written denominator at most \(2a_0W^2\le Z\). Consequently their count is
\[
 \gg M^4/(b^2W^2).
\]
Here \(M\le W\), so the ceiling and additive constants do not affect the lower bound. When \(a_0\) is one odd split prime, omit that prime from the product list. Every output is squarefree and odd. Apart from the single zero difference, the two reduced sides have equal positive numbers of prime factors, and the translated denominator is strictly composite.

For \(Z=N^{1/4+o(1)}\), \(a_0,b=N^{o(1)}\), \(Y=e^{Q_X+O(1)}\) and \(m_0\gg Y/\log Y\), one has \(M=W^{1-o(1)}\). Indeed \(j\log(2Y)=\log W+O(\log Y)\) and \(j\log(j\log Y)=o(\log W)\). This gives \(N^{1/4-o(1)}\) oriented outputs. At most \(\sum_{a\le Z}\tau(a)\ll Z\log(2Z)\) primitive split ideals have denominator through \(Z\), and any one written denominator has at most \(N^{o(1)}\) orientations. The same exponents therefore hold for counts of distinct denominators.

For any fixed \(C_1\), outside \(X^{o(1)}\) input products the split-prime supply at \(Y\) holds simultaneously for every such \(c\le e^{C_1Q_X}\). Apply the quadratic estimate above at the single scale \(Y\) to the odd squarefree moduli \(D'=cN\le 2Xe^{C_1Q_X}\). Quadratic reciprocity gives \((\ell/D')=(D'/\ell)\). Ramification omits \(O(\log D')\) entries. Each exceptional \(D'\) has \(X^{o(1)}\) divisors, bounding the number of exceptional input products. The translated count for general helpers retains its hypotheses about the coset representative and the index.

## Consequence for the phase window

Return to \(c=1\) and the original congruence branch. On the set of input pairs satisfying the simultaneous prime estimate, consider any sequence with \(h=N^{o(1)}\). Take the next dyadic \(Y\) above \(\max(e^{Q_X},h^{2/\delta})\). Eventually \(Y\le X^{1/16}\), and \(A_P(Y)>0\). This supplies a prime mixed seed \(a_0=N^{o(1)}\) with no separate assumption on that seed. For the composite count now use the smaller prime-product scale \(e^{Q_X+O(1)}\), exclude the seed prime, and take \(b=h\). For \(Z=N^{1/4+o(1)}\) this gives \(N^{1/4+o(1)}\) distinct strictly composite, squarefree mixed denominators below \(Z\).

The ordinary class number formula and Siegel's bound give \(hR_0=N^{1/2+o(1)}\) for the ordinary regulator \(R_0\), hence \(R_0=N^{1/2+o(1)}\) here. The phase-circle fraction covered by windows of length one around the mixed centers is exactly \(M_P(Z)/(2R_0)\), since one is below the separation bound for all large \(N\). For any \(1\le H\le e^{C_2Q_X}\) with fixed \(C_2\), monotonicity gives the same lower bound and the sum of the individual window lengths gives the upper bound \(HM_P(Z)/(2R_0)\). Thus the true fraction for a uniformly placed window is \(N^{-1/4+o(1)}\), even when strictly composite squarefree denominators alone are retained. The same upper exponent holds with all denominators allowed. The exceptional-pair estimate is absolute, and no lower bound on the number of input fields satisfying the class-number restriction is asserted.

The scanner starts at a fixed phase. Its relevant event is that at least one matched ideal has a mixed generator with \(\log(2+|y|)\le e^{O(Q_N)}\). The prime estimate supplies a class match at quarter cost when \(h\le e^{KQ_X}\) for fixed \(K\). Under the weaker hypothesis \(h=N^{o(1)}\), the prime search above costs \(N^{o(1)}\). The period fraction controls a uniformly placed window. Neither calculation places a center near the scanner's fixed starting point. [Denominator and height contract for the continued-fraction search](mixed-square-norm-coverage.md)
