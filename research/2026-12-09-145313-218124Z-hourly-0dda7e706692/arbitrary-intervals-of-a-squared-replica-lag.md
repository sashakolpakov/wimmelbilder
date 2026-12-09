# Arbitrary intervals of a squared replica lag

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\) an integer. Put \(e_d(x)=\exp(2\pi i x/d)\) and \(F(z)=\sum_{r^2=1\bmod n^2}e_{n^2}(rz)\). Give the triples consisting of a common unit low \(u\in[0,n)\) and two digits \(J_1,J_2\bmod n\) weights \(\lvert F(u+nJ_1)F(u+nJ_2)\rvert^{2m}\), then normalize over all triples. Write \(W=2(J_1-J_2)\bmod n\) and \(A=W^2\bmod n\).

**Theorem.** Given a unit \(s\bmod n\), an offset \(\beta\bmod n\), and any cyclic interval \(I\) specified by a start and a length from 0 to \(n\), one can sample the bit \({\bf1}_{[\beta+sA]_n\in I}\) exactly in expected \(\operatorname{poly}(m,L)\) bit work. This includes singleton intervals and their complements. The output has the marginal law of one measurement on a fresh triple. The cost is polynomial in numerical \(m\) and uniform in the interval length. The earlier equal-bin and balanced-semiprime results supply the Fourier ingredients. [Quadratic phase coins and interval bins of a squared replica lag](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md)

## Conditioning on divisibility of the lag

Find and remove the whole powers of primes \(p\le(16(m+1))^{128}\) by trial division, in polynomial work in \(m,L\). At each of these known powers sample the actual local pair from the global row law and retain \(A\) there, using the cofactor from the original \(n\). The global CRT components are independent. Write \(N\) for the remaining modulus. On each \(D=p^e\parallel N\), put \(P=n/D\). The independent variables \(x_D=P^{-1}W\bmod D\) have density relative to uniform
\[
 f_D(x)=\sum_{j=-m}^m h_j^2 e_D(jx),\qquad
 h_j=\frac{\binom{2m}{m+j}}{\binom{2m}{m}},\qquad
 0\le f_D(x)\le C_m=\sum_j h_j^2\le1+\sqrt{\pi m}.
\]
Indeed \(p>2m\) makes the local digit Fourier labels distinct. Their phases at the common low cancel in the difference, and all rows have equal sums. The known-component procedure for small primes retains the actual squared row sums. [Local difference law and sampling at supplied components](warm-sampling-of-physical-lags-at-a-common-square-low.md)

For \(N>1\), draw the physical lag at modulus \(N\) by the exact promotion sampler and retain only its gcd \(g\) with \(N\). Multiplication by a unit, including the small cofactor in the original \(W\), preserves every local valuation. Thus \(g\) has exactly the required distribution of \(\gcd(W,N)\). Discard the sampled lag and the auxiliary promotion information. The promotion sampler has polynomial expected bit work here. Factor \(g\) by ordinary trial division, stopping when the remainder is 1. This takes \((1+p_{\max}(g))\operatorname{poly}(L)\) bit work, with \(p_{\max}(1)=1\). At \(p^e\parallel N\) the hit probability is \(C_m/p\) for \(e=1\) and \(1/p\) for \(e>1\). The second formula follows by averaging \(f_D\) on the multiples of \(p\), where each nonzero label has zero mean. Hence \(\mathbb E p_{\max}(g)\le1+C_m L\). [Promotion without the prime list](warm-sampling-of-physical-lags-at-a-common-square-low.md#implementing-the-promotions-without-the-prime-list)

For each hit recover its whole power \(D\) from \(n\). The value \(v_p(g)=j\le e\) specifies the valuation stratum of \(x_D\), counting zero as valuation \(e\). Conditional on \(g\), the components remain independent. Propose a uniform element of the indicated stratum and accept with probability \(f_D(x)/C_m\), repeating on rejection. For \(j=e\) return zero directly. The stratum mean of \(f_D\) is 1 for \(j<e-1\), \((p-C_m)/(p-1)\) for \(j=e-1\), and \(C_m\) for \(j=e\). These follow by subtracting the two nested multiple sets, whose means are 1 except for the singleton at zero. The middle value exceeds \(1/2\) at the chosen cutoff. A nonzero uniform stratum draw uses a uniform unit modulo \(p^{e-j}\) times \(p^j\). These samplers take expected polynomial work in \(m,L\) at every specified hit pattern. Retain \(P^2x_D^2\bmod D\) on each hit.

Let \(R\) be the product of the untouched whole powers and \(K=n/R\). For \(R=1\) all required residues are known. Otherwise CRT on the known components gives \(y_0=[\beta+sA]_K\), taking \(y_0=0\) if \(K=1\). Write the physical word as \(y_0+Kv\), \(0\le v<R\). Intersecting \(I\) with these sites gives a cyclic interval on \(v\) by integer endpoint divisions, also when \(I\) crosses zero. Write \(J\) for the shorter of this arc and its complement and \(b=|J|/R\le1/2\). Record whether to invert the final bit. Empty cases are deterministic. On \(R\) let
\[
 X=\sum_D(R/D)x_D\bmod R,\qquad
 v=c+sK X^2\bmod R,\qquad c=K^{-1}(\beta-y_0)\bmod R ,
\]
where \(D\) runs over the whole prime powers of \(R\). Indeed \(W\bmod R=KX\). The \(x_D\) are independent with their original laws conditioned on being units. All subsequent bounds hold at every outcome of the preceding sampling.

## Two estimates on the remaining unit squares

Write \(U_D=\Pr(x_D\text{ is a unit})\), equal to \(1-C_m/p\) for \(e=1\) and \(1-1/p\) for \(e>1\). It exceeds \(1/2\). For a supplied word \(v=z\), put \(t=(z-c)/(sK)\bmod R\). The density \(\rho(z)=R\Pr(v=z)\) is zero if for some \(D\), \(t/(R/D)^2\bmod D\) fails to be a unit square. Otherwise each local equation has two roots \(\pm x\), and
\[
                  \rho(z)=\prod_D\frac{2f_D(x)}{U_D}.
\]
This uses the evenness of \(f_D\). With factors, evaluate the density in expected polynomial work in \(m,L\) and the precision in bits. To find a local root, test the unit square modulo \(p\) by Euler's criterion. For a nonzero square \(t'\bmod p\), a random \(a\bmod p\) makes \(a^2-t'\) a nonsquare with probability \((p-1)/(2p)\). Indeed \(\sum_a(\frac{a^2-t'}p)=-1\), by counting \((a-y)(a+y)=t'\). In the resulting quadratic field extension, \((a+\sqrt{a^2-t'})^{(p+1)/2}\) squares to \(t'\) by the field norm and hence lies in the base field. Binary powering and lifting the root by its unit derivative cost polynomial expected bit work. The local density bound is \(4C_m\).

Let \(\Phi(a)=\mathbb E e_R(av)\). Apart from the global phase \(e_R(ac)\), its factor at \(D\) is
\[
 \frac{1}{D U_D}\sum_{\substack{x\bmod D\\p\nmid x}} f_D(x)e_D(\gamma x^2),
 \qquad \gamma=asK(R/D).
\]
For each harmonic with label \(j\), subtract from the complete quadratic sum the sum on multiples of \(p\). With the original \(D^{-1}\) normalization the first has modulus at most \(\sqrt{(a,D)/D}\). The subtracted sum is \(1/p\) times the normalized quadratic sum with modulus \(D/p\) and coefficients \(p\gamma,j\), with value \(1/p\) at \(D=p\). Its modulus is at most the same bound since \((p\gamma,D/p)\le p(a,D)\). Both evaluations use gcd reduction and the ordinary odd-modulus completed-square formula, including a vanishing sum if the gcd fails to divide the linear coefficient. Thus, writing \(r=\omega(R)\),
\[
 |\Phi(a)|\le(4C_m)^r\sqrt{(a,R)/R},\qquad
 Z(4C_m)^r\le R^{1/32},\qquad Z=\sum_{d\mid R}d^{-1/2}.
\]
For the second inequality each Euler factor is bounded by \(4C_m/(1-p^{-1/2})\le8C_m\le16(m+1)<p^{1/128}\). In particular \(\rho(z)\le R^{1/32}\) also. The roughness bound is public and independent of \(r\).

## Exact interval decision

If \(0<b\le R^{-1/4}\), set \(B=\lceil R^{1/32}\rceil\). For \(bB<1\) open a gate with probability \(\theta=bB\) and return zero on closure. On opening, factor \(R\), choose \(z\) uniformly in \(J\), and return one with probability \(\rho(z)/B\). The total one-probability is exactly \(R^{-1}\sum_{z\in J}\rho(z)\). If \(bB\ge1\), use the direct factored draw below. Thus the probability of requiring the factors is at most \(2R^{-7/32}\).

If \(b>R^{-1/4}\), use a signed unbiased score \(T\) of mean \(\Pr(v\in J)-b\). After factoring \(R\), select \(d\mid R\) with probabilities \(d^{-1/2}/Z\) by independent truncated geometric exponents. Pick \(l\) uniformly in \(0,\ldots,L-1\), then an integer \(j\) uniformly in \([2^l,2^{l+1})\). Retain it with probability \(2^l/j\), discarding if \(dj>R/2\). A discarded draw has score zero. Otherwise give \(a=dj\) a fair sign. Its unconditional probability is
\[
 q(a)=\frac{\sum_{d\mid(a,R)}\sqrt d}{2L|a|Z}.
\]
Put \(K_J(a)=R^{-1}\sum_{x\in J} e_R(-ax)\) and \(T=\operatorname{Re}(K_J(a)\Phi(a))/q(a)\). Fourier inversion gives its mean. The geometric-sum bound \(|K_J(a)|\le1/(2|a|)\) and the divisor term \(d=(a,R)\) give
\[
                     |T|\le L Z(4C_m)^r/\sqrt R\le L R^{-15/32}.
\]
Use the rational bound \(\kappa=L/\lfloor R^{15/32}\rfloor\). Open a gate with probability \(\theta=\min(1,\kappa/b)\). For \(\theta<1\) return a Bernoulli bit of mean \(b\) on closure. On opening, factor \(R\), draw the score, and return a Bernoulli bit of mean \(b+T/\theta\). This lies in \([0,2b]\subset[0,1]\), and averaging gives exactly \(\Pr(v\in J)\). For \(\theta=1\) draw a word directly after factoring. In this regime the opening probability is at most \(2L R^{-7/32}\). [Interval score and precision bounds](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#a-bounded-unbiased-score-for-an-interval-correction)

A direct factored draw samples each remaining \(x_D\) from a uniform unit proposal with acceptance \(f_D(x)/C_m\). The acceptance mean is \(U_D/\big((1-1/p)C_m\big)\ge1/(2C_m)\), so the draw costs expected polynomial work in \(m,L\). The rational gates and regime boundary are computable by integer powering and roots. For numerical coins one can compute the \(h_j\) exactly in polynomially many bits in numerical \(m\), then evaluate the phases with certified intervals. Local normalizers exceed \(1/2\), \(q(a)\ge1/(2L R^2)\), \(\theta^{-1}=O(R)\) on the nontrivial open branches, and each of the at most \(L\) local factors has magnitude at most \(4C_m\) in the density calculation. These bounds give guard lengths polynomial in \(m,L\) and the requested bits. Refinement against independent uniform tapes yields exact decisions in polynomial expected work.

Harvey and Hittmeir give a deterministic complete factorization in \(O(R^{1/5}\operatorname{poly}(\log(2R)))\) bit operations. Either interval gate uses it with probability at most \(2L R^{-7/32}\), and \(7/32-1/5=3/160>0\). This pays for the factorization at every remaining \(R\), including the capped cases. Combining these bounds with the expected cost of discovering \(g\) proves the theorem. [Harvey and Hittmeir, *A log-log speedup for exponent one-fifth deterministic integer factorisation*](https://arxiv.org/abs/2105.11105)

The valuation conditioning and the two interval estimates were developed in joint discussion.
