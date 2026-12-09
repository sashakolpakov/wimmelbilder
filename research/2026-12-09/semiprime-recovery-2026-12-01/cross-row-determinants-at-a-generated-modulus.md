# Cross-row determinants at a generated modulus

Fix an odd semiprime \(N=pq\) with \(p<q<2p\), and take the dyadic height \(H\le p<2H\). Write \(n=\lceil\log_2(2N)\rceil\). Let \(2\le s\) satisfy \(2^s\le(n/\log n)^{1/4}\), and put \(X=H^s\). In the common-modulus sampler restricted to \((D,N)=1\), the probability that **any pair** \(i<j\) yields a proper gcd with \(N\) from either integer
\[
 \Delta_{ij}=h_i t_j-h_j t_i,\qquad
 \delta_{ij}=\frac{\Delta_{ij}}{\gcd(h_i,h_j)}
\]
is at most \(N^{-1/3+o(1)}\) as \(N\) grows. The estimate holds on each input in this range. It includes a choice of pair made after seeing all the records. Using the angular labels \(k_i=Dt_i\) multiplies each determinant by the unit \(D\) and leaves the gcd unchanged.

To specify the law, let \(U\) denote the uniform distribution on unit integers in \([X,2X)\), and put \(u_D=\Pr(k\ne0,\ D\mid k)\) for one original Fourier pair. In the \(s\)-reading experiment, \(D\) has density \(u_D^s/\mathbb E_U u_D^s\) relative to \(U\). Given \(D\), the readings are independent copies conditioned on \(k\ne0,\ D\mid k\). The proof first bounds the two-reading experiment at the *same* \(X\), then accounts for the change in modulus law. [Exact sampler and its unit-modulus law](independent-fourier-readings-at-one-generated-modulus.md)

## Counting two rows with their shared divisor

For this step allow any \(X\ge H^2\). In the two-reading proposal there is one shared component \(d\). Given \(d\), set \(B=\lceil H/d\rceil\), draw \(J_1,J_2\) independently and put \(h_i=dJ_i\). Each \(J_i\) is uniform in \((bB,(b+1)B]\) for a block index with probability \(2^{-b-1}\). Its point mass is at most \(1/B\). On a retained canonical tuple \(d=\gcd(h_1,h_2)\). A condition on \(J_1t_2-J_2t_1\) can therefore be bounded before the canonical test. The expected number of raw proposals for an accepted unit-modulus pair is \(O(\log(2H))\), uniformly in this range of \(X\), by (1) of the sampler. [Two-row specialization](independent-fourier-readings-at-one-generated-modulus.md)

Fix \(\ell=p\) or \(q\). Take \(M=\lceil10\log_2(2\ell)\rceil\) and discard \(J_i>MB\), an event of raw probability at most \(2^{1-M}\) for the two rows together. Also discard \(\ell\mid t_1t_2\), which has raw probability \(O(\ell^{-2})\). Indeed \(d\) and each \(J_i\) have probability \(O(1/\ell)\) of being divisible by \(\ell\), uniformly in the geometric block scale for \(J_i\). The divisor drawn from \(h_i\) contains \(\ell\) with conditional probability at most \(\mathbf1_{\ell\mid h_i}/\ell\). Its independent inverse-square multiplier contains \(\ell\) with probability \(\ell^{-2}\). These are bounds on a raw proposal, so all subsequent acceptance tests may be omitted in this upper count. [Divisor and multiplier laws](exact-sampling-of-nonzero-angular-multiples.md)

Given the raw rows, the chosen divisor \(a_i\mid h_i\) has probability \(\varphi(a_i)/(a_i^2\Theta_{h_i})\le1/a_i\), where \(\Theta_{h_i}\ge1\). Write
\[
 A_i=(a_i,d),\qquad b_i=a_i/A_i,\qquad J_i=b_i y_i,\qquad
 t_i=\epsilon_i A_i b_i v_i.
\]
Here \(A_i\mid d\) and \(b_i\mid J_i\), the latter because \(a_i\mid dJ_i\). The sign \(\epsilon_i\) is fair and the positive \(v_i\) have independent masses \(1/(\zeta(2)v_i^2)\). After dividing \(J_1t_2-J_2t_1\) by \(b_1b_2\), the integer to test is
\[
             \epsilon_2y_1 A_2v_2-\epsilon_1y_2 A_1v_1.
\]
Both \(b_i\) are units mod \(\ell\) on the retained event. If this integer is a nonzero multiple of \(\ell\), one of its two terms has magnitude at least \(\ell/2\). Suppose the first does. Then \(y_1\le MB/b_1\) forces \(v_2\ge\ell b_1/(2MB A_2)\).

Fix \(A_i,b_i,v_i\) and both signs. For each of the at most \(MB/b_2\) possibilities for \(y_2\), the congruence specifies one class for \(y_1\bmod\ell\), since \(A_2v_2\) is a unit. There are at most \(1+MB/(\ell b_1)\) choices for \(y_1\). Multiplying by \(B^{-2}\), an upper bound on the two raw row point masses given \(d\), gives
\[
                  \frac{M}{B b_2}+\frac{M^2}{\ell b_1 b_2}.
\]
In the first term, the required lower bound on \(v_2\) gives \(\sum v_2^{-2}\ll MB A_2/(\ell b_1)\). This holds also when the threshold is below one. In the second term one can sum over every \(v_2\ge1\). Including the divisor probability bound \(1/(A_1b_1 A_2b_2)\) and summing \(v_1^{-2}\), the result is \(O(M^2/(\ell A_1 b_1^2 b_2^2))\). The case where the second term of the determinant is large gives the exchanged bound. Sum over all \(b_i\ge1\), then over \(A_i\mid d\). The conditional raw contribution is \(O(M^2\tau(d)^2/\ell)\). Extending the divisor sums here only adds nonnegative terms.

The shared-component proposal satisfies \(\mathbb E\tau(d)^2\ll(1+\log(2H))^3\). To see this, use \(\tau^2\le\tau_4\) and \(\sum_{a\le Y}\tau_4(a)\le Y(1+\log Y)^3\). A uniform dyadic interval up to \(2H\) loses a factor of at most two relative to this initial-interval average. A geometric block of length \(H\) costs a factor \(b+1\), summable against \(2^{-b-1}\) even with the three logarithms. Restoring the discarded events and multiplying by the mean proposal count gives
\[
 \Pr_2\big(\delta_{12}\ne0,\ \ell\mid\delta_{12}\big)
             \ll \frac{(1+\log(2N))^6}{\ell}.                     \tag{1}
\]
For the unpeeled determinant the only additional event needed is \(\ell\mid d\), of raw probability \(O(1/\ell)\) under the same shared-component proposal. Thus (1) also bounds the union of the two nonzero divisibility tests. A zero determinant always has gcd \(N\).

## Changing the number of readings at the same modulus

For \(s\ge3\) and sufficiently large \(N\), we have \(X=H^s>N\). Write \(F(k)\) for the original angular marginal. The bound \(F(k)\ll H\tau(|N-k|)/k^2\) applies to every \(k=tD,\ t\ne0\), because this range excludes \(k=N\). It controls how much the additional readings can reweight the two-row estimate. [Angular marginal bound](factor-mass-at-generated-angular-moduli.md)

For \(r=2\) and \(r=3s-4\), let \(K=2^r\). The pointwise bound \(\tau(a)^r\le \tau_K(a)\) holds prime power by prime power. At exponent \(e\), each of the \((e+1)^r\) choices of an \(r\)-tuple of exponents in \([0,e]\) determines the counts of its \(2^r\) level sets among levels \(1,\ldots,e\), including the empty set. The counts sum to \(e\) and recover each coordinate exponent. Summing ordered \(K\)-factorizations over their first \(K-1\) entries gives \(\sum_{a\le Y}\tau_K(a)\le Y(1+\log Y)^{K-1}\), with constant one. At least \(X/2\) of the moduli are units for large balanced \(N\). For fixed \(t\ne0\), the positive arguments \(|N-tD|\) are distinct and at most \(3|t|X\). Hence
\[
       \mathbb E_U\,\tau(|N-tD|)^r
              \le 6|t|(1+\log(3|t|X))^{K-1}.
\]
Let \(L_0=1+\log(3X)\). Since \(K/(rL_0)\le1/4\) for all sufficiently large inputs in the given range, \((L_0+\log|t|)^{(K-1)/r}\le L_0^{(K-1)/r}|t|^{1/4}\). Minkowski's inequality and \(\sum_{t\ge1}t^{-2+1/r+1/4}\le\sum_{t\ge1}t^{-5/4}\) now give, with an absolute \(C\),
\[
              \|u_D\|_{L^r(U)}\le \frac{CH}{X^2}L_0^{(K-1)/r}.
                                                               \tag{2}
\]
In both moment orders \(2^r\log L_0=O((n/\log n)^{3/4}\log n)=o(n)\). The unit-pool lower bound gives \(\mathbb E_U u_D\gg H/X^2\), so Jensen gives \(\mathbb E_U u_D^s\ge(cH/X^2)^s\). [Unit-pool mass](exact-sampling-of-nonzero-angular-multiples.md)

Let \(f_D\in[0,1]\) be the conditional probability that a fixed pair gives a proper gcd in either test. Under either tuple law it is the same function of \(D\). Hölder's inequality gives
\[
 \Pr_s(E_{12})
 =\frac{\mathbb E_U[u_D^s f_D]}{\mathbb E_U u_D^s}
 \le
 \frac{(\mathbb E_U u_D^{3s-4})^{1/3}
              (\mathbb E_U u_D^2)^{2/3}}{\mathbb E_U u_D^s}
       \Pr_2(E_{12})^{2/3}.
\]
The prefactor is \(\exp(o(n))\) by (2) and the lower bound. Equation (1) at both primes gives \(\Pr_2(E_{12})\le N^{-1/2+o(1)}\). This proves the \(N^{-1/3+o(1)}\) bound after taking a union over \(\binom{s}{2}\) pairs. For \(s=2\), equation (1) already suffices. The estimate concerns these determinant gcds on the specified unit-modulus law. It leaves the success probability of other operations on the records open.
