# Reciprocal-multiplier comparisons at small denominators

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m=n^3L\), written in binary. At a **written** unit low \(u\in[0,n)\), let \(J\bmod n\) be the common stationary high digit after conditioning \(m\) independent digits at this low on equality. The lift \(u+nJ\) has weights proportional to \(\big|\sum_{z^2=1\bmod n^2}\exp(2\pi i z(u+nJ)/n^2)\big|^{2m}\). Set \(I=\{0,\ldots,\lfloor n/2\rfloor-1\}\). For a written multiplier \(v\bmod n\), the observation is the disagreement bit of \(1_I(T)\) and \(1_I(T+2vJ)\), where \(T\bmod n\) is uniform independently of \(J\). Each call uses a fresh record. Write \([z]_d\) for the least nonnegative residue modulo \(d\).

This bit is an observable of a common conic high pair after full-pair equality normalized at a fixed full low. For the axial angle \((1,0)\) and canonical low \((u,0)\), the two high coordinates are \(J,T\). One can equally use a fresh uniform conic angle \((X,Y)\) at the written \(u\). With high pair \((i,j)\) use \(T=-\lambda Yi+Xj\) and \(J=c+Xi+Yj\), including the public carry \(c\) before computing the bit. The measurement law above is the same at each angle. [Radial digit, uniform tangent and half-interval comparison](parity-of-a-modal-lift-from-coarse-conic-projections.md)

**These bits at a polynomial-size menu of multipliers give all-input factorization with polynomial expected oracle overhead on the original bit-length scale.** One interface uses only reciprocals of small denominators and estimates their bit means to inverse-polynomial accuracy. A second uses random numerators and allows a constant root-mean-square additive error in the bit means over those numerators. Both permit a fixed amount of corruption among the denominators, measured by the logarithms of the affected moduli. The construction and the random-numerator decoding arose in joint discussion with ROOT.

## A short integer at each low

Handle powers of two, primality and perfect powers by the usual integer tests, and trial-divide through \(200L\). For each whole \(D=p^e\parallel n\), set \(P_D=n/D\), and let \(r_D(u)\) be the least signed representative of \(2P_D^{-2}u\bmod D\). Define
\[
 H(u)=\sum_D P_D^2r_D(u),\qquad x(u)=(H(u)-2u)/n .
\]
Reduction modulo every \(D\) shows that \(x(u)\) is integral, including for the unrestricted lows used in the success analysis. At a unit low the unique mode \(U_*=u+nJ_*\) satisfies \(2U_*\equiv H(u)\bmod n^2\), so \(2J_*\equiv x(u)\bmod n\). The probability of a nonmodal digit is at most \(b_*=(n-1)e^{-\pi^2L}\). On the remaining composites,
\[
             |x(u)|/n\le\tfrac12\sum_D1/D+2/n<1/16,
\]
as \(\omega(n)\le L\) and all \(D>200L\). [Local modal residues and concentration](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

Put \(K=16L\). For every prime \(\ell\le K\), take the largest power \(t=\ell^e\le K\). Denote this pairwise coprime set by \(\mathcal T\) and its product by \(M=\operatorname{lcm}(1,\ldots,K)\). Its construction by a sieve is polynomial in \(L\). Each \(t\) is coprime to \(n\). Compute \(\nu_t=[t^{-1}]_n\) and \(h_t=(t\nu_t-1)/n\), so \(h_tn\equiv-1\bmod t\). The binary multipliers \(\nu_t\), or their small-numerator multiples modulo \(n\), may themselves have numerical size of order \(n\).

Write \(\|y\|=\min_{j\in\mathbb Z}|y-j|\) for distance in turns and \(\|z\|_t=t\|z/t\|\) for a residue distance. An interval of length \(\lfloor n/2\rfloor\) and its translate by \(z\) differ on \(2\|z\|_n\) sites. Therefore at the mode, using \(v=a\nu_t\bmod n\), the bit mean is
\[
         P^*_{u,t}(a)=2\left\|\frac{a h_t x(u)}t+
                                   \frac{a x(u)}{tn}\right\|.             \tag{1}
\]
The actual mean \(P_{u,t}(a)\) differs from (1) by at most \(b_*\) everywhere.

## Two ways to recover a square residue

For the first interface use only \(a=1\). At a good denominator for a specified \(u\), allow the supplied bit mean to differ from \(P_{u,t}(1)\) by at most \(1/(8t)\). Estimate that mean to \(1/(16t)\) by \(O(t^2\log(2K))\) independent draws. Hoeffding's inequality with an absolute constant gives simultaneous success probability at least \(99/100\) on all good denominators at this low. On surviving inputs \(b_*<1/(16K)\) (fixed small inputs could also use trial division). Thus the estimate differs from \(P^*_{u,t}(1)\) by at most \(1/(4t)\). By the Lipschitz bound for distance,
\[
           \left|\frac t2P^*_{u,t}(1)-\|h_t x(u)\|_t\right|
                  \le |x(u)|/n<1/16.
\]
Multiplying the estimate by \(t/2\) and rounding to the nearest integer recovers \(d_t=\|h_t x(u)\|_t\). Squaring and multiplying by \(h_t^{-2}\bmod t\) gives \(x(u)^2\bmod t\), including at powers of two and when \(x(u)\) is a nonunit.

For the second interface draw \(a\) uniformly from the ordinary integers \(0,\ldots,t-1\) and make **one** call at \([a\nu_t]_n\). At a good denominator for this \(u\) require the supplied Bernoulli means \(Q_{u,t}(a)\) to have normalized RMS error
\[
        \left(t^{-1}\sum_{a=0}^{t-1}|Q_{u,t}(a)-P_{u,t}(a)|^2\right)^{1/2}
                      \le 1/32 .                                         \tag{2}
\]
For each candidate \(d\bmod t\) set \(F_d(a)=2\|ad/t\|\). At the true candidate \(d=h_t x(u)\bmod t\), (1) and \(t^{-1}\sum_a(a/t)^2<1/3\) give
\[
 \|Q_{u,t}-F_d\|_2\le 1/32+b_*+2|x(u)|/(\sqrt3 n)<1/8 ,
\]
where the norm averages over the actual numerator menu. This bound accounts for the small displacement in (1) even with nonnegative representatives near \(t-1\).

For \(d'\not\equiv\pm d\bmod t\), the functions \(\cos(2\pi ad/t)\) and \(\cos(2\pi ad'/t)\) are orthogonal on \(a\bmod t\) and each has squared norm at least \(1/2\). This follows by expressing them as sums of the characters at the two signed frequencies, also when a frequency is its own negative. Since \(\cos(\pi F_d(a))=\cos(2\pi ad/t)\), their separation gives \(D=\|F_d-F_{d'}\|_2\ge1/\pi\).

Take \(B=C\lceil\log(2K)\rceil\) independent pairs \((a,Y)\) at this denominator, with fresh uniform numerator and one fresh returned bit per pair. Minimize the empirical mean of \((Y-F_{d'}(a))^2\) over \(0\le d'<t\), using these same records for all candidates. The expected loss of a wrong signed class exceeds the loss at \(d\) by at least
\[
              D^2-2D\|Q_{u,t}-F_d\|_2
                      \ge \pi^{-1}(\pi^{-1}-1/4)>0.02 .
\]
Each sample loss difference lies in \([-1,1]\). Hence a wrong class ties or beats the correct one with probability \(e^{-c_1 B}\) or less for an absolute \(c_1>0\). There are at most \(K^2\) candidates over all denominators. A sufficiently large absolute \(C\) makes the probability of any wrong selection at a good denominator at most \(1/100\). The template values are exact rationals \(2\min([ad']_t,t-[ad']_t)/t\). Ties within a signed class produce the same square, giving \(x(u)^2\bmod t\) by the same unit inverse. This method uses \(O(K\log(2K))\) returned bits per low and polynomial local arithmetic. Assumption (2) concerns conditional bit means averaged over numerators. It permits different biases at different numerators.

## Correcting bad denominators and recovering a proper divisor

Use ordinary CRT on the decoded square residues and take its output \(0\le R_0<M\). Every binomial coefficient \(\binom Kj\) divides \(M\), since its valuation at each prime is a sum of at most \(\lfloor\log_\ell K\rfloor\) floor differences of zero or one. Consequently
\[
                   M\ge2^K/(K+1)>n^8,\qquad \log M=O(K\log(2K)).
\]
With all residues correct, \(R_0=x(u)^2\) directly. More generally suppose all good denominators were correctly decoded and the product \(E\) of bad denominators at this low is at most \(M^{1/4}\). Then \(G=M/E\) divides \(R_0-x^2\). As \(G\ge M^{3/4}>x^2\), this difference is nonnegative. The reduced denominator \(d\) of \((R_0-x^2)/M\) divides \(E\) and
\[
 \left|\frac{R_0}{M}-\frac{R_0-x^2}{M}\right|=\frac{x^2}{M}
                         <\frac1{2E^2}\le\frac1{2d^2}.
\]
Thus this rational is a convergent of \(R_0/M\) by the continued-fraction approximation criterion. Include zero and the terminal rational. For every convergent \(a/d\), test whether \(R_0-Ma/d\) is an integer square with roots in \((-n/16,n/16)\). Keep both signs. The resulting list contains \(x(u)\) and has \(O(1+\log M)\) entries. This computation needs neither the bad denominator set nor its size.

Draw a uniform residue \(u\bmod n\), return any proper gcd immediately, and restart at zero. At a unit run the chosen menu with independent randomness at the two written lows \(u\) and \(u'=[2u]_n\). For every paired choice of list entries form \(J=2^{-1}x\bmod n\) and \(J'=2^{-1}x'\bmod n\). Test the gcd with \(n\) of
\[
               (u'-2u)/n+J'-2J .
\]
For the true choices this integer is \((U_*(u')-2U_*(u))/n\) modulo \(n\), retaining the carry from the canonical low. Locally, multiplication by \(2P_D^{-1}\) modulo \(D\) gives \((r_D(u')-2r_D(u))/D\), which is \(0\) or \(\pm1\). A zero carry occurs with probability \((2\lfloor D/4\rfloor+1)/D\in[1/3,2/3]\) under unrestricted uniform lows. The local residues are independent by CRT. At two distinct primes the chance of unequal zero-carry indicators is at least \(4/9\), and this guarantees a proper gcd or the earlier nonunit split. The zero address has no unequal carries. [The doubled-low gcd and its success probability](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

For a uniform unit address assume the bad denominators have average logarithmic mass
\[
        \mathbb E_{u\;\mathrm{unit}}
           \frac{\sum_{t\;\mathrm{bad\ at}\;u}\log t}{\log M}\le1/64 .
\]
Here a denominator is bad if the relevant mean-accuracy premise of the chosen interface fails. Markov's inequality gives \(\Pr(E>M^{1/4})\le1/16\) for a uniform unit address. Doubling permutes the unit addresses, so the probability of excessive corruption at either low is at most \(1/8\), without any independence assumption on their bad sets. For the random-numerator interface, a single global RMS bound \(1/256\) on \(Q-P\), averaged over uniform units, denominators chosen with weights \(\log(t)/\log M\), and uniform numerators, suffices for this bad-mass condition by Markov applied to the squared errors. Adding the two statistical failure probabilities gives verified split probability at least \(4/9-1/8-2/100>1/4\) per fresh run on composites with two distinct prime bases or more. The estimate charges the bad events even when an earlier nonunit gcd already split the input.

Both the costs and the accuracy requirements refer to the supplied input \(n\). In the inverse-only version let \(T_1\) be the mean cost per bit over a uniform unit low and a uniform member of \(\mathcal T\) at numerator one. At most \(O(K^2\log(2K))\) calls per denominator at each of the two addresses give expected supplier cost \(O(K^3\log(2K)T_1)\) per run. In the random-numerator version average \(T_2\) over uniform unit lows, uniform members of \(\mathcal T\), and uniform numerators modulo the chosen member. The expected supplier cost is \(O(K\log(2K)T_2)\). These bounds include calls at bad denominators. Each low has the uniform unit marginal on a unit run, and the full menu bounds the work of a run stopped early. Independent restarts and verification give a bounded expected number of runs per split. Integer roots, CRT, the convergent lists, template evaluation, and the sieve use polynomial bit work in \(L\). Recursion on verified factors, with the same parameters recomputed on each residual modulus, completes factorization. Thus a uniform polynomial or quarter-scale expected cost for the relevant bit supplier preserves that scale. Access to bits at the two specified lows, including fresh independent draws there, is part of the interface.
