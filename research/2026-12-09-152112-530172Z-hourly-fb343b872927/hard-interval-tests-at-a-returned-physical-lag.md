# Hard interval tests at a returned physical lag

For odd \(n>1\) and integer \(m\ge1\), take a common unit low \(u\bmod n\) and two digits \(J_1,J_2\bmod n\) with the global normalization of \(|F(u+nJ_1)F(u+nJ_2)|^{2m}\), where \(F(z)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma z)\) and \(e_N(x)=\exp(2\pi i x/N)\). Put \(W=2(J_1-J_2)\), \(\Delta=uW\), \(A=W^2\) and \(Y=u^2\), all modulo \(n\). The record gives \(A=\Delta^2/Y\) since \(Y\) is a unit. The following experiment returns the full \(\Delta\) and then tests a second word of this same record. [Physical lag and replica normalization](warm-sampling-of-physical-lags-at-a-common-square-low.md)

**Theorem.** Fix \(T=(64(m+1))^{128}\). Choose a target word \(Z\) for all the tests in a transcript.

* For \(Z=A\) the result holds on every odd input.
* For \(Z=Y\) assume each prime base \(p>T\) dividing \(n\) occurs to exponent at least two.

After returning \(\Delta\), one can answer exactly a test of whether \([aZ+b]_n\) lies in any specified cyclic interval. Its stride, offset and endpoints may depend on the returned lag. The complete joint sampler costs expected \(\operatorname{poly}(m,\log n)\) bit work plus the cost of obtaining the test. An explicit partition into \(B_0\) cyclic intervals can be sampled with a further \(O(B_0)\) expected calls to the conditional one-test procedure, proposing a bin index uniformly and accepting on a successful test of its interval. Each attempt uses the same conditioning information and fresh conditional test randomness.

With a supplied bound \(h\ge\omega(n)\), one can instead answer a whole adaptive binary tree of depth \(d\) on the chosen \(Z\). The strides may be different and need not be units. For fixed \(d,h\) the cost is again polynomial in numerical \(m,\log n\) and the written test lengths. The adaptive outputs have the law of tests on one underlying \(Z\). The expected cost of exposing prime bases dividing the returned lag is averaged under its actual sampling law.

## Conditioning at each prime power

Find the whole powers \(D=p^e\parallel n\) with \(p\le T\) by trial division. At these known powers draw the actual local triple, retaining both \(\Delta_D\) and \(Z_D\) before any test. This includes the row-sum tilt of the global experiment. Write \(P=n/D\). At every remaining power, \(p>2m\) gives a uniform unit \(u_D\) independent of \(x=P^{-1}W\bmod D\). The latter has relative density
\[
 f_D(x)=\sum_{|j|\le m}h_j^2e_D(jx),\qquad
 h_j=\binom{2m}{m+j}/\binom{2m}{m},\qquad
 0\le f_D\le C_m=\sum_j h_j^2\le B=1+\lceil2\sqrt m\rceil .
\]
CRT gives independent local components. The exact promotion sampler draws the remaining full lag without its prime list. Its marginal is uniform on each fixed local valuation stratum since \(\Delta_D=u_D P x\). Hence using the remaining modulus for this promotion has the correct lag distribution with the original physical cofactors \(P\). Combine with the known residues by CRT. [Component and promotion samplers](warm-sampling-of-physical-lags-at-a-common-square-low.md#implementing-the-promotions-without-the-prime-list)

Let \(g\) be the gcd of the returned lag and the remaining modulus. Factor \(g\) by trial division until its remainder is one, and recover the whole power of each revealed base from \(n\). The cost is at most \((1+p_{\max}(g))\operatorname{poly}(\log n)\), with the empty case costing polynomial work. Indeed \(\Pr(p\mid\Delta)=C_m/p\) for \(e=1\) and \(1/p\) for \(e>1\). In the latter case averaging \(f_D\) on multiples of \(p\) kills every nonzero label. Summing \(p\Pr(p\mid\Delta)\) over the bases pays for the search in expectation.

For such a hit set \(\delta=\Delta\bmod D\), \(v=\min(v_p(\delta),e)\). The conditional \(x\) has its original density restricted to valuation \(v\). Every compatible \(x\) gives the same likelihood for \(\delta\) under the uniform unit multiplier. At \(v=e\) set \(x=0\) and draw a uniform unit \(u_D\). Otherwise sample \(x\) by uniform proposals on its stratum with acceptance \(f_D(x)/B\). The mean of \(f_D\) there is one for \(v<e-1\), and \((p-C_m)/(p-1)>1/2\) at \(v=e-1\), by subtraction of the two nested sets of multiples. Draw a uniform lift to \(D\) of
\[
        u_D=(\delta/p^v)\,[P(x/p^v)]^{-1}\pmod {p^{e-v}}.
\]
All lifts are units. Store the resulting \(Z_D\). This treats the original nonunit lag, including its zero components.

At each remaining power, \(\delta\) is a unit. Given this value, \(x\) has density \(f_D(x)/(D U_D)\) as a probability per unit site, where \(U_D=1-C_m/p\) for \(e=1\) and \(U_D=1-1/p\) otherwise. Both exceed \(1/2\). The conditional low is \(u_D=\delta/(P x)\). The two possible target coordinates are consequently
\[
         A_D=P^2x^2,\qquad Y_D=(\delta/P)^2 x^{-2}.                      \tag{1}
\]
This is a conditional product law, independent across the remaining powers. In particular the value of a unit lag leaves the local **squared lag** law dependent only on the unit constraint. For the **square low**, its value enters the unit multiplier in (1).

## Character sums for the inverse square

On a remaining \(D=p^e\) for \(Z=Y\), assume \(e\ge2\). The normalized local characteristic, up to an affine offset phase, is \(U_D^{-1}\sum_{|j|\le m}h_j^2 S_D(j,a)\) with
\[
       S_D(j,a)=D^{-1}\sum_{x\in(\mathbb Z/D)^\times}
                          e_D(jx+a x^{-2}).
\]
Here \(a\) includes the unit multiplier in (1), any current unit affine scaling, and the CRT unit for the Fourier modulus. An inactive frequency contributes one after normalization. At a nonzero frequency write \(a=p^{e-v}c\) with \(c\) a unit and \(1\le v\le e\). Summing over lifts from \(p^v\) kills the sum unless \(p^{e-v}\mid j\). In the surviving case one gets the same normalized unit sum at modulus \(p^v\) with coefficients \(j/p^{e-v},c\).

If \(v<e\), only \(j=0\) survives since \(m<p\). Substitution \(x\mapsto x^{-1}\) gives an ordinary quadratic sum on units. At \(v=1\) its value is \(G_p(c)-1/p\), where \(G_p(c)=p^{-1}\sum_{z\bmod p}e_p(cz^2)\). The subtraction removes \(z=0\). At \(v\ge2\) this unit sum is exactly zero, because varying the last digit at a unit leaves a nontrivial linear character with coefficient \(2cz\) modulo \(p\). The same zero applies to \(j=0\) when \(v=e\).

For \(v=e\) and \(j\ne0\) let \(f(x)=jx+c/x^2\). Its critical units modulo \(p\) solve \(jx^3=2c\). There are at most three, each a simple root since \(p>3\) and \(j,c,x\) are units. Obtain every root by taking the gcd with \(X^p-X\) modulo \(p\) and splitting the resulting product of distinct linear factors. For a split polynomial of degree two or three, a random polynomial of smaller degree has independent uniform values at its roots. Taking the gcd with its \((p-1)/2\)-th power minus one therefore yields a nontrivial split with probability bounded below by an absolute constant. Modular powering uses polynomial work in \(\log p\), and the factors certify the result. Hensel lift each root uniquely to a critical unit \(r\bmod p^v\). [Cantor–Zassenhaus splitting in odd characteristic, §20.2](https://shoup.net/ntb/ntb-b1.pdf#page=315)

For \(v=2t\ge2\), grouping \(x=r_0+p^t y\) first over every unit \(r_0\bmod p^t\) gives zero unless \(f'(r_0)=0\bmod p^t\). Each surviving residue can be represented by its full critical lift \(r\), and its contribution to the normalized sum is \(p^{-t}e_{p^v}(f(r))\). For \(v=2t+1\ge3\) use the same grouping, writing \(y=z+pw\) with \(z\bmod p\), \(w\bmod p^t\). Terms of order \((p^t y)^3\) vanish modulo \(p^{2t+1}\). The \(w\)-sum again imposes \(p^t\mid f'(r_0)\). At the full critical lift the linear term vanishes, so the contribution is
\[
             p^{-t}e_{p^v}(f(r))\,G_p(3c/r^4).
\]
The quadratic coefficient \(3c/r^4\) is a unit. The usual odd-prime Gauss formula gives each \(G_p\) by a Legendre symbol and the known fourth root of unity divided by \(\sqrt p\). The total magnitude in either parity is at most \(3p^{-v/2}\). These formulas evaluate every required coefficient to any absolute bit precision in expected polynomial work in \(m,\log n\) and the precision once the active prime bases are known. A large exponent-one base at a unit lag instead has general sums \(p^{-1}\sum_{x\ne0}e_p(jx+c/x^2)\) at full conductor \(p\). The repeated-base hypothesis is used to make the full-conductor evaluation affordable. [Prime-field magnitude bound for this phase](a-full-physical-lag-and-a-coarse-bin-of-its-common-low.md#an-interval-discrepancy-uniform-in-the-unit-lag)

## Transfer to the interval algorithms

For either target, let \(N\) be the remaining modulus after known components are sampled. Splitting off any product \(K\) of known whole powers fixes a canonical residue \(z_0\) modulo \(K\). Writing the original word \(z=z_0+Kz'\) makes \(z'\) on the coprime remainder the unit-affine transform \(K^{-1}(z-z_0)\). Every original hard affine interval test pulls back to another such test by integer endpoint division. Subsequent splits have the same form. All local scale factors in (1) continue to use the original \(P\) and \(\delta\). If the remainder is one, the tests are already determined.

The two interval algorithms cited below use the following three local operations on the remaining unit law.

* A full draw at a known power is obtained by uniform unit proposals with acceptance \(f_D/B\), followed by (1) and the current affine map. The acceptance mean is at least \(1/(2B)\).
* The point density relative to uniform is zero unless the indicated affine fiber gives a unit square. Otherwise it is \(2f_D(x)/U_D\le4B\). The two roots are opposite, with equal \(f_D\). In the inverse case first invert the unit target in the root equation. Square-root extraction over the known prime and lifting have polynomial expected bit cost by the degree-two version of the splitting procedure above.
* At address \(k\bmod N\), write \(Q=N/(k,N)\). The normalized local characteristic at an active \(D\) is bounded by \(8B/\sqrt{D/(k,D)}\). For \(Y\) this is the preceding calculation, including the partial-conductor subtraction. For \(A\), expand \(f_D\) and subtract the multiples of \(p\) from each complete quadratic sum. Square completion and reduction by the coefficient gcd give the bound for all exponents, including one. Only bases dividing \(Q\) are active. Factoring \(Q\) and recovering the original whole powers by division suffice for coefficient evaluation. All exact local factors have magnitude at most one, which controls guard bits in their product. [Unit-restricted direct quadratic sum](arbitrary-intervals-of-a-squared-replica-lag.md#two-estimates-on-the-remaining-unit-squares)

For a single test on the affine remainder an arbitrary stride \(a\) can first be reduced to a unit stride by projecting to \(M=N/(a,N)\) and dividing endpoints and the offset on the attainable congruence class. At any retained \(p^f\parallel M\) with \(f<e\), every nonconstant label \(0<|j|\le m<p\) vanishes on averaging over lifts of a unit modulo \(p^f\). Thus \(x\bmod p^f\) is now a uniform unit. Its square and inverse square both have the ordinary uniform unit-square law, up to the known unit factor. All three operations retain their bounds at such projected powers, even \(f=1\). On factoring a base of \(M\) one can recover the original \(D\) and tell which formula applies. A zero stride or \(M=1\) gives a deterministic test.

For clarity, the one-interval algorithm on the resulting modulus \(M>1\) uses the point bound \((8B)^{\omega(M)}\) and the characteristic bound \((8B)^{\omega(M)}\sqrt{(k,M)/M}\). The trial cutoff gives \((8B)^{\omega(M)}\sum_{v\mid M}v^{-1/2}\le M^{1/32}\), since at every remaining \(p\), \(8B/(1-p^{-1/2})\le64(m+1)<p^{1/128}\). For the smaller arc of relative size \(b\le M^{-1/4}\), its positive density gate opens with probability \(O(M^{-7/32})\) and evaluates a point density at a uniform site. For larger \(b\le1/2\), the signed divisor-frequency proposal has absolute score at most \(L M^{-15/32}\). Opening with probability at most \(O(LM^{-7/32})\) pays for the factorization of \(M\) in \(M^{1/5}\operatorname{poly}(L)\) bit work. In the capped case one can use the full local draws. These are exactly the local bounds and operations of the arbitrary-width algorithm. [Exact interval decision and the two gates](arbitrary-intervals-of-a-squared-replica-lag.md#exact-interval-decision)

For the bounded-\(\omega\) tree use the recursive algorithm on the full affine remainder. It counts a proposed leaf, samples a uniform site in it, and uses the known-power point density upon splitting a prime. Following an empty small-prime search, its signed frequency correction factors just the active conductor \(Q\), with bound \((8B)^h/\sqrt Q\). The affine-fiber pullback, complete draw and coefficient evaluation above supply each step, including inverse-square coefficients at odd exponents. Substituting \(8B\) for the local constant in the cited theorem gives expected cost \(2^d(1+h)(8B)^{2h}\operatorname{poly}_d(m,L,\text{test lengths})\). All post-preprocessing bounds are uniform in the retained lag and local residues. The lag-gcd search is paid separately by its original-law estimate. [Fixed-depth joint interval decisions, fiber recursion and conductors](fixed-depth-joint-interval-decisions-of-a-squared-replica-lag.md)

The direct-square transfer and the critical-point computation for the inverse square were developed in joint discussion.
