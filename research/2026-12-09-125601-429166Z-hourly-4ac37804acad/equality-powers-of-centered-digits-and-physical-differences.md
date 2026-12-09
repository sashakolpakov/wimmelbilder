# Equality powers of centered digits and physical differences

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(e_v(t)=\exp(2\pi i t/v)\). Take \(m\ge1\) independent copies of a digit \(j\bmod n\) and condition them to be equal. We treat two base laws.

* Prescribe the same low digit \(u\) of the stationary scalar \(U=u+nj\) for every copy. The scalar has weights proportional to \(\left|\sum_{z^2=1\bmod n^2}e_{n^2}(Uz)\right|^2\).
* For each copy take two independent physical centered norms at unit low norm one, with high digits \(y_1,y_2\), and use \(j=(y_1-y_2)/2\bmod n\). The observed low-norm-one law agrees with the scalar-low-one realization \(y_i=2j_i\bmod n\), as multiplication of \(U\) by a root of one pairs its different low-root strata. Here \(j\) is the difference of independent digits within one copy. Equality is imposed across copies. [Bounded convolution density and its physical realization](bounded-convolution-density-and-factor-recovery.md)

For numerical \(m\), with \(r=\omega(n)\le4\) supplied, any fixed-depth tree of affine interval tests on the common word has an exact sampler in expected \(\operatorname{poly}(m,L,\text{test input bits})\) work. For **binary** \(m\), with the factorization supplied, even the full common word has an exact \(\operatorname{poly}(\log(2m),L)\) sampler. At arbitrary binary powers a uniform-in-address supplier for just one ordinary interval bit in the second physical law would give all-input factoring with polynomial overhead. There is also an unconditional full-word sampler once \(m\ge4n^2 L\) in the zero-phase cases. The balanced ternary line construction treats a different affine constraint under which most sums of local frequency labels remain distinct. [Prescribed balanced ternary lines](prescribed-balanced-ternary-lines-of-centered-digits.md)

## Local powers and the normalizer

Write \(P=p^e\parallel n,\ c=n/P\), and use inverses of \(c\) at the indicated moduli. The base density relative to the uniform digit is a product of local factors
\[
 F_P(j)=1+\kappa\cos\!\left(2\pi\left[\theta_P+2c^{-1}j/P\right]\right).
\]
Brackets here only group the angle. For the prescribed scalar low take \(\kappa=1,\ \theta_P=[2c^{-2}u]_{P^2}/P^2\), using the two local signs. For the physical difference take \(\kappa=1/2,\ \theta_P=0\), since differencing cancels the phases and squares each of the two coefficients \(1/2\). [Local digit density](lag-conditioned-affine-tests-of-two-centered-digits.md) [Difference spectrum](affine-interval-tests-of-independent-centered-digits.md)

Put \(A_s=[z^s](1+\kappa(z+z^{-1})/2)^m\) for \(-m\le s\le m\). Independence gives the **raw probability of equality** and the **conditional density relative to uniform** as
\[
 n^{1-m}\prod_{P\parallel n} M_P,\qquad
 \prod_{P\parallel n}F_P(j)^m/M_P,\qquad
 M_P=\sum_{\substack{|s|\le m\\P\mid 2s}} A_s e^{2\pi i s\theta_P}.
 \tag{1}
\]
Indeed \(M_P\) is the average of \(F_P^m\) over the local grid, hence \(1\le M_P\le2^m\) by Jensen. For \(\kappa=1\), \(A_s=2^{-m}\binom{2m}{m+s}\). If all prime powers \(P>2m\), the multiplier of \(n^{1-m}\) is \((2^{-m}\binom{2m}{m})^r\) in this case. At \(P\le2m\), (1) retains the aliases, including their phases.

At a proposed frequency \(k\bmod n\), its local coefficient, in the expansion with \(e_n(kj)\), is
\[
 \frac{1}{M_P}\sum_{\substack{|s|\le m\\2s=k\bmod P}} A_s e^{2\pi i s\theta_P}.              \tag{2}
\]
Sieve primes through \(2m\) and remove their complete powers from \(n\). Write \(N\) for the remaining cofactor. Every removed \(P\) is known, so (1) and (2) are short finite sums even when \(P\) itself is large. All \(A_s\) are computable exactly in polynomial work in \(m\) and have \(O(m+\log(2m))\)-bit numerators and denominators. The lower bound on \(M_P\) permits absolute precision \(2^{-B}\) with \(O(B+m+L)\) working bits.

On \(N\), the \(2s\) are pairwise distinct even modulo each prime. The integers \(D_s=\gcd(N,k-2s)\) are therefore pairwise coprime. Unless \(\prod_sD_s=N\) the coefficient is zero. Otherwise the rough local amplitude product is
\[
                      \prod_{s=-m}^m (A_s/A_0)^{\omega(D_s)}.
\]
The rough prime count is known by subtraction. For each \(D_s,N/D_s\), recognize one and prime powers by ordinary integer algorithms. If neither side has count zero or one, \(r\le4\) forces both counts to be two. For the scalar low, form the unique \(Z\bmod n^2\) equal to \(2s\bmod D_s^2\) on each nontrivial block, and zero on the squared removed part. Its phase \(e_{n^2}(uZ)\) is exactly the product of the local phases on \(N\), including the cofactor inverses in \(\theta_P\). For the difference law the phase is one. This evaluates a specified global coefficient without listing the hidden primes. It also computes (1)'s scaled normalizer from the removed factors and \(A_0^{\omega(N)}\).

There are at most \(K=(2m+1)^r\) supported coefficients, each of modulus at most one by positivity and normalization. For a fixed-depth leaf, use the known interval Fourier envelope of total mass \((1+2L)^{O(\mathrm{depth})}\) to search frequency intervals, suppressing boxes of mass at most \(\varepsilon\). The absolute omitted leaf error is at most \(K\varepsilon\). At a retained singleton apply (2) and the rough gcd test, then evaluate the leaf's character sum by the fixed-dimensional affine algorithm. At precision stage \(j\), choose \(\varepsilon=2^{-j}/(16\cdot2^{\mathrm{depth}}K)\), budgeting the same error per retained supported term for numerical evaluation. The stage costs \(2^j\operatorname{poly}(m,L,\text{input bits}+j)\). Comparing cumulative leaf probabilities with one uniform binary fraction leaves ambiguity of probability \(O_{\mathrm{depth}}(2^{-j})\). After stage \(L\), an unresolved comparison pays for a single scan of all \(n\) frequencies on its \(O(1/n)\) entry probability. Cache the at most \(K\) candidates for subsequent refinements by requiring the rough gcd test and at least one admissible summand in (2) at each removed power. An algebraically vanishing sum may remain in this list. This proves the numerical-power theorem, including tests on the high digit \([\lfloor u^2/n\rfloor+2uj]_n\) in the first law. [Envelope, character sums and exact selection](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

## Exact full draws with binary exponent and known factors

The components in (1) are independent. For the scalar low put \(r_0\) equal to the least signed residue of \(2c^{-2}u\bmod P\). The bijective local change
\[
           2c^{-2}(u+nj)\equiv r_0+Px\bmod P^2
\]
uses \(x=x_0+2c^{-1}j\bmod P\) with known \(x_0\). On signed representatives \(|x|\le(P-1)/2\), put \(\eta=r_0/P\), \(|\eta|<1/2\). Up to a common factor the local weights are \(w(x)=\cos^{2m}(\pi(x+\eta)/P)\). For the difference law use \(x=2c^{-1}j\bmod P,\ \eta=0\), with \(w(x)=(1-\tfrac23\sin^2(\pi x/P))^m\). In both cases \(x=0\) maximizes \(w\).

Let \(D=\max(1,\lceil P/\sqrt m\rceil)\), computed by integer square comparisons. On \(|x|<2D\) use envelope one for \(w(x)/w(0)\). On \(2^iD\le |x|<2^{i+1}D\), \(i\ge1\), use \(2^{-2i}\). For the shifted cosine case integrate \(\tan z\ge z\) from \(\pi|\eta|/P\) to \(\pi|x+\eta|/P\). The resulting ratio is at most \(\exp[-\pi^2m(|x|^2-|x|)/P^2]\). For the difference law the bound is \(\exp[-(8/3)m x^2/P^2]\) since \(|\sin(\pi x/P)|\ge2|x|/P\). These bounds verify the envelope. Its mass is \(O(D)\). The true relative mass is \(\gg D\). Use the maximizing point for bounded \(D\), and the \(\gg D\) integers \(|x|\le P/(16\sqrt m)\) otherwise. On these sites \(-\log\cos z\le2z^2\) for \(|z|\le\pi/3\), so each relative weight is bounded below by a positive constant.

Draw the truncated dyadic bins by their integer lengths times their rational envelope heights, then draw a uniform site and accept by the weight-to-envelope ratio. The acceptance has a constant lower bound. Evaluate the log ratio by subtracting the two log weights **before** exponentiating. For the shifted grid every cosine is positive and its angular distance to a zero is at least \(\pi/(2P^2)\). Thus \(O(\log(2m)+L+j)\) working bits suffice to compute the acceptance probability to absolute \(2^{-j}\), including division by an envelope height \(\gg P^{-2}\). If the log ratio falls below the requested exponential cutoff, enclose its exponential between zero and that cutoff’s exponential. Lazy uniform comparisons give exact output in expected polynomial bit work. CRT and the displayed inverse changes return the full digit at arbitrary binary \(m\) with the supplied factorization.

## One mixed atom at an intermediate binary power

Now use zero phase, either the physical difference law or the scalar law at \(u=0\). Let \(D_0=\max_{P\parallel n}P\), \(B=\lceil\log_2(2L)\rceil\), and choose a dyadic exponent in \([D_0^2 B,2D_0^2 B]\). At each \(P\), the ratio to the central weight has the form \((1-\lambda\sin^2(\pi x/P))^m\), with \(\lambda=1\) or \(2/3\). The total noncentral weight relative to the center is at most \(3e^{-8B/3}\), by the preceding zero-shift Gaussian bound and a geometric series. Thus the product of local relative normalizers is at most \(\exp(3L e^{-8B/3})<2\).

Take \(x=1\) at \(P=D_0\), zero elsewhere. Its noncentral local ratio is at least \(\cos^{2m}(\pi/D_0)\ge\exp(-4\pi^2m/D_0^2)\), using the same cosine bound on \([0,\pi/3]\). The resulting word is
\[
          j_*=[2^{-1}(n/D_0)]_n,\qquad \gcd(j_*,n)=n/D_0 ,
\]
and its probability exceeds \(\gamma=(4L)^{-120}\). Thus if \(n\) has at least two distinct primes, a single word carrying a proper gcd has inverse-polynomial mass.

Try every dyadic power through \(2n^2B\), only \(O(L)\) trials. At each power bisect the physical interval \([0,n)\), estimating each queried interval's mass within \(\gamma/4\) using independent calls to its one-bit decision sampler. Retain at threshold \(\gamma/2\) and cap the level at \(\lceil4/\gamma\rceil\) intervals, abandoning a failed trial on overflow. With all estimates accurate no cap is exceeded and every ancestor of a word of mass at least \(\gamma\) survives. Bounded-variable concentration with polynomially many calls gives constant overall success by a union bound over the capped trials. Verify singleton gcds, restart independently on failure, and preprocess primes and perfect powers before recursive splitting. All query lengths and work outside the supplier are polynomial in \(L\). Supplier time polynomial in \(L,\log(2m)\) gives polynomial expected complete factoring. More generally a uniform target-scale supplier on the same \(n\) with polynomial dependence on \(\log(2m)\) preserves that scale. The factorization-supplied full sampler above gives the converse. The dyadic choice and heavy-word observation were obtained independently in the common-low discussion.

One fixed half-width also suffices if the caller may supply the stride and offset. For a fixed half interval \(I\), a fresh uniform \(c\), and its Fourier coefficient \(\widehat{1_I}(1)\), the bounded complex score \(1_I(tj+c)e_n(-c)/\widehat{1_I}(1)\) has conditional mean \(e_n(tj)\) given \(j\). The denominator has modulus at least \(1/4\) by geometric summation. The real score mean therefore has Fourier coefficient at least \(\Pr(j_*)/2\) at \(j_*\). Independent decisions on fresh words suffice in the uniform-address heavy-coefficient search. [Two uniform-address evaluations per energy sample](mixed-fourier-frequencies-from-uniform-address-scores.md)

## An unconditional very-high-power case

At zero phase and \(m\ge4n^2 L\), write \(w_j\) for the product of local ratios to the centers, so \(w_0=1\). Every nonzero \(j\) has a noncentral component and hence \(w_j\le\exp[-(8/3)m/n^2]\le n^{-2}/(n-1)\). Give zero proposal weight one and each nonzero digit proposal weight \(n^{-2}/(n-1)\). Normalize these public weights to draw the proposal and accept zero immediately. Only on a nonzero proposal factor \(n\), by trial division if desired, and accept with probability \(w_j(n-1)n^2\). Repeat to acceptance. The weights give the exact law and mean acceptance is at least \(1/(1+n^{-2})\). The \(O(n^{-2})\) branch probability pays the numerical factorization, and the same binary-power log evaluation gives polynomial expected cost in \(L,\log(2m)\) for the full word on every odd \(n\). This guarantee uses the common public maximizer at zero phase.
