# Reading the factor sum at a fixed list of scan lengths

Let \(N=pq\) for distinct odd primes. Write \(C(m)\) for the mean of the sign recording whether a uniform-start window of \(m\) bins contains an even or odd number of multiples of \(p\) or \(q\). Count a common multiple once. A shifted Jacobi spectrum has the same anonymous law. The [single-window result](one-dark-parity-reading-and-the-factor-sum.md) gave a search using adaptively chosen lengths. Two fixed lengths per small auxiliary prime suffice, with inverse-polynomial precision. A second decoder uses constant precision and more numerators. Both reductions charge the acquisition of the actual readings.

## Two widths give an integer residue

Take an auxiliary prime \(B\ge3\) coprime to \(N\). Put \(m_j=\lfloor jN/(2B)\rfloor\) for \(j=1,2\) and \(w_j=1-j/B\). Define \(T(z)=(-1)^{\lfloor z\rfloor}(1-2\{z\})\). The existing factor-or-approximation screen at tolerance \(e\), together with trial division up to \(O(1/e)\), gives
\[
 C(m_j)=w_j L_j+O(e),\qquad L_j=T(jp/(2B))T(jq/(2B)).
\]
The screen computes small-resonance factors using square discriminants. If it continues, its Fourier estimate holds uniformly in the width. The constants in the \(O(e)\) bound can be made at most one by calling that screen with a sufficiently smaller tolerance. Replacing the fractional widths by their integer floors changes the product of triangle functions by at most \(2/p+2/q\), and the wrap factor by at most \(2/N\). [Screen, proof and cost](one-dark-parity-reading-and-the-factor-sum.md#which-long-readings-can-actually-be-generated)

Write \(a=\operatorname{dist}(p,2B\mathbb Z)\), \(b=\operatorname{dist}(q,2B\mathbb Z)\), \(x=B-a\), \(y=B-b\). Then \(B|T(p/(2B))|=x\) and likewise for \(y\). The identity \(T(2z)=2|T(z)|-1\) gives the integer equations
\[
 P=B^2|L_1|=xy,\qquad V=B^2 L_2=(2x-B)(2y-B),\qquad
 H=x+y=(4P+B^2-V)/(2B).
\]
If each measured mean and each modelling error are at most \(1/(48B^2)\) from their respective targets, divide by \(w_j\ge1/3\) and round to recover both integers \(P,V\). Here the measurement error includes the sampling error and any source bias. The square of the factor sum satisfies
\[
 (p+q)^2\equiv 2B^2-2BH+H^2-2P+2N\pmod{4B}.
\]
In fact \(p=\pm a\bmod 2B\) implies \(p^2=a^2\bmod4B\), with the same identity for \(q\). This calculation avoids choosing which of \(a,b\) belongs to which prime.

Preselect consecutive odd prime moduli until their product exceeds \((N+1)^2\); a proper gcd with one of them already factors \(N\). Combine the recovered residues modulo \(B\) by CRT. The canonical representative equals the integer \((p+q)^2\). Its square root gives \(p+q\), and a second square root of the discriminant gives the factors. The largest \(B\) is \(O(\log N)\) for sufficiently large inputs by the elementary Chebyshev bound on the product of primes. All screens, exact reconstruction and sampling overhead for inverse-polynomial accuracy cost \(\operatorname{poly}(\log N)\). For instance, \(O(B^4\log((2+\log N)/\eta))\) independent bounded outputs per width pay for its sampling error with overall failure probability \(\eta\), with sufficiently small mean bias and fixed absolute constants. The query lengths, including the stopping criterion for the list, depend only on \(N\).

## A version with constant mean accuracy

Another choice uses \(m_j=\lfloor jN/B\rfloor\) for a few uniformly sampled \(j\bmod 2B\) per auxiliary prime. Lengths above \(N\) can be reduced with a sign; reflection around \(N/2\) also reduces the actual width. Run the same public small-relation screen once at a sufficiently small constant tolerance. On continuing, the mean as a function of \(j\) is uniformly close to
\[
 V_B(j)=T(j/B)\,T(jp/B)\,T(jq/B).
\]
For \(0\le j<B\) the first factor is the wrap correction \(1-2j/B\). Translation by \(B\) negates both the raw mean and this product. The rounding error has the same uniform bound as above.

On the \(2B\)-cycle, \(T(j/B)\) is the autocorrelation of the word that is positive on the first \(B\) sites and negative on the rest. Its normalized coefficients are nonnegative and sum to one. The mass at frequency \(1\) is \(1/[B\sin(\pi/(2B))]^2\ge 4/\pi^2\). The three factors of \(V_B\) therefore have nonnegative spectra with masses at least \(4/\pi^2\) at \(1,p,q\bmod2B\), respectively. Convolution gives
\[
 \widehat V_B(1+p+q)\ \ge (4/\pi^2)^3>1/16 .
\]
Frequency collisions only add nonnegative terms here. The estimate is independent of \(B\) and of how close the two factor residues are.

For a sampled \(j\), use one anonymous parity sign and its known cosine at each of the \(2B\) public frequencies. Independent pairs of \(j\) and sign estimate all these real coefficients simultaneously. Choose screen, source and sampling tolerances so their combined error is at most \(1/128\); all are absolute constants. Retain every frequency with estimated coefficient at least \(1/32\). The true \(1+p+q\bmod2B\) survives, and each retained frequency has ideal mass at least \(3/128\). There are at most 42 of them. Use fresh samples per grid and \(O(\log((2+B_{\max})/\eta))\) draws per grid to obtain these guarantees simultaneously. The numerators can all be drawn before requesting any readings.

Reduce each retained frequency minus one modulo \(B\). This produces a list of bounded size containing \(s=p+q\bmod B\). For each prime form the monic polynomial with the listed candidates as roots and pad with factors \(X\) to degree 42. Combine its coefficients by CRT over the moduli into one monic \(F\) modulo \(M=\prod B\). Choose enough auxiliary primes that \(M>(N+1)^{42}\). Then \(F(s)=0\bmod M\) and \(s<M^{1/42}\). The univariate monic small-root algorithm lists \(s\) in polynomial bit work. Verify each candidate by its discriminant. On exceptional data cap each list at 42 or abort that run, so the unsuccessful executions have bounded overhead as well. [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

This route needs only \(O(\log N)\)-sized denominators and constant mean accuracy on randomly chosen numerators. A uniform absolute error bound is sufficient; a small mean absolute error over the uniform numerators of each grid also suffices. A fresh random guess of the factor residue per grid has no such accuracy guarantee.

## The first missing arithmetic bit

At the single width \(m=\lfloor N/5\rfloor\), let \(c_\ell=(\ell/5)\) for \(\ell=p,q\), after screening out 5. Directly on the four unit residues modulo 5 (with their odd lifts modulo 10),
\[
 5T(\ell/5)=1+2c_\ell .
\]
Consequently the factor-or-screened mean is within any prescribed tolerance \(e\) of
\[
 \frac{3}{125}(1+2c_p)(1+2c_q).
\]
The public Jacobi symbol \(c=(N/5)\) gives the following cases.

| Condition | Mean of the public comparison coin |
|---|---:|
| \(c=-1\) | \(-9/125\) |
| \(c=+1\) and \(5\) is a square modulo \(N\) | \(27/125\) |
| \(c=+1\) and \(5\) is a nonsquare modulo \(N\) | \(3/125\) |

Quadratic reciprocity gives \((5/\ell)=(\ell/5)\); on the \(c=+1\) branch both local symbols agree. Thus there is an additional genuinely computable fractional width on every input with \(c=-1\). On the \(c=+1\) branch, simulating this width with sufficiently small constant mean error and deciding the quadratic residuosity of the **fixed integer 5** reduce to each other, allowing the preliminary screen to return a factor. In the simulation-to-decision direction use the midpoint \(15/125\) and independent repetitions. In the other direction sample the indicated rational coin. Giving \(N\bmod 10\) alone cannot resolve the two rows on the positive-Jacobi branch. This equivalence is for one width. Learning that single bit does not give all the small-modulus readings for factoring.

More generally, on the promise that one factor is \(\pm1\bmod 2B\), \(L_j=T(j/(2B))T(jN/(2B))\) for every \(j\). To verify this take \(p=\sigma+2Bv,\ \sigma=\pm1\). The sign introduced by translating the first triangle is \((-1)^{jv}\); the translation in \(N=\sigma q+2Bvq\) introduces the same sign since \(q\) is odd. For an odd prime \(B>5\), a solver based solely on \(N\bmod 2B\) cannot determine the two informative means across all compatible unit classes. Indeed a fixed putative value \(s^2\bmod B\) in a class \(N=c\bmod B\) would require every \(u\in\mathbb F_B^\times\) to satisfy \((u^2+c)^2-s^2u^2=0\). This is a monic quartic and \(B-1>4\). The obstruction concerns a congruence table and allows algorithms using the rest of \(N\).

The quarter-time question is now concrete even in a nonadaptive experiment. It suffices to generate the informative readings across a polynomial-size family of small rational grids, including grids on which the local factor classes are unknown. The public residue formulas above cover only part of that family.

## An exact reading at a prescribed start

There is also an arithmetic experiment in which no approximation or preliminary screen is needed. Use the public, unshifted Jacobi reference and anchor every scan just before site 1. Let \(B\equiv1\bmod4\) be a prime coprime to \(N\). For \(1\le j\le (B-1)/2\), measure the sign of the parity of the dark count on \([1,\lfloor jN/B\rfloor]\). The sign is exactly \(r_p(j)r_q(j)\), where \(r_t(j)=(-1)^{\lfloor jt/B\rfloor}\). This follows by counting multiples of each prime up to the integer endpoint. There is no common multiple in the window.

Select the indices \(S\) that are quadratic residues modulo \(B\) in this range, and multiply their signs. Put \(s=(B-1)/4\) and \(R_S(t)=\prod_{j\in S}r_t(j)\). The reading has the exact values
\[
 R_S(p)R_S(q)=
 \begin{cases}
 R_S(N), & (N/B)=-1,\\
 N^s(p/B)\pmod B, & (N/B)=+1.
 \end{cases}
\]
Interpret the modular output as its unique sign. The first case takes \(O(B)\) public floor and modular operations or fewer. In the second case both local Legendre symbols coincide. Quadratic reciprocity identifies their common sign with the answer to whether \(B\) is a square modulo \(N\). On this branch one exact parity reading gives that answer and that answer generates the reading. A supplied square root modulo \(N\) is one sufficient certificate for the positive answer. Neither direction requires an anonymous mean, and both use the specified indices jointly.

For the proof let \(G=\mathbb F_B^\times/\{\pm1\}\), with representatives \(1,\ldots,(B-1)/2\). For any subset \(E\) of these representatives write \(D(E)=(-1)^{\sum_{j\in E}j}\prod_{j\in E}j\bmod B\). If \(tj\equiv \epsilon j'\bmod B\) with \(j'\) the representative, oddness of \(t\) gives \(r_t(j)=\epsilon(-1)^{j+j'}\). Multiplication over the subset yields
\[
 R_E(t)\equiv t^{|E|}D(E)/D(tE)\pmod B.
\]
The residue subgroup \(S\) has index two in \(G\) because \(-1\) is a square modulo \(B\). If exactly one factor stabilizes \(S\), the two translates are \(S,NS\) and the displayed product is \(R_S(N)\). If both factors stabilize it, the product is \(N^s\). If both exchange the cosets, write \(E'\) for the complement. For any nonsquare \(t\) with odd lift, squaring \(R_S(t)\) and using Euler's criterion gives \((D(S)/D(E'))^2=-1\bmod B\). The product is therefore \(-N^s\). This proves both cases.

For example, with \(B=13\) the mask uses just the indices \(1,3,4\). If \(N=323\), the three public floors \(24,74,99\) have odd sum, giving the true reading \(-1\) without factoring. This experiment acquires a parity of several chosen windows. It does not supply their separate parities or the random-start means in the decoder above.

## The maximum required scan length

There is a different tradeoff when maximum aperture is the scarce resource. Given raw anonymous parity readings with sufficiently small constant mean error, lengths up to \(O(N^{3/4})\) suffice with polynomial decoding work. More generally, for a ceiling \(1\le L\le N\), the overhead is \((1+N^{3/4}/L)\operatorname{poly}(\log N)\) at fixed failure probability. This prices the decoder conditional on its readings.

Set \(p\le q\). On the \(N\)-cycle use \(g(x)=(-1)^{(x\bmod p)+(x\bmod q)}\). The [single-window Fourier computation](one-dark-parity-reading-and-the-factor-sum.md#where-the-spectral-line-occurs) applies at both choices of the local frequency signs. The power spectrum of \(g\) has mass at least \(16/\pi^4\) at **each** of \((q+p)/2,(q-p)/2\bmod N\). Their sum is \(q\). Its autocorrelation and the raw once-only parity mean at lag \(d\) differ by at most \(2|d|/N\) for \(|d|<N\), since only starts crossing the common zero can change the sign.

Use the [dyadic spectral-cell search](labelled-filter-paths-and-window-parity.md#a-pair-of-one-bit-window-readings-that-suffices) with the following lag selection. At cell width \(R\), take \(U=\lfloor N/R\rfloor\), and ask for the unsigned width \(|d|\) where \(d\) is the difference of two independent uniform integers in \([0,U)\). Multiply the reading by \(\cos(2\pi cd/N)\) for cell center \(c\). Evenness permits the absolute width. For the autocorrelation of \(g\), the expected result weights the mass at \(\xi\) by
\[
 \left|U^{-1}\sum_{a=0}^{U-1}\exp(2\pi i a(\xi-c)/N)\right|^2.
\]
This weight is at least \(4/\pi^2\) at cyclic distance at most \(R/2\) and is bounded by \(\min(1,R^2/t^2)\) at positive distance \(t\). Both inequalities follow from the geometric sum, using \(N/(2R)\le U\le N/R\) at all tested widths. Thus the two desired cells each have expected ideal score at least \(64/\pi^6>0.066\). The sum of weights over the dyadic centers, including the wrapped and truncated last cell, is bounded by an absolute constant for every frequency by summing the inverse-square tail. Since the spectrum has mass one, only boundedly many cells per depth have score above \(0.02\). Keep cells with estimated score above \(0.04\), and abort on exceeding the resulting constant cap. For \(R\ge256\) the seam error is below \(2/R\). Including a reading bias at most \(1/256\) and sampling error at most \(1/256\) keeps the total error below \(0.02\). Independent samples and a union bound over the capped tests suffice.

Stop at dyadic width \(H\), rounded up from \(\max(256,N/(L+1),N^{1/4}/16)\). Then \(|d|\le L\). If \(H\) exceeds the initial dyadic width below \(N/2\), use the direct interval search on all of \([0,N)\) instead. This occurs for bounded \(N\) or bounded \(L\). Among the pairs of retained centers **allow the same cell twice**. One center sum is within cyclic distance \(H\) of \(q\). Split each wrapped interval and search it in blocks of radius at most \(N^{1/4}/16\) using the monic linear small-root theorem for an unknown divisor of size at least \(\sqrt N\). The larger prime always qualifies. Test the listed roots by gcd. There are \(O(1+H/N^{1/4})\) blocks per interval. This gives the stated work, and the choice \(L=\lceil N^{3/4}\rceil\) gives polynomial overhead. The known computational supply on balanced inputs, using individual interval searches, reaches widths \(N^{1/4}\exp(O(Q_N))\) in quarter time; the two ranges leave a gap. [Monic interval search](translate-bank-incidence-and-search.md#three-paid-searches)

## Reproducible checks

The [decoder](rational_width_decoder.py) recovered the two factors of a 201-bit semiprime using 124 fixed-width means, rounded to the nearest multiple of \(1/(64B^2)\). The 62 auxiliary primes ended at 307. The largest observed value of \(B^2\) times the absolute discrepancy between the exact mean and the grid model was \(1.488\cdot 10^{-25}\). On seven grids the observed target coefficients ranged from 0.07329 to 0.21667. The [exact finite-mean routine](dark_window_oracle.py) used the known primes to generate the inputs. This tests the inference and rounding. It does not time a factorization from \(N\) alone.

The same script checked the prescribed-start submask directly against dark sites counted by gcd. All 232 public negative-symbol cases agreed. The other 236 cases agreed when the fixture supplied the quadratic-residuosity bit.
