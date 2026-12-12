# Harmonic reports at several prescribed divisor-gap addresses with common noise

Alexander Kolpakov — Thanksgiving 2026

There is an exact sampler for some measurements at different addresses of the same divisor-gap experiment, including two neighboring frequencies whose difference is the input \(n\). Which addresses they measure matters. Measuring both frequencies at the same address on each of a short list of queries would reveal the cofactor. At two addresses satisfying a public congruence, the joint experiment below is already available on every composite input.

Let \(n\ge25\) be composite and coprime to six. Write \(p\) for its least prime, \(q=n/p\), \(s=(p-1)/2\). Independently draw uniform integers \(0\le I<s-1\) and \(0\le J<s\), and put \(W=I-J\). Generate and disclose a uniform prime \(C\in[B_0,2B_0]\), where \(B_0\ge n^3\). At a prescribed residue \(r\) the address is \(v_r=[(r-2W)p^{-1}]_C\). Every report in this note uses the **same** \(W\). This coupling also has a physical realization. With \(\kappa=[n^{-1}]_C\), translate the original uniform rank by \(j\kappa/(2C)\) modulo one. The fractional part of \(2qC U\), hence \(W\), stays fixed, and the two residues advance by \(j\) and \(jq\kappa\) modulo \(C\). Starting at prescribed \(r_0\), this realizes \(v_r\) at the translate \(j=r-r_0\). This follows from the same-rank representation of the two floor sites. [Physical rank representation](https://github.com/sashakolpakov/wimmelbilder/blob/7cb68f0f93859d8961ae16af712f95c96187c99e/research/2026-12-12-164836-385556Z-hourly-5ffa09497048/exact-high-carrier-banks-with-a-coprime-residue-and-coarse-physical-rank.md).

At each of at most \(d\) steps a row reports a bit with success probability \((1+\operatorname{Re}e_C(a v_r))/2\) or \((1+\operatorname{Im}e_C(a v_r))/2\), where \(e_C(x)=\exp(2\pi i x/C)\). The coins are conditionally independent given \(W\) and the chosen rows. The frequency \(a\) at each node of the possible answer tree is committed before the pad is drawn. The address and the choice of sine or cosine may use the pad and the preceding answers. For a path and signs \(\epsilon_i\in\{0,1,-1\}\), form the integer \(A=\sum_i\epsilon_i a_i\) and \(B=[\sum_i\epsilon_i a_i r_i]_C\). A proper \(\gcd(A,n)\) immediately gives a verified divisor. For a standalone transcript assume every signed sum on every possible path is either a unit modulo \(n\) or a multiple of \(n\). With a public proper-gcd exit allowed, a carrier tree exhibiting another sum may instead return its verified divisor.

* For a unit \(A\bmod n\), require \(|A|\le B_0^2/n\). Its address sum \(B\) is unrestricted.
* For \(n\mid A\), including \(A=0\), require an integer \(z\) with \(n\mid Cz-2A\) and \(|z-2A/C|\le D\). Also require that, for \(\nu=[n^{-1}B]_C\), the distance from \(\nu/C\) to the nearest half integer be at most \(D/n\).

Use a fixed integer bound \(D\ge1\) for the address-selection rule on every possible pad and path. Both tests use public data. In the second case \(z\) is a multiple of \(n\), so take the nearest one. Candidate trees can also be checked after disclosure. The expected work below applies to protocols satisfying the stated conditions over fresh pads. Tree construction and arithmetic on its parameters are charged.

**Exact joint sampling.** For every supported native composite and carrier tree satisfying the standalone assumption and both mode tests, there is an exact sampler of the complete transcript in \(\exp(O(d))\operatorname{poly}(D,\log n,\log B_0,\text{written data})\) expected bit work. In particular it costs \(L_n[1/4,O(1)]\) for \(d=O(Q)\), \(D\le\exp(O(Q))\), and polynomial-bit parameters and node rules, where \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). This is a bound for producing the specified measurements.

For an example with unrestricted address choices, use the two frequencies \(1,n+2\). All their nonzero signed sums are units on these inputs. A closer comparison to the cofactor receiver uses \(1,n+1\). Let \(r_2\) be arbitrary after disclosure, and set \(r_1=[(n+1)r_2]_C\). The difference mode has \(A=\pm n,\ B=0\). Its \(z=0\) works with \(D=1\). The other nonzero sums are units. This samples a genuine pair of neighboring frequencies on one realization, even for macroscopic addresses. A second example uses frequency one twice, at \(r\) and \(r+n\). Its difference mode has \(A=0,\ B=\pm n\), hence the rotation test passes. Signs of the second frequency may also depend on the first answer in these examples.

## Why the address sum enters

In the public comparison take \(P=n\). In the native law take \(P=p\). Write \(s_P=(P-1)/2\) and \(D_k(x)=k^{-1}\sum_{j=0}^{k-1}e^{2\pi i jx}\). Expanding the path factors gives at most \(3^d\) modes of coefficient absolute sum at most one. Each mode is
\[
 E_P(A,B)=e_C(BP^{-1})\,D_{s_P-1}(x_P)\overline{D_{s_P}(x_P)},\qquad
 x_P=[-2A P^{-1}]_C/C .
\]
The expression also holds for an adaptive path, since that path fixes all of its reported addresses and signs. On a common alias \(\rho=z-2A/C\) with \(n\mid Cz-2A\), both \(x_P\) equal \(\rho/P\) modulo one. When \(|\rho|\le P/2\) the triangular factor differs by at most \(28/P\) from the characteristic value of the difference of two independent continuous uniforms on \([0,1/2]\) at frequency \(\rho\). To see this for each geometric factor, fill its consecutive mesh cells by uniform jitter of width \(1/P\). The resulting characteristic function is multiplied by a factor differing from one by at most \(\pi|\rho|/P\). Multiply this by \(|D_k(\rho/P)|\le\min(1,5/(2|\rho|))\), then move the uniform interval from \([0,k/P]\) to \([0,1/2]\) at cost at most \(6/P\). Frequency zero gives equality. [Single-address comparison and retained-ticket construction](https://github.com/sashakolpakov/wimmelbilder/blob/7cb68f0f93859d8961ae16af712f95c96187c99e/research/2026-12-12-171001-743851Z-hourly-effe2b20325c/shared-harmonic-reports-at-zero-address-on-a-divisor-gap.md).

For the protected multiple-of-\(n\) modes the two rotations are \(e_C(q\nu)\) and \(e_C(\nu)\). Since \(q\) is odd, the two phases coincide at each half integer. The rotation test bounds their difference by \(2\pi D/p\). Pretrial through \(2D\), stopping at the square root. On a hit the least prime is known. Otherwise these modes have error at most \((56+2\pi D)/p\).

At each dyadic height \(H=1,2,4,\ldots\), extend increasing trial division through \(2H\) or the square root. For every unit sum \(A\), test \(\gcd(n,Cz-2A)\) at all integers \(|z-2A/C|\le H\). On any failed test, find the least prime by continuing the trial scan. If the height clears, for each \(P=p,n\) the centered \(P(x_P-\operatorname{round}(x_P))\) lies outside that window because it has the form \(z-2A/C\) with \(P\mid Cz-2A\). Thus each geometric product has magnitude at most \(O(1/H^2)\), regardless of the rotation. For the constants used in the implementation the bound \(7/H^2\) suffices from the displayed estimate on \(D_k\). On clearance \(p>2H\). Each cumulative probability in lexicographic order for the true transcript therefore differs from the public one by at most \(100(1+D)2^d/H\).

Use one uniform binary ticket. Return its public transcript as soon as its enclosure avoids all public CDF boundaries to this tolerance. If the least prime is found first, return its native transcript on the same ticket. Both CDFs are computable from the displayed finite geometric sums using certified trigonometric enclosures, treating zero frequency separately. The nonzero geometric denominators have modulus at least \(4/C\). Arithmetic uses precision polynomial in the written inputs and requested fractional bits. Enclose the ticket and boundaries to \(1/H\) or better on clearance tests. If exact native comparison is needed, refine until decided. The union bound over finitely many fixed boundaries gives a geometric refinement tail. [Geometric evaluation and the single periodic measurement](https://github.com/sashakolpakov/wimmelbilder/blob/7cb68f0f93859d8961ae16af712f95c96187c99e/research/2026-12-12-171001-743851Z-hourly-effe2b20325c/one-periodic-address-measurement-at-a-disclosed-divisor-gap-pad.md).

## Work on the fresh prime pad

There are at most \(6^d\) unit sums over all paths. Fix one of these integers \(A\) and a prime \(\ell\mid n\). Divide \([B_0,2B_0]\) into blocks of \(\ell\) consecutive integers. On a block the center \(2A/C\) varies by at most \(2|A|\ell/B_0^2\). Hence there are \(O(1+H+|A|\ell/B_0^2)\) eligible integers \(z\) anywhere in that block. Each selects at most one congruence class of \(C\bmod\ell\), since \(2A\) is a unit modulo \(\ell\). A nonunit \(z\bmod\ell\) selects none. The same upper bound holds on a partial block. Passing from uniform integers to uniform primes costs \(O(\log B_0)\) by the prime number theorem in dyadic intervals. Thus the chance that any unit test fails at height \(H\) is at most
\[
 O\!\left(6^d(\log n)(\log B_0)(1+H)/p\right).
\]
The committed carrier tree is crucial to this count, while the addresses never enter it. The prime pad itself can be produced by uniform proposals and polynomial-time primality testing. [Prime number theorem](https://dlmf.nist.gov/27.2) and [polynomial-time primality testing](https://annals.math.princeton.edu/2004/160-2/p12).

For every fixed pad, reaching height \(H>1\) before repair requires the ticket to have been close to a boundary at the preceding cleared height. Its probability is \(O(4^d(1+D)/H)\). The window searches at a reached height take \(O(6^d H)\) gcds, up to polynomial written work. Multiplying the **pad-uniform** ticket bound by the pad failure bound pays the \(O(p)\) trial expense of a gcd repair at each height, even on composites where the triggering gcd did not identify the least prime. The initial pretrial costs \(O(D)\). At a final trial hit the ordinary height invoice already pays for the scan. There are \(O(\log n)\) heights. This proves the claimed cost.

The proof also explains why the exact transcript alone rarely distinguishes the two input laws on rough balanced inputs. For a unit sum and either \(P=p\) or \(P=n\), repeat the block count at modulus \(P\). If \(P=n\), an eligible \(z\) must be a unit modulo \(n\), since \(2A\) is. The probability that the centered residual has magnitude at most \(Y\) is \(O((\log B_0)((1+Y)/P+|A|/B_0^2))\). Summing this with the geometric bound over dyadic residual magnitudes gives expected absolute characteristic \(O((\log B_0)/P)\). For protected modes the previous uniform bound applies when \(p>2D\), and the trivial probability bound suffices otherwise. Using the precommitted unsigned expansion weights (each row has magnitudes \(1/2,1/4,1/4\)) shows that the expected total variation distance from the public transcript is \(O(2^d(1+D+\log B_0)/p)\). Thus the sampler admits a quantitative statistical comparison to an implementable law on the same public input.

## A cofactor frequency observable on two independent draws

An experiment using the individually available measurements does retain a Fourier coefficient at \(q\). Its size can be computed. Take \(B_0=n^3\). Before the pad is drawn, choose \(b\) uniformly from the units modulo \(n\), represented in \([1,n)\). At the same prescribed \(r\) and the same fresh pad, measure frequency \(b+n\) on one record and frequency \(b\) on an independent record. The singleton sampler above applies separately to both, with independent tickets conditional on \(b,C,r\). The shared pad has its required uniform marginal in both cost estimates. To obtain a complex score, choose the cosine or sine coin with equal probability, independently on each record. For a bit \(X\) use \(2(2X-1)\) in the cosine case and \(2i(2X-1)\) in the sine case. The conditional mean of each score at its underlying address is the complex phase.

Put \(\tau=[p^{-1}]_C\), and write \(p\tau=1+Ck\). For the first score times the conjugate of the second, the mean conditional on \(C,r\), now averaged over \(b\), is
\[
     e_C(qr)\left[
        \frac{p\,\Pr(W=W')-1}{p-1}+O(n/C)
            \right],
     \qquad \Pr(W=W')=\frac{2s-1}{3s(s-1)} ,                     \tag{1}
\]
where \(W'\) is independent of \(W\). Indeed let \(\phi(t)=\mathbb E e^{2\pi i tW}\). The exact envelope at fixed \(b\) is
\(\phi(-2(b+n)\tau/C)\overline{\phi(-2b\tau/C)}\).
Since \(|W|<p/2\), both factors can be evaluated instead at \(-2bk/p\) with total absolute error \(O(n/C)\). Reduction of \(b\) modulo \(p\) is uniform on the nonzero residues, and \(2k\) is a unit there. By character orthogonality the sum of the \(p\) squared Fourier magnitudes is \(p\Pr(W=W')\), since the support of \(W\) has length less than \(p\). Remove the zero frequency, whose squared magnitude is one. The collision formula follows by summing the squares of the two copies of the weights \(1,2,\ldots,s-1\) and dividing by \(s^2(s-1)^2\).

The coefficient in (1) is asymptotic to \(1/(3p)\). With a common \(W\) at the same \(r\), the corresponding envelope at these neighboring frequencies would instead be \(\phi(-2q/C)=1+O(n/C)\). A public screen localizes the contribution in (1). For any integer \(J\ge1\), discard \(b\) if \(\gcd(n,2b+Cj)>1\) for some \(|j|\le J\). Any proper gcd verifies a divisor. If \(z\) is the centered representative of \(2bk\bmod p\), then \(p\mid 2b+Cz\), so every surviving \(b\) has \(|z|>J\). Before discarding, \(z\) is uniform over the nonzero residues modulo \(p\). For either physical factor the centered geometric residual is, up to sign and reduction modulo \(p\), \(z+2b/C\) or \(z+2(b+n)/C\). Both geometric products are \(O((1+|z|)^{-2})\). The **unnormalized** total absolute contribution from survivors is consequently \(O(1/(p(1+J)^3))\). This calculation puts a scale on the correlation that survives independent draws. It gives no acquisition of a coefficient of inverse-quarter magnitude for balanced semiprimes.

## The unresolved pair

At prescribed residues near \(C/2^j\), the neighboring frequencies \(1,n+1\) would recover \(q\) if both measurements applied to the same address, as shown by the coarse-sector receiver in the single-address paper. In the present expansion that pair has \(A=n,\ B=nr\), so \(\nu=r\). For instance \(r\) near \(C/4\) fails the rotation test for subpower \(D\). Another formulation takes a frequency \(a\) at each of the tiny addresses 2 and 4. For common \(W\), write \(\theta_r=2\pi a v_r/C\). Then
\[
       2\,\mathbb E[\cos\theta_2\cos\theta_4]
             -\mathbb E[\cos(2\theta_3)]
            =\cos(4\pi a p^{-1}/C).
\]
Here the difference mode has \(A=0,\ B=\pm2a\), so the unknown rotation survives after the triangular factor has become one. At a single fixed integer address \(r\), odd or even, the marginal is cheaper: on a shared alias the rotation is exactly \((-1)^{rz}e^{-2\pi i r\rho/(2P)}\) for \(B=Ar\), by reducing \(2[AP^{-1}]_C\) modulo \(C\) and using that \(P\) is odd. Its sign is public and the residual phase error times the decaying geometric product is \(O((1+|r|)/p)\). Individual marginal acquisition does not implement the product in the display. Determining the rotation in the latter experiment with the stated resources remains open.

## One small unit frequency that would suffice on its own

The following receiver needs separate draws at a **single** frequency \(0<b<n\), for one prime pad \(C\ge n^3\). The choice of \(b\) depends on that pad:
\[
       b=[-C\,2^{-1}]_n,\qquad k=(C+2b)/n .
\]
Both \(b\bmod n\) and \(k\bmod C\) are units. Indeed \(C\) and 2 are coprime to \(n\), and \(0<k<C\). For a chosen \(t\) prescribe \(r=[2k^{-1}t]_C\). Since \(2b\equiv nk\bmod C\), the angle in the single requested row is exactly
\[
            b v_r/C\equiv qt/C-\lambda W/p\pmod1,
            \qquad \lambda=1+2b/C .                              \tag{2}
\]
Unlike the uniform multiplier average in (1), this choice puts all the draws at one specific common resonance.

Suppose the low \(j-1\) bits of \(q\) are known, with value \(g\). Choose \(t\) nearest to \(C/2^j\). Ask whether the angle in (2) belongs to the half-open semicircle centered at \(g/2^j\). A wrapped semicircle requires at most three canonical bins. The two candidates for \(q/2^j\bmod1\) are the center and its antipode. On the event \(|W|\le\lfloor s/2\rfloor\), the distance of the observed angle from the correct candidate is at most
\[
     \frac{q}{2C}+\frac{\lambda(p-1)}{4p}<\frac14,
\]
because \(2n+2b(p-1)<C\). For \(1\le u\le s\), summing the two exact tails of the triangular weights gives
\(\Pr(|W|\ge u)=(s-u)^2/[s(s-1)]\).
At \(u=\lfloor s/2\rfloor+1\) this is strictly less than \(1/4\). Thus **one hard membership bit is correct with probability greater than \(3/4\)**. Fresh repetitions and majority voting with \(O(\log(2+\log n))\) draws per bit suffice to obtain a constant probability of recovering all of \(q\). Check divisibility and repeat if necessary. An addressed supplier with fresh draws within \(1/8\) total variation of the requested law still suffices. If common \(W\) were retained throughout, the same central event would make every bit correct in one pass, with probability greater than \(3/4\).

A soft-bit supplier suffices as well. The mean complex phase is \(e_C(qt)\phi(-\lambda/p)\). The two normalized Dirichlet factors in \(\phi(-\lambda/p)\) have magnitudes at least \(2/\pi\) because \(s\lambda/p<1/2\). Its argument is \(+\pi\lambda/p\) from the half-step difference between their two centers. For \(p\ge5\) this is less than \(0.64\) radians. Estimating its two components to a fixed accuracy separates the same antipodal candidates.

There is also a fully predeclared address and cut list. After testing primes through 19, put \(J_0=\lceil\log_2 n\rceil\). Independently on each record choose \(j\) uniformly from \(0,\ldots,J_0\), take \(h=2^j\), and use address \(r=2h\) with 256 fixed equal sectors. Return only \(j\) and the sector index. A fresh \(C\) may be used in each record. The underlying complex mean at this address is \(e(\lambda h/p)\phi(-\lambda/p)\), where \(e(x)=e^{2\pi i x}\). Before binning its phase differs from \(h/p\), in turns, by at most
\[
    (2n/C)(2n)/p+\lambda/(2p)<0.025\qquad(p\ge23,\ C\ge n^3).
\]
Its magnitude exceeds \(4/\pi^2\). Sector midpoints perturb a unit complex observation by at most \(\pi/256\). Averaging over the fresh pads preserves the preceding angle sector and a real projection of at least \((4/\pi^2)\cos(2\pi\cdot0.025)\) in the desired direction. Hence estimating the midpoint mean to complex error \(0.02\) gives circular phase error less than \(1/16\) turn for each \(2^j/p\). Standard bounded-variable concentration and uniform index coverage take \(O((J_0+1)\log(2+J_0))\) passive records for constant joint success probability, with absolute constants.

Unwrap the estimated phases by taking the centered lift at \(j=0\), and thereafter the lift divided by \(2^j\) closest to the preceding estimate of \(1/p\). The correct candidate is within \(3/(16\cdot2^j)\) of that preceding estimate, whereas consecutive candidates are \(2^{-j}\) apart. The final error is at most \(1/(16n)\), enough for rounding the reciprocal to \(p\) because \(p^2\le n\). Verify the result by division. Neither the pad nor the frequency has to be disclosed by this passive interface.

This is a specific open acquisition at the quarter-time target. The work bound above requires committing all unit frequency sums before drawing \(C\). For the choice (2), its screen at \(A=b\) includes \(z=-1\) by height two and returns \(\gcd(n,-C-2b)=n\) on every pad. That result reveals no proper divisor, and full repair on every draw has no rare-event cost saving.

## Finite checks

A registered checker compared 168 path probabilities against direct enumeration and verified 42 exact transcript draws on seven small native inputs. A further \(199\cdot227\) input exercised a gcd repair at height 16. For a 239-bit semiprime three bare-input runs generated their fresh prime pads and cleared using public calculations. The unrestricted unit-sum pair required 524,272 gcds, the congruence-aligned neighboring frequencies required 98,292, and the repeated frequency required 262,136. All three matched native-factor grading on the original tickets. Two negative controls rejected unprotected rotations. An independent suite checked 1,152 signed words, 3,596 bounds on individual Fourier terms and 144 direct path comparisons. The two-independent-draw experiment in (1) was checked separately at 984 choices of multiplier and address. These experiments validate the calculations for their specified couplings.

The small tuned-unit receiver was checked separately against known native inputs. On seven small examples the grader verified 280 exact phase identities and all 41 tested hard-bit success probabilities exceeded three quarters. On the 239-bit fixture, thirteen of sixteen whole paths with shared noise recovered the cofactor, and a fresh-noise majority path recovered it. A separate passive decoder received only the index and sector of each sample. It recovered the least prime on three inputs, including the 239-bit input with 491,520 records in 240 dyadic arms, using two specified admissible prime pads per fixture. Known factors generated those records. Neither receiver experiment supplies them on an unfactored input.
