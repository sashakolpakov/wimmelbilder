# Fourier readings and Jacobi marks on eight factor-bearing sites

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) with distinct primes \(p,q>3\). The product of two signed divisor-relation projections has eight nonzero sites. A numerical sample from its squared amplitudes gives a proper divisor with certainty. We compute what can be sampled after the discrete Fourier transform of those *signed amplitudes*. Its physical frequency is always a unit. Its regular \(K\)-bin label admits an exact classical sampler in expected \((1+K/\sqrt n)\operatorname{polylog}n\) bit work. After seeing that label one may choose a fixed number of further affine interval tests on the same frequency: their joint law has a sampler to total variation \(\epsilon\) in expected \((1+K/\sqrt n)\operatorname{poly}_d(\epsilon^{-1},\log n)\) work at fixed depth \(d\). These bounds include the cost of searching for concealed frequencies.

On the original eight sites, a different observation reveals the local quadratic character of a supplied unit at one common hidden prime. A positive-Jacobi query decides quadratic residuosity on \(n\), while a bank with written square witnesses admits an exact public joint sampler. For any modulus with at least two distinct prime bases other than a squarefree semiprime, every live Fourier frequency of the field-margin projection product gives a proper gcd, after 2 and 3 have been stripped. These guarantees concern distinct physical measurements. Neither supplies a general fast algorithm for returning a numerical site of the original shell.

## The signed sites

Write \(f=\delta_0-\delta_1\), \(g=\delta_2-\delta_3\). The projection \(\Pi\) takes an array on \(\mathbb F_p\times\mathbb F_q\) to its part with zero row and column sums. For a zero-sum vector \(f\),
\[
 n(\Pi f)(x)=nf(x)-p\sum_{j\equiv x\ (p)}f(j)-q\sum_{j\equiv x\ (q)}f(j).
\]
In the product \((\Pi f)(x)(\Pi g)(x)\), each surviving site matches one \(a\in\{0,1\}\) at one prime and one \(b\in\{2,3\}\) at the other. Its raw amplitude is \((-1)^{a+b}/n\). The four pairs give eight distinct sites, with counting norm squared \(8/n^2\). Write \(v\) for either mixed square root of one modulo \(n\), put \(e=(1+v)/2\bmod n\), and set \(e_n(j)=\exp(2\pi i j/n)\). The eight unit-norm amplitudes \(\sigma/\sqrt8\) have labels
\[
 x=(1-e)a+eb\quad\text{or}\quad ea+(1-e)b
   =\frac{a+b\ \pm(b-a)v}{2},\qquad \sigma=(-1)^{a+b}.
\]
The final expression denotes the two alternatives, with modular division by two. Scanning gcds against the four anchors at any of these sites gives a proper factor. The endpoint tags \(a,b\) under counting probability are independent fair choices and independent of the orientation. [Original centered projections and the eight-site shell](https://github.com/sashakolpakov/wimmelbilder/blob/6ea1f025e370a5e8085e512fb04ebea3b1018ddc/research/2026-12-13-010530-070714Z-hourly-58d4136f402e/centered-shifts-with-only-factor-bearing-sites.md)

## The physical Fourier intensity

Write \(X=e_n(et)\), \(Y=e_n((1-e)t)\). For the frequency \(t\bmod n\), the two orientations contribute \((1-X)(1-Y)X^2\) and \((1-X)(1-Y)Y^2\). The exact physical probability therefore is
\[
             \mu(t)=\frac{|(1-X)(1-Y)(X^2+Y^2)|^2}{8n}.
\]
The factor \(X^2+Y^2\) never vanishes because \(n\) is odd. The first two factors vanish precisely when \(t\) is a nonunit, since \(e\) is zero on one component and one on the other. Thus the Fourier image has support exactly \((\mathbb Z/n)^\times\), whereas every original nonzero site supplies a proper gcd with a written anchor.

To obtain a public comparison from the signed amplitudes, write each site as \(A+Bv\). In the square of the Fourier sum retain all pairs with the *same* \(B\), including all eight diagonal terms. For \(B=1,-1\) the two positive terms in each group give \(e_n(t)+e_n(2t)\). For \(B=1/2,-1/2,3/2,-3/2\), each group is a single negative term of modulus one. If \(n\) has prime divisor 5, trial division already finds it; the displayed grouping itself is valid on the stated semiprimes. Consequently
\[
 \nu(t)=\frac{2|e_n(t)+e_n(2t)|^2+4}{8n}
       =\frac{1+\tfrac12\cos(2\pi t/n)}n.
\]
It is normalized and lies between \(1/(2n)\) and \(3/(2n)\). The full density satisfies \(n\mu(t)\le8\). The sign in the public cosine comes from the original endpoint marks.

The remaining unordered pairs have differences \(A+Bv\) with \(B\ne0\), where now \(A,B\) denote differences of the formal coordinates. Each \(2B\) is a nonzero integer of absolute value at most six. Check its gcd with \(n\); every failed unit test supplies a proper divisor. With a unit progression stride \(u\) and a written modulation \(k\) in the original frequency coordinate, every transformed mode \(h=u(A+Bv+k)\) satisfies
\[
              (h-u(A+k))^2=(uB)^2\pmod n .
\]
Both global roots \(u(A+k)\pm uB\) are public. Any other root gives a proper gcd with either of their differences, since \(2uB\) is a unit and \(n\) is a semiprime. The true mixed mode cannot equal either global root.

Tile a centered interval \([-D,D]\) by intervals of radius \(\sqrt n/32\). The univariate monic, full-modulus small-root theorem applied after each translation lists all roots on each tile in polynomial bit work in \(\log n\). For the radius take slack \(1/\lceil\log_2(2n)\rceil\) in the usual bound \(\tfrac12n^{1/2-\mathrm{slack}}\). This clears the requested interval of all mixed terms or gives a verified factor at cost \((1+D/\sqrt n)\operatorname{polylog}n\). No mixed root enters the test. [Cohn and Heninger, *Ideal forms of Coppersmith's theorem and Guruswami–Sudan list decoding*, Theorem 1.1](https://arxiv.org/abs/1008.1284)

## Sampling angular readings

After a clear, any omitted harmonic on that progression has normalized interval sum at most \(1/(2D)\) by geometric summation. There are at most 28 unordered pairs, each with signed coefficient magnitude \(1/4\) in the real cosine expansion of \(n\mu\). Thus for an interval \(I\) in the selected coordinate,
\[
                 |\mu(I)-\nu(I)|\le 7/(2D).
\]
For regular bins propose one by its Haar mass \(w\ge1/(2K)\). Accept with probability \(\mu(I)/(8w)\), with unconditional acceptance \(1/8\). One uniform ticket compared with the public sum has uncertainty \(O(1/(wD))\). Double \(D\) until the decision clears or a factor appears; on contact, the factors give the eight signed sites and the finite geometric sums for the *same* ticket. The probability of reaching each next scale times its window cost is \(O((1+K/\sqrt n)\operatorname{polylog}n)\), and there are \(O(\log n)\) scales. Outward-rounded real comparisons use independent binary tickets; their expected precision cost is polynomial in the written sizes. This proves the exact bin bound.

For prescribed intervals \(I\) of length \(H\), initially take \(D\ge28n/H\), clipped to the whole period. A clear gives \(\mu(I)\ge H/(4n)\); a full search gives a factor. With factors known, null intervals can be recognized by ordinary inclusion-exclusion for unit sites. At a unit frequency the first two factors in the literal intensity have absolute values at least \(4/p\) and \(4/q\) in some order. The last one has absolute value at least \(1/n\), by the distance of odd-order roots from a half turn. A nonempty positive interval thus has \(\mu(I)\gg n^{-5}\). Known-factor inversion of its conditional CDF uses the finite pair sums and polynomially many guard bits.

Here is how the estimate handles a second carrier chosen *after* seeing the bin. A positive trigonometric-polynomial weight \(W=\sum_kc_k e_n(kt)\le1\) on that bin requires one shifted window per written \(k\); the bound on the weighted numerator is \(7\sum_k|c_k|/(2D)\). Jointly propose the first bin by Haar length and the second bit fairly, using \(W\) or \(1-W\) as its probability. Accept with probability \(\mu({\bf1}_I W)/(8w)\), with the chosen bit's probability substituted for \(W\). This prices, for example, an exact cosine bit with a different carrier and phase on every first-bin branch.

For a hard affine cut \(v_0t\in J\bmod n\) on the proposed primary interval, write \(H=|I|\). For tolerance \(\beta\), test integers \(b\le B_0=\lceil16/\beta\rceil\) for a centered return \(\|bv_0\|_n\le D_0\), with \(D_0=\lceil(1+\log_2(2B_0))n/(H\beta)\rceil\). A proper gcd of a stride is already a split, and a zero stride gives a constant test. On a short return the cut inside \(I\) is an exactly known union of \(O(B_0+HD_0/n)\) APs: split the index modulo \(b\), then list the consecutive accepted run within each winding of the signed returning step. Otherwise each nonzero secondary harmonic of order \(<B_0\) averages on this interval with magnitude at most \(n/(2HD_0)\). The Haar fraction within \(\beta\) of the two cut endpoints is \(O(\beta)\): enlarge the two collars by \(\beta\), convolve with the positive discrete Fejér kernel of order \(B_0\), and use its tail bound \(O(1/(B_0\beta))<1/2\), constant coefficient \(O(\beta)\), and nonconstant coefficient sum \(O(\log B_0)\). Smoothing the hard bit with the Fejér kernel of order \(\min(n,\lceil8/\beta^2\rceil)\) now costs \(O(\beta)\) average error inside the primary interval. The trivial direct backend suffices when \(1/\beta\) is comparable with \(n\).

At fixed depth \(d\), intersect each proposed path's short AP lists by CRT, and multiply its dispersed positive Fourier polynomials. The number of pieces, number of terms and coefficient sums are \(\beta^{-O(d)}\operatorname{poly}_d(\log n)\). The leaf weights sum to one at each site. The density bound eight and a union bound over the binary tree convert the Haar errors to joint physical error \(O(2^d\beta)\), without conditioning prematurely on earlier bit choices. Propose one leaf uniformly, then compare its weighted interval mass with a retained ticket as above. The proposal acceptance is \(1/(8\cdot2^d)\); for a prescribed positive primary interval the initial lower bound costs only another constant factor on a clear. This proves the adaptive sampling invoice with \(\beta\) a sufficiently small multiple of \(\epsilon/2^d\).

The comparison \(\nu\) also provides a factor test on a promise of actual statistical excess. If the physical and public hard-transcript laws are \(\eta\) apart, choose the two smoothing errors to total at most \(\eta/2\). For a proposed first bin and uniform leaf the mean absolute difference of leaf masses divided by \(w\) is then at least \(\eta/2^d\), and the variable is at most eight. Taking \(D\) of order \(2^d K\) times the maximum piece-count and coefficient-sum product, divided by \(\eta\), makes this difference at most \(\eta/2^{d+1}\) on a clear. A random branch therefore finds a verified divisor with probability \(\Omega(\eta/2^d)\). All cost bounds remain quarter-scale for \(K\le\sqrt n\,\exp(O(Q_n))\) and inverse-quarter \(\epsilon,\eta\), where \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\). The proof uses the thresholding method for a cubic high digit; the signed site array, its grouped public baseline and the frequency quadratics here come from the literal shell. [Adaptive cubic angular readings](https://github.com/sashakolpakov/wimmelbilder/blob/b4f99e713fcd3c403d657405f2d12dece5db2654/research/2026-12-13-010651-538297Z-hourly-3bb43cfa1ba9/adaptive-angular-readings-from-the-upper-digit-of-a-cubic-spectrum.md)

## Fourier support at general odd composite moduli

Let \(n\) now have arbitrary prime-power structure, and remove 2 and 3 by trial division so that the four anchors are separated in every native field. The projection uses the one-coordinate margins on the *prime fields*, even when the modulus has repeated prime powers. For \(r\mid n\) prime, let \(f_r(x)={\bf1}_{x=0\bmod r}-{\bf1}_{x=1\bmod r}\); define \(g_r\) at 2 and 3 in the same way. The field-margin projection of these centered marks gives \(n\Pi f(x)=nf(x)-\sum_r r f_r(x)\). At any written anchor the other mark and all its margins vanish; also \(f_r g_r=0\). Hence on every site,
\[
 n^2(\Pi f)(x)(\Pi g)(x)=\sum_{r<s}rs\,[f_r(x)g_s(x)+f_s(x)g_r(x)] .
\]
Different unordered pairs are orthogonal under the counting inner product: a field appearing in just one of the pairs carries a mean-zero local factor. For \(m=rs\) the summand on the right is \(m\) times the eight-site signed array modulo \(m\), lifted periodically to modulus \(n\). Its squared norm before division by \(n^4\) is \(8nm\). The squared norm of the original product is therefore \(8E_2/n^3\), where \(E_2=\sum_{r<s}rs\). It vanishes on a one-prime-base input.

The Fourier transform of a periodic lift from \(m\) vanishes outside the multiples of \(n/m\). Within that subgroup the normalized law is the semiprime law \(\mu_m(h)\) already computed, supported exactly at its units. Thus different prime pairs have disjoint spectral supports, since every frequency from the pair \(\{r,s\}\) satisfies
\[
              t=(n/(rs))h,\qquad \gcd(h,rs)=1,\qquad \gcd(t,n)=n/(rs).
\]
For two or more prime bases the full physical Fourier law is exactly the mixture selecting \(\{r,s\}\) with probability \(rs/E_2\) and returning \((n/(rs))h\) for \(h\sim\mu_{rs}\). Whenever \(n\) is not itself squarefree with exactly two prime divisors, **every live frequency gives a proper divisor by one gcd**. This is a factor readout from a supplied physical frequency. Forming its prime-pair mixture from the bare input requires an additional acquisition step; the earlier semiprime coarse-bin invoice is not asserted for that mixture.

## Which Jacobi marks reveal the orientation

These observations are on an original site \(x\) drawn with probability \(1/8\) from the signed shell's squared amplitudes. The public cubic
\[
 E(x)=x(x-1)(7-2x)/6
\]
has values 0 at 0 and 1, and 1 at 2 and 3. Thus it equals one at the prime \(r_B\) on which \(x\) has tag \(b\), and zero at the other prime. For every unit \(t\bmod n\) the sign
\[
              J_t=\left(\frac{1+(t-1)E(x)}n\right)
                  =\left(\frac{t}{r_B}\right)
\]
uses the same uniformly chosen \(r_B\) on the entire physical record. If \((t/n)=+1\), the sign is deterministic and positive exactly when \(t\) is a quadratic residue modulo \(n\). If \((t/n)=-1\), it is fair. This gives an exact quadratic-residuosity decision from the former sign; no equivalence between that decision problem and factoring is needed. [Goldwasser and Micali, *Probabilistic encryption*](https://doi.org/10.1016/0022-0000(84)90070-9)

Conversely, a decision oracle for quadratic residuosity of units with positive Jacobi symbol suffices to generate the whole joint word, even for successive queries chosen from prior answers. Positive-Jacobi tags use the oracle directly. Retain the first negative-Jacobi tag \(g\) and one independent fair orientation sign \(Z\). For any further negative tag \(t\), the ratio \(t/g\) has positive Jacobi symbol; multiply \(Z\) by its common local sign, determined by the oracle. Prior positive answers and the two endpoint tags do not bias the choice of \(r_B\). In particular the public family \(t_i=g^{e_i}s_i^2\), with unit witnesses \(s_i\) and a common negative-Jacobi \(g\), has the factor-independent, exact joint law \(J_{t_i}=Z^{e_i}\).

More generally let a supplied ring circuit \(H\), with public constants, addition, subtraction and multiplication, request the raw Jacobi mark of \(H(x)\). Sample and retain the public endpoint tags \(a,b\); compute \(A=H(a)\), \(B=H(b)\bmod n\). A proper gcd of either value gives both factors. A global zero at either endpoint gives raw sign zero. For units,
\[
              \left(\frac{H(x)}n\right)
                =\left(\frac{A}n\right)\left(\frac{B/A}{r_B}\right).
\]
The preceding oracle procedure applies path by path. On discovering a factor after disclosing a negative sign, choose the unique prime consistent with its retained orientation; with no previous negative ratio, select the component fairly. Fair filling of any zero, if requested, uses a fresh independent coin. This describes adaptive words of arithmetic-circuit signs and tags. The numerical site \(x\) itself, and paired canonical parities of \(2E(x)-1\) that reconstruct its mixed root, carry more information than the certified squareclass words.

## Independent numerical checks

A native implementation of the two margin projections recovered the 40 signed sites across \(n=35,77,143,221,437\). All 913 Fourier addresses agreed with the product formula and the positive grouped baseline agreed with its direct grouped sum. Across 30 chosen stride/bin settings the admissible cleared interval bounds held; six settings found the small divisor five. A 150-bit input \((2^{61}-1)(2^{89}-1)\) tested all 11 distinct formal quadratic pairs at radius \(2^{20}\). At stride one all tests cleared. A separately planted public stride put \(2^{19}+1\) at a mixed frequency and returned both factors. The two searches used 22 dimension-four integer-lattice shortness certificates. The search received only the modulus, stride and window, with the known primes used for planting and grading.

At \(n=1009\cdot1013\) the retained-ticket implementation proposed a Haar primary bin and a fair secondary sign, using carrier \(i^2+13i+17\) and phase \(2\pi(3i+2)/n\) chosen by the proposed bin \(i\). It returned 24 labels at each of \(K=5,23\). All 817 proposal decisions matched a separate full-shell evaluation on the same tickets, including 796 window clearances and 21 factor repairs. This small end-to-end stream screened the congruences directly; the 150-bit fixtures separately graded the certified lattice path. The hard-cut smoothing tests and their public controls are in the earlier cubic study.

On the five small moduli all 6,336 site/unit pairs gave the predicted Jacobi signs, including 396 positive-symbol unit classifications across the moduli and 120 entries in separately certified squareclass banks. The adaptive circuit test used seven small polynomial circuits, all endpoint tags, both hidden orientations and seven initial selector states. It matched the distribution of all 280 paths and 840 circuit evaluations, including zero endpoints and proper-gcd exits. Known-prime local evaluations supplied reference answers. The simulated decision oracle operated by a public precomputed table of squared units on these small inputs. None of these finite runs supplies an unrestricted residuosity decision or a numerical sample of the original eight sites on new unfactored inputs.

The additional field-margin test covered \(n=25,49,77,175,245,539,385,1001,5005\). It checked every signed site, every Fourier address and the exact integer norm identity. Both one-base products vanished. On the six non-semiprime inputs with at least two bases, all 848 live Fourier addresses had the predicted proper gcd. At \(n=385\) the 124 addresses had gcds 5, 7 and 11 with counts 60, 40 and 24, respectively. At \(n=175\) all 24 live addresses had gcd 5.
