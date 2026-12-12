# Tilting the visible quadratic bank at a hidden semiprime crossover

A first-harmonic score on a quadratic bank can be normalized and sampled at two useful strengths without knowing the factors of the input. At high strength the sampler accepts a prescribed Jacobi-minus tag. At the crossover it draws a uniform tag, takes the normalized tilted law for that tag, and forgets the tag. A symmetric identity at precisely \(2+\sqrt n\) pays for the crossover. Both samplers return the complete bank of numerical evaluations and smoothed reports in polynomial expected bit time, including its zero fibers. The construction and the crossover identity arose in joint discussion with the authors of the first-harmonic reduction.

## The visible bank and its four components

Let \(n=pq\) with distinct odd primes, \(L=\lceil\log_2(2n)\rceil\), and \(h=24L\). Supply a unit tag \(g\) of Jacobi symbol \(-1\). Label its positive prime \(p\) and its negative prime \(q\) for the proof. The input algorithm needs neither prime. The shared parent \(U\) is initially a uniform unit. Each \(f_i(X)=X^2+a_iX+b_i\) initially has independent uniform coefficients. At each prime, the unit observation multiplies an evaluation by a uniform unit square if the evaluation is a unit and substitutes a fresh uniform unit if it is zero. The first and second targets, at \(U,U^2\), are \(1,g^{B_i}\), with fresh fair bits averaged in the likelihood before normalization. Post \(S_i=f_i(U)\) and \(Z_i=f_i(1)+E_i\bmod n\), where the independent errors have mass \(K(x)/n\) for \(K(x)=1+\cos(2\pi x/n)\). All coefficient and parent variables are integrated in this visible output. [Exact aligned-bank sampler](https://github.com/sashakolpakov/wimmelbilder/blob/6642dd2619daa8c0e73ca3bb785b67c2204cb0f8/research/2026-12-12-104324-338563Z-hourly-de7d5006a8e1/canonical-bins-of-an-aligned-quadratic-evaluation.md)

Write \(\delta_i=Z_i-S_i\), \(J_i(x)=1+\kappa_i\cos(2\pi x/n)\), \(\lambda_i=1+\kappa_i/2\), and \(A=\prod_{i=1}^h\lambda_i\) with \(0\le\kappa_i\le1\). The tilted law multiplies the visible probability by \(T=\prod_iJ_i(\delta_i)\) and divides by its mean. Our two choices of coefficients below are explicit rational or quadratic-algebraic numbers. Coin comparisons involving a cosine use certified dyadic enclosures and fresh uniform bits.

At the positive prime the shared parent equals one with probability
\[
 \alpha=\frac{(2-1/p)^h}{(2-1/p)^h+p-2},\qquad
 \beta=1-\alpha,\qquad \frac{\beta}{\alpha}\le n(5/3)^{-h}.
\]
At the negative prime the second likelihood averages to one, leaving a uniform unit parent independent of the positive-prime state. Denote by \(\mu_\ell\) the square of a uniform field element at \(\ell\). Let \(\nu_p\) give zero mass \(1/(2p-1)\) and each nonzero square mass \(4/(2p-1)\). These laws follow by weighting a uniform field value by \(1+\chi_p\) once or twice. In particular, when \(U=1\bmod p\), the \(S_i\) are independent with native law \(\nu_p\otimes\mu_q\). For \(U\ne1\bmod p\), their untilted native law is \(\mu_p\otimes\mu_q\).

Here are the unnormalized tilted weights, with the common original denominator \(q-1\) suppressed. The two column headings record the negative-prime parent.
\[
\begin{array}{c|cc}
 & U\ne1\bmod q & U=1\bmod q\\ \hline
 U=1\bmod p & \alpha(q-2) & \alpha A\\
 U\ne1\bmod p & \beta(q-2) & \beta C .
\end{array}                                                        \tag{1}
\]
In the left column the true \(f_i(1)\) are conditionally uniform at \(q\) given all the posted \(S_i\), both parents and the positive-side data. This follows from invertibility of the two evaluation sites \(1,U\) at \(q\) and the constant second likelihood there. Convolution with \(K\), whose only frequencies are \(0,\pm1\), then makes the \(\delta_i\) independently Haar modulo \(n\). Their tilted masses are \(J_i(x)/n\), independently of \(S\) within either left cell. In the upper right cell \(\delta_i=E_i\), with tilted masses \(K(x)J_i(x)/(n\lambda_i)\) independently of \(S\). Both kernels have constant-mean rejection samplers from uniform residues.

For completeness the lower right entry requires only one field sum once both primes have been exposed. At fixed \(u=U\bmod p\ne0,1\), let \(S,W\) be the positive-prime values at \(u,u^2\). These are independent with law \(\mu_p\). Interpolation gives
\[
 d_p=f_i(1)-S=(u-1)(u^2-1)+(S-W)/u,\qquad d_q=0 .
\]
Writing \(S=x^2,W=y^2\), the map \((x,y)\mapsto(x-y,x+y)\) is invertible. The distribution of the product of its coordinates is \(1/p\) times a unit point mass at zero plus \(1-1/p\) times Haar, since each nonzero element has \(p-1\) representations and zero has \(2p-1\). It follows that
\[
 c_{i,u}=1+\frac{\kappa_i}{2p}
   \cos\!\left(\frac{2\pi [q^{-1}(u-1)(u^2-1)]_p}{p}\right),\qquad
 C=\frac1{p-2}\sum_{u=2}^{p-1}\prod_i c_{i,u}\ \le A.              \tag{2}
\]
Here \(q^{-1}\) expresses the primitive \(n\)-character restricted to residues zero modulo \(q\). Within this cell, choose the common \(u\) with weights \(\prod_i c_{i,u}\). For each row propose its unweighted \(S,W\bmod p\) and \(S\bmod q\) and retain it with probability \((1+\kappa_i\cos(2\pi d/n)/2)/\lambda_i\), where \(d\) combines \(d_p\) and zero. Then draw \(\delta_i\) from a uniform proposal with acceptance \(K(\delta_i-d)J_i(\delta_i)/4\). The first rejection has acceptance at least \(1/3\), the second at least \(1/8\). This completes every cell in (1).

The upper-row \(S\) sampler uses one independent uniform-residue ticket per row. A prime dividing its ticket is proposed for a zero. Retain every proposal at \(q\), and thin each at \(p\) by \(p/(2p-1)\). Fill each nonzero component by the square of a fresh Haar unit. On tickets with unit gcd this needs only global squaring. Any proper gcd gives both primes. A ticket equal to zero permits trial division, charged at most \(h/n\) times \(O(\sqrt n)\) operations per bank. This yields the full upper-row \(S\) law without a prime list for a prescribed tag. With known factors, lower-left \(S\) costs only independent ordinary field squares.

Sampling a finite mixture on a branch where (2) is needed costs \(O(n\,\mathrm{poly}(h,L))\) expected bit operations. One may scan the \(p-2\) parents, approximate cumulative probabilities, and compare them to one fresh binary real. All factors in (2) lie between \(1-1/(2p)\) and \(1+1/(2p)\). The upper-row contribution to the total in (1) is at least one half for the stated \(h\). Products, rare-gate divisions by \(1/n\), and cumulative probability normalization require \(O(h+L)\) guard bits in addition to the requested absolute precision. With \(O(p)\) thresholds, an additional \(O(\log p)\) bits make the probability of an undecided uniform comparison decrease geometrically. Approximation can proceed with positive enclosures and known row weights. No comparison between two algebraic constants differing by an unknown amount is required.

## A prescribed tag at high strength

Take \(\kappa_i=1\) on \(r=5L\) rows and zero elsewhere. The tilted probability outside the upper right cell is at most
\[
       \frac{q-2}{\alpha A}+\frac{\beta C}{\alpha A}
       \le\frac{2n}{A}+n(5/3)^{-h}\le\frac1n.                       \tag{3}
\]
Indeed \(A=(3/2)^{5L}>4^L\ge4n^2\), and \((5/3)^2>2\). With probability \(1-1/n\) sample that cell directly using only the supplied tag and the zero tickets. On the remaining \(1/n\) gate trial-factor \(n\) and use the residual mixture obtained from the normalized (1) by subtracting \(1-1/n\) from the upper right entry and dividing all entries by \(1/n\). Equation (3) ensures nonnegativity. The rare field scan and factorization have polynomial expected cost after averaging over this gate. Thus the normalized tilted bank at a **fixed tag**, with no hidden labeling supplied, samples exactly in polynomial expected bit time. At the same strength its unnormalized mean to additive \(1/4\) recovers the negative prime. [First-harmonic scalar reduction](https://github.com/sashakolpakov/wimmelbilder/blob/a8f69f79ebb0ba8ab89e344285c4a8b97e099401/research/2026-12-12-105034-996249Z-hourly-985045e515a2/a-factor-from-a-product-of-first-harmonics-in-an-exact-sampler.md)

## A hidden tag at the crossover

Choose a Haar Jacobi-minus tag, normalize and tilt for each given tag, and average the resulting normalized laws. Output only \((S_i,Z_i)_{1\le i\le h}\). In particular, the tag distribution is fixed before taking this average. Tilting the joint prior on tags and visible data in one normalization would reweight tags by their different means.

Tune \(A=2+\sqrt n\) by taking the smallest \(r\) with \((3/2)^r\ge2+\sqrt n\), the first \(r-1\) coefficients one, and
\[
 \kappa_r=2\left(\frac{2+\sqrt n}{(3/2)^{r-1}}-1\right).
\]
All other coefficients vanish. Here \(r\le5L\), and the comparison for \(r\) can be made with integer arithmetic by squaring positive bounds. First restrict (1) to its **entire upper row** and normalize. Given an orientation, the resulting right-cell probability and its average over the two equally likely orientations are
\[
 \theta_q=\frac{A}{q-2+A},\qquad
 \frac{\theta_p+\theta_q}{2}=\frac{A}{2\sqrt n}.                    \tag{4}
\]
Indeed \(1/(p+\sqrt n)+1/(q+\sqrt n)=1/\sqrt n\). Both cells of the upper row have the same \(S\) law at a fixed orientation. Their tilted \(\delta_i\) laws depend only on the chosen cell and the known coefficients.

To simulate the averaged upper row, first draw all \(h\) independent zero tickets. If they are all units, generate \(h\) independent global unit squares for the \(S_i\), choose the right cell by (4), and generate its reports. On this path the ticket statuses have the same probability at both orientations. If any ticket is a nonunit, obtain the factors from a proper gcd or, in case of a zero ticket, by trial division as above. Choose the orientation with a fresh fair bit, choose its right cell with probability \(\theta_q\), and apply its zero-proposal thinning to the **already drawn** tickets. This preserves the correlations of the branch with the observed zero pattern. It also explains why replacing \(\theta_q\) by (4) after observing physical zeros would generally be incorrect.

Finally restore the full lower row. In the actual fixed-orientation tilted posterior its probability is
\[
 e_q=\frac{\beta(q-2+C)}
             {\alpha(q-2+A)+\beta(q-2+C)}
       \le \frac{\beta}{\alpha}\le 1/n .                              \tag{5}
\]
With probability \(1-1/n\) draw the averaged upper row by the preceding procedure. On the \(1/n\) gate factor \(n\), choose the orientation fairly and then choose its lower row with probability \(ne_q\), otherwise its upper row. Sample that row conditionally using (1) and (2). For each orientation the net mass of its lower row is \(e_q\). The net mass of its upper row is \(1-e_q\). Thus the averaged result is exact for every pair of distinct odd primes, with the same polynomial expected bit cost as (3). The critical right-cell mass of the averaged upper row is \(1/2+1/\sqrt n\), so neither column is a rare correction there.

Some tag information can be retained. Raising a unit to \(2^L\) kills the two-primary subgroup of each native unit group and is an automorphism on its odd part. For a Haar Jacobi-minus tag, \(g^{2^L}\) is therefore independent of its two possible sign orientations and uniform on the odd-order image. The visible conditional law depends on \(g\) only through those signs. One may append its exact numerical \(2^L\)-th power by powering a fresh independent uniform unit. On the promise \(p,q\equiv3\bmod4\), the unordered pair \(\{g,-g\}\) likewise has an orientation-independent law because negation exchanges orientations freely. One may append this pair from an independent Jacobi-minus draw. The original tag is correlated with the right-cell weight in (4); these operations retain its indicated projections. The next case retains the fixed tag under an additional gap promise.

## Keeping a prescribed tag on near-square inputs

At the same \(A=2+\sqrt n\), a certified gap bound \(0<|q-p|\le D\le\sqrt n/2\) suffices for an exact **fixed-tag** upper-row sampler of expected cost
\[
 \left(1+\frac{D^2}{n^{3/4}}\right)\mathrm{poly}(L).
                                                                         \tag{6}
\]
In particular \(D\le n^{3/8}\) gives polynomial expected work. Finitely many small moduli can be handled directly. Restoring the generic positive parent by its separate gate (5) gives the same bound for the entire visible bank.

Write \(P=\sqrt n\) and \(\theta_0=A/(2P)\). Since \(|q-P|\le D\), \(q\ge P/2\), and \(\lvert (A/(x+P))'\rvert\le1/P\) on \(x\ge P/2\), we have \(|\theta_q-\theta_0|\le D/P\). Both Bernoulli atoms of \(\theta_0\) exceed \(1/5\) for \(n\ge15\). Set \(\gamma=\min(1,5D/\lfloor P\rfloor)\) for an integral bound \(D\). With probability \(1-\gamma\) use the \(\theta_0\) coin. Only on the \(\gamma\) gate find a factor by the certified interval search below, identify \(q\) from the supplied tag and use the corrected coin \((\theta_q-(1-\gamma)\theta_0)/\gamma\). Both corrected atoms are nonnegative by the preceding bounds. Within the fixed upper row the branch coin is independent of \(S\), so its numerical \(S\) and reports use the earlier fixed-tag construction. The gap gate uses only \(\theta_q\) after the split. The field sum (2) is reserved for the independent \(1/n\) correction of (5).

The lesser prime lies in \([\lfloor P\rfloor-D,\lfloor P\rfloor]\) and is comparable to \(P\). On a dyadic band \([2^j,2^{j+1})\) intersecting this short interval, the archived divisor-listing theorem lists all divisors of \(n\) in an integer window of length \(2^{\lfloor j^2/L_n\rfloor}\) in polynomial bit time, where \(L_n\) is the bit length of \(n\). Since \(j=\log_2 P+O(1)\), this length is bounded below by a constant times \(P^{1/2}\). Thus finding the split costs \(O((1+D/P^{1/2})\mathrm{poly}(L))\) **when the gap gate is open**. Multiplying by \(\gamma=O(D/P)\) proves (6). An elementary version instead uses Fermat's search from \(\lceil P\rceil\) to \((p+q)/2\), a distance at most \(D^2/(8P)\) by the difference-of-squares identity. It gives expected polynomial work already for \(D\le P^{2/3}=n^{1/3}\). Both active searches can take much longer than their expected contribution. No gap-dependent search is run on the closed gap gate. [Divisor listing on short integer intervals](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/sharp-divisor-heat-sums-in-supplied-operand-residues.md#listing-the-marked-divisors-of-a-retained-product)

## A visible test for resampling procedures

The unused rows contain a test of which noise kernel was drawn. Put \(m=h-r\ge19L\), and let \(D\) be the visible event that the average of \(\cos(2\pi\delta_i/n)\) over those rows is at least \(1/3\). Under any unweighted bank with a fixed tag,
\[
 P(D)\le\frac1{q-1}+\exp(-m/18).
\]
This follows by charging all negative-prime coincidences and using Hoeffding's inequality on the remaining independent, mean-zero cosines of range two. On the upper right cell of either tilted law these cosines are independent with mean \(1/2\), giving \(P(D\mid\text{upper right})\ge1-\exp(-m/72)\). Equations (3)–(5) thus give \(P_T(D)\ge c>0\) at high strength for each tag and at the crossover for the hidden tag, with absolute \(c\). At the crossover, the untilted bound averages the two orientations, replacing \(1/(q-1)\) by \((1/(q-1)+1/(p-1))/2\).

Any selection or cloning procedure whose returned bank is one of its independent untilted proposals needs \(\Omega(q)\) expected proposals at high strength to produce the tilted law within sufficiently small constant TV. At the hidden-tag crossover the bound is \(\Omega(\min(p,q))\). Indeed the chance of seeing even one proposal in \(D\) is bounded by \(P(D)\) times the expected count, by conditioning on whether the next proposal is requested. The result permits scoring a proposal by every observable jointly and using adaptive stopping. Even a signed one-proposal weight \(w\) representing the entire tilted law satisfies \(\mathbb E_P w^2\ge P_T(D)^2/P(D)\) by Cauchy–Schwarz. The exact samplers above construct fresh conditional data; these bounds concern selection or a universal single-proposal importance weight. An analytic estimate for a particular scalar has a different cost model.

## Finite checks

The accompanying standard-library checker uses the four unordered pairs \((3,5),(3,11),(5,7),(7,11)\). At all 36 generic positive-prime parents it exhausts 2,836 monic coefficient pairs and verifies every entry of the shifted product histogram. In the 8,468 two-ticket configurations it checks all 128 joint zero-pattern and critical-branch entries in \(\mathbb Q(\sqrt n)\). The odd-part tag-image multiplicities agree exactly in the two orientations for all 56 Jacobi-minus units across the four moduli. Numerical checks of the trigonometric factors, tuning and four normalized branch masses over 24 profiles gave maximum absolute discrepancy \(8.9\cdot10^{-16}\) against a declared tolerance \(10^{-12}\). These small-modulus computations check the formulas; the rare-branch work bound follows from the explicit gates above.

A separate exact check of the near-square correction covers all 314 qualifying prime pairs below 200, 921 interval covers and 1,842 oriented Bernoulli decompositions, including 508 with a nontrivial gap gate. The small window check tests coverage by direct enumeration; its runtime does not test the lattice-algorithm bound.
