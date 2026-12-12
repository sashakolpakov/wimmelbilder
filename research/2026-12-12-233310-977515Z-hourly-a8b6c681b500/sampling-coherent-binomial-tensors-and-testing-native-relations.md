# Searching for elliptic relations with a bank of tensor modes

Alexander Kolpakov — Thanksgiving 2026

A tensor of translated points on an elliptic curve gives a distribution on integer combinations of those points. We give an exact sampler for independent binary binomial counts weighted by the squared modulus of a finite sum of characters. The expected bit cost depends polynomially on the logarithm of the reciprocal normalizing constant. When the characters can be distinguished on the count box by a specified interpolation test, that logarithm has a polynomial bound in the written input. One additional sampling law tests the entire span. If any choice of coefficients places mass \(\eta\) on relations distinguishing two primes of the input, the same public sampler finds a factor with probability at least \(\eta/(2k)\) per draw, where \(k\) is the number of listed modes. The arithmetic question for a general input is which publicly chosen span contains such a distribution.

## The arithmetic event

Let \(n=pq\) with distinct odd primes, and let \(E\) be a smooth elliptic curve over \(\mathbb Z/n\) with given points \(P_0,P_1,\ldots,P_s\). Its two reductions define relation lattices
\[
 \mathcal R_r=\{(b_0,\ldots,b_s)\in\mathbb Z^{s+1}:
                   \textstyle\sum_i[b_i]P_i=O\text{ over }\mathbb F_r\},
 \qquad r=p,q.
\]
Equivalently the degree-zero divisor \(\sum b_i([P_i]-[O])\) is principal in that reduction. The factoring event in this paper is \((1,K_1,\ldots,K_s)\in\mathcal R_p\triangle\mathcal R_q\). Its public test uses scalar multiplication and addition, checking denominators and exceptional chart conditions with gcds. A differing zero test during the calculation supplies a factor. If all earlier choices agree at both primes, the last infinity test differs. Branches in both fields with the same exceptional case use the corresponding group formula, including doubling and the identity. Thus on every vector in the event the public test succeeds. A factor encountered earlier on other vectors is also valid. Integer coefficients use their binary representations. The identification with the degree-zero Picard group is the classical group law on a genus-one curve. [Silverman, *The Arithmetic of Elliptic Curves*, Chapter III](https://doi.org/10.1007/978-0-387-09494-6).

A switch choosing the translate \(P_i\) or the origin, repeated \(m_i\) times with independent probability \(\rho_i\), has count \(K_i\sim{\rm Bin}(m_i,\rho_i)\). The integer vector describes the modes that survive after adding the chosen translates. A coherent weight changes the relative amplitudes of entire count vectors. Throughout let \(m_i\ge1\) be binary integers, \(0<\rho_i<1\) rational, \(e(t)=\exp(2\pi i t)\), and let
\[
 v_j(x)=\prod_{i=1}^s e(\theta_{ji}x_i),\qquad
 f(x)=c^*v(x),\qquad Z=\mathbb E|f(K)|^2 .
\]
The turns \(\theta_{ji}\) and the real and imaginary parts of \(c_j\) are rational. Scale \(c\) by a common rational bound so that \(\sum_j|c_j|\le1\). The base expectation is over independent counts. Input size includes the list of \(k\) rows and all bit lengths, even when \(m_i\) is much larger than the list.

## Sampling a finite character sum

**Theorem 1.** For \(Z>0\) an exact draw from \(\Pr(K=x)|f(x)|^2/Z\) has expected bit cost polynomial in the input size and \(1+\log(1/Z)\). More generally the construction accepts any given real weight \(h(x)\in[0,1]\) represented as a finite sum of product characters, with coefficients computable to \(b\) absolute bits in time polynomial in the input and \(b\). The cost also includes the term count, coefficient guard bits, and the precision cost of the coefficient supplier. In this formulation \(Z=\mathbb Eh\).

For a fixed prefix, write \(g(u)\) for the conditional expected weight with the next count set to \(u\) and the suffix still random. Each character in the suffix contributes a product of factors
\[
 (1-\rho_i+\rho_i e(\gamma_i))^{m_i}.
\]
Consequently \(g(u)\) is a finite linear combination of \(e(\gamma u)\), with at most \(k^2\) terms in the original squared-amplitude problem. The prefix mean \(t=\sum_{u=0}^m w(u)g(u)\), where \(w\) is the next binomial mass, has the same complete characteristic-function evaluation. Every prefix reached under the desired law has \(t>0\). Compute a positive dyadic \(\lambda\le t\) within a factor of eight of \(t\) by refining absolute approximations and stopping when their lower and upper endpoints have ratio at most two, then rounding the lower endpoint down to a power of two. The arithmetic uses \(O(1+\log(1/t))\) guard bits in addition to input and summation guards.

We need a short upper bound for \(w\) that can be summed against \(g\). Choose the least positive integer \(H\) with \(2^{1-H}\le\lambda/(m+1)\). For every \(0\le j\le H\) form an integer interval \(I_j\) with
\[
 \{w\ge2^{-j}\}\subset I_j\subset\{w\ge2^{-j-1}\}.
\]
Empty intervals are permitted. Split the support at a mode \(\lfloor(m+1)\rho\rfloor\). On each side search outwards for the cut at \(j+1/2\) in \(-\log_2 w\), using estimates accurate to \(1/8\) and ordered binary search. Every position of true value \(\le j\) passes and every position of true value \(\ge j+1\) fails. Monotonicity of the true log mass ensures the returned cut lies between the two prescribed sets even when the estimates fluctuate inside the uncertainty interval. A rejected mode can give an empty interval. Define
\[
 s(u)=2^{1-H}+\sum_{j=0}^{H}2^{1-j}\mathbf1_{I_j}(u).
\]
Then \(w(u)\le s(u)\le8w(u)+\lambda/(m+1)\). For the lower bound use \(j=\lceil-\log_2 w(u)\rceil\) if \(j\le H\) and otherwise use the constant term. For the upper bound sum the geometric series over all \(j\) with \(2^{-j}\le2w(u)\). The interval complement and all the endpoints have short descriptions.

Stirling's formula evaluates log factorials here in bit time polynomial in \(\log(m+1)\) and the desired absolute precision. For example, to evaluate \(\log l!\) to \(b\) bits use a direct product at \(l=O(b+1)\). Otherwise take \(O(b+1)\) terms with \(l\) greater than a fixed sufficiently large multiple of the number of terms. The first omitted term bounds the remainder on the positive real axis and is exponentially small in that number. The usual Bernoulli number bound follows from their zeta-value formula. The differences of log factorials and the terms \(m\log\rho\) use \(O(\log(m+1))\) extra guard bits, plus the bit lengths of the data. This procedure also evaluates \(w(u)/s(u)\) finely, since \(s(u)\ge2^{1-H}\). [NIST DLMF, §5.11(i–ii)](https://dlmf.nist.gov/5.11), [§24.8](https://dlmf.nist.gov/24.8).

Define \(S=\sum s(u)g(u)\). Positivity and \(g\le1\) give \(t\le S\le9t\). Draw a proposal with probabilities \(s(u)g(u)/S\), and accept it with probability \(w(u)/s(u)\). The result conditional on acceptance has exactly the desired law and the average number of trials is at most nine. To draw the proposal, each cumulative sum is a sum over the listed intervals clipped at a queried integer. Its character values are finite geometric sums. Compute simultaneously \(z^a\) and \(\sum_{j<a}z^j\) by binary doubling and concatenation. This works at \(z=1\) and for nearly equal phases. The intermediate magnitudes are at most \(m+1\); with \(O(\log(m+1))\) operations per power, \(O((\log(m+1))^2)\) additional bits suffice by error propagation. Complete binomial factors use binary powers of disk-bounded bases. Evaluating the elementary phases and their products to a prescribed absolute tolerance has polynomial bit cost. Coefficient errors are summed with the magnitudes of the terms. Division by \(S\) uses \(S\ge t\).

For exact discrete simulation, compare a uniform binary fraction with the computed cumulative fractions by interval refinement. At absolute precision \(b\), the chance it is within \(O(2^{-b})\) of any of the at most \(m+2\) endpoints is \(O((m+2)2^{-b})\). Binary search with that same fraction therefore takes polynomial expected bit work; zero-mass sites have zero chance of selection. The independent acceptance coin uses the same refinement principle with one endpoint. Given a prefix the work is polynomial in the input and \(1+\log(1/t)\). Under the target law the prefix probability is its base probability times \(t/Z\). It follows at each depth that
\[
 \Pr_{\rm target}(0<t<Z\,2^{-h})\le 2^{-h},\qquad h\ge0.
\]
All fixed polynomial moments of the precision cost are thus bounded in terms of the initial \(Z\), uniformly over suffix degeneracy. Summing over the coordinates proves the theorem.

## Quantitative independence on the count box

Here is a sufficient public test for a lower bound on the Gram matrix \(G=\mathbb E[vv^*]\). Merge repeated full rows. For each row \(j\), assign every rival \(l\ne j\) to an axis \(i_l\) where \(e(\theta_{ji_l})\ne e(\theta_{li_l})\), using at most \(m_i\) rivals on axis \(i\). These assignments, one per row, can be found by capacitated bipartite matching, with capacities capped at \(k-1\). A single axis with \(m_i\ge k-1\) and all its phases distinct is one example.

For a fixed assignment put \(d_i=\#\{l:i_l=i\}\), \(z_{li}=e(\theta_{li})\), and use the interpolation polynomial
\[
 P_j(T)=\prod_{l\ne j}\frac{T_{i_l}-z_{li_l}}{z_{ji_l}-z_{li_l}}.
\]
Its coefficient \(\ell^1\) norm is bounded by \(B=\prod_{l\ne j}2/|z_{ji_l}-z_{li_l}|\). If all rational turn denominators are at most \(2^h\), distinct turns differ modulo one by distance at least \(2^{-2h}\), hence \(B\le2^{(2h+1)(k-1)}\). Take \(a_i=\min(\lfloor(m_i+1)\rho_i\rfloor,m_i-d_i)\). Applying the coefficients of \(P_j\) to \(f(a+\alpha)\) over its monomials isolates \(\overline c_j v_j(a)\). One such point has \(|f|\ge |c_j|/B\). Each coordinate of the box lies within \(d_i\) of the mode, and one step outward in either direction retains at least the fraction \(\min(\rho_i,1-\rho_i)/(m_i+1)\) of the previous mass. A public lower bound for \(\Pr(K=a+\alpha)\) is
\[
 W_j=\prod_i \frac1{m_i+1}
       \left(\frac{\min(\rho_i,1-\rho_i)}{m_i+1}\right)^{d_i}.
\]
Thus for arbitrary \(c\), choosing \(j\) with \(|c_j|\ge\|c\|_2/\sqrt{k}\) proves
\[
 \lambda_{\min}(G)\ \ge\ 
 \frac{\min_j W_j}{k\,2^{2(2h+1)(k-1)}} .                 \tag{1}
\]
All exponents in this bound have polynomial bit cost including writing its logarithm to unit accuracy. This certificate is sufficient; alternative certified lower bounds on the nonzero spectrum can be used.

## Searching the whole span

**Theorem 2.** Suppose a dyadic \(\delta\in(0,1]\) bounds the smallest positive eigenvalue of \(G\) from below, in the sense that \(\delta\le\lambda_{\min}^+(G)\). Use the public nonnegative weight
\[
 L(x)=v(x)^*(G+\delta I)^{-1}v(x).
\]
For every event \(B\) and every nonzero normalized law obtained from the supplied span,
\[
 \Pr_L(B)\ \ge\ \frac{\Pr_f(B)}{2\,\operatorname{rank}(G)} .           \tag{2}
\]
Indeed \(v(x)\) belongs to the range of \(G\) at every base site of positive mass. Project \(c\) to that range. Cauchy–Schwarz with \(G+\delta I\) gives \(|c^*v(x)|^2\le 2(c^*Gc)L(x)\). Also \(\mathbb EL=\sum_{\lambda>0}\lambda/(\lambda+\delta)\le\operatorname{rank}(G)\), proving (2). Without singularity one may obtain \(\delta\) by rounding down (1).

The law in (2) is acquired by Theorem 1. The matrix entries of \(G\) are complete binomial characteristic functions, \(\|v(x)\|^2=k\), and \(L\le k/\delta\). After rescaling by \(\delta/k\), its mean is at least \(\delta/(2k)\). The entries of the inverse can be evaluated by certified finite-precision linear algebra since the ridge matrix has spectral lower bound \(\delta\) and norm at most \(k+1\). For instance a sufficiently accurate dyadic Hermitian approximation has lower bound \(\delta/2\); exact rational elimination followed by the inverse perturbation identity bounds the propagated error by \(2\|\Delta G\|/\delta^2\). Express \(L\) with the same \(k^2\) difference characters used above. This specifies an exact sampler and charges logarithmic precision in \(1/\delta\).

Apply (2) to the elliptic factoring event. If \(T\) independent draws find no factor, the probability of that outcome under the hypothesis \(\sup_c\Pr_f(B)\ge\eta\) is at most \(\exp[-T\eta/(2k)]\). This gives a reproducible randomized test of a proposed frequency bank without guessing coefficients or receiving the primes. On the same hypothesis a verified factor takes at most \(2k/\eta\) expected draws. If the descriptions, \(\log(1/\delta)\), and \(1/\eta\) have \(L_n[1/4,O(1)]\) size or cost, the entire conditional test stays within that bound. Choosing frequencies with this guaranteed visibility for every input remains open.

## Two independent draws for a coupled event

Sometimes one can test a Cartesian product of two lists in a batch. Suppose \(x,y\) are independent base records and \(f(x,y)=a(x)^*u(y)\), where \(a\) has \(k\) entries of modulus one and \(\|u(y)\|_2\le1\). Entries are written characters with coefficients as above, and \(Z=\mathbb E|f|^2>0\). Let \(G_a=\mathbb Eaa^*\) and choose a positive dyadic \(\delta\le\min(1,Z)\) within a fixed factor of \(\min(1,Z)\) by the complete Gram calculation. Put
\[
 L_a(x)=a(x)^*(G_a+\delta I)^{-1}a(x),\quad
 M_u(y)=u(y)^*(G_a+\delta I)u(y).
\]
Pointwise \(|f|^2\le L_a M_u\), \(\mathbb E L_a\le k\), and \(\mathbb E M_u=Z+\delta\mathbb E\|u\|^2\le2Z\). Every event of mass \(\eta\) under the normalized coupled law consequently has mass at least \(\eta/(2k)\) under the independent draws with respective weights \(L_a,M_u\). Both weights are computable character sums and have public upper bounds \(k/\delta,k+1\). Their unscaled means are at least \(k/(k+\delta)\) and \(Z\), respectively, so the sampler's expected precision is paid. This comparison alone asserts a single-pair success probability. Pairwise reuse of samples in a faster search must account for dependence between pairs sharing an endpoint.

## What a complete set of quotient modes tests

Suppose the frequencies are all the characters of a written finite abelian quotient, evaluated at a label \(\ell(x)\) of the count vector. They span every function of that label by finite Fourier inversion. The optimal coherent probability of \(B\) is exactly \(\max_b\Pr(B\mid\ell=b)\) over occupied labels. For the unregularized Gram inverse on its range, the normalized leverage law gives each occupied label equal weight and keeps the original conditional law inside. To see this, use the indicator functions as a basis on the occupied classes. The Gram there is diagonal with entries \(\Pr(\ell=b)\). Thus the public test can visit rare quotient classes without access to the factors, but only the behavior *within* a class determines its factor rate.

We tested the four parity characters of two counts on \(E:y^2=x^3-x+1\) with \(P_1=(0,1)\), \(P_2=(1,1)\), \(P_0=O\), \(m_1=12,\ m_2=10,\ \rho_1=2^{-20},\ \rho_2=1/4\). Use all products of two distinct primes in \([11,47]\) that are coprime to \(16\cdot23\), the absolute discriminant. For each input and each of the 143 count vectors, perform ordinary binary scalar multiplication and affine addition modulo the composite. On equal abscissae test whether the ordinates are negatives before using doubling. Test zero conditions by gcd before every division. Grade the terminal identities separately in the two prime fields. Accumulate exact rational binomial masses in each parity class. The public tests returned proper factors on 1,096 of 6,435 words, including all 324 asymmetric terminal identities. Forty-two of the 45 inputs admitted at least one such terminal identity. Some other words found a factor in an intermediate chart.

For the terminal event the largest improvement of the equally weighted parity classes over the original law came at \(n=1247\). The probability increased from \(2.695\cdot10^{-53}\) to \(1.179\cdot10^{-48}\), while the optimum over all four-mode amplitudes was \(4.714\cdot10^{-48}\). These rounded values come from exact fractions. The within-class probability quantifies the remaining difficulty even in the example with the largest relative gain.

## Numerical protocols for the sampler

An independent check compared each conditional distribution in Theorem 1 to exhaustive enumeration using rational arithmetic in \(\mathbb Q(i)\). The following six panels specify the data. In the list, tuples of nodes are given per axis, and amplitudes are written in the convention \(f=\sum c'_j v_j\).

* For counts \((7,5)\), probabilities \((1/8,3/4)\), use nodes \((1,1,-1,-1)\), \((1,i,1,i)\) and amplitudes \((1,1,-1,-1)/4\).
* For counts \((6,4)\), probabilities \((1/7,3/4)\), use nodes \((1,z,z^2)\), \((1,-i,-1)\), \(z=(24+i)/(24-i)\), and amplitudes \((1,-2,1)/4\). A single-axis variant uses count 9, probability \(1/101\) and \(z=(129+i)/(129-i)\). The non-torsion Gaussian-rational nodes check the geometric-sum arithmetic with exactly representable near-collisions.
* For counts \((4,3,2)\), probabilities \((1/2,1,0)\), use nodes \((1,1,-1,1)\), \((i,i,1,-i)\), \((1,-1,i,1)\), and amplitudes \((1,-1,1,-i)/4\). Two boundary controls use identical nodes \((i,i)\) and opposite half amplitudes at count 2, or count 0 and amplitudes \((1,1)/4\). The deterministic axes in these controls can also be substituted directly.

Use both exact superlevel sets \(\{w\ge2^{-j}\}\) and the largest permitted enlargements \(\{w\ge2^{-j-1}\}\). For each positive prefix evaluate \(S\), every cumulative endpoint and the unnormalized accepted masses, normalize, and multiply the resulting conditionals along paths. The check covered 68 positive and 24 zero prefixes, 294 cumulative cutoffs and 308 full-word comparisons. A separate 104-bit interval endpoint tested binary geometric sums at all four fourth roots of unity, including empty intervals.

A separate rational-matrix check used constant, rank-one, nearly singular, and three-dimensional complex banks, with a null control. It computed both independent-arm laws and checked all 29 product cells, including an example of total coherent weight \(1/3940649673949184\). For 34 subsets of the finite supports it compared the weighted event matrix with \(2\mathbb E[L\mathbf1_B]G\), testing positive semidefiniteness of their difference by all principal minors (162 in total). This verifies the coefficient-uniform comparison across each tested span. The analytical results above supply the bounds for larger inputs.

For reproducibility the two-arm matrix panels are given here as lists of row vectors. In each pair of lists the weights follow the row order. These controls use the matrix inequalities for general finite vectors, which follow from the same Cauchy–Schwarz argument.

1. Use the single left row \((1)\) and two identical right rows \((1)\) with weights \(8/9,1/9\).
2. Use the left rows \((1,i)/2,(i,-1)/2,(0,0)\) with weights \(1/4,1/4,1/2\), and the right rows \((1,i)/2,(1,-i)/2,(0,0)\) uniformly.
3. Use left rows \((1/2,1/2),(1/2,1/2+2^{-24}),(i/2,i/2)\) with weights \(3/7,2/7,2/7\), and right rows \((1,-1)/2,(i,-i)/2\) with weights \(1/101,100/101\).
4. Use uniform left rows \((1/2,i/4,0),(i/2,1/3,1/4),(0,1/2,i/3),(1/3,0,-i/4)\) and right rows \((1/3,-i/2,1/3),(i/4,0,1/2),(1/3,i/5,-i/2)\) with weights \(1/2,1/3,1/6\). The null control has single rows \((1,0)\) and \((0,i)\).

For the independent-arm check use the largest power of two at most \(Z\), capped at one. For the all-coefficient test use the largest such power at most \(e_r(G)/\operatorname{tr}(G)^{r-1}\), where \(r\) is the rank and \(e_r(G)\) is the sum of the order-\(r\) principal minors. This ratio bounds the smallest positive eigenvalue from below.
