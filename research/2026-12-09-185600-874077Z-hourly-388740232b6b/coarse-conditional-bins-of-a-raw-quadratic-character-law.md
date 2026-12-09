# Coarse conditional bins of a raw quadratic-character law

Let \(n\ge3\) be odd and squarefree, let \(L=\lceil\log_2(2n)\rceil\), and suppose the count \(r=\omega(n)\) is supplied. For \(Y\in\mathbb Z/n\) consider the probability mass function
\[
 \mu(y)=\frac1n\prod_{p\mid n}\left(1+\frac{\chi_p(y)}2\right),
 \qquad \chi_p(0)=0 .
\]
This is the full scalar law for coincident reference lines and a split nondegenerate binary quadratic normalized by its unit value on the reference. It includes residues having any pattern of zero components. Fix a written unit \(a\), an offset \(b\), and \(X=[aY+b]_n\). [Local quadratic value law](binary-quadratic-values-on-a-critical-projective-line.md#the-local-value-law)

For any cyclic interval \(I\) there is a real random score of mean \(\Pr(X\in I)-|I|/n\), bounded in absolute value by \(9L/(8\sqrt n)\). Generating its discrete parameters takes polynomial expected bit work. Given those parameters the score is computable to \(s\) absolute bits in \(\operatorname{poly}(L+s)\) work after reducing \(a,b\) modulo \(n\). As a consequence, on any prescribed window one can sample the exact conditional bin of \(X\) in polynomial expected time whenever every bin contains at least \((9/4)L\sqrt n\) positions. The input can specify a binary number of bins by equally spaced cuts. Both bounds hold for growing \(r\).

## Two independent samples of sparse prime marks

We need two lists of independent marks on the unknown primes of \(n\). The first includes \(p\) with probability \(2/(\sqrt p+2)\). The second includes each \(p\ge5\) with probability \(2/\sqrt p\). Both lists have polynomial expected bit cost. Here is a direct implementation of the prime-interval occupancy method. [Independent marks from interval occupancy](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#identifying-every-occupied-site)

For a band \((P,2P]\), \(P=2^j<n\), open an independent gate of probability \(R=\min(1,2L\,2^{-\lfloor j/2\rfloor})\). On closure the band is empty. On opening list the divisors of \(n\) that are primes in the band. The following deterministic search through \(T=\min(2P,n)\) costs \(O(\sqrt T\,\operatorname{poly}(L))\). Put \(h=\lceil\sqrt T\rceil\). Form \(\prod_{i=1}^h(x+i)\bmod n\) and use fast multipoint evaluation at successive multiples of \(h\) for the full length-\(h\) blocks through \(T\). Fast multiplication and monic polynomial remainders over \(\mathbb Z/n\) suffice. A partial last block costs \(O(h)\) modular products. Inspect block products in increasing order against the current cofactor by gcd. Scan the integers of a block individually only on a nontrivial gcd, removing every newly found prime. An integer meeting the remaining cofactor for the first time at a prime divisor must itself be that prime, since each smaller integer has already been checked or excluded. Each scanned block removes at least one prime, giving at most \(L\) such scans.

Given the band list and its local probabilities \(c_p\), compute \(Q=1-\prod(1-c_p)\). The union bound gives \(Q\le R\). Activate on an opening with probability \(Q/R\). On activation draw the first mark in increasing order with weights \(c_p\prod_{p'<p}(1-c_{p'})/Q\) over the eligible band primes, and draw subsequent marks independently. Empty lists require no comparison. These steps give exactly the independent marks in the band. On a nonempty eligible list \(Q\gg1/\sqrt n\), so normalizing first-mark probabilities requires only \(O(L+\log L)\) guard bits. Exact real coins and categorical choices use an independent uniform bit tape against successively refined bounds. The uncertainty probability at precision \(s\) is \(O(L2^{-s})\) even for a categorical comparison. Finally \(R\sqrt{2P}=O(L)\) in every band, so summing the expected searches over all bands proves the claimed cost.

Let \(g\) be the product from the first list and \(J\) the size of the independently drawn second list. Write
\[
 Z=\prod_{p\mid n}(1+2/\sqrt p),\qquad
 \widehat Z=2^J
 \begin{cases}
 1+2/\sqrt3,&3\mid n,\\
 1,&3\nmid n.
 \end{cases}
\]
Then \(\Pr(g=d)=2^{\omega(d)}/(\sqrt d\,Z)\) for \(d\mid n\), and \(\mathbb E\widehat Z=Z\). On every outcome \(2^{-r}\widehat Z\le9/8\). Indeed each \(p\ge5\) contributes at most one after its factor of \(1/2\), and the deterministic factor for \(3\), divided by two, is less than \(9/8\).

## The interval score

Write \(e_q(t)=\exp(2\pi i t/q)\). For \(k\ne0\bmod n\) put \(g=(k,n)\), \(q=n/g\), \(k=gv\) with \(v\) a unit modulo \(q\). The characteristic function is
\[
 \mathbb E e_n(kX)=e_q(vb)\,2^{-\omega(q)}
       \epsilon_q\chi_q(av)/\sqrt q,
 \qquad
 \epsilon_q=\begin{cases}1,&q\equiv1\bmod4,\\ i,&q\equiv3\bmod4.\end{cases}
\]
In fact the projection of \(Y\) modulo \(q\) retains the same prime factors in its density at the primes of \(q\). In the expansion of that density, every term omitting one such prime has zero sum against the primitive additive character \(e_q(av\,\cdot)\). The surviving term is the primitive quadratic Gauss transform for the Jacobi symbol \(\chi_q\). Its phase follows from the signed fundamental discriminant \((-1)^{(q-1)/2}q\). Thus the full coefficient needs only \(q\bmod4\), a Jacobi symbol, and the exponent count \(r-\omega(g)\). [Montgomery and Vaughan, Theorems 9.5 and 9.17](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf#page=19)

Draw \(g,J\) as above, and write \(q=n/g\). If \(q=1\) return zero. Otherwise put \(\ell=\lceil\log_2 q\rceil\). Draw \(j\) uniformly in \(0,\dots,\ell-1\), then draw \(|v|\) uniformly in \([2^j,2^{j+1})\cap\mathbb Z\) and its sign fairly. Return zero when \(|v|>(q-1)/2\) or \((v,q)>1\). Each eligible \(v\) has probability \(1/(2\ell\,2^j)\). Put \(D_I(k)=\sum_{x\in I}e_n(-kx)\) and return
\[
 S_I=\frac{\widehat Z}{2^r}\frac{g}{\sqrt n}\,(2\ell\,2^j)
 \operatorname{Re}\!\left[e_q(vb)\epsilon_q\chi_q(av)\,\frac{D_I(gv)}n\right].
\]
Fourier inversion gives the discrepancy as the sum of the real nonconstant terms. Division by the two proposal probabilities produces the displayed score with \(Z\) in place of \(\widehat Z\), since \(\omega(g)+\omega(q)=r\) and \(\sqrt{g/q}=g/\sqrt n\). Independence of \(\widehat Z\) preserves the expectation. A consecutive lift works also for a wrapping interval. Its geometric sum satisfies \(|D_I(gv)|\le q/(2|v|)\), proving the asserted deterministic bound using \(2^j\le|v|\). The denominator of the geometric formula has magnitude at least \(4/q\). Reducing rational turns modulo one, enclosing the exponentials and square roots, and allowing \(O(L+\log L)\) guard bits gives the stated absolute precision cost. Empty and full intervals may return zero directly.

## Exact conditional bins

Partition a nonempty prescribed cyclic window \(K\) into consecutive bins \(I_i\) of lengths \(h_i\ge(9/4)L\sqrt n\). Assume that the bin containing a proposed position and its endpoints are computable in polynomial bit time, as with cuts at \(\lfloor i|K|/B\rfloor\). Propose a uniform position in \(K\). For its bin \(i\), draw a fresh score \(S_{I_i}\) and accept the bin with probability
\[
               \frac12+\frac{nS_{I_i}}{2h_i}.
\]
The coin lies in \([1/4,3/4]\) on every realization. Lazy comparison with a fresh bit tape is exact in polynomial expected time, including the \(O(L)\) guard for scaling by \(n/h_i\). Bin \(i\) is proposed and accepted with probability \(n\Pr(X\in I_i)/(2|K|)\). Independent retries therefore return its exact conditional law given \(X\in K\), with at most four expected attempts. Only the proposed bin needs a score. The supplied prime count enters in the deterministic scale \(2^{-r}\) of that score.

The raw Fourier formula arose in the adjacent-value discussion. The divisor proposal, independent estimate of its normalizer and bounded-discrepancy construction were developed jointly. The unit-supported sign law has a separate interval sampler. [Adjacent quadratic values](two-adjacent-quadratic-values-on-a-three-prime-modulus.md) · [Intervals for the unit-supported product](interval-observations-of-products-of-quadratic-character-laws.md)

## Smaller bins on inputs with a lower bound for their prime factors

Suppose a lower bound \(1\le P\le\min_{p\mid n}p\) is available. The full-conductor term in the point density can be evaluated at every written \(y\) without the factors. Namely,
\[
      n\mu(y)=1+2^{-r}\chi_n(y)
             +\sum_{\substack{d\mid n\\1<d<n}}2^{-\omega(d)}\chi_d(y).
\]
This expansion holds on nonunits too. Its first two terms together are between \(1/2\) and \(3/2\). Subtracting these terms leaves only smaller character conductors on the rare factorization branch.

After factoring \(n\), let \(W=\sum_{d\mid n,\,d<n}\sqrt d\). Choose one proper divisor \(d\) with probability \(\sqrt d/W\), returning a zero score at \(d=1\). For a bin \(I_i\), the sum \(\sum_{x\in I_i}\chi_d(a^{-1}(x-b))\) has an unbiased real score bounded by \(L\sqrt d\), by the signed-frequency construction for a consecutive interval shifted by \(b\), multiplied by the known sign \(\chi_d(a)\). Multiply that score by \(2^{-\omega(d)}W/\sqrt d\). Its expectation is the sum of the displayed proper-conductor remainder over the positions of the bin. Its magnitude is at most \(LW\). To sample the divisor without a list of divisors, order the primes \(p_j\) and choose the first omitted prime \(p_j\) with weight \(\prod_{i<j}\sqrt{p_i}\prod_{i>j}(1+\sqrt{p_i})\). Include earlier primes, and choose later ones independently with odds \(\sqrt{p_i}\). These positive weights sum to \(W\). [Bounded interval scores for a supplied conductor](interval-observations-of-products-of-quadratic-character-laws.md#one-random-fourier-term-for-an-interval-discrepancy)

Put \(S=\sum_{p\mid n}p^{-1/2}\). Then \(W\le\sqrt n(e^S-1)\le\sqrt n S e^S\), where \(S\le L/\sqrt P\) and \(S\le2\sqrt L\) by ordering the primes. Thus a public upper bound for \(LW\) is
\[
                G=4L^2\,2^{3\lceil\sqrt L\rceil}\lceil\sqrt{n/P}\rceil .
\]
Propose a uniform position \(x\) in the prescribed window, determine its bin \(I_i\) and its length \(h_i\), and compute \(A_x=(1+2^{-r}\chi_n(a^{-1}(x-b)))/4\). Assume \(h_i\ge4G\) for every bin. Open a gate with probability \(R_i=2G/h_i\). On closure accept the bin with probability \(A_x\). On opening factor \(n\) and independently draw the proper-conductor score \(T_i\) above. Accept with probability \(A_x+T_i/(4h_iR_i)\). The change on an opening is at most \(1/8\) in absolute value. The resulting accepted bin probabilities are proportional to their exact native masses, since summing over all \(x\in I_i\) supplies the pointwise baseline and its entire proper-conductor correction. Mean acceptance is at least \(1/8-G/(4\min_i h_i)\ge1/16\).

With \(F(n)\) the expected time for complete factorization, the expected work is polynomial overhead plus \(O(GF(n)/\min_i h_i)\). As \(F(n)\le\exp(O(\sqrt{L\log(2L)}))\), the sampler runs in polynomial expected bit time for minimum bin length at least \(\sqrt{n/P}\exp(C\sqrt{L\log(2L)})\) with sufficiently large absolute \(C\). For three primes all within a fixed factor of one another, one may use \(P\) a fixed multiple of \(n^{1/3}\) rounded down to a valid integer. The sufficient width then decreases to \(n^{1/3}\exp(O(\sqrt{L\log(2L)}))\). The preceding \(O(L\sqrt n)\) threshold remains available independently of \(P\). [Lenstra and Pomerance, complete factorization in §10](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf#page=28)
