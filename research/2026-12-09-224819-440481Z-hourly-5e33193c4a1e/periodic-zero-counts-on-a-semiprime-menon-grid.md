# Periodic zero counts on a semiprime Menon grid

Let \(n=pq\) with distinct odd primes \(p<q\), with only \(n\) supplied. Choose one of its four divisors \(m\) uniformly and set \(d=n/m\). Draw \(J\) independent words \(du\) on this same grid, with \(u\bmod m\) uniform subject to \(\gcd(du-1,n)=1\). Let \(C\) count the zeros. For any binary period \(M\ge1\) and horizon \(1\le J\le n\), there is an exact sampler for \(C\bmod M\). With \(L=\lceil\log_2(2n)\rceil\), put
\[
 Y=\left\lceil64 nM^2L/J\right\rceil,\qquad
 {\cal E}(x)=\exp\!\big(c(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3}\big)
\]
for a sufficiently large absolute \(c\). The expected bit cost is
\[
       {\cal E}\!\left(2+\min(\lceil\sqrt n\rceil,Y)\right)
                           \operatorname{poly}(L,\log(M+1)).
\]
At \(J=n\) this is at most \({\cal E}(M+2)\operatorname{poly}(L,\log(M+1))\). On the promise \(q\le R p\), with fixed \(R\), the cost is polynomial in the written input whenever \(Y\le\sqrt{n/R}\). For example at \(J=n\) this includes \(M\le c_R n^{1/4}/\sqrt L\) for a suitable \(c_R>0\).

The procedure can return the grid category \(m=1\), \(1<m<n\), or \(m=n\), together with the residue. Choosing the middle category directly gives the law conditioned on a proper grid. On general semiprimes this category retains the fair mixture of the two proper grids. The [full count and threshold receiver](factoring-from-a-binary-zero-count-on-one-menon-grid.md) and the [central clipped-count sampler](central-zero-count-windows-on-a-semiprime-menon-grid.md) concern other observations of the same experiment.

## The two endpoint grids

The grid contains zero once. Its sizes at \(m=1,p,q,n\) respectively are \(1,p-1,q-1,\varphi(n)\). Conditional on a grid of size \(B\), \(C\) has law \(\operatorname{Bin}(J,1/B)\). The first grid gives \(C=J\). On the last grid the entire count is available in polynomial expected bit time. Write \(y=\varphi(n)/n\), so \(y\ge1/4\) and a uniform-residue gcd test supplies a \(y\)-coin. Draw \(N\sim\operatorname{Bin}(J,8/n)\). Of these \(N\) candidates retain each independently with probability \(1/(8y)\). The thinned count has the required binomial law and \(\mathbb E N\le8\). To get the retention coin, race a \(1/8\)-coin against a \(y\)-coin by choosing sides fairly and trying again on a failure. The odds of a first-side win are \(1/(8y)\le1/2\), so the fixed-gap odds factory has constant expected work in races. All count draws here can use the [binary-sized exact binomial sampler](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) and the [explicit odds factory](succinct-interval-labels-of-a-nonzero-semiprime-product.md#correcting-a-verified-search-at-fixed-rank).

## When a proper grid is close to uniform

For \(v=p,q\), write \(P_v\) for \(\operatorname{Bin}(J,\alpha_v)\bmod M\) with \(\alpha_v=1/(v-1)\). The target conditioned on a proper grid is \(P=(P_p+P_q)/2\). Write \(U\) for uniform measure modulo \(M\). Take \(M\ge2\), since period one is immediate. For \(0<\alpha\le1/2\), set \(\sigma^2=J\alpha(1-\alpha)\). On the \(M\)-grid the discrete Fourier transform of the binomial law has magnitudes
\[
  |1-\alpha+\alpha e^{2\pi i\ell/M}|^J
  =\left(1-4\alpha(1-\alpha)\sin^2(\pi\ell/M)\right)^{J/2}
  \le \exp(-8\sigma^2 |\ell|^2/M^2)
\]
for centered \(\ell\). Fourier inversion bounds the relative error at every site by \(2\sum_{j\ge1}\exp(-8\sigma^2 j^2/M^2)\). In particular \(\sigma^2\ge32M^2L\) gives relative error at most \(\epsilon=2^{-64L}\), by comparison with a geometric series. This bound is pointwise, including at the least likely output.

For \(Y\ge\sqrt n\), repeated bounded-time small-prime searches through \(\lceil\sqrt n\rceil+1\) give a verified factorization at the stated cost, and one actual binomial draw completes the answer. Otherwise \(q>Y\). Since \(\sigma_v^2\ge J/(2v)\), the smaller-prime grid \(P_p\) meets the relative error bound on every such input. The larger-prime grid \(P_q\) meets it whenever \(p>Y\). The argument uses the bounded-time guarantee to find all primes below a cutoff with probability at least \(1/2\). [Lenstra, Pila and Pomerance, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

## A baseline that can be sampled before finding the primes

Define \(P_0=(U+P_q)/2\) when \(p\le Y\) and \(P_0=U\) otherwise. This distribution has an exact sampler at cost \({\cal E}(Y+2)\operatorname{poly}(L,\log(M+1))\). Make three independent small-prime searches on \(n\) through \(Y+1\), accepting only a verified prime factor at most \(Y\). On failure return a uniform residue. On success let \(a\) denote the success probability of this three-search procedure. The factors are now known, and \(a\ge7/8\). With probability \((1/2)/a\) make a \(P_q\) draw and otherwise return a uniform residue. Generate that coin by racing a fair coin against fresh repetitions of the same three-search procedure on its original input, then converting the win probability to its odds. The odds are at most \(4/7\), within the fixed gap of the cited factory. If \(p>Y\) success is impossible. If \(p\le Y\) the chance of the \(P_q\) branch is exactly \(1/2\). Thus the unknown finder-success probability disappears from the baseline law.

At every residue \(z\) one has \(P_0(z)\ge1/(2M)\) and
\[
                         |P(z)-P_0(z)|\le\epsilon/M .
\]
Set \(\rho=2^{-32L}\). The weights \(P(z)-(1-\rho)P_0(z)\) are nonnegative and sum to \(\rho\). With probability \(1-\rho\) draw from \(P_0\). With probability \(\rho\) factor \(n\) by trial division and sample the residual weights divided by \(\rho\). These weights are rational once the factors are known. For a grid of size \(B\), compute them using the coefficients of
\[
             (B-1+X)^J\bmod (X^M-1)
\]
divided by \(B^J\) for its residue probabilities. The two prime-role laws and the uniform law suffice to calculate both \(P\) and \(P_0\). Classifying \(p\le Y\) uses the actual factors on this branch. No computation of \(a\) is required. In this range \(Y<\sqrt n\) implies \(M\le n\), and \(J\le n\). Integer coefficients have \(O(nL)\) bits, as does a common denominator for the residual using the two binomial denominators, \(M\), and the dyadic gate. Even schoolbook cyclic multiplication, trial division and categorical sampling from integer weights take at most \(O(n^8)\operatorname{poly}(L)\) expected bit operations here. The gate pays this cost. Together with the endpoint choices of probabilities \(1/4,1/2,1/4\), this proves the unconditioned result. At \(J=n\), the stated \({\cal E}(M+2)\) form follows by enlarging its absolute constant for \(M\ge L\), and by absorbing \({\cal E}(O(L^3))\) in a polynomial for \(M<L\).

On the balanced promise and \(Y\le\sqrt{n/R}\), both variances meet the same lower bound, since \(p\ge\sqrt{n/R}\). Use the uniform baseline for both grids and omit the small-prime search entirely. The same rare correction is valid even if the identity of the designated smaller or larger grid is also returned. This yields the polynomial expected cost in the introduction.

At the transition to a larger period the hidden proper-grid mixture can have an order-one discrepancy from uniform. For example, at \(J=n\) its \(p\)-role has mean \(\mu=n/(p-1)\) and variance at most \(3q/2\). The residues of integers within \(2\sqrt{3q/2}\) of \(\mu\) have probability at least \(3/8\) in the proper mixture, by Chebyshev's inequality on that role alone. At \(M\ge64\sqrt q\) their uniform probability is at most \((4\sqrt{3q/2}+2)/M\). The location of this arc depends on the unknown primes.

## A proper-grid observation on a rough modulus

For any odd composite \(n\), condition on a uniformly chosen proper, nontrivial divisor \(1<m<n\). On a promised input whose least prime base is at least \(Y\), the same normalized periodic observation has polynomial expected bit cost without any supplied divisor count. Indeed the grid size is
\[
             B_m=m\prod_{\substack{p\mid m\\p\nmid n/m}}(1-1/p).
\]
It satisfies \(2\le\varphi(m)\le B_m\le m\le n/p_{\min}\). Thus every proper grid has \(\sigma_m^2\ge Jp_{\min}/(2n)\ge32M^2L\), so their uniform mixture satisfies the pointwise bound relative to \(U\). Use the same gate with baseline \(U\). On its rare branch fully factor \(n\), enumerate the proper divisors and average their exact cyclic laws before subtracting the uniform mass. There are at most \(n\) divisors, and even the product of all denominators \(B_m^J\) has \(O(n^2L)\) bits. The same elementary arithmetic with, for example, an \(O(n^{10})\operatorname{poly}(L)\) bound on this branch is paid by \(\rho\). The conclusion here is for the conditioned proper-grid law.

The verified-search baseline and the exact periodic correction were developed in the joint discussion.
