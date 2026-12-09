# Positive-anchor divisor moments on one progression

Let \(q=2^e\) for an integer \(e\ge0\), let \(0\le r<q\) be an integer, and let \(t\) have rational real and imaginary parts with \(\Re t\ge0,\ |t|\le q\). For integers \(K\ge3,\ b\ge1\), all the moments
\[
 F_k(t)=\sum_{\substack{n\ge1\\ n\equiv r\bmod q}}
               \frac{\sigma_1(n)}{(n+t)^k},\qquad 3\le k\le K,
\]
admit simultaneous absolute error \(2^{-b}\) in deterministic bit work
\[
 (1+q^{2/3})\operatorname{poly}(K,b,\log(2q),\operatorname{bits}(t)).
\]
This includes \(t=0\). The algorithm computes the divisor sums on the initial segment of the specified progression and uses the modular transformation for its remaining heat integral. Put \(r_*=r\) if \(r>0\) and \(r_*=q\) otherwise. For real \(0\le v\le q\), computing \(F_k(v)\) with \(b+K\lceil\log_2(2q)\rceil+2\) absolute precision bits before multiplying by \((r_*+v)^k\) gives the same cost bound for the normalized moments to error \(2^{-b}\).

## Split at a positive heat time

Write \(A_r(y)=\sum_{n\equiv r(q),\,n\ge1}\sigma_1(n)e^{-ny}\). With \(e_d(x)=\exp(2\pi i x/d)\), set
\[
 S_d(u,v)=\sum_{a\bmod d}^{*}e_d(ua+v\bar a),\qquad c_d(r)=S_d(-r,0),
 \quad S_1=c_1=1.
\]
The rational-cusp transformation for \(E_2\), projected onto \(n\equiv r\bmod q\), gives
\[
 A_r(y)=\sum_{j=0}^{2} C_j y^{-j}
 -\frac{4\pi^2}{q y^2}\sum_{d\mid q}\frac1{d^2}
      \sum_{n\ge1}\sigma_1(n) S_d(-r,-n)
                         \exp[-4\pi^2 n/(d^2y)],
\]
where \((C_0,C_1,C_2)=q^{-1}\sum_{d\mid q}c_d(r)(1/24,-1/2,\zeta(2)/d^2)\). The negative inverse frequency comes from the modular substitution at the cusp. Each specified dyadic \(S_d\) is computable to absolute error \(2^{-p}\) in bit work polynomial in \(p+\log(2q)\). After division by the common power of two, stationary phase requires at most eight unit-root phases, with the fully divisible case giving \(\varphi(d)\). This covers \(r=0\). [Cusp transformation](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Dyadic projection and stationary phase](one-dyadic-residue-of-broad-divisor-resolvents.md#projecting-before-the-bessel-sum)

Choose an integer \(X\ge q\). In the final elementary bound \(X=2^{\lceil4e/3\rceil}\). Split \((k-1)!F_k(t)=\int_0^\infty y^{k-1}e^{-ty}A_r(y)\,dy\) at \(y=1/X\). Absolute convergence follows from \(\sum_n\sigma_1(n)n^{-3}=\zeta(2)\zeta(3)\). On \(y\ge1/X\), the coefficient multiplying \(\sigma_1(n)\) in \(F_k(t)\) is exactly
\[
 \frac{e^{-(n+t)/X}}{(n+t)^k}
           \sum_{i=0}^{k-1}\frac{((n+t)/X)^i}{i!}.
\]
For the integral below \(1/X\), substitute the transformed heat sum and set \(s=Xy\). The contribution to \(F_k\) is
\[
 \frac{1}{(k-1)!}\left[
 \sum_{j=0}^2 C_j X^{j-k}\int_0^1 s^{k-1-j}e^{-ts/X}\,ds
 -\frac{4\pi^2 X^{2-k}}q
 \sum_{d\mid q}\frac1{d^2}\sum_{n\ge1}\sigma_1(n)S_d(-r,-n)
       \int_0^1 s^{k-3}e^{-(t/X)s-\alpha_{d,n}/s}\,ds\right],
 \qquad \alpha_{d,n}=\frac{4\pi^2 nX}{d^2}.
\]
All endpoint exponents are nonnegative. The dual series integrated here is absolutely convergent, by its uniform exponential decay for \(s\le1\).

## Cutoffs and bit cost

Take \(p=b+C(K+\log(2qX)+\log(b+K+2))\) rounded up, with sufficiently large absolute constants throughout. Keep original progression indices \(n\le Y=\lceil C'Xp\rceil\) and dual indices \(n\le M_d=\lceil C'p(1+d^2/X)\rceil\). The absolute value of the upper integral coefficient is bounded by \(e^{-n/(2X)}(2/n)^k\), by retaining half of \(e^{-ny}\) for integration. Thus its discarded sum is at most \(C_1 2^K(1+X)e^{-Y/(2X)}\). For a dual cutoff use \(\sigma_1(n)\le n^2,\ |S_d|\le d,\ |e^{-ts/X}|\le1\), and
\[
 \sum_{n>M}n^2e^{-a n}\le C_2(1+a^{-3})e^{-aM/2},\qquad a>0 .
\]
Here \(a=4\pi^2X/d^2\), \(X^{2-k}\le1\), and \(\sum_{d\mid q}1/d\le2\). The two tails are each below \(2^{-b-4}\).

Compute the elementary integrals by expanding \(e^{-ts/X}\) on \([0,1]\) and integrating its monomials. For the remaining integrals truncate \(s<2^{-J}\) with \(2^J\ge C_3(p+1)q^2\) chosen within a factor two of the threshold. Since \(\alpha_{d,n}\ge4\pi^2/q^2\), the total discarded contribution is below \(2^{-b-4}\) because the retained weights have total absolute value polynomial in \(q,X,p\). Divide \([2^{-J},1]\) into dyadic panels and subdivide each into eight. On complex disks of radius one quarter of each panel midpoint the real part of \(1/s\) is positive. The modulus of the integrand there is at most \(e^2(5/4)^K\), using \(|t|/X\le1\). Each real half-panel fits in half its disk radius. Thus degree \(O(p)\) Taylor integration per panel suffices, with extra \(O(\log(2+M_q)+\log(2q)+\log(p+K+2))\) bits for accumulated weights and errors. The scaled Taylor coefficients follow from truncated inversion and exponentiation about a positive midpoint. Their input arguments, including \(\alpha_{d,n}2^J\), have polynomial bit lengths. Large negative real exponents can be rounded to zero to the working absolute precision, allowing guard bits for the finite Taylor factors. The upper integral coefficients have elementary evaluations with polynomially many bits as well. These bounds charge numerical \(K\).

One sieve gives all dual \(\sigma_1(n)\) to \(M_q\). The loops over the dyadic conductors together cost \((1+q^2/X)\operatorname{poly}(p,K,\log(2qX),\operatorname{bits}(t))\), since \(\sum_{d\mid q}d^2\le4q^2/3\). For the original segment, sieve the primes up to \(\sqrt Y\). Strip the powers of two from each progression member. For every odd prime \(\ell\le\sqrt Y\), the indices \(j\) with \(\ell\mid r_*+qj\) form one computable residue class modulo \(\ell\). Visit just those indices and record their valuations. Any remaining factor greater than one is prime, and the recorded prime powers give \(\sigma_1\) exactly. The number of prime-index visits is \(O(\sqrt Y+(1+Y/q)\log(2Y))\) by the harmonic sum bound. The records can be sorted by index for sequential integer arithmetic. For \(q=1\) the progression starts at one, and the same sieve applies. Both lists of divisor sums and all dual phases are shared across the orders. Choosing the indicated \(X\) balances \(\sqrt X\) against \(q^2/X\) and proves the stated bound.

A sharper deterministic option factors each of the \(O(1+Y/q)\) retained integers separately in \(Y^{1/5}\operatorname{polylog}(2Y)\) bit work each. Choosing \(X=2^{\lceil15e/11\rceil}\) gives \(1+q^{7/11}\) in place of \(1+q^{2/3}\), with polynomial factors as above. This option uses the full integer factorization algorithm. [Harvey–Hittmeir, Theorem 1.1](https://doi.org/10.1090/mcom/3708)

## What a high normalized moment measures

For real \(0\le v\le q\), the first term in \((r_*+v)^kF_k(v)\) is exactly \(\sigma_1(r_*)\). For every later term \(n=r_*+jq,\ j\ge1\), the ratio \((r_*+v)/(n+v)\) is at most both \(2/3\) and \(2/(j+2)\), since \(r_*+v\le2q\). Using three powers for summation and the rest for suppression gives
\[
 0\le (r_*+v)^kF_k(v)-\sigma_1(r_*)\le
 C_4q(1+\log(2q))(2/3)^{k-3}.
\]
Indeed \(\sigma_1(n)\le n(1+\log n)\le q(j+1)(1+\log(q(j+1)))\), and \(\sum_{j\ge1}(j+1)(1+\log(j+1))/(j+2)^3\) converges. At \(k=3+\lceil C_5\log(2q)\rceil\) with a sufficiently large absolute \(C_5\), the tail is less than \(1/8\). A normalized reading with absolute error \(1/4\) therefore returns \(\sigma_1(r_*)\) by rounding, even at \(v=q\). This describes the precision and arithmetic content of a single reading independently of the cost of acquiring it.
