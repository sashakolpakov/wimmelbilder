# Exact conditional weights for the elliptic quartic test

The fixed quartic root test on a three-square-class address has an exact conditional address sampler on odd moduli with at most three prime bases. Its expected work is polynomial in the bit length, averaged over ordinary conic initialization and the address draws. It works at every initialized seed, including those that generate a proper subgroup. The algorithm computes the weight of each proposed address by deterministically factoring just its part of the modulus that matches the seed. Knowing the number of prime bases is unnecessary. [The fixed root test](elliptic-orders-from-one-address-and-a-polynomial-root-test.md#a-fixed-root-test-that-gives-the-full-curve-order)

## The conditional address

Write \(L=\lceil\log_2(2n)\rceil\), \(m=\omega(n)\le3\), and assume the small-prime preprocessing of the fixed test, so all remaining bases exceed \(80(L+1)+8\) and 257. The seed has \(x_0=t-1\), \(d=t^3-t\) a unit, and \(P=(dt,d^2)\) on \(E_d:Y^2=X^3-d^2X\). An ordinary draw takes a uniform point of \(P+K\) for the conic source's subgroup \(K\) containing \(2P\), retries until it is finite of nonzero ordinate at every residue prime, and returns its abscissa divided by \(d\), minus one. The goodness probability is at least \(2^{-m}\) at each initialized seed. [Conic initialization and sampling](three-integer-sections-for-mixed-prime-witness-addresses.md) · [Coset goodness for boundedly many bases](two-rational-sections-and-a-fixed-three-class-address.md#sampling-with-a-bounded-number-of-prime-bases)

For each \(v^e\parallel n\) put \(c_v=|(P+2E_d(\mathbb F_v))\cap E_d[2]|\in\{0,1,2,4\}\). The fixed test has eight simple baseline roots modulo \(v^e\) and four more for each of the \(c_v\) eligible two-torsion translates when \(x\equiv x_0\pmod v\). Put
\[
 g=\gcd(n,(x-x_0)^L\bmod n),\qquad W(x)=\prod_{v\mid g}(1+c_v/2).
\]
The conditional probability of the test on a fresh uniform auxiliary word is exactly \(8^m W(x)/n\), by CRT. Given \(x\), factor \(g\) and compute each \(c_v\) by testing the four points \(P+T\) for membership in \(2E_d(\mathbb F_v)\). Each has nonzero ordinate. The ordinary two-descent test asks whether its abscissa and its abscissa minus \(d\) are squares, both computable by modular powering. The third square condition follows from the curve equation. Equivalently one can count roots of the four fixed quartics using polynomial gcd with \(Z^v-Z\) over the now known field. For \(g=1\) the answer is \(W=1\).

Accept \(x\) with probability \(W(x)/27\), retrying at the same seed. Since \(1\le W\le27\), at most 27 ordinary proposals are needed in expectation on each seed. The output is exactly the address marginal conditioned on a successful quartic test for that seed's actual law. When \(m\) is supplied, the formula also evaluates the absolute per-address probability. Returning the auxiliary word as well would yield a factor at any two distinct bases with probability at least \((1/24)(7/8)\) by taking its gcd with \(n\) after subtracting 1. Indeed 1 belongs to each root set of size between 8 and 24, and the local choices are independent given the accepted address. [Address and auxiliary-word distinction](elliptic-orders-from-one-address-and-a-polynomial-root-test.md#the-address-marginal-after-the-small-root-test)

## Average work of the deterministic weight

For a uniform point of \(C_a\oplus C_b\) with \(a\mid b\), let \(o\) be its order. Then
\[
                         \mathbb E(1/o)\le {2(1+\omega(b))\over\sqrt{ab}}.       \tag{1}
\]
For \(\ell^\beta\parallel b\), \(\alpha=v_\ell(a)\), put \(U=v_\ell(b/o)\). For \(1\le j\le\beta\), independence of the cyclic coordinates gives
\(\Pr(U\ge j)=\ell^{-j-\max(0,j-(\beta-\alpha))}\). Tail summation gives
\[
 \mathbb E\ell^U
 =1+(1-1/\ell)\left(\beta-\alpha+\sum_{i=1}^{\alpha}\ell^{-i}\right)
 \le(1+\beta-\alpha)(1+1/\ell).
\]
Multiply these inequalities using independence across primes. Divisor pairing bounds \(\tau(b/a)\le2\sqrt{b/a}\). Ordering the primes as \(\ell_i\ge i+1\) gives \(\prod_{\ell\mid b}(1+1/\ell)\le1+\omega(b)\). Dividing by \(b\) proves (1).

For the actual conic initialization, \(t=(2((1-u^2)/(1+u^2))^2-1)/3\) with uniform \(u\) outside the finitely many excluded residue classes at each base. This degree-four map has at most four preimages per value. At each \(v\) its distribution is therefore pointwise at most a constant times the uniform law on \(t\ne0,\pm1\); the CRT exclusions at other bases preserve this bound. Under uniform eligible \(t\), separate the two classes of \(d\). For a representative \(\eta\) of its class, assigning either ordinate sign uniformly gives a uniform point off the four two-torsion points on \(w^2=\eta(t^3-t)\). The twist isomorphism identifies that point with \(P\) up to sign, preserving its order \(o_v\). The Hasse bound gives group size comparable to \(v\), and the finite-field elliptic group has at most two cyclic factors. Applying (1) to each twist yields \(\mathbb E_u(1/o_v)\ll(1+\log v)/\sqrt v\). [Twist identification and the uniform point law](integer-index-collisions-on-one-elliptic-witness.md#why-a-fresh-seed-separates-two-bases)

Before the goodness retry the local projected coset is uniform and has size at least \(o_v/2\), since it contains a translate of \(\langle2P\rangle\). At most the two points \(\pm P\) match the seed abscissa. Conditioning on global goodness increases the upper bound by at most \(2^m\). Thus an ordinary draw at the random initialized seed satisfies \(\Pr(v\mid g)\ll(1+\log v)/\sqrt v\), with an absolute constant for \(m\le3\).

Use deterministic small-factor searches through successively doubled bounds \(Y\) on the unmatched remainder of \(g\). The Pollard–Strassen product search lists all bases up to \(Y\) in \(O(\sqrt Y\,\mathrm{poly}(L))\) bit operations. Strip their entire powers and stop when the remainder is one or a certified prime. This costs at most \(\mathrm{poly}(L)(1+\sum_{v\mid g}\sqrt v)\), since the final search bound need never exceed twice the largest base of \(g\). The hit bound pays for each term after averaging. At a fixed seed the expected total work of rejection is the mean cost of one trial divided by its acceptance probability, even when cost and acceptance are correlated within a trial. The divisor is at least \(1/27\) on every seed, so the full sampler has polynomial expected bit work over initialization and sampling. Repeated draws from one randomly initialized seed have the same expected invoice per draw. Conditioning on a chosen atypical seed can raise its work. [Deterministic range search and collision handling](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## Moments and precision

On a seed uniform on all admissible addresses the local match indicators are independent, with probabilities \(1/D_v\) for \(D_v=(\#E_d(\mathbb F_v)/4-c_v)/2\asymp v\). Thus
\[
 \mathbb E W^2=\prod_{v\mid n}\left(1+{(1+c_v/2)^2-1\over D_v}\right)
              \le \exp\left(8\sum_{v\mid n}1/D_v\right).
\]
Even trial division through the largest matching prime costs polynomial expected work at every such seed, by charging \(\sum_{v\mid n}v/D_v\). For balanced distinct primes \(n=pq\) with at least one \(c_v>0\), the variance of \(W\) is \(\Theta(n^{-1/2})\). The upper bound follows by expansion of the two products for the moments. Conditioning on the positive component's indicator gives the lower bound since the conditional means differ by at least \(1/2\). The full local-order identity is \(\#E_d(\mathbb Z/n)=8^m N_0\mathbb E W\), where \(N_0\asymp n\) is the number of admissible addresses here. Even given \(N_0\), root-mean-square precision of order \(1/n\) on \(\mathbb E W\) costs order \(n^{3/2}\) independent draws for the ordinary sample mean in this case. Exact conditional sampling does not supply this fine mean.

There is also an unbiased diagnostic with polynomial expected work for every fixed \(x\). Let \(W_{<Y}\) use just matching primes below \(Y\). Draw \(j=0,\ldots,L-1\) with probability \(q_j\propto2^{-\lceil j/2\rceil}\), set \(Y=2^j\), and return \(1+(W_{<2Y}-W_{<Y})/q_j\). The dyadic increments telescope, and \(\sum_j q_j\sqrt{2^j}=O(L)\) pays for deterministic search on \(g\) through the selected cutoff. On a full-uniform seed the increment vanishes unless some matching base lies in its band. Since \(W\le27\), its mean square is at most \(27^2\sum_{Y\le v<2Y,\,v\mid n}1/D_v\). Consequently the score variance over address and band is \(O(\sum_{v\mid n}\sqrt v/D_v)\). Its individual scores can exceed 27. The exact acceptance coin above uses the deterministic weight.
