# Counts and projections of several modular lines

Let \(P_k(X)=\prod_{j=1}^k(X-j)\), with \(P_0=1\). For \(n>1\), let \(C_k\) count ordered pairs \((x,y)\) modulo \(n\) satisfying \(yP_k(x)=0\). For a fixed unit \(c\bmod n\), let \(\pi_k\) be the distribution of \(w=x+cy\) under the uniform law on those pairs. Complete factorization reduces to fine readings on a single residual modulus, either of \(C_k/n^2\) or of \(\pi_k(0)\), by varying only \(k\). On every squarefree modulus, the projected word has an exact sampler of expected cost polynomial in \(\log n\) and \(\log(2k)\), without a supplied factorization.

## Two scalar readings on the same modulus

Given \(N\ge2\), put \(L=\lceil\log_2(2N)\rceil\) and remove all powers of the primes through \(L\) by trial division. Stop if the remainder is 1. Fix the remainder \(n\) for every query \(0\le k\le L\). For \(p^e\parallel n\), at most one factor of \(P_k(x)\) is divisible by \(p\). Thus for \(1\le t\le e\) the event \(p^t\mid P_k(x)\) has probability \(k/p^t\) under uniform \(x\bmod p^e\). There are \(\gcd(P_k(x),p^e)\) choices of \(y\) at \(x\), of mean \(1+\sum_{t=1}^e(p^t-p^{t-1})k/p^t\). The Chinese remainder theorem gives
\[
 C_k=n\prod_{p^e\parallel n}(1+s_p k),\qquad s_p=e(1-1/p).
\]
In particular \(C_0=n\). The reduced denominator of \(s_p\) is \(p\), since \(1\le e\le L<p\).

An absolute error of at most \(1/(4n^2)\) in \(C_k/n^2\) allows recovery of \(C_k\) by rounding. Interpolate \(F(T)=n\prod_p(1+s_pT)\) from \(C_0,\ldots,C_L\). Its degree is at most \(L\). Factor it over the rationals and read \(s_p=-1/\alpha\) from each root \(\alpha\). The denominators give every prime, and division in \(n\) gives the exponents.

Alternatively fix the **single projected address** \(w=0\), with \(c=1\) sufficient. There \(x=-cy\), so \(yP_k(-cy)\) has \(k+1\) distinct roots modulo each \(p\mid n\), and each has exactly one lift modulo \(p^e\). Write \(h=\omega(n)\). Then \(\pi_k(0)=(k+1)^h/C_k\), including \(\pi_0(0)=1/n\). Its reduced denominator is at most \(n^2\). An absolute error at most \(1/(4n^4)\) suffices to recover it by continued fractions, by the separation of distinct rationals of denominator at most \(n^2\). Interpolate the degree-\(L\) polynomial whose values at \(k=0,\ldots,L\) are
\[
 \frac{(k+1)^L}{\pi_k(0)}=F(k)(k+1)^{L-h}.
\]
Discard the roots \(-1\). Every root contributed by \(F\) remains, since \(e(p-1)=p\) has no solution for a prime \(p>2\). This procedure requires no input value of \(h\).

Both reductions use at most \(L\) supplied readings of \(O(L)\) absolute precision bits. The second interpolation has integer data of \(O(L\log(2L))\) bits by the displayed identity and \(C_k\le n^2\). Newton differences add at most \(L\) bits, and multiplying the binomial basis by \(L!\) gives integer polynomials of polynomial bit height. Rational polynomial factorization and the remaining arithmetic have polynomial cost. Given the factors, the formulas compute both types of readings exactly. An unconditional draw of the relation bit needs two uniform words and \(O(k)\) modular operations. A related exact coin has mean \(C_k/(n\tau(n^k))\), by the local divisor counts \(1+ke\). [Rational polynomial factorization](https://doi.org/10.1007/BF01457454) · [Exact coin with the divisor-count normalization](projected-square-coincidences-at-prescribed-content.md#a-common-exact-coin-for-every-power-of-the-modulus)

## Squarefree moduli and written offsets

Let \(n\) now be any squarefree modulus. First allow any list of \(k\ge1\) written offsets \(a_j\), with repetitions, and put \(P(X)=\prod_j(X-a_j)\). At \(p\mid n\), let \(t_p\) count the distinct offset residues. At fixed \(w\), choosing \(x\) fixes \(y=c^{-1}(w-x)\). The allowable \(x\)'s modulo \(p\) are the union of the offset residues and \(w\) itself. Thus the full fiber size is
\[
 \prod_{p\mid n}\big(t_p+1-\mathbf1_{p\mid P(w)}\big).
\]
Propose \(w\) uniformly modulo \(n\), compute \(g=\gcd(n,P(w))\), and factor just \(g\) by trial division of the changing remainder. At each exposed prime compute \(t_p\) from the list and retain the proposal with probability \(t_p/(t_p+1)\), using independent coins. Repeat if any coin rejects. The resulting acceptance probability at \(w\) is the fiber size divided by the constant \(\prod_p(t_p+1)\).

For a uniform proposal, \(\Pr(p\mid g)=t_p/p\). The trial-division work is at most one plus the largest prime factor of \(g\), up to polynomial bit factors, taking that prime factor as zero for \(g=1\). Its expected numerical bound is at most \(1+\sum_{p\mid n}p\Pr(p\mid g)\le1+k\omega(n)\). Mean acceptance is \(\prod_{p\mid n}(1-t_p/[p(t_p+1)])\ge\varphi(n)/n\ge1/(1+\omega(n))\), using CRT and the ordered distinct primes \(p_i\ge i+1\). Independent retries give expected polynomial bit work in the written data.

For consecutive offsets and \(p\le k\), every \(x\) is an offset residue, giving a constant fiber size \(p\). Their projected coordinates are uniform. After omitting these constant factors, the acceptance weight becomes
\[
 f(w)=\left(\frac{k}{k+1}\right)^{d(w)},\qquad
 d(w)=\#\{p\mid n:\ p>k,\ w\bmod p\in[1,k]\}.
\]
Here \(w\bmod p\) is the representative from 0 through \(p-1\). This is the same projected law whose point probability occurs in the second reduction.

## Consecutive offsets with binary multiplicity

Set \(\ell=\lceil\log_2(2n)\rceil\). We implement an exact coin of mean \(f(w)\) at a proposed \(w\) without forming \(P_k\) or finding the primes through \(k\). Draw \(J\) uniformly in \([1,k]\), factor \(\gcd(w-J,n)\), and let \(c_J\) be its number of prime factors greater than \(k\). Each prime counted by \(d(w)\) matches exactly one \(J\), so \(k\,\mathbb E_J c_J=d(w)\). A probe rejects with probability \(k\log(1+1/k)c_J/\ell\), which lies in \([0,1]\). Independently draw a Poisson number of mean \(\ell\) of these independent probes, keeping \(w\) exactly when none rejects. The Poisson generating function gives
\[
 \Pr(\text{keep}\mid w)=\exp[-k\log(1+1/k)\mathbb E_J c_J]=f(w).
\]
The case \(k\ge n\) can simply return a uniform word. For \(1\le k<n\), the Poisson count can be generated as the sum of \(\ell\) independent Poisson(1) draws by inversion of their factorial series. For each draw the number of thresholds examined has a factorial tail. At precision \(b\), comparison to a uniform real against each of the first \(b\) thresholds is unresolved with probability \(O(b2^{-b})\), and the remaining tail is \(O(1/b!)\). Adaptive precision therefore has polynomial expected cost. The probe coin uses a certified approximation to the logarithm with an extra \(O(\log(2k)+\log\ell)\) precision bits before scaling, followed by lazy comparison to an independent uniform real.

Under uniform \(w\), each conceptual probe has \(\Pr(p\mid w-J)=1/p\), even though all probes for one proposal use the same \(w\). Charging the full list of probes before early termination gives expected trial-division work polynomial in \(\ell,\log(2k)\) by the largest-prime bound above. Independent proposals have mean acceptance \(\prod_{p\mid n,\,p>k}(1-k/[p(k+1)])\ge\varphi(n)/n\). This proves the binary-multiplicity sampling claim.

## Restricted proposals

Both acceptance rules can be used on a nonempty set \(E\) having a supplied uniform sampler. If \(\omega(n)\le h\), the number of proposals has mean at most \(2^h\) for written offsets, or \((1+1/k)^h\) for the consecutive rule. The arithmetic cost per proposal still depends on its law. For written offsets one trial-division bound is \(1+\sum_{p\mid n}p\Pr_E(p\mid P(w))\), up to bit factors. It is at most \(1+k\omega(n)/\beta\) for \(\beta=|E|/n\). Averaged over a partition with leaf probabilities \(\beta\), the first bound is at most \(1+k\omega(n)\). Thus for bounded \(h\), uniform-word selection of the leaf gives polynomial average work if its uniform proposals have polynomial average cost. A prescribed tiny leaf may have different costs. For example, with \(k=1\) and a supplied odd squarefree coprime split \(n=DE\), choose \(z=1\bmod D\), \(z=2\bmod E\). The neighboring sites \(z,z+1\) have relative weights \(2^{-\omega(D)}:1\). For a promised product of two distinct primes with consecutive written offsets, every fixed leaf admits the inexpensive weight test after stripping primes through \(k\). The gcd with the rough part is 1, a proper divisor of it, or its whole value, and the corresponding prime counts are then known.

There is also a bound for *every* proposal law in the consecutive case. At fixed \(w\), \(\Pr_J(p\mid w-J)\le1/p+1/k\) for every \(p\mid n\), including the small primes discovered in the probe. Factor its gcd using a polynomial-time primality test on each remainder and a doubling Pollard–Strassen search for its least prime divisor whenever composite. Each such divisor \(p\le\sqrt n\) costs \(O(\sqrt p\,\operatorname{poly}(\ell))\). Thus expected probe cost, including binary arithmetic, is bounded by \(\operatorname{poly}(\ell,\log(2k))(1+n^{1/4}/k)\), summing \(\sqrt p(1/p+1/k)\) over at most \(\ell\) eligible primes. For \(k\ge\ell\), \(f(w)\ge e^{-1}\) uniformly. This gives polynomial cost for arbitrary supplied proposals at \(k\ge n^{1/4}\), in addition to their own sampling cost. [Factor-range search by block products](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

If the proposal is uniform on a unit-stride arithmetic progression of \(H\) sites (step coprime to \(n\)), the same divisibility probability is bounded by \(1/p+1/\max(H,k)\) by conditioning on either independent index. The resulting cost per probe uses \(\max(H,k)\) in place of \(k\). Also \(\mathbb E d(w)\le k\sum_{p\mid n,\,p>k}(1/p+1/H)\) by union over offsets. Jensen's inequality gives \(\mathbb E f(w)\ge \exp[-\sum_{p\mid n}1/p-\ell/H]\ge e^{-\ell/H}/(1+\ell)\), again using \(p_i\ge i+1\). Thus \(H\ge\ell\) or \(k\ge\ell\) gives polynomially many retries, and the full cost includes the displayed per-probe bound.

The same-modulus readings and Poisson probe construction were developed in discussion with ROOT.
