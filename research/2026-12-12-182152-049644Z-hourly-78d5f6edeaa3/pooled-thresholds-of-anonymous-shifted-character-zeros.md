# Pooled thresholds of anonymous shifted-character zeros

Alexander Kolpakov — Thanksgiving 2026

A single yes/no report can reveal a factor even when it omits the successful coordinates. The threshold matters. On every composite integer, a complete polynomial lattice search computes a sufficiently high threshold on many small auxiliary primes, with a verified factor as a possible alternative output. For independent public shifts there is also an exact sampler for the coordinates together with the canonical threshold bit. In contrast, one can invert the pooled OR from polynomially many such records if a supplier for that lower threshold is given.

## The record and its public geometry

Let \(p\) be the least prime divisor of a composite \(n\), write \(q=n/p\), and use \(L=\log_2 n\) and \(Q=(\log n)^{1/4}(\log(2+\log n))^{3/4}\), with natural logarithms in \(Q\). Select distinct auxiliary primes \(\ell_i\equiv3\bmod4\), \(X\le\ell_i\le2X\), coprime to \(n\), for \(1\le i\le K\), and \(1\le r\le K\). Encountering an auxiliary prime dividing \(n\) already supplies a factor. Write \(\chi_i\) for the Legendre symbol and \(\epsilon_i=-\chi_i(n)\). Independently draw \(a_i\) uniformly from the nonzero field elements and post the numerical coordinates
\[
 c_i=a_i+\epsilon_i n/a_i\pmod{\ell_i}.
\]
Each posted value has exactly two preimages since \(\epsilon_i n\) is a nonsquare. Thus the attainable coordinates have equal probability \(\theta_i=2/(\ell_i-1)\). The raw shifted character of \((a_i+p)(a_i+\epsilon_i q)\) vanishes precisely when \(c_i=-p-\epsilon_i q\). This holds for repeated prime bases and for composite \(q\). The record retains every \(c_i\) but only the bit that at least \(r\) raw characters vanished. Its unmarked bit alone has the public Poisson-binomial law. [Reciprocal quotient and single-coordinate raw zeros](https://github.com/sashakolpakov/wimmelbilder/blob/5233d2614b29621935fd75ae361446ff3172eb2f/research/2026-12-12-180404-992156Z-hourly-c090a7bd3b76/a-reciprocal-quotient-for-an-anonymous-shifted-character.md)

## An exact grouped test on written coordinates

For a prime divisor \(v\le\sqrt n\) define \(S(v)=\#\{i:c_i+v+\epsilon_i(n/v)=0\bmod\ell_i\}\). Put \(P=\prod_i\ell_i\), \(Y=\prod_{j=1}^r\ell_{(j)}\) using increasing order, and
\[
 G=\frac{(\log_2 Y)^2}{2\log_2 P}.
\]
There is a deterministic algorithm listing **all** prime divisors \(v\le\sqrt n\) with \(S(v)\ge r\), in
\[
 U=(1+n^{1/4}2^{-G})\operatorname{poly}(L,K,\log(2X))
 \tag{1}
\]
bit operations. In particular it decides whether any such factor exists. On a semiprime it computes the canonical bit on every written panel. On any composite it returns a certified canonical zero on an empty list, or a verified proper divisor on a nonempty list. The latter divisor can differ from the least prime. All coordinates and the threshold can be specified in advance without providing their random generation history or any native factor.

Use CRT to compile a single monic quadratic \(F(Z)=Z^2+C Z+D\) with \(C=c_i\) and \(D=\epsilon_i n\) modulo \(\ell_i\). For \(x\mid n\) and \(\ell_i\nmid n\), multiplication by the unit \(x\) gives
\[
 \ell_i\mid F(x) \quad\Longleftrightarrow\quad c_i+x+\epsilon_i(n/x)=0\bmod\ell_i .
\]
Consequently \(S(x)\ge r\) implies \(\gcd(F(x),P)\ge Y\). Apply the degree-dependent polynomial gcd window theorem with native row \((n,Z)\) and one quadratic row \((P,F)\). The moduli are coprime. The theorem lists every divisor in a width-\(W\) block for which
\[
 \frac{(\log_2 x)^2}{L}+
 \frac{(\log_2\gcd(P,F(x)))^2}{2\log_2 P}\ \ge\ \log_2 W+8.
\]
It tries all multiplicity profiles for the two rows in polynomial time per block. In particular it needs no subset of successful primes. Its integer certificate consists of polynomials in both powers of the ideals \((n,Z)\) and \((P,F)\). Their evaluations have the corresponding divisibilities. Once an upper bound on a polynomial's absolute value is below that product, the integer value is zero and all integer roots in the block can be listed. The quadratic degree contributes the factor two in \(G\). [Degree-dependent polynomial gcd window theorem](https://github.com/sashakolpakov/wimmelbilder/blob/11f0420ab6bb077ca52f1858162725f9222d2f9e/research/2026-12-12-115744-026561Z-hourly-9b334537ec5d/polynomial-gcd-windows-for-input-defined-cyclotomic-multiples.md) · [Linear partial-gcd predecessor](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/partial-gcd-scores-in-a-single-divisor-window-lattice.md)

On a dyadic band \(2^h\le x<2^{h+1}\) up to \(\sqrt n\), use width roughly \(2^{h^2/L+G-10}\), capped at the band length. Use direct division for singleton blocks. Downward approximations of the exponent to within one bit, or rational log enclosures with this additive accuracy, suffice for the eight-bit margin. Since \(h-h^2/L\le L/4\), the band contains \(O(1+n^{1/4}2^{-G})\) blocks. Verify primality, divisibility, the centered range and the exact signed count on each candidate. Extra polynomial roots or a large gcd from fewer than \(r\) arms do not produce a false positive. This proves (1).

For an arbitrary hidden decomposition, the complete list certifies the existential question over centered prime factors. It cannot identify a privately chosen factor among several candidates. The canonical least-prime convention has a further exact algorithm. On a nonempty list, test integers in increasing order through its smallest member; the first divisor is \(p\). Return whether \(p\) belongs to the list. This costs at most \(\sqrt n\,\operatorname{poly}(L)\) extra on that panel.

## Paying for the canonical repair

For independent public coordinates, each fixed prime \(v\mid n\) has independent hit indicators with rates \(\theta_i\), since its distinguished coordinate is attained at \(a_i=-v\). No independence between *different* divisors is required. Let \(\tau_r\) be the public tail probability \(\Pr(\sum_i Z_i\ge r)\) of independent Bernoulli variables of rates \(\theta_i\). There are at most \(L\) distinct native primes. A union bound gives an exact joint sampler on all composite inputs, with expected bit cost
\[
 U+\min(1,L\tau_r)\sqrt n\,\operatorname{poly}(L).
 \tag{2}
\]
The sampler answers on the very panel it generated, including every panel sent to repair. The total variation distance of the same coordinates accompanied by an always-zero bit from the exact native record is precisely \(\tau_r\).

For an explicit polynomial-time range, take dyadic \(X\asymp L^2\) and all eligible primes in its band. The fixed-progression prime number theorem and removal of at most \(L\) native primes give \(K\asymp X/\log X\); deterministic enumeration here is polynomial in \(L\). For sufficiently large \(n\) choose \(r=\lceil3\sqrt{KL/\log_2 X}\rceil<K/2\). Then \(G\ge9L/4\), since \(\log_2 P\le2K\log_2 X\). With \(\mu=\sum_i\theta_i=O(1/\log X)\), the Chernoff bound \(\tau_r\le(e\mu/r)^r\) makes the repair term polynomial as well. Bounded initial sizes may use trial division. In this example the threshold is a vanishing fraction of the arms even though it is far out in the upper tail. More generally (1) reaches \(\exp(O(Q))\) with polynomially written parameters when \(G\ge L/4-O(Q)\); formula (2) separately accounts for exact canonical repair.

## What a lower pooled threshold reveals

Fix arm \(i\). Conditional on its distinguished value the threshold bit has mean \(\Pr(Z_{-i}\ge r-1)\); on each other attainable value it has mean \(\Pr(Z_{-i}\ge r)\), where \(Z_{-i}=\sum_{j\ne i}Z_j\). The signed gap
\[
 \pi_i=\Pr(Z_{-i}=r-1)
 \tag{3}
\]
is publicly computable by multiplying the Bernoulli generating polynomials. If \(\pi_i\ge\alpha>0\) throughout, then \(O(X\alpha^{-2}\log(2KX/\delta))\) independent native records suffice to identify every distinguished coordinate with probability \(1-\delta\). Indeed every attainable cell has probability at least \(1/X\); Chernoff bounds for its occupancy and Hoeffding bounds for its conditional mean give simultaneous estimation to less than \(\alpha/3\). Maximize within each arm. Polynomial processing per record suffices. If \(P>n^2\), CRT then gives the integer \(H=p^2+q^2\) from the residues \(c_{i,*}^2-2\epsilon_i n\). Both \(H+2n\) and \(H-2n\) are perfect squares. Their integer square roots recover \(p,q\), with final division for verification.

For OR, a negative record excludes its displayed coordinate on every arm at once. A false coordinate on arm \(i\) is excluded in one draw with probability \(\theta_i\prod_{j\ne i}(1-\theta_j)\). Thus in a full comparable large-prime band \(O(X\log(2KX/\delta))\) records suffice by a union bound. More generally for \(2\le r\le K/2\) in that band, expansion over size-\((r-1)\) hit subsets gives \(\pi_i\gg(c/(r\log X))^{r-1}\) for an absolute \(c>0\). Here \(K\asymp X/\log X\) and \(\prod_j(1-\theta_j)\gg1\) are required. With \(P>n^2\), \(X\le\exp(O(Q))\) and \(r(\log r+\log\log X)=O(Q)\), this yields a quarter-budget receiver given records of quarter-budget cost. A bounded public function \(f\) of the hit count has the same conditional-mean argument with gap \(\mathbb E[f(1+Z_{-i})-f(Z_{-i})]\), provided its magnitude is bounded below and its sign is used. These are statements about records retaining all posted coordinates. Marginalizing those coordinates leaves a score distribution computable from the public rates alone.

## Finite arithmetic

Two preregistered programs checked distinct certificates. The first reconstructs candidate symmetric traces \(H\) by a linear CRT lattice and then verifies the original signed equations. On the 239-bit input, reflecting all 96 distinguished coordinates gave a symmetric-trace root but zero qualifying signed factors. A planted 82-hit panel passed and an 81-hit panel failed. On \(385=5\cdot7\cdot11\), a panel qualifying \(7\) passed the existential test and failed the least-prime test. The square \(121\) passed both. Exhausting 256 independent hit patterns on eight smaller arms verified all 64 leave-one-out pivotal probabilities.

The second program used the direct quadratic and native linear ideal in one block over the full centered interval. Its signed candidate lists agreed with the grader on nine panels. Certified dimensions were three and six. On 224 arms, threshold 96 accepted the 96-hit panel, rejected 95 hits even though the polynomial returned the native prime, and certified an empty list for an independently generated public panel. Each finite certificate verifies its monic-base divisibility and exact coefficient norm. The finite implementation has a dimension cap and signals failure if no certificate is found; the complete asymptotic algorithm uses the cited multiplicity and dimension bounds.

A separate blind OR decoder received the numerical coordinates and one pooled bit on each of 16,000 panels for the 239-bit input. Its 12,972 negative records left exactly one candidate per arm across 53 primes from 263 through 919. CRT and two integer square roots returned the verified factor pair. Native factors were used only to generate the OR records and grade the tests. This last check measures the receiver; the high-threshold algorithm supplies a different bit.
