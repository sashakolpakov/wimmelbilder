# Input-polynomial exponents and the predecessors of balanced primes

Alexander Kolpakov — Thanksgiving 2026

One way to use angular observations of a native divisor-gap pair is to look for an exponent divisible by the predecessor of a hidden prime. The exponent can be chosen after inspecting the input. We quantify how often a specified family of such choices can work, and how often its random modular powers can yield an incidental split.

Fix a size band \(X\le p,q\le2X\) and draw \(p,q\) independently and uniformly from the primes in the band. Set \(n=pq\), \(L=\log X\) and \(Q=L^{1/4}(\log L)^{3/4}\). Supply a band-dependent list of nonzero integer polynomials \(F_i\). Suppose the number of polynomials, the sum of degrees, and the total bit length of their coefficients are each at most \(S=\exp(O(Q))\). All coefficients are fixed before the particular prime pair is drawn. At execution one may select any listed polynomial using the full input, or move among them adaptively. A branch or factor of a formula may be included by counting its own polynomial in the list.

Put \(B=\exp(\sqrt L)\). With probability at least
\[
                      1-\exp(-(1-o(1))\sqrt L),
\]
**both** hidden primes \(a=p,q\) have a prime \(r_a>B\) dividing \(a-1\) such that \(r_a\nmid F_i(n)\) for every \(i\). The same conclusion, with the same exponent, holds on uniformly unordered prime pairs or on distinct prime pairs. The witnesses can depend on the hidden primes. The proof does not require finding them.

## Counting the exceptional inputs

The number of integers up to \(2X\) having all prime factors at most \(B\) is at most
\[
   (2X)^\alpha\prod_{r\le B,\ r\text{ prime}}(1-r^{-\alpha})^{-1},
   \qquad \alpha=1-1/\log B .
\]
This follows by summing \((2X/j)^\alpha\) over all integers supported on those primes. The Euler product is \((\log B)^{O(1)}\). Indeed, \(r^{-\alpha}\le e/r\); the prime-square and higher-log terms are uniformly bounded for large \(B\) because \(\alpha\ge3/4\). Also \(\sum_{r\le B}1/r\le e\log\zeta(1+1/\log B)\le e\log(1+\log B)\). Thus the number of eligible primes with a smooth predecessor is bounded by \(X\exp(-\sqrt L+O(\log L))\). Dividing by the number of band primes costs \(O(L/X)\) by the prime number theorem. [NIST Digital Library of Mathematical Functions, §27.2](https://dlmf.nist.gov/27.2#E3).

Next remove band primes congruent to 1 modulo an \(r>B\) that divides the content of some \(F_i\). There are at most \(O(S)\) such primes \(r\), because the contents divide nonzero written coefficients. Each removes at most \(X/B+1\) integers from the band. For each remaining \(p\) whose predecessor has a large prime factor, choose one such factor \(r\) of \(p-1\). Every \(F_i\bmod r\) is a nonzero polynomial. Since \(p\equiv1\bmod r\),
\[
                          F_i(pq)\equiv F_i(q)\pmod r.
\]
There are at most \(\deg F_i\) admissible residue classes for a root, and every such class contains at most \(X/r+1\) possible \(q\)'s. The chance, for this \(p\), that any listed value contains \(r\) is at most \(O(SL(1/B+1/X))\). Interchanging the two primes and taking a union proves the assertion. This bound includes choices resulting in \(F_i(n)=0\), although a zero exponent cannot be used to produce an exclusion certificate.

## Consequences for the physical angle and modular-power tests

Let \(p\) now denote the least hidden prime and \(s=(p-1)/2\). The first and third gap coordinates, before their physical rounding on any compatible pad, can be written \((\{sV\},\{(s-1)V\})\) with one uniform real \(V\). Indeed one can take \(V=\{2(n/p)U\}\) for the original physical rank \(U\). At a fixed first coordinate \(x=\{sV\}\), the second is a translated uniform \(s\)-point grid on the circle, by writing \(sV=j+x\). Multiplication by an integer \(k\ne0\) leaves a translated grid of size \(s/\gcd(s,k)\). For \(k=F_i(n)\) on a good input, the odd prime \(r_p\mid s\) misses \(k\). Each such grid has more than \(B\) sites. The conditional probability of any circular interval differs from its length by at most \(1/B\), uniformly in \(x\) and both interval endpoints. A partition into \(J\) written intervals therefore has label law within \(J/B\) of its uniform-angle reference in total variation. This conclusion continues to hold upon integrating over any exposed finite first-coordinate observation. For adaptive queries on fresh physical ranks, sum the per-query bounds. Correlations between several harmonics of the same second coordinate require a joint argument.

On these same inputs, consider a fresh uniformly random base modulo \(n\). Its initial nonunit probability is at most \(2/X\). Conditional on being a unit, the probability that it is a root of \(z^{2|F_i(n)|}=1\) modulo the hidden prime \(a\) is
\[
                    \frac{\gcd(2|F_i(n)|,a-1)}{a-1}\le 1/r_a<1/B ,
\]
by cyclicity of the multiplicative group. For any divisor \(e\) of \(|F_i(n)|\), either sign condition \(z^e=\pm1\bmod a\) implies this root-group membership. This includes each integral exponent in the halving ladder for \(|F_i(n)|\). A list of \(T\) fresh bases and any choice or reuse among the written exponents has split probability at most \(2T/X+2TS/B\), even if the choices use earlier outputs. For \(T=\exp(O(Q))\), averaging the bad-input probability still gives \(\exp(-(1-o(1))\sqrt L)\). This concerns those specified modular-power gcd exits and a uniform pool of bases. Algorithms constructing other gcd arguments or exponents from the individual input have additional options.

The obstruction allows a genuine positive case. A short list for which some \(p-1\mid 2t|F_i(n)|\) occurs can be tested using unit powers and their halving ladders. Any proper gcd is checked directly. Including a written range of multipliers \(t\) with quarter-size total data leaves the population estimate above valid. Establishing an input-dependent exponent supply beyond this menu, or using a different source with a verified all-input cost, remains necessary for this route.

## Finite census

The replay used the fifteen exponents \(2tF(n)\) with \(t\in\{1,3,7\}\) and \(F(z)\in\{1,z-1,z+1,z^2-1,30(z-1)\}\). For each unordered pair, including squares, direct tests at both prime predecessors were checked by modular polynomial evaluation at each prime power dividing the predecessor. The three bands starting at 128, 512 and 2,048 gave 1,072,980 comparisons. In the largest band 1,278 of 32,640 pairs had a listed exponent divisible by the smaller prime's predecessor; 1,879 pairs hit at least one predecessor. The finite witness check used \(B=11\). Its root and smooth branches were exercised; none of these coefficients has a content prime above 11. The asymptotic conclusion follows from the counting argument.
