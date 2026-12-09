# Labeled prime readings with prescribed binary digits

On the good spatial table, a prime reading can have a prescribed prefix after its leading binary digit and a prescribed odd suffix. Both strings can have length comparable to the bit length of \(N\). The prime has polynomial bit length and costs polynomial expected work to generate. If its suffix is \(1\bmod 8\), any two different positive odd squareclasses through a public bound \(H\) disagree on nearly half the readings or more. With an arbitrary odd suffix, a separating family can be made from products with known prime factors. These are statements about the address of a spatial reading. The hidden label at an arbitrarily specified original residue modulo \(N\) and the corresponding additive Fourier frequency are separate quantities.

## Sampling an actual prime in the specified interval

Let \(N\ge3\) be odd, \(H\ge N\), \(M=2^b,\ b\ge3\), \(a\) an odd residue modulo \(M\), and \(0\le j<2^g\). Shorter suffixes may be extended to three bits. Condition on a good table. A fresh draw consists of a uniform unit \(x\bmod N\) and true labels \((x/s)\) for the table's squarefree conductors \(s\mid N\). The same table supplies independent draws. Its original setup probability, and the need to cap attempts when the table condition is unobserved, carry over. [Labeled-table source](known-prime-addresses-that-separate-factor-conductors.md)

Take \(S=\lceil\log_2(2NMH)\rceil+g\) and \(L=C S^3\), with a sufficiently large fixed positive integer \(C\). Inside
\[
 [2^L+j2^{L-g},\,2^L+(j+1)2^{L-g})
\]
trim inward to the nearest multiples of \(NM\), leaving \([X,X+Y)\). Thus \(Y\asymp 2^{L-g}\) and \(X\asymp2^L\), uniformly in \(j\). Every integer in the interval has prefix \(j\) in the \(g\) positions following the leading one. Draw a fresh labeled \(x\), compute the CRT lift \(c\in[0,NM)\) of \((x,a)\), and sample uniformly one of the \(Y/(NM)\) integers congruent to \(c\) in that interval. Keep it if it is prime. Repeat with fresh \(x\) on each rejection. Every eligible prime has the identical proposal probability \(NM/(Y\varphi(N))\). Its labels are preserved by \(W\equiv x\bmod N\). This produces the uniform law on these primes, without computing their number. Primality testing, sampling and all arithmetic cost polynomial bit work per proposal. [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12)

Here and below use the effective prime number theorem in arithmetic progressions with the possible exceptional term retained. For a reduced residue \(u\bmod Q\), the interval count has main term
\[
 \frac{I-\chi_*(u)I_\beta}{\varphi(Q)},\qquad
 I=\int_X^{X+Y}\frac{dt}{\log t},\qquad
 I_\beta=\int_X^{X+Y}\frac{t^{\beta-1}}{\log t}\,dt,
\]
and absolute error \(O(Xe^{-c_0\sqrt{\log X}})\). The second summand is present only for the one possible exceptional real character modulo \(Q\). This follows by subtracting the two endpoint formulas for the same modulus. Both endpoints are composite multiples of \(NM\). The constants in this form are absolute and the exceptional term is explicit in the theorem; the sampler never has to identify it. For all moduli \(Q\le MH^3\), the relative error after multiplying the absolute bound by \(\varphi(Q)/I\) is
\[
 O(MH^3\,2^g L\,e^{-c_1\sqrt L})=o(1)
\]
uniformly as \(S\) increases. Taking \(C\) sufficiently large bounds this error by any fixed small constant for every input in the stated range. [Montgomery and Vaughan, Corollaries 11.17 and 11.20](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=400) · [Strömbergsson, Theorem 15.6](https://www2.math.uu.se/~ast10761/analtalt08/www_notes.pdf#page=230)

For \(Q=M\), there is no exceptional term. Every nonprincipal real dyadic character is induced by one of the three primitive characters of conductor 4 or 8. On the positive real axis the Dirichlet series of each has positive sum, by grouping complete periods. For the character of conductor 4 each group is a positive difference. For the two characters of conductor 8 the signs in an odd block are \(++--\) or \(+--+\). The first block sum is positive by monotonicity, the second because \(t^{-\sigma}-(t+2)^{-\sigma}\) decreases strictly for real \(\sigma>0\). The principal character has no exceptional zero. The accepted-prime count is therefore \((1+o(1))I/\varphi(M)\). The acceptance probability is comparable to \(NM/(\varphi(N)\varphi(M)L)\), so \(O(L)\) fresh proposals suffice in expectation.

## One prime and a specified suffix

For two distinct squareclasses of positive odd \(h,h'\le H\), put \(D=\operatorname{sf}(hh')>1\), where \(\operatorname{sf}\) removes all even prime exponents. The product of their two candidate signs on each retained prime is \(\chi(W)=(W/D)\), since \(W>H\). This is a nonprincipal primitive real character of odd conductor \(D\le H^2\). For analysis only, sum the prime count at modulus \(MD\) over \(u=(a,z)\) with \(z\) running over the units modulo \(D\), weighting each term by \(\chi(z)\). The ordinary main term vanishes. The exceptional term vanishes as well unless the odd component of \(\chi_*\) equals \(\chi\). In that case the signed sum has main term
\[
                  -\psi(a) I_\beta/\varphi(M)
\]
for a real character \(\psi\) modulo \(M\). The total absolute error is \(O(\varphi(D)Xe^{-c_0\sqrt{\log X}})\). The bound just proved makes its ratio to the number of retained primes \(o(1)\), uniformly in the candidates and all the specified bits.

For \(a\equiv1\bmod8\), every possible \(\psi(a)\) is \(+1\), and \(I_\beta>0\). Thus \(\mathbb E\chi(W)\le o(1)\) and the two candidates disagree with probability at least \(1/2-o(1)\). This lower bound can be taken to be \(1/3\) uniformly by the choice of \(C\). In particular \(O(\log(H/\delta))\) independent neutral primes \(W_i\equiv1\bmod M\) separate every pair of squareclasses through \(H\) with probability at least \(1-\delta\). Use a union bound over at most \(H^2\) pairs. Their high-bit prefixes can all be prescribed.

There is a weaker single-prime guarantee for every odd \(a\). For any three distinct odd squareclasses represented through \(H\), use the common odd squarefree modulus \(E=\operatorname{rad}(h_1h_2h_3)\le H^3\). The three pair-difference characters on its unit group are nonprincipal and distinct. At modulus \(ME\) at most one of them is the odd component of the exceptional character. At least two pairs therefore have signed mean \(o(1)\) for any specified \(a,j\). With independent rows at that fixed address, the probability all three candidates agree on all rows is at most \((2/3)^m\). A union bound over triples gives at most two different squareclasses per observed sign vector with \(m=O(\log(H/\delta))\) rows. A possible exceptional contribution with \(\psi(a)=-1\) prevents the preceding one-sided proof from giving unique separation on every such single-prime progression.

## Products at any odd suffix

Fix a separating bank of neutral primes \(W_1,\ldots,W_m\). For any odd \(a\bmod M\) obtain one base prime \(W_a\equiv a\bmod M\) by the first procedure. For a fresh vector \(e\) of independent fair bits, form the fully factored positive integer
\[
                  V=W_a\prod_{i=1}^m W_i^{e_i}.
\]
It has suffix \(a\), and every true tag of \(V\) is computed by multiplying the observed prime tags. Its written bit length is \(O((m+1)L)\) for the construction above. The product generally has a different high-bit prefix from its constituent primes.

For every nontrivial class \(h\le H\), its bank sign vector is nonzero because the unit class is among the candidates. Different classes have different vectors. Thinking of these signs as bits, \((V/h)\) is the corresponding linear functional of \(e\) plus a fixed bit from \(W_a\). Hence it is an **exact fair sign** over the choice of \(e\). For any two distinct nontrivial squareclasses their two nonzero vectors are linearly independent over \(\mathbb F_2\), so the two signs are exactly independent. This holds conditional on the entire separating bank and on \(W_a\). The same bank may serve a sequence of suffix requests chosen from previous readings, provided each subset uses fresh bits.

There is a label-controlled version. On a good two-tag table for \(N=pq\), write \(s_1,s_2\) for its distinct nontrivial conductors. The product of these two characters has third nontrivial conductor \(\operatorname{sf}(s_1s_2)\le N\). The \(2\)-by-\(m\) matrix of the two observed neutral-bank tags has rank two on the separating event. Solving its two binary equations can impose **either sign independently** at the requested suffix. One solution uses at most two neutral primes in addition to \(W_a\), by choosing pivot columns. Sampling a uniform solution also has an exact interpretation. For a class \(h\) outside the squareclass span of \(s_1,s_2\), \(h\le H\), its bank vector lies outside their two-dimensional span: the four vectors in that span belong to the four actual classes \(1,s_1,s_2,\operatorname{sf}(s_1s_2)\), all represented through \(H\). Thus its reading remains a fair sign conditional on the two imposed labels. This permits a controlled measurement even though the table does not reveal the names of its conductors.

The bank gives an exact way to combine labeled spatial readings at a chosen *lifted integer* address. For a candidate supplied as an integer, its bank vector and its agreement are cheap to evaluate. Reading out the name of the matching conductor from those evaluations at quarter cost remains open. In particular, varying the imposed labels at fixed suffix does not measure a hidden sign at the particular residue \(a\bmod N\).
