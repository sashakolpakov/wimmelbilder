# A bounded elliptic-curve trial on balanced prime pairs

Let \(X=2^j\) tend to infinity, take \(p<q\) uniformly among the pairs of primes in \([X,2X)\), and set \(N=pq\). For a fixed positive constant \(c\) take an integer cutoff \(B\) with
\[
 \log B=(c+o(1))(\log X)^{1/4}(\log\log X)^{3/4},\qquad
 u=\frac{\log X}{\log B}.
\]
Write \(\rho\) for the Dickman function. A bounded trial using at most two elliptic curves splits \(N\) with joint probability \(\gg \rho(u)/\log X\) in \(O(B(\log X)^3)\) bit operations. The joint probability averages over the input pair and the algorithm's coins. Its proved lower bound has logarithm \(-(1+o(1))u\log u\). This is an application of classical ECM and analytic estimates.

The scale can be chosen from \(N\) alone. For example, tabulate \(B_j=2^{\lceil(j\lceil\log_2(j+1)\rceil^3)^{1/4}\rceil}\), which realizes a fixed positive \(c\). For the displayed input law, \(X\le\sqrt N<2X\), so \(j=\lfloor\log_2\sqrt N\rfloor\) is recovered exactly by integer comparisons. Run the single two-curve trial at \(B_j\). The total cost is \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), and every returned divisor is verified by exact division.

## Count smooth centers first

Write \(\Psi(x,B)\) for the count of positive \(B\)-smooth integers up to \(x\). For each fixed \(a>0\),
\[
 \Psi(aX,B)=(a+o(1))X\rho(u).
\]
Indeed \(\log B\gg(\log\log X)^2\), so Hildebrand's global estimate applies. The shift in the Dickman argument is \(O(1/\log B)\), and \(\log(u+1)/\log B=o(1)\). The Dickman ratio estimate makes the shift a relative \(1+o(1)\) change. Also \(\rho(u)=\exp(-(1+o(1))u\log u)=X^{-o(1)}\). [Hildebrand and Tenenbaum, Theorem 1.1, Lemma 2.2 and Corollaries 2.3–2.4](https://www.numdam.org/item/JTNB_1993__5_2_411_0/)

Consequently there are \((1/10+o(1))X\rho(u)\) smooth integers \(m\in[11X/10,6X/5]\). For all but \(O(X^{1-\eta})\) integer centers in that interval, \((m,m+\sqrt m]\) contains \(\gg\sqrt X/\log X\) primes, for an absolute \(\eta>0\). To see this, use monotonicity of the exceptional-set exponent and the unconditional saving at \(1/6+\Delta\) for a sufficiently small fixed \(\Delta>0\). These give \(\mu(1/2)<1\). The definition uses a fixed relative error in the von Mangoldt sum over real centers. Each integer center where the sum is below \(\sqrt m/2\) contributes the disjoint interval \([m,m+1/4]\) to the real exceptional set with relative error \(1/3\), up to endpoints. Moving the interval ends this distance changes the sum by \(O(\log X)\). There are \(O(1)\) squares in each such interval, and the total number of powers with exponent at least three up to \(3X\) is \(O(X^{1/3}\log X)\). Their total possible von Mangoldt contribution is \(o(\sqrt X)\). [Bazzanella and Perelli, definition of \(\mu\), Corollary 1(i) and Theorem 2(i)](https://iris.polito.it/retrieve/handle/11583/1397856/44327)

Discarding all exceptional centers leaves \(\gg X\rho(u)\) smooth centers. If \(p\in(m,m+\sqrt m]\), then \(|m-p|<\sqrt p\). Let \(S_p\) count \(B\)-smooth integers in \((p-\sqrt p,p+\sqrt p)\). Reversing the order of counting gives
\[
 \sum_{11X/10<p<13X/10} S_p
 \gg X^{3/2}\rho(u)/\log X .
\]
The sum ranges over primes. Removing \(S_p\le2\) costs \(O(X/\log X)\).

There is a matching upper bound for \(\sum_{X\le p<2X}S_p\). All contributing smooth centers lie in \([X/2,3X]\), which has \(O(X\rho(u))\) of them. For each center, every contributing prime lies in an interval of length \(4\sqrt X\). The Brun–Titchmarsh inequality with modulus 1 bounds its prime count by \(O(\sqrt X/\log X)\).

## Actual trial and the size of its guarantee

Use Lenstra and Pomerance's ECM with integer parameters \(a=y=N,\ w=B,\ h=2\). For \(S_p\ge3\), Theorem 7.1 gives the lower bound \(1-c_6^{2S_p/(\sqrt p\log N)}\), with \(0<c_6<1\), in time \(O(B(\log N)^3)\). Take the lower bound to be zero for \(S_p<3\). Since \(S_p\le 2\sqrt p+1\), for large \(X\) the positive bound is comparable to \(S_p/(\sqrt X\log X)\). Every prime \(q\in[3X/2,2X)\) works with each prime counted in the lower-bound sum. The prime number theorem gives \(\asymp X/\log X\) choices of \(q\) and \(\asymp X^2/(\log X)^2\) possible input pairs. The lower and upper smooth-count bounds therefore place the **average of the theorem's success guarantee** between constant multiples of \(\rho(u)/\log X\). The actual success probability inherits the lower inequality. [Lenstra and Pomerance, §7, Theorem 7.1, p. 501](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf#page=19)

For a bounded implementation with fair bits, independently draw six integers of \(\lceil\log_2 N\rceil\) bits, two triples \((a,x,y)\). If any integer exceeds \(N-1\), end this trial. Acceptance has probability at least \(2^{-6}\), and conditional on acceptance the two triples have the exact independent uniform law. Use Lenstra's original schedule running through all integers \(2\le r\le B\) in increasing order. Multiply by \(r\) repeatedly up to the exponent in (2.4), using binary double-and-add for each multiplication. Corollary (2.8) gives the same lower estimate with the Hasse interval centered at \(p+1\). Translating an open interval by one changes the count by at most one. Dropping \(S_p\le4\) in the lower sum and incorporating the factor \(2^{-6}\) preserves the result for this explicit schedule. [Lenstra, algorithms (2.3)–(2.5), Corollary (2.8) and time analysis (2.9)](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1987c/art.pdf)

There is also a uniform limitation on that particular guarantee. Every smooth \(m\) counted by \(S_p\) has a smooth divisor \(d\in(\sqrt p/B,\sqrt p]\). Multiply its prime factors, with their multiplicities, until crossing \(\sqrt p/B\). At most \(2B+1\) multiples of each such \(d\) lie in the interval. Thus
\[
 \frac{S_p}{\sqrt p}
 \le (2B+1)\,\frac{\Psi(\sqrt p,B)}{\sqrt p}
 \le \exp\bigl(-(\tfrac12-o(1))u\log u\bigr)
\]
uniformly for \(p\in[X,2X)\), by the same global smooth-number estimate at \(\sqrt p\) and \(\log B=o(u\log u)\). Even increasing \(h\) to \(\exp(O((\log X)^{1/4}(\log\log X)^{3/4}))\) leaves the theorem's displayed certificate at most \(\exp(-(\tfrac12-o(1))u\log u)\). This upper bound concerns the certificate. Additional ways ECM can split \(N\) are outside the count.

One input-level consequence follows by combining the lower average with this uniform upper. A fraction at least \(\exp(-(\tfrac12+o(1))u\log u)\) of the prime pairs have per-input guaranteed success \(\gg\rho(u)/\log X\). To see this, discard values below half the lower bound on the mean, and bound each remaining value by the uniform upper divided by a constant multiple of \(\log X\). Repeated independent trials on a fixed input require a bound on that input's own success probability.

## Small least prime factors

For every individual semiprime, Lenstra, Pila and Pomerance's Corollary 1.2 finds all prime factors up to \(v\) with probability at least \(1/2\) in \(L_v[2/3,O(1)](\log N)^3\) bit operations. Thus the quarter budget covers every semiprime with least prime factor satisfying
\[
 \log p\le C(\log N)^{3/8}(\log\log N)^{5/8}
\]
for fixed \(C\). Set \(\log v\) at this threshold and repeat independently. The exponents give \((\log v)^{2/3}(\log\log v)^{1/3}=O((\log N)^{1/4}(\log\log N)^{3/4})\). This is a direct specialization of the previously used genus-two algorithm. Its smoothness theorem uses a different cutoff from the one in this balanced-pair trial. The near-square-root intervals in recent all-interval smooth-number results also require much larger smoothness thresholds. [Primary algorithm, p. 397](https://math.dartmouth.edu/~carlp/hyperI.pdf) · [Genus-two order distribution](https://people.maths.ox.ac.uk/pila/HyperII.pdf) · [Prior local use](../wimmelbilder/notes/implicit-base-recognition.md) · [Jain, Theorem 1.2](https://doi.org/10.1093/qmath/haag010)
