# Balanced prime pairs with a large prime dividing both predecessors

For a balanced semiprime \(N=pq\), a divisor \(d\) of \(G=\gcd(p-1,q-1)\) gives the congruence \(p+q\equiv N+1\pmod{d^2}\). At \(d\asymp N^{1/4}\) this leaves only a bounded number of possible sums. We construct inputs at essentially this threshold where one prime accounts for all but \(O(\log\log N)\) of \(\log G\). Every small-prime search on \(N-1\) misses that prime. The construction permits prescribed residues of the two factors.

## Statement

Fix \(A\ge0\). Write \(L=\log X\). There is a constant \(C=C(A)>0\) such that, with \(R=\sqrt X/L^C\), the following holds for all sufficiently large \(X\). Choose any integer \(1\le W\le L^A\) and units \(a,b\bmod W\). One may take \(W=1\) for the result without congruence conditions. There are

\[
  \gg_A \frac{X^2}{R\,\varphi(W)^2 L^3}
\]

distinct semiprimes \(N=pq\) with \(X<p\le5X/4\), \(3X/2<q\le7X/4\), \(p\equiv a\pmod W\) and \(q\equiv b\pmod W\). For each there is a prime \(R<t\le2R\) dividing \(N-1\) exactly once, with

\[
   G=t h,\qquad 1\le h\le L^{2A+4}.
\]

Consequently \(\log G=\tfrac14\log N+O_A(\log\log N)\). Every divisor of \(G\) supported on primes at most \(R\) is at most \(L^{2A+4}\). If the integer \(t\) were supplied, the congruence for \(p+q\) would give only \(O_A(L^{2C})\) candidates. The count is an existence theorem at each scale. It does not assert that this family has positive density among all balanced semiprimes.

## Counting the progressions

For either of the two specified prime intervals \(I\), put \(V_I=\int_I du/\log u\asymp X/L\). For any fixed \(B>0\) the Bombieri–Vinogradov theorem, applied at the two endpoints and converted to prime counts by partial summation, gives a constant \(C_0(B)\) for which

\[
 \sum_{m\le\sqrt X/L^{C_0(B)}}\ 
 \max_{(z,m)=1}\left|\pi(I;m,z)-V_I/\varphi(m)\right|
 \ll_B X/L^B .
\]

Here \(\pi(I;m,z)\) counts primes of \(I\) in the indicated residue class. The maximum permits a different residue for every modulus. The logarithmic power in the modulus range matters for placing \(t\) within a power of \(\log X\) of \(\sqrt X\). [Kedlaya, Theorem 17.1](https://kskedlaya.org/ant/chap-bombieri.html#thm-bombieri)

Take \(B>A+4\) and \(C>C_0(B)+A+1\). Each prime \(R<t\le2R\) exceeds \(W\), and \(tW\) lies in the range of the theorem. On the first prime interval impose residues \(1\bmod t\) and \(a\bmod W\). On the second impose \(1\bmod t\) and \(b\bmod W\). The Chinese remainder theorem gives a unit class in each case. Both main terms are at least \(cX/(R\varphi(W)L)\) for an absolute \(c>0\). Each prime \(t\) where either count falls below half this lower bound costs at least \(cX/(2R\varphi(W)L)\) in one of the two error sums. Since the moduli \(tW\) are distinct, there are at most

\[
 O_B\big(R\varphi(W)L^{1-B}\big)=o(R/L)
\]

such primes. The prime number theorem gives \(\gg R/L\) primes in this band. Thus \(\gg R/L\) choices of \(t\) each give \(\gg X^2/(R^2\varphi(W)^2L^2)\) prime pairs by independent selection from the two intervals.

## Controlling the rest of the common divisor

For one such \(t\) write \(i=(p-1)/t\), \(j=(q-1)/t\) and put \(U=2X/R\). Both indices lie between 1 and \(U\). For \(K=L^{2A+4}\) the number of **all integer pairs** in this range whose gcd exceeds \(K\) is at most

\[
   \sum_{K<e\le U}\lfloor U/e\rfloor^2\ll U^2/K .
\]

Taking \(e=\gcd(i,j)\) includes each discarded pair. We can also discard the pairs where \(t^2\mid N-1\). Since \(N-1=t(i+j)+t^2ij\), this amounts to discarding \(i+j\equiv0\pmod t\), at a cost of at most \(U(1+U/t)\) pairs. Both upper bounds are \(o(U^2/(\varphi(W)^2L^2))\), so at least half the prime pairs for each good \(t\) survive for large \(X\). On these pairs \(G=t\gcd(i,j)\), as asserted. A surviving pair cannot occur for two distinct primes \(t\) from the band, since their product exceeds \(R^2>2RK\ge G\). The separated intervals also fix the order of the two factors. Multiplying the pair count by the number of good \(t\) proves the stated lower bound.

## What the input residues reveal

Fix a unit residue \(n\bmod W\). At every odd prime \(\ell\mid W\) where \(n\equiv1\pmod\ell\), prescribe independently whether \(\ell\) should divide \(G\). For each prime power \(\ell^v\parallel W\) in this prescription choose \(a\equiv1\pmod{\ell^v}\) for inclusion and \(a\equiv-1\pmod{\ell^v}\) for exclusion. Choose \(a\) to be a unit at the other prime powers and set \(b\equiv n/a\pmod W\). Then \(ab\equiv n\pmod W\), while the selected classes realize exactly the prescribed pattern. The count above applies to each pattern separately, uniformly in the permitted moduli. A rule using only \(N\bmod W\) must give the same response on these inputs.

In particular, let \(B_N=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), with a fixed implied constant. For large \(X\) this is less than \(R\), so even the whole \(B_N\)-smooth part of \(N-1\) has common overlap with \(G\) at most \(L^{2A+4}\) on this family. The separated intervals also give \((p+q)/2-\sqrt N=(q-p)^2/[2(p+q+2\sqrt N)]\gg X\), the distance that a direct Fermat search must cover.

Given the prime factorization of \(N-1\), the required prime is among the \(O(1)\) factors of size at least \(R\), since \(\log N/\log R=O(1)\). One can dispense with knowing \(X\) by testing all the listed prime factors above \(N^{1/4}/(\log N)^{C+1}\). This includes \(t\) for large \(X\). For each candidate test every plausible value of \(p+q\) in its residue class modulo the square, verifying the discriminant and the product. The total work after the supplied factorization is polynomial in \(\log N\). The counting argument gives no runtime bound for locating a sufficient prime factor of \(N-1\) from \(N\) alone.
