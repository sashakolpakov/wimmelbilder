# The high-cusp portion of a divisor heat reading at height \(1/q\)

Let \(q=2^e\), \(e\ge0\) integral, and \(r\) be any residue modulo \(q\). Write \(e_m(v)=\exp(2\pi i v/m)\), \(\tau_a=(a+i)/q\), and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)\exp(2\pi i n\tau)=(1-E_2(\tau))/24\). The progression heat reading at time \(2\pi/q\) is \(q^{-1}\sum_{0\le a<q}e_q(-ra)A(\tau_a)\).

For rational \(H>1\), keep the numerators \(a\) for which some integral modular transformation of determinant one sends \(\tau_a\) to imaginary part at least \(H\). Write \(\mathcal C_H\) for this set. When \(1<H\le q\),
\[
 \frac{q}{288H}\ \le\ |\mathcal C_H|\ \le\ \min(q,3q/H).
\]
For integer \(b\ge1\) and \(H\ge 10(b+\lceil\log_2(2q)\rceil+1)\), the contribution
\[
 Z_H=\frac1q\sum_{a\in\mathcal C_H}e_q(-ra)A(\tau_a)
\]
is computable to absolute error \(2^{-b}\) in deterministic bit work
\[
 (1+\sqrt{q/H})\operatorname{poly}(b,\log(2q),\operatorname{bits}(H)).
\]
For \(H>q\) the set is empty. Taking the displayed integer precision threshold for \(H\) fixes its description from \(b,q\). The count concerns Fourier numerators. Their partial sum can have cancellation, and the complementary numerators still contribute to the progression reading.

## The exact disk and its population

A reduced rational cusp \(h/c\) with \(c>0\) uses a matrix with bottom row \((c,-h)\). Put \(k=ca-qh\). Its transformed height is
\[
 \frac{\Im\tau_a}{|c\tau_a-h|^2}=\frac{q}{k^2+c^2}.
\]
Changing the top row adds an integer to the transformed argument. Replacing \(a\) by \(a+q\) replaces \(h\) by \(h+c\) for the same \(k\). Thus we can fix \(0\le a<q\) and take all integer \(h\), including \(0\) at \(c=1\). A bottom row with \(c=0\) leaves the height \(1/q<H\).

Set \(R=\sqrt{q/H}\). Two pairs \((k,c),(k',c')\) in the closed disk of radius \(R\) for the same numerator satisfy \(q\mid c'k-ck'\). The absolute determinant is at most \(R^2=q/H<q\), so it vanishes. Hence \(h/c=h'/c'\), and primitivity with positive denominators forces the pairs to agree. This also gives unique ownership at equality with the threshold. For each \(1\le c\le R\), let \(g=\gcd(c,q)\). Each possible \(k\) is a multiple of \(g\) with at most \(g\) lifts \(a\bmod q\). Dropping primitivity gives at most \(g(1+2R/g)\le3R\) lifts per \(c\), proving the upper bound. If \(R<1\) there is no such \(c\).

For \(R\ge2\), take \(D=\lfloor R/2\rfloor\), odd \(c\le D\), and \(1\le k\le D\) coprime to \(c\). Each gives \(a=[c^{-1}k]_q\) and \(h=(ca-k)/q\) coprime to \(c\). These pairs lie inside the disk and give different \(a\) by uniqueness. There are at least \(D^2/2\) pairs before imposing coprimality. Those with a common odd prime are at most \(D^2\sum_{j\ge3}j^{-2}\le4D^2/9\), by the integral comparison after \(j=3\). At least \(D^2/18\ge R^2/288\) pairs remain. For \(1\le R<2\) the numerator \(a=0\) already supplies the cusp \(h/c=0/1\), which suffices.

## Summing all qualifying cusps, including even denominators

The transformation law is \(E_2(\gamma\tau)=(c\tau-h)^2E_2(\tau)-(6i/\pi)c(c\tau-h)\). For a selected pair, replacing \(E_2(\gamma\tau_a)\) by its constant term \(1\) accordingly replaces \(A(\tau_a)\) by
\[
 B_c(k)=\frac1{24}\left[1-\frac{q^2}{(k+ic)^2}
                              -\frac{6icq}{\pi(k+ic)}\right].
\]
For \(H>1\), \(\sum_{n\ge1}\sigma_1(n)e^{-2\pi nH}\le2e^{-2\pi H}\), since \(\sigma_1(n)\le n^2\). The absolute error in \(Z_H\) is at most \(2q^2e^{-2\pi H}\), using \(|k+ic|\ge1\) and \(|\mathcal C_H|/q\le1\). At the stated precision threshold this is below \(2^{-b-2}\). [Weight-two transformation and heat normalization](simultaneous-additive-twists-of-broad-product-resolvents.md#the-cusp-and-the-regularized-primitive) · [Zagier, transformation of \(E_2\)](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

For a fixed \(c\le R\), compute \(K_c=\lfloor\sqrt{q/H-c^2}\rfloor\) by rational comparisons and integer square root. Insert \(\sum_{d\mid\gcd(h,c)}\mu(d)\) to enforce primitivity. For \(d\mid c\), the terms with \(d\mid h\) have \(k=d g j\), where \(c'=c/d,\ g=\gcd(c',q)\), and satisfy
\[
 a\equiv\overline{c'/g}\,j\pmod {q/g},\qquad |d g j|\le K_c .
\]
Indeed \(d\mid h\) is equivalent, for \(k=ca-qh\), to \(ca\equiv k\bmod qd\). Summing \(e_q(-ra)\) over the \(g\) lifts gives zero unless \(g\mid r\). When \(g\mid r\) the contribution of this divisor to the unnormalized sum is
\[
 \mu(d)g\sum_{|d g j|\le K_c}
       e_{q/g}\!\left(-(r/g)\overline{c'/g}\,j\right) B_c(dg j).
\]
For \(q/g=1\) use the constant character one. This formula includes \(k=0\), even \(c\), and \(r=0\). It contains only a linear character in the interval variable.

The poles of \(B_c(k)\) lie at \(-ic\). Partition the real \(k\)-range into a central interval \([-c,c]\) and the two dyadic tails \(2^\ell c\le |k|\le 2^{\ell+1}c\). Split each interval into sixteen panels, clip to \([-K_c,K_c]\), and assign boundary sites once. At a panel midpoint \(k_0\), a complex disk of radius \(\max(c,|k_0|)/2\) stays at least that far from the pole. Its real half-panel uses at most half the disk radius. The modulus of \(B_c\) on the disk is \(O(q^2)\). Taylor polynomials of degree \(O(b+\log(2q))\) therefore give any required pointwise error \(2^{-b}q^{-O(1)}\). This pays for the lifted terms before Möbius cancellation, since their total number counted with multiplicities is at most \(3R\sum_{c\le R}\sum_{d\mid c}1=O(R^2(1+\log(2R)))\).

Each polynomial times a linear character sums over an integer interval in polynomial bit work. For example, split the interval length in binary and concatenate blocks using the binomial shift for powers of \(j\) and the multiplicative shift for the character. This requires \(O(\log(2q))\) block operations per moment of polynomial degree. The endpoints, roots of unity, and explicit Taylor coefficients require only polynomial precision because products of shift factors along a doubling path have logarithmic magnitude \(O((b+\log(2q))\log^2(2q))\). The value of \(\pi\) and the character phases can be approximated with these guard bits. Sieving divisors and their Möbius values through \(\lfloor R\rfloor\) takes \(O(R\operatorname{polylog}(2q))\) work. Their total number of appearances is \(O(R(1+\log(2R)))\), giving the asserted evaluation bound without listing the qualifying Fourier numerators individually.
