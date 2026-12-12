# Factor recovery from exponentially thin quadratic mean-square windows

Alexander Kolpakov — Thanksgiving 2026

There is an absolute \(c>0\) for which the following scalar operation suffices for complete integer factorization. On an odd nonsquare \(w\), read
\[
 A_w(j)=\frac1w\sum_{t\bmod w}\left|\sum_{i=-j}^j(-1)^i e^{2\pi i t i^2/w}\right|^2
\]
with absolute error at most one, **only** at integer indices in the range
\[
 1\ \le\ j^2/w\ \le\ 1+\exp(-c\sqrt{\log w}).                    \tag{1}
\]
An input \(N\) requires only two moduli and logarithmically many scalar calls per recursive block. Each modulus has \(O(\log N)\) bits. The additional bit work is polynomial. This preserves a uniform \(L_N[1/4,O(1)]\) bound for the proposed operation. The construction does not require the factorization of the auxiliary moduli.

For \(j^2<2w\), let \(C_w(j)\) count positive pairs \(d<e,\ de=w,\ d+e\le2j\). Orthogonality in \(t\) gives \(A_w(j)=1+4j-8C_w(j)\). Equal magnitudes of \(i\) contribute \(1+4j\). Distinct magnitudes can collide only when \(i^2-k^2=w\), where \((d,e)=(i-k,i+k)\) for \(i>k>0\). All eight ordered signed pairs have weight \(-1\). The nonsquare hypothesis excludes \(k=0\). Thus a call gives the integer count by rounding, and \(j^2<w\) gives count zero without a call.

## A common padding integer

Remove 2 and 3, handle primes, and consider a remaining composite \(n\). Define the square
\[
 M_k=\prod_{i=1}^k \big((2^i+1)(2^i+3)\big)^2 .
\]
Use the largest \(k\) for which \(M_k^4\le n\), and put \(M=M_k\). We can treat the bounded range \(k<2\) directly. The logarithm of \(M_k\) is \(\Theta(k^2)\), by summing the binary lengths of the factors, so \(k=\Theta(\sqrt{\log n})\). If \(\gcd(M,n)>1\) it is already a proper divisor since \(M<n\). Otherwise every auxiliary factor below is coprime to \(n\).

Every real \(v\in[-\log3,\log3]\) has a divisor ratio \(D/E\), \(DE=M\), with
\[
 |\log(D/E)-v|\le 2^{1-k}.                                      \tag{2}
\]
For each \(i\) put \(\nu_i=\log((2^i+3)/(2^i+1))\). The two identical copies of the pair have three assignments to the two sides giving log ratios \(-2\nu_i,0,2\nu_i\). These three points cover \([-3\nu_i,3\nu_i]\) within distance \(\nu_i\). At the first stage \(3\nu_1=3\log(5/3)>\log3\). At each later stage the previous residual has magnitude at most \(\nu_{i-1}<2\nu_i\), since \((1+2/(2^i+1))^2>1+2/(2^{i-1}+1)\). Choosing the closest of the three points leaves a final error at most \(\nu_k<2^{1-k}\). This argument certifies the existence of the pair. The algorithm neither knows the target \(v\) nor enumerates assignments or divisors of \(M\).

## Removing the pairs that do not give a factor

Take \(S\) to be the smallest odd integer at least \(\lceil\log_3 n\rceil+1\). Fix the two moduli
\[
 \kappa=3^S M,\qquad w=n^2\kappa,\qquad \eta=4^{\,1-k}.
\]
Both moduli are odd nonsquares, since the valuation of \(\kappa\) at 3 is odd. We have \(\kappa<27n^{5/4}\) and \(w<27n^{13/4}\). Define the integer upper index \(J=\lfloor\sqrt{w(1+\eta)}\rfloor\) using rational arithmetic. Because \(k=\Theta(\sqrt{\log n})\), for some fixed \(c>0\) and all sufficiently large \(n\), \(\eta\le\exp(-c\sqrt{\log w})\). The same inequality holds with \(\kappa\) in place of \(w\).

At any nonnegative \(j\le J\) the number of pairs contributing to \(C_w(j)\) for which at least one operand gives a proper nontrivial gcd with \(n\) is exactly
\[
 B(j)=C_w(j)-C_\kappa(\lfloor j/n\rfloor).                        \tag{3}
\]
Indeed the smaller operand of a contributing pair is at least \(j-\sqrt{j^2-w}>(\sqrt2-1)\sqrt w\) when \(w\le j^2<2w\). This exceeds \(\kappa\) for sufficiently large \(n\), because \(\sqrt w=n\sqrt\kappa\) and \(\kappa<27n^{5/4}\). An operand coprime to \(n\) would divide \(\kappa\), which is therefore impossible. If neither operand gives a proper gcd, both are multiples of \(n\). Dividing both by \(n\) gives exactly a \(\kappa\)-pair at the second cutoff in (3), since the half-sum of two odd integers is an integer. Conversely every such pair gives a pair to subtract. Both calls needed by (3) fall within their respective ranges (1) when above threshold, since \(\lfloor j/n\rfloor^2/\kappa\le j^2/w\). Below threshold the corresponding term is zero.

To prove that the fixed pair of moduli suffices, fix a prime \(p\mid n\) with \(p\le\sqrt n\); it is used only in the proof. An odd \(1\le s\le S\) satisfies \(1/3\le p^2/3^s\le3\). Apply (2) to its logarithm. The operands
\[
 d=(n/p)\,3^{(S+s)/2} D,\qquad e=np\,3^{(S-s)/2} E
\]
satisfy \(de=w\), \(\gcd(d,n)=n/p\), and \(|\log(d/e)|\le2^{1-k}\). Their half-sum \(i\) obeys
\[
 i^2/w=1+\sinh^2\!\left(\tfrac12\log(d/e)\right)\le1+\eta.
\]
Here \(\sinh(|x|/2)\le |x|\) for \(|x|\le1\). Thus \(B(J)>0\). The unknown \(s,D,E\) required no extra queries. Binary-search the least \(j\) with \(B(j)>0\). This works because \(B(j)\) counts an increasing set of actual pairs. The pair entering there is unique and equals \(j\pm\sqrt{j^2-w}\). Test both gcds and verify the split. This also handles repeated prime factors of \(n\), including perfect powers. Recursing after verified splits finishes in polynomially many calls and additional bit operations.

The previously available direct evaluation from short divisor intervals costs \(O((1+\sqrt{(j-\sqrt w)_+})\operatorname{polylog} w)\). At the top of (1), \(j-\sqrt w\) can still be of order \(\sqrt w\,\exp(-c\sqrt{\log w})\). This bound on direct evaluation therefore exceeds the desired complexity. The open operation is a uniform evaluation in the wider **absolute** range specified by the thin **relative** window (1).
