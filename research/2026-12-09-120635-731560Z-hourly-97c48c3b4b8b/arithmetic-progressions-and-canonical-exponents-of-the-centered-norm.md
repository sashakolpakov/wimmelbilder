# Arithmetic progressions and canonical exponents of the centered norm

Fix an odd integer \(n>1\), \(M=n^2\), and a low digit \(0\le u<n\). The stationary scalar \(U\bmod M\) has mass proportional to \(|\sum_{z^2=1\bmod M}e_M(Uz)|^2\), with \(e_m(t)=\exp(2\pi i t/m)\). Conditional on this low, write \(U=u+nj\). Let \(Y=[aj+b]_n\) be the canonical integer in \([0,n)\) for any supplied unit \(a\bmod n\). For every \(0<\epsilon<1\), with an effective constant independent of \(u,a,b,n,s,h\), we have
\[
 \Pr(Y\equiv s\bmod h\mid u)\le C_\epsilon h^{-1+\epsilon}\qquad(1\le h\le n).
\]
The modulus \(h\) need not divide \(n\). The estimate supplies an ordinary exponent search when \(\gcd(P(B^Y),n)\) has an appreciable chance of splitting \(n\). A canonical integer used as an exponent generally falls outside the usual ring-circuit comparison. [Conditional spectrum](coarse-high-digit-bins-of-the-centered-conic-norm.md) and [CRT-compatible readouts](crt-compatible-gcd-readouts-of-centered-norm-tests.md)

## Frequencies on an arithmetic progression

The conditional density of \(j\) relative to uniform is \(\sum_Z c_Ze_n(jZ)\). Independently at each whole \(p^{2e}\parallel M\), the label for \(Z\) is \(0,2,-2\), with absolute weight \(1,1/2,1/2\), respectively. These weights multiply and sum to \(2^{\omega(n)}\); the phase of \(c_Z\) is \(e_M(uZ)\). Changing from \(j\) to \(Y\) multiplies the frequencies modulo \(n\) by \(a^{-1}\) and changes only the phases.

Each progression inside \([0,n)\) has at most \(1+n/h\) elements. Put \(K\) equal to the least signed representative of \(ha^{-1}Z\bmod n\). For each label the normalized exponential sum along the progression has absolute value at most \(2/h\). If \(K\ne0\), geometric summation and \(|\sin(\pi K/n)|\ge2|K|/n\) give the second bound \(1/(2|K|)\).

There are at most three distinct \(K\)'s with \(|K|\le n^{1/6}/4\). At a given \(p^e\parallel n\), the projected frequencies take at most three residues, so among any four such frequencies two coincide there. Hence \(n\) divides the product of all six pairwise differences. For four distinct short integers this product is nonzero and has absolute value at most \((n^{1/6}/2)^6<n\).

At fixed \(K\), each \(p^e\parallel n\) with \(p^e\nmid h\) forces the label uniquely if it exists: after removing the power of \(p\) in \(h\), the three choices remain distinct modulo the remaining odd prime power. A fully absorbed prime power has sum of weights two. Thus the total absolute coefficient weight at one \(K\) is at most \(2^{\omega(\gcd(h,n))}\). Combining both frequency ranges gives
\[
 \Pr(Y\equiv s\bmod h\mid u)
 \le 6\,2^{\omega(\gcd(h,n))}/h + 2\,2^{\omega(n)} n^{-1/6}.
\]
For \(h\le n^{1/8}\) use \(2^{\omega(m)}\le C_\delta m^\delta\) with \(\delta=\epsilon\) on the first term and \(\delta=1/24\) on the second. The bound follows by separating the finitely many primes below \(2^{1/\delta}\). For \(h>n^{1/8}\) the density bound \(2^{\omega(n)}\) instead gives \(2\,2^{\omega(n)}/h\), and \(\delta=\epsilon/8\) suffices. This proves the assertion.

For unstrided \(j\), a stronger approximation holds when \(h\le n^{1/4}\) and \((h,n)=1\). Here \(n\mid K(K-2h)(K+2h)\). All except \(0,\pm2h\) have \(|K|\gg n^{1/3}\), since for large \(n\) the nonzero product otherwise has magnitude below \(n\) when \(|K|\le n^{1/3}/4\). The exceptions come from the three global labels. The zero mode gives \(1/h+O(1/n)\). Each other global label contributes \(O(1/n)\): for a progression of length \(m=n/h+O(1)\) the absolute geometric sum before normalization is \(|\sin(2\pi hm/n)/\sin(2\pi h/n)|=O(1)\). Summing the absolute error across the \(h\) classes gives total variation \(O(h\,2^{\omega(n)}n^{-1/3})\) from uniform modulo \(h\) at every low. Finitely many small \(n\) can be absorbed in the constant.

## The actual high digit at nonunit lows

For the actual high digit \(Y=[\lfloor u^2/n\rfloor+2u j]_n\) a fixed nonunit low can concentrate the law. For example \(u=0\) gives \(Y=0\). Averaging over the original uniform low restores the same \(C_\epsilon h^{-1+\epsilon}\) progression bound. The following projection argument arose in independent review.

Put \(g=(u,n),\ m=n/g\). Then \(Y=y_0+gT\) with \(0\le y_0<g\), and \(T\) is a canonical unit-affine reordering of \(j\bmod m\) for \(m>1\). Marginalizing to this modulus retains exactly the terms with \(g\mid Z\), changing their frequencies to \(Z/g\bmod m\). At primes dividing \(g\), the only surviving local label was zero even before division. At the other primes the three new labels are zero and opposite units whose difference is also a unit. The total absolute weight is at most \(2^{\omega(m)}\). The six-difference proof applies over \(m\) with these labels. A further unit-affine reordering of \(Y\) modulo \(n\) has the same description.

A progression for \(Y\), when compatible with \(y_0\), specifies a progression of step \(h'=h/(g,h)\) for \(T\). For \(h'\le m\) use the preceding estimate. For \(h'>m\) use the pointwise bound \(2^{\omega(m)}/m\). Their summed bounds also cover \(m=1\). The average of \((g,h)^{1-\delta}\) over \(u\) is at most \(\tau((h,n))\): dominate it by the sum of \(k\) over \(k\mid(h,n)\) dividing \(u\), each of probability \(1/k\). Also \(\Pr(m=d)=\varphi(d)/n\) for \(d\mid n\), giving \(\mathbb E[m^{-1+\delta}]\le n^{-1+\delta}\tau(n)\). Using \(\tau(t)\ll_\delta t^\delta\) and \(h\le n\) proves the claim with \(2\delta=\epsilon\). For the divisor bound, large primes have \(a+1\le2^a\le p^{a\delta}\), and the finite product of the small-prime suprema of \((a+1)p^{-a\delta}\) is an effective constant.

## A search for productive exponents

Let \(B\) be a supplied unit modulo \(n\) and \(P\) an integer polynomial of positive numerical degree \(D\) with \(s\) nonzero monomials. Check the gcd of its coefficient content with \(n\). A proper gcd splits the input; coefficients all vanishing modulo \(n\) give only gcd \(n\). Assume henceforth that this content is coprime to \(n\). A constant polynomial needs just one gcd. A proper \((B,n)\) already splits the input, and \(B=0\bmod n\) requires only testing exponents zero and one.

Suppose \(\gcd(P(B^Y),n)\) is proper with probability \(\eta>0\) in a law with the asserted progression bound. Call a prime \(p\mid n\) eligible if some exponent in \([0,n)\) yields a proper gcd divisible by \(p\). Its order \(h_p=\operatorname{ord}_p B\) is at most \(p-1\), and the exponents with \(P(B^Y)=0\bmod p\) lie in at most \(D\) classes modulo \(h_p\), since \(P\) reduces to a nonzero polynomial there. Every success uses an eligible prime. The progression bound and a union bound imply that some eligible prime satisfies
\[
 h_p\le (C_\epsilon D\,\omega(n)/\eta)^{1/(1-\epsilon)} .
\]

Choose such a prime and one successful exponent \(Y_*\) for it. Write \(z=[Y_*]_{h_p}\). Then \(p\mid P(B^{z+kh_p})\) for every \(k\ge0\), and some whole \(q^e\parallel n\) fails to divide \(P(B^{Y_*})\), allowing \(q=p\). Over \(\mathbb Z/q^e\), the sequence \(P(B^{z+kh_p})\) in \(k\) satisfies the monic recurrence with characteristic polynomial \(\prod_\nu(X-B^{h_p\nu})\) over the monomial exponents \(\nu\). Each geometric sequence is annihilated by its own linear factor of the shift. If the first \(s\) values vanished every subsequent value would vanish. Therefore testing consecutive exponents \(0\le t<s h_p\) finds a proper gcd. For \(P(X)=X-1\), the exponent \(t=h_p\) itself suffices: \(h_p\mid Y_*\) and \(\gcd(B^{h_p}-1,n)\) is a multiple of \(p\) dividing the successful proper gcd.

One can use \(\omega(n)\le\log_2 n\) in a search cutoff. At \(\epsilon=1/2\) the deterministic search fits \(\exp(O(Q))\) when \(D,s,\eta^{-1}\) and the written data and evaluation costs fit that budget, with \(Q=(\log n)^{1/4}(\log\log(3n))^{3/4}\). It requires no orders, order smoothness or sampled high digits. A binary multiplier in the exponent can be absorbed into the base by repeated squaring. For the full value \([U^2]_M=[u^2]_n+nY\) at a fixed low, replace the base by \(B^n\) and incorporate \(B^{[u^2]_n}\) into the polynomial argument. For a fixed nonunit low, its gcd with \(n\) is already a split or the high digit is deterministic. The search comparison assumes the stated ideal success; it supplies no all-input choice of a successful readout.
