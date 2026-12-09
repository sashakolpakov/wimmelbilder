# A sharp mean-error threshold for midpoint divisibility on two-prime inputs

Let \(n=pq\) for distinct odd primes \(p<q\), and let \(B_n(u)=[n\mid\binom{2u}{u}]\) for \(0\le u<n\). Fix \(0<\delta\le1/8\). Given repeatable query access to \(g(u)\in[0,1]\) satisfying
\[
 \frac1n\sum_{u=0}^{n-1}|g(u)-B_n(u)|\le\frac18-\delta ,
\]
both factors can be recovered with expected work and queries polynomial in \(\log n\) and \(1/\delta\), apart from the cost of the answers. Real readings need polynomial-bit access. The erroneous values may be chosen adversarially at this input. Along semiprimes with \(q/p\to1\), the public upper-half indicator has mean error tending to \(1/8\).

## An exact count in the lower half

Write \(I=\{0,\ldots,(n-1)/2\}\), \(k_r=(r-1)/2\), and \(\ell_r(u)=[u\bmod r>r/2]\). For distinct odd primes \(r,s\) set
\[
 G(s,r)=\#\{1\le j\le k_r:\ sj\bmod r>r/2\}.
\]
The number \(A\) of \(u\in I\) with \(\ell_p(u)=\ell_q(u)=1\) is exactly
\[
 A=\frac{k_pk_q-G(q,p)-G(p,q)}2,\qquad
 \frac18-\frac{3}{4p}\le\frac A n\le\frac18 .
\tag{1}
\]
To see this, count the high \(p\)-residues on \(I\). There are \(k_q\) complete \(p\)-periods and a final interval \(0,\ldots,k_p\) of residues. The count is \(k_pk_q\). Restricting to units modulo \(n\) removes \(G(q,p)\) multiples of \(q\). Interchanging the primes gives the other marginal. Pairing units by \(u\mapsto n-u\) places exactly \(2k_pk_q\) units in \(I\). On these units let \(D\) count sites with both indicators zero. Adding the two marginal counts and subtracting the lower unit count gives \(A-D=-G(q,p)-G(p,q)\). Reflection sends lower double-low units to upper double-high units. There are \(k_pk_q\) double-high residues on the entire grid by the Chinese remainder theorem, so \(A+D=k_pk_q\). The bounds use \(0\le G(s,r)\le k_r\).

The factorial valuation formula gives \(v_r\binom{2u}{u}=\sum_{j\ge1}[\{u/r^j\}>1/2]\) at an odd prime \(r\). On \(I\), \(2u<n<q^2\), so a positive bit requires \(\ell_q(u)=1\). Conversely both low digits high suffice. Thus \(f=1_I B_n\) has normalized mass \(\alpha\ge A/n\), supported where \(\{u/q\}>1/2\).

## Recovering a factor from the noisy readings

Use \(S(t)=2[\{t\}>1/2]-1\) and \(h=1_I g\). If \(\mathbb E\) averages over all residues \(u\bmod n\), then
\[
 \mathbb E\, h(u)S(u/q)
 \ \ge\ \mathbb E\, f(u)S(u/q)-\mathbb E|h-f|
 \ \ge\ \delta-\frac{3}{4p}.
\]
Take \(F=\lceil(64/\delta)^2\rceil\) and trial-divide through \(F\), stopping if a factor is found. We may assume \(q>p>F\), giving a lower bound of \(3\delta/4\).

The continuous mean of \(S\) is zero. Its convolution \(S_F\) with the normalized Fejér kernel of order \(F\) has the same mean, degree \(F-1\), and Fourier coefficients of absolute value at most one. For a shift \(v\), the two jump points of \(S\) give
\[
 q^{-1}\sum_{j=0}^{q-1}|S(j/q)-S(j/q-v)|\le4\|v\|+8/q ,
\]
by counting grid sites in the two arcs of length \(\|v\|\). Here \(\|v\|\) is distance to an integer. The kernel is bounded by \(\min(F,1/(4F\|v\|^2))\), so its integral against \(\|v\|\) is at most \((1+\log F)/F\). Consequently the mean absolute smoothing error on the \(q\)-grid is at most \(4(1+\log F)/F+8/q\le\delta/4\). This grid is uniform when \(u\) is uniform modulo \(n\). Since \(|h|\le1\), \(\mathbb E\,h(u)S_F(u/q)\ge\delta/2\).

Expanding \(S_F\) shows that one of the fewer than \(2F\) nonzero modes \(k\), \(0<|k|<F\), satisfies
\[
 \big|\widehat h(kn/q)\big|\ge\frac{\delta}{4F},
 \qquad \widehat h(b)=\mathbb E\,h(u)e^{-2\pi i b u/n}.
\]
The search uses query access to \(h\) and the known modulus \(n\). One randomized trial lists all coefficients of this magnitude with probability at least \(3/4\), in work polynomial in \(\log n\) and \(F/\delta\). Since \(|k|<q\), the gcd of the indicated frequency with \(n\) is \(p\). Take gcds of the listed frequencies, verify a proper divisor, and repeat with fresh randomness until successful. [Heavy-frequency search, finite-precision bounds and query model](approximate-binomial-divisibility-and-hidden-prime-frequencies.md)

## The public predictor near equal factors

Let \(g_+(u)=[u>n/2]\) and \(\rho=q/p\). As \(p\to\infty\) and \(\rho\to1\),
\[
 \frac1n\sum_u |g_+(u)-B_n(u)|
 =\frac A n+O(\rho-1+1/n)=\frac18+O(\rho-1+1/p).
\]
Indeed, on \(I\) the two low digits decide the bit exactly whenever \(2u<p^2\). The remaining lower interval has at most \((n-p^2)/2+1\) sites. In the upper half every \(q^2/2<u<p^2\) produces carries at both second positions. For \(\rho<\sqrt2\) the upper sites outside this interval number at most \((q^2-n)/2+(n-p^2)+3\). Both bounds are \(O((\rho-1)n+1)\).

There are prime pairs with \(\rho\to1\), for example consecutive large primes by the prime number theorem. Hence every fixed allowance strictly greater than \(1/8\) admits the explicitly computable \(g_+\) on infinitely many inputs. An algorithm guaranteed to factor using every reading meeting such an allowance would have to succeed on those inputs with the public reading alone. This example establishes the limiting error of that reading and leaves the exact endpoint and the complexity of factoring from other information in \(n\) open. [Prime number theorem](https://dlmf.nist.gov/27.2)

## Intervals giving exact positive and negative answers

Suppose a bound \(q/p\le R<2\) is supplied, and first test divisibility by \(3\). For every integer \(u=n/3+s\) in these open intervals the sign of \(s\) gives the bit.
\[
 \frac{\sqrt{Rn}}6<|s|<\frac{\sqrt{n/R}}3 ,
 \qquad B_n(u)=[s>0].
\tag{2}
\]
Both intervals lie in \(I\) for \(p,q>3\), even when their endpoints fall between integers. For \(r=p,q\), the ratio bound gives \(\sqrt{n/R}\le r\le\sqrt{Rn}\), so \(1/6<|s|/r<1/3\). The complementary prime \(n/r\) has residue \(1\) or \(2\) modulo \(3\). Starting at either \(1/3\) or \(2/3\), adding \(s/r\) puts \(\{u/r\}\) strictly in the upper semicircle for \(s>0\), and in the lower one for \(s<0\). Both low carries occur on the right. On the left the missing \(q\)-carry decides the zero, since \(2u<q^2\).

There is also a positive interval of macroscopic length when \(R<\sqrt2\). Every integer \(Rn/2<u<n/R\) satisfies \(q^2/2<u<p^2\), giving both second-position carries. If separate bounds \(P_-\le p\) and \(q\le Q_+\) are available, the same certificate applies on \(Q_+^2/2<u<P_-^2\) whenever it is nonempty. These interval tests use only the supplied bounds and the index.
