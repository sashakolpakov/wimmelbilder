# Factoring semiprimes from independent counts on long binomial windows

Let \(n=pq\) with distinct odd primes \(p<q\), put \(L=\lceil\log_2(n+1)\rceil\), \(S=300L+1\), and write \(B_n(x)=[n\mid\binom{2x}{x}]\). A record gives \(s,r,z\) and an estimate of the single integer
\[
 C=\sum_{0\le u<H} B_n((z+u)\bmod W),\qquad W=2^s,\quad H=2^r.
\]
Here \(s,r\) are independent uniforms in \(\{0,\ldots,S-1\}\) and \(z\) is uniform in \(\{0,\ldots,W-1\}\). Residues are least nonnegative. The receiver takes fresh independent records. It can alternatively restrict the public menu of \(r\) to \(128H\ge\sqrt n\) throughout.

There is an absolute \(c_0>0\) for which the following holds. Suppose each reported count has absolute error at most a given \(E\ge0\), except on a set of probability at most \(c_0/(2S^2)\) under the record law, including estimation randomness. The factors can be recovered with \(O(S^2)\) expected records. Direct gcd tests cost \((1+E)\operatorname{poly}(L)\) per record for \(E\le2^{O(L)}\). A lattice calculation gives polynomial work for all \(E\le n^{1/4}\operatorname{poly}(L)\). These costs exclude producing the records. The estimate may be rounded to an integer at the outset by increasing the error allowance by one and clipped to \([0,H]\).

## A switch determined by one count

Suppose \(H\le W\) and the \(H\) successive bits contain exactly one change, between offsets \(i-1\) and \(i\), with \(1\le i<H\). Then \(i=C\) or \(i=H-C\), depending on the direction of change. Its site is thus one of \((z+C)\bmod W\) and \((z+H-C)\bmod W\). We will exhibit events where the site \(x\) satisfies
\[
              1<\gcd(x,n)<n
       \quad\text{or}\quad 1<\gcd(2x-1,n)<n .
\]
No test of the single-change hypothesis is needed. For an integer reading \(c\) the receiver clips the range \([c-\lceil E\rceil,c+\lceil E\rceil]\) to \([0,H]\), tries both candidate sites for each integer in it, and takes the two gcds at each site. A record with \(H>W\) may be skipped.

In each of three regimes we identify one allowed pair of exponents and a set of starts of absolute positive probability. The choices involving the factors are used only to prove the probability bound. The receiver uses the same tests on every record. Trial division through a sufficiently large absolute constant handles the bounded small primes below.

## Comparable primes, \(q\le4p/3\)

Take the largest dyadic \(W\le(3/2)\sqrt{3n/4}\) and take \(H=W/64\). On this prefix the positive sites form the interval
\[
       [b,\min(W,p)),\qquad b=(q+1)/2,
\]
whose length is at least \(W/18\) for sufficiently large inputs. Indeed \(W\le3p/2\) excludes second-position carries and \(p\le x<W\) has low residue modulo \(p\). If \(W\le p\), then \(b/W<8/9+1/(2W)\). If \(W>p\), use \((p-q/2)/W\ge2/9\). These are the balanced-window bounds at \(R=4/3\). [Balanced binomial window](exact-distance-samples-from-a-balanced-binomial-window.md)

For every integer \(b-H/2\le z<b\) the window crosses just the switch at \(b\), and \(2b-1=q\). These starts are ordinary sites in the prefix and have probability \(1/128\). Here \(H>\sqrt n/128\).

## Intermediate primes, \(4p/3<q<p^{5/4}\)

Take dyadic lengths \(p^2\le W<2p^2\) and \(q/64\le H<q/32\). Throughout the slab \(5p^2/8\le y\le3p^2/4\), doubling \(y\) produces an outgoing carry at the second base-\(p\) position, since \(p^2/2<y<p^2\). Also \(2y\le3p^2/2<q^2\), because \(q>4p/3\). By the factorial valuation formula, \(B_n(y)\) on this slab is exactly the test \(y\bmod q\ge(q+1)/2\).

Choose the switch sites \(x=jq\) in \([2p^2/3,7p^2/10]\). There are at least \(p^2/(30q)-1\ge p^2/(40q)\) such sites for sufficiently large \(p\), since \(q<p^{5/4}\). Each index satisfies \(0<j<p\), so \(\gcd(x,n)=q\). The full \(H\)-neighborhood of each site stays in the slab and in the prefix, since \(H<q/32<p^{5/4}/32\) and the margins at the two ends of the slab are \(p^2/24\) and \(p^2/20\). For each start \(x-H/2\le z<x\) the low base-\(q\) test changes just once, from one to zero at \(x\). These sets of starts are disjoint. Their combined probability is at least \((p^2/(40q))(H/2)/(2p^2)\ge1/10240\).

## Separated primes, \(q\ge p^{5/4}\)

Take dyadic lengths \(q^{100}\le W<2q^{100}\) and \(q/64\le H<q/32\). Both exponents fit in the public menu. Restrict \(z=qm+i\) to the complete block \(0\le z<q^{100}\), and consider the event \(A\) that
\[
 (q+1)/2-H/2\le i<(q+1)/2,
 \qquad\text{all 99 base-}q\text{ digits of }m\text{ are at most }(q-3)/2.
\]
It has probability \((H/(2W))((q-1)/2)^{99}\ge2^{-108}\) for sufficiently large \(q\). Throughout each such window the higher digits stay fixed, its low digit does not wrap, and the window remains in the complete block. The \(q\)-divisibility bit changes from zero to one at the single site \(x=qm+(q+1)/2\).

We next ensure that \(p\) divides the binomial throughout this same window. Put \(e=\lceil\log_p H\rceil\) and \(k=\lfloor\log_p W\rfloor-e\), so \(k\ge99\log_p q-2\ge121\). Under the unrestricted uniform start \(z<W\), residues modulo \(p^{e+k}\le W\) have density at most twice uniform. From \(z\) through \(z+H-1\) the block of \(k\) digits above the first \(e\) positions takes at most two values, \(v=\lfloor z/p^e\rfloor\bmod p^k\) and \(v+1\bmod p^k\). Each has density at most twice uniform. A digit strictly above \((p-1)/2\) forces a carry in doubling. The unconditional probability that either block lacks such a digit is at most
\[
                 4\left(\frac{p+1}{2p}\right)^k<2^{-118}
\]
once \(p\ge1000\), using \(k\ge121\). This bound may be subtracted from \(\Pr(A)\) without any independence assumption.

At the switch \(2x-1=q(2m+1)\). Conditional on \(A\) and on the other digits of \(m\), its lowest digit ranges uniformly over \((q-1)/2\) consecutive values. Thus the probability of \(p\mid2m+1\) is at most \(1/p+2/(q-1)\). Subtract this fraction of \(\Pr(A)\), as well as the bad-block probability. The resulting starts have just one product-bit switch, whose site gives the proper factor \(q\), with probability at least \(2^{-109}\).

In all regimes the chosen \(H\) satisfies \(128H\ge\sqrt n\), since the last two choices have \(H\ge q/64\) and \(q>\sqrt n\). Each useful switch identifies the larger prime \(q\). The exponents are drawn with joint probability at least \(1/S^2\), also under the restricted menu. We can take \(c_0=2^{-110}\) after the constant trial division. Subtracting the allowed probability of count error gives per-record success probability at least \(c_0/(2S^2)\). Independent repetition to a verified proper gcd gives the stated expected sample bound.

## Power-sized errors in the count

In every useful case the proper factor dividing \(x\) or \(2x-1\) is the prime \(q>\sqrt n\). For any reported record with \(H\le W\), the two candidate sites as the possible count varies in its clipped error interval each run over a cyclic interval of at most \(2\lceil E\rceil+1\) sites. Split at the seam into ordinary integer intervals. Test both the site and twice the site minus one; for the second test enlarge its image to the entire integer interval between its endpoints. It suffices to find all proper gcds produced by an integer in these constantly many intervals with a divisor at least \(\sqrt n\).

For clarity put \(\beta=1/2,\ t=L+2,\ d=2t\), and take \(V=\lfloor n^{1/4}/16\rfloor\). Bounded small inputs can be treated directly. Around a supplied integer center \(a\), search offsets \(|x|\le V\) using the polynomials
\[
 n^{t-i}(a+x)^i\quad(0\le i<t),\qquad
 x^j(a+x)^t\quad(0\le j<d-t).
\]
Their coefficient vectors after substitution of \(Vx\) have full rank and determinant \(n^{t(t+1)/2}V^{d(d-1)/2}\) by triangularity. LLL produces a nonzero combination \(G(Vx)\) of norm at most \(2^{(d-1)/4}\) times the determinant's \(d\)-th root. If an integer \(x_0\) in the search range satisfies \(q\mid a+x_0\), then \(q^t\mid G(x_0)\). Since \(|x_0/V|\le1\), Cauchy–Schwarz gives
\[
 \frac{|G(x_0)|}{q^t}
 \le\sqrt d\,2^{(d-1)/4}16^{-(d-1)/2}\,
 n^{\beta(1-\beta)/2}<1
\]
for all sufficiently large inputs. Here \(t/d=\beta\) and \(V\le n^{\beta^2}/16\). Thus \(G(x_0)=0\). List the integer roots by univariate polynomial factorization and verify candidate gcds. This is the linear polynomial lattice construction for an approximate divisor, applied to an interval around a multiple of the unknown prime. [Determinant estimate for the long-window receiver](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

Use a grid of centers of spacing \(V\) for each candidate interval. The number of lattice reductions per record is \(O(1+E/n^{1/4})\), with polynomial dimension and coefficient bit lengths in \(L\). This gives the asserted polynomial arithmetic cost at the larger error allowance. The guarantee is on absolute count error. At the displayed useful lengths a fixed positive error allowance on the density would permit substantially larger errors in the count.
