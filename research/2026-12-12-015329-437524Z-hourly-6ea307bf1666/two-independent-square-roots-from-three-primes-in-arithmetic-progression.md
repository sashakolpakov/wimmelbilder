# Two independently signed square roots from three primes in arithmetic progression

Fix \(r\ge 1\). Let \(N\) be an odd integer with at most \(r\) distinct prime divisors, let \(G=((\mathbb Z/N\mathbb Z)^\times)^2\), and take \(T=\lfloor\sqrt N/4\rfloor\). For all sufficiently large \(N\) with least prime divisor at least 53, a randomized algorithm of expected \(\operatorname{poly}_r(\log N)\) bit cost draws uniformly from the following triples:

\[
 T/2<a<b<\ell\le T,\qquad a+\ell=2b,\qquad
 a,b,\ell\text{ primes congruent to }3\bmod8,\qquad
 a/b,\ell/b\in G .
\]

The three primes must be units modulo \(N\). A single signed elliptic point on a disclosed curve supplies roots \(x\) and \(y\) of the two ratios. Conditional on both the triple and the public elliptic record, \(x,y\) are independent and uniform on their respective square-root fibers. This applies to every sufficiently large semiprime after the small-prime exits, regardless of balance. For factoring applications a small prime divisor can be returned directly. The size qualification on the sampling assertion ensures that the target set is nonempty.

## A circle of norm two

Write \(R=\mathbb Z/N\mathbb Z\). In \(R[i]\), choose a uniformly random \(w\) with invertible norm by rejection and put \(\alpha=(1+i)w/\bar w=x+iy\). This is uniform on the circle \(x^2+y^2=2\). Indeed \(w\mapsto w/\bar w\) is a homomorphism onto the norm-one group. At odd \(p^e\) its kernel consists of the scalar units. The unit algebra modulo \(p\) is either the split algebra or the quadratic field, and in each case the image has \(p-\chi_p(-1)\) elements. Lifting contributes \(p^{e-1}\) possibilities on the circle by its nonsingular equation. These counts also give the full image size from the kernel and the unit count upstairs. Multiplication by \(1+i\) identifies the two circles since \(2\) is invertible.

Take two such independent points \((x,y),(x',z)\), requiring all four coordinates and \(x'^2-x^2\) to be units. The local norm-two circle over \(\mathbb F_p\) has \(p-\chi_p(-1)\) points. Deleting its coordinate axes removes at most four points. Once \((x,y)\) has survived, the additional forbidden pairs are \((\pm x,\pm y)\), four distinct points for every allowed first point. The guard depends only on residues mod \(p\). Consequently the first point stays uniform on the allowed circle at every prime power. All generating and guard rejections have inverse-polynomial or better success in \(\log N\), since there are at most \(r\) primes, each at least 53.

Disclose \(c=x'/x\) and the signed point
\[
 P=(U,V)=(c^2x^2,c^2xyz),\qquad V^2=U(U-2)(U-2c^2).
\]
The unit guards make the three roots \(0,2,2c^2\) pairwise distinct modulo every prime divisor of \(N\). The record determines the squared coordinates and the product \(xyz\). At each \(p^e\) a unit square has exactly the two opposite roots. Given the record, four triples of local signs occur with equal probability. The two signs of \(x,y\) can be set independently, after which the signs of \(z,x'=cx\) are determined. The Chinese remainder theorem preserves the independence over different prime powers. The private variables in this statement are \(x,y,z,x'\). In particular the public record omits the signed first coordinate \(x\).

The address \(u=x^2\) is uniform on
\[
 \mathcal S=\{u\in G:2-u\in G\}.
\]
In fact every \(u\in\mathcal S\) has \(2^{2\omega(N)}\) first circle points above it. Each point allows the same number of second points by the guard count. The second address is now \(y^2=2-u\).

## Recovering both ratios from one address

For the observed \(u\), seek a reduced fraction \(a/b\) with \(a,b\in(T/2,T]\) and \(a\equiv ub\bmod N\). This uses polynomial-time two-dimensional lattice reduction on \(\{(s,t):s\equiv ut\bmod N\}\), of determinant \(N\). A candidate has norm at most \(\sqrt 2T\). Every vector independent of it has norm at least \(N/(\sqrt 2T)>\sqrt 2T\). The candidate is primitive for a triple of distinct primes, so Gauss reduction returns it up to overall sign. Choose the positive denominator, put \(\ell=2b-a\), and check every interval, congruence, unit, distinctness and primality condition. If a test fails, restart. Fractional reconstruction is required only to succeed when a legal candidate exists.

Every eligible triple accepts at exactly one address. Distinct reduced fractions in this box are incongruent modulo \(N\) by the determinant bound. Conversely, the reconstructed \(\ell\) satisfies \(\ell/b=2-u=y^2\bmod N\). Because \(u\) is uniform on \(\mathcal S\), the accepted triples have identical probabilities. All tests depend on squared coordinates, so the conditional sign law is preserved.

## How often the test succeeds

Color the primes in \((T/2,T]\) congruent to \(3\bmod8\) and coprime to \(N\) by their tuples of Legendre symbols at the distinct primes dividing \(N\). Two units have the same color precisely when their quotient belongs to \(G\), including above repeated prime factors by Hensel lifting. The prime number theorem in the fixed progression and the removal of at most \(r\) primes give at least \(\delta_r T/\log T\) primes of one color, for a constant \(\delta_r>0\).

The finite relative Szemerédi estimate for three-term progressions gives \(\gg_{\delta_r}T^2/(\log T)^3\) increasing progressions in any such subset of the primes up to \(T\) for all sufficiently large \(T\). The uniformity in the subset matters since the coloring depends on \(N\). In Green and Tao's proof the normalized count in Theorem 3.5 has a lower bound depending only on the density and the length. Section 11 fixes the small-prime sieve parameter at a sufficiently large constant and selects a reduced residue class carrying a positive fraction of the given density. Bounding the three prime weights by \(O(\log^3 T)\) gives the stated count. Degenerate progressions contribute \(O(T)\) to the unweighted count. Restricting the subset to the stated interval and residue class at the start keeps every resulting triple there. [Green and Tao, *The primes contain arbitrarily long arithmetic progressions*, Theorem 3.5 and Section 11](https://arxiv.org/pdf/math/0404188)

Each progression counted in that color is an eligible triple. As \(|\mathcal S|\le N\) and \(T^2\asymp N\), a fresh guarded row succeeds with probability \(\gg_r (\log N)^{-3}\). The algorithm never evaluates a Legendre symbol at an unknown prime. The proof uses the bounded number of colors to establish its runtime.

## What the two marks give for factoring

The available third root \(x/y\) of \(a/\ell\) always satisfies \(x/(y(x/y))=1\) in \(R\). Obtaining a further root \(w\) of \(a/\ell\) whose signs are uniform conditional on the previous two would allow a split by \(\gcd(w-x/y,N)\) with probability \(1-2^{1-\omega(N)}\). For a semiprime with distinct prime factors that probability is one half. The identity \(a+\ell=2b\) produces both prime labels in one row while leaving the construction of this further root open.
