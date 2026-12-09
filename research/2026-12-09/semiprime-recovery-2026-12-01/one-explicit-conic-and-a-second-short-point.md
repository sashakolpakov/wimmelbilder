# Factoring and a second short point on one explicit conic

Given a positive integer \(N>47\), first test the primes through 47. For every remaining \(N\), a deterministic polynomial-time construction gives a positive definite integral binary form \(F\) of Gram determinant \(s\in\{2N,6N\}\), a primitive square point \((1,0)\), and a cutoff \(M=\lfloor2\sqrt{s/3}\rfloor\). A **second** primitive point up to simultaneous sign, of square height at most \(M\), exists exactly when \(N\) is composite. Every such point gives a proper divisor in polynomial bit time. Conversely any proper divisor produces such a point by two-dimensional lattice reduction in polynomial bit time. The argument includes powers of primes and integers with repeated prime factors.

This uses the diagonal lattice from the [small-divisor test for a sampled form](opposite-short-ray-after-a-small-divisor-test.md). Here the choice of the form, its known point, and the sharper separation of that point from every other short point are deterministic. It is a reduction of the search problem; the bound on the work to search the conic remains open.

## Construction

Choose \(c\in\{2,6\}\) so that \(-cN\) is a nonzero square modulo 5, and put \(s=cN\). Exactly one choice works because 3 is a nonsquare modulo 5. Let \(r\) be the largest power of 5, including 1, with \(9r^2\le N\), so
\[
                   \sqrt N/15<r\le\sqrt N/3 .
\]
Lift a fixed choice of the square root of \(-s\bmod5\) to \(b\bmod r^2\) by Hensel lifting; take the centered integer representative. At \(r=1\) put \(b=0\). Define
\[
  F(x,y)=r^2x^2+2bxy+\frac{b^2+s}{r^2}y^2,\qquad
  X=r^2x+by,\qquad r^2F(x,y)=X^2+s y^2 .
\]
All coefficients have \(O(\log N)\) bits. The displayed determinant is \(s>0\), and \((1,0)\) has height \(r\le M\). A different primitive ray has \(y\ne0\).

## Every other short point yields a proper divisor

Let \((x,y)\) be primitive with \(y\ne0\) and \(F(x,y)=m^2,\ 1\le m\le M\). Since \(s\equiv2\bmod4\), odd \(y\) would give a difference of two squares equal to 2 modulo 4. Hence \(y\) is even, \(x\) is odd, and both \(X\) and \(m\) are odd. If \(\gcd(m,N)>1\), this gcd is proper because \(M<N\). Otherwise define
\[
             V_\pm=(rm\pm X)/2,\qquad
             V_+V_-=s(y/2)^2 .
\]
The strict inequality \(|X|<rm\) follows from \(y\ne0\). Consequently
\[
    0<V_\pm<rm\le rM\le (2\sqrt2/3)N<N .
\]
Their sum \(rm\) is a unit modulo \(N\), while \(N\mid V_+V_-\). Each full prime power dividing \(N\) therefore divides exactly one of \(V_+\) and \(V_-\). Since both factors are positive and below \(N\), neither can contain all of \(N\). Thus \(\gcd(V_+,N)\) is a proper divisor. In particular when \(N\) is prime the other short point cannot exist.

## Existence and the converse construction for every composite

Write \(1<D<N\) for any divisor, \(A=2D\), and \(C=(c/2)(N/D)\), so \(AC=s\). Both \(A,C\) exceed 47 and \(A\) is coprime to \(r\). On the lattice
\[
                   Au\equiv bv\bmod r
\]
use the positive norm \(Au^2+Cv^2\). The index is \(r\) and the metric covolume is \(r\sqrt s\). The first vector of a Gauss-reduced basis has nonzero squared length at most \(2r\sqrt{s/3}\). Indeed if the reduced coefficients are \(a',b',c'\) with \(|b'|\le a'\le c'\), its squared covolume \(a'c'-b'^2/4\) is at least \(3a'^2/4\).

Both coordinates of this vector are nonzero. On either axis the nonzero coordinate would be a multiple of \(r\) since \(A,b\) are units modulo \(r\) (at \(r=1\) this statement is automatic). But
\[
               2\sqrt{s/3}/r < 30\sqrt2 < 47 <\min(A,C).
\]
An axial vector would exceed the bound. Set
\[
       m=(Au^2+Cv^2)/r,\quad X=Au^2-Cv^2,\quad y=2uv.
\]
The congruence \(Au\equiv bv\bmod r\) and \(b^2+s\equiv0\bmod r^2\) imply \(m\in\mathbb Z\). Moreover
\[
              A(X-by)=(Au-bv)^2-(b^2+s)v^2
                    \equiv0\bmod r^2 .
\]
It follows that \(x=(X-by)/r^2\) is integral. The identity \(X^2+s y^2=(rm)^2\) yields \(F(x,y)=m^2\) with \(m\le M\) and \(y\ne0\). Divide \(x,y\) by their positive common content. Its square divides \(m^2\), so dividing \(m\) by the same content makes the ray primitive and preserves the height bound. One need not assume \(\gcd(D,N/D)=1\).

Thus for this family the unmasked yes-or-no question is already answered by primality testing. Locating a witness has exactly the search content of finding a proper divisor, under deterministic polynomial-time reductions in both directions. In particular a uniform expected \(L_N[1/4,O(1)]\) algorithm returning any second short ray on these composite inputs would give that bound for finding a proper divisor. No independence from the known point is required. The earlier [constant-height list](constant-height-square-points-and-residue-line-decisions.md) and [random-mask decoding](short-signed-scans-of-square-point-directions.md) apply to their own sampled forms; neither gives the missing search bound here.
