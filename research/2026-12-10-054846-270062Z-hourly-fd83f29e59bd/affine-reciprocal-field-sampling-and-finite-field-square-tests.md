# Uniform reciprocal fields at a large radix and finite-field square tests

Let \(n\) be an odd composite integer coprime to 3. Put \(N=3^a n\) for the least \(a\) with \(3^a\ge n\), take \(k\asymp(\log N/\log\log N)^{1/4}\), and let \(s\) be the least power of two with \(s^{4k}\ge N\). Write \(m=s^2\) and prescribe a monic reciprocal irreducible binary polynomial \(h\) of degree \(2k\). Use the multiplier construction with \(M=m+1\) and \(\kappa=M^2Kz\). It supplies \(T=\kappa N\), with \(M^2\mid T\), \(T\equiv1+mh_1\bmod 2m\) and \(\kappa=N^{o(1)}\) on every draw. Here and below the asymptotic size bounds and \(k\ge4,\ m\ge100k\) apply for sufficiently large \(n\).

We give an exact uniform sampler for the **entire** coefficient box of monic reciprocal \(F\in\mathbb Z[X]\) with
\[
        \deg F=2k,\qquad F\bmod2=h,\qquad F(m)=T,\qquad \|F\|_\infty\le B.       \tag{1}
\]
For large public \(B=N^{o(1)}\) specified below, sampling takes expected polynomial bit work. Although a factor-bearing field exists with probability at least \(0.99\) over the public multiplier, the fraction in (1) for which a root \(\alpha\) is a square in \(\mathbb Q(\alpha)\) is \(O(m^2\sqrt{k/B})\). We also sample subject to complete ordinary reciprocal square identities over an arbitrary written list of odd prime fields, in expected work polynomial in \(k\) and the total binary input. The samples include the integer \(F\) and can include its local witnesses. [One-multiplier support theorem](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md#one-multiplier-in-the-reciprocal-coefficient-family).

## Integral coordinates and an exact height cutoff

Call a coefficient array reciprocal of formal degree \(b\) if \(X^b A(1/X)=A(X)\), permitting zero end coefficients. Put
\[
             Q_m(X)=(X-m)(mX-1)=mX^2-(m^2+1)X+m .
\]
There is a computable feasible point \(F_0\) of height \(A\le 1+(\kappa+2)m+(m+1)^2\). All fields with the indicated parity and value, before the height cutoff, occur exactly once as
\[
         F(X)=F_0(X)+2XQ_m(X)E(X),\qquad
         E\in\mathbb Z[X]\ \text{reciprocal of formal degree }2k-4.              \tag{2}
\]
Indeed, the difference of two such \(F\)'s divided by \(2X\) is integral, reciprocal of formal degree \(2k-2\), and vanishes at \(m\) and \(1/m\). The roots are distinct, and the product \(Q_m\) is primitive. Gauss's lemma gives the integral quotient by \(Q_m\), whose reciprocal symmetry follows by cancellation. The converse and uniqueness follow directly. There are \(k-1\) free integer coefficients of \(E\), including its middle coefficient.

For the construction of \(F_0\), start with the zero-one lift \(H\) of \(h\). We have \(H(m)\equiv T\bmod 2m\), and the free weights at indices 1 and \(k\) are \(m+m^{2k-1}\) and \(m^k\), of gcd \(m\). Bézout's identity gives an integral feasible point by even changes at those two positions. There is also a real feasible point obtained from \(H\) by changing just its first free coefficient by \((T-H(m))/(m+m^{2k-1})\). This change has size at most \((\kappa+2)m\), since \(N\le m^{2k}\). The integer point minus the real point is \(2XQ_m\) times a real reciprocal array by the same root argument. Round its free coefficients to nearest integers and subtract the resulting integer multiple in (2) from the integer point. The rounding costs at most \(\|Q_m\|_1=(m+1)^2\) in height. The real point and this quotient are rational, so the construction uses exact arithmetic with polynomially many input bits.

A coefficient of \(E\) of maximum absolute value contributes a central term of magnitude \((m^2+1)\|E\|_\infty\) to one coefficient of \(Q_mE\). Its two neighbors contribute at most \(2m\|E\|_\infty\). Consequently
\[
 (m-1)^2\|E\|_\infty\ \le\ \|Q_mE\|_\infty\ \le\ (m+1)^2\|E\|_\infty .         \tag{3}
\]
Use integer \(B\ge100k\max(A,m^2)\), and set
\[
 U=\left\lfloor\frac{B+A}{2(m-1)^2}\right\rfloor,\qquad
 V=\left\lfloor\frac{B-A}{2(m+1)^2}\right\rfloor.
\]
Draw the free entries independently and uniformly from \([-U,U]\) and accept exactly when (1) holds. The outer cube contains every admissible field, and \([-V,V]^{k-1}\) is contained in the acceptance set. Its relative size is bounded below by an absolute constant. Indeed the side ratio is at least
\[
 \frac{(m-1)^2}{(m+1)^2}\,
 \frac{1-A/B-(m+1)^2/B}{1+A/B+(m-1)^2/B}
 \ \ge\ 1-O(1/k)
\]
with the displayed guards, and there are \(k-1\) free coordinates. This proves the asserted uniformity and expected cost without knowing the number of fields in the box.

To include the short true witness on the multiplier's cover event, one may use
\[
   H_G=1+2(1+\kappa)m+3(m^2+1),\qquad
   B\ \ge\ \max\{m^6,(2k+1)H_G^2,100k\max(A,m^2)\}.                           \tag{4}
\]
In the cited construction the balanced padded factors have ratio at most 3. The real solution at the two outer indices changes the zero-one lift by at most \(2(1+\kappa)m\), using \(s^{2k}\ge\sqrt N\). The integral kernel rounding there costs at most \(3(m^2+1)\), since each position meets at most three rows and each entry has size at most \(m^2+1\), including the doubled middle. This gives \(G\) of height at most \(H_G\), so \(F(X^2)=G(X)G(-X)\) has height at most \((2k+1)H_G^2\). Any \(B\) of the order of the right side of (4) is \(N^{o(1)}\). The genuine witness gives a proper original gcd, as in the cited construction. For all \(B=N^{o(1)}\) here, \((s+1)^{2k}\sqrt{\|F\|_2}<N\) eventually because \(s^{2k}<2^{2k}\sqrt N\). Other candidates can be verified against \(n\) directly.

## An upper bound on the square fraction

Suppose that a root \(\alpha\) of \(F\) has a square root in \(\mathbb Q(\alpha)\). The monic minimal polynomial \(G\) of that square root has degree \(2k\) and \(F(X^2)=G(X)G(-X)\). The involution \(\alpha\mapsto1/\alpha\) takes the square root to \(\epsilon\) times its inverse, for \(\epsilon\in\{1,-1\}\). The conjugates pair under this operation, giving \(X^{2k}G(\epsilon/X)=\epsilon^kG(X)\). When \(\epsilon=1\), evaluating at \(i\) shows that \(G(i)\) is an integer or \(i\) times an integer according to the parity of \(k\), so \(F(-1)=G(i)\overline{G(i)}\) is an integer square. When \(\epsilon=-1\), evaluation at 1 shows that \((-1)^k F(1)=G(1)^2\). These conditions cover both symmetries of a global square root. [Minimal polynomial and reciprocal involution](coefficient-height-census-for-reciprocal-global-squares.md#2-a-square-root-has-only-k-free-coefficients).

In the outer proposal fix every free entry except the middle coefficient of \(E\). As that integer varies, each of \(F(1)\) and \(F(-1)\) follows an injective arithmetic progression, with step magnitudes \(2(m-1)^2\) and \(2(m+1)^2\), respectively. At height-accepted points \(|F(\pm1)|\le(2k+1)B\). Thus at most \(2(1+\sqrt{(2k+1)B})\) middle coefficients can meet one of the two square requirements and pass the height check. Divide by \(2U+1\gg B/m^2\) and then by the constant overall height acceptance. This proves the claimed \(O(m^2\sqrt{k/B})\) upper bound. In particular (4) gives \(O(\sqrt{k}/m)\).

## Complete local identities in expected polynomial work

Let \(\ell\) be an odd prime. Reduction of (2) modulo \(\ell\) identifies the \(k-1\) free coordinates bijectively with the affine hyperplane of monic reciprocal degree-\(2k\) polynomials \(F\) satisfying \(F(m)=T\) over \(\mathbb F_\ell\). Multiplication by \(2XQ_m\) is injective over that polynomial ring, even when \(m=1/m\) in the field. The hyperplane has dimension \(k-1\) because its middle coefficient has nonzero evaluation weight \(m^k\). Thus the inverse can be computed by linear algebra or polynomial division.

Every monic reciprocal degree-\(2k\) polynomial is uniquely \(Y^k f(Y+Y^{-1})\) for a monic degree-\(k\) polynomial \(f\), by comparing outer coefficients successively. Write \(G(X)=X^k g(X+X^{-1})\) in the same fashion and define \(g^-(u)=(-1)^k g(-u)\). The complete ordinary reciprocal identity is equivalently
\[
 F(X^2)=G(X)G(-X)\quad\Longleftrightarrow\quad f(u^2-2)=g(u)g^-(u).              \tag{5}
\]
The right-hand product is monic and even, so determines \(f\) uniquely. At \(u=s+s^{-1}=v\) the evaluation restriction is \(g(v)g(-v)=(-1)^k T/m^k\).

Draw a uniform monic \(g\) with this restriction. For \(v\ne0\), select uniformly among field pairs with the specified product, and then interpolate a uniform monic \(g\) of degree \(k\) at the two distinct points. There are \(\ell-1\) pairs at a nonzero product and \(2\ell-1\) at zero. For \(v=0\) we have \(\ell\mid m+1\), hence \(T=0\bmod\ell\) by the chosen multiplier. Here a single condition \(g(0)=0\) suffices. Given the values, add to their interpolation polynomial the product of the distinct linear factors times a uniform monic polynomial of the remaining degree. This samples all eligible \(g\) with equal mass in either case.

The number \(W\) of monic preimages of this \(f\) can be found by factoring \(g\). Reflection takes a monic irreducible \(p(u)\) to \((-1)^{\deg p}p(-u)\). For each orbit of size two let \(b,c\) be its multiplicities in \(g\), including a missing factor with multiplicity zero. In \(gg^-\) each has multiplicity \(b+c\), which can be distributed in \(b+c+1\) ways to form a preimage. A reflection-invariant irreducible has just one possible multiplicity. All distributions preserve degree and the product condition at \(v\). Consequently \(W=\prod(b+c+1)\le\tau(g)\), where \(\tau\) counts monic divisors including multiplicities. Accept the uniform \(g\) with probability \(1/W\). Each eligible \(f\) now contributes the same mass, and conditional on \(f\) its retained \(g\) is uniform among all local witnesses. Polynomial factorization over a finite field has expected polynomial bit cost in the degree and \(\log\ell\), including repeated factors. [Finite-field polynomial factorization, Shoup, Chapter 20](https://www.shoup.net/ntb/ntb-v2_0.pdf#page=584).

Here is a uniform bound on the retry count. Fix any of the allowed values at \(t\le2\) distinct interpolation points, and let \(D\) be monic of degree \(j\le\lfloor k/2\rfloor\). If \(b(D)\) of those points are roots of \(D\), the conditional probability that \(D\mid g\) is at most \(\ell^{-j+b(D)}\). Indeed \(g/D\) must interpolate at the other \(t-b(D)\) points, and \(k-j\ge t\). For a uniform monic \(D\) of degree \(j\), expansion of the product over the \(t\) points gives
\[
 \mathbb E_D\ell^{b(D)}
 =\mathbb E_D\prod_i\bigl(1+(\ell-1)\mathbf1_{\{D(v_i)=0\}}\bigr)
 \le (1+(\ell-1)/\ell)^t\le 2^t .
\]
Divisibility by any \(r\) distinct named linear factors has probability at most \(\ell^{-r}\). Summing over the \(\ell^j\) monic choices at each degree, then pairing divisors with their complements, yields \(\mathbb E\tau(g)\le2^{t+1}(1+\lfloor k/2\rfloor)\). This survives averaging over the allowed endpoint values. Jensen's inequality gives \(\mathbb E(1/W)\ge1/\mathbb E\tau(g)\), so \(O(k)\) proposals suffice in expectation. Also the number of possible \(g\)'s is at least \((\ell-1)\ell^{k-2}\). The fraction of the entire affine field hyperplane eligible for (5) is therefore at least \((1-1/\ell)/[8(1+\lfloor k/2\rfloor)]\).

## Simultaneous local tests on one integer field

Supply distinct odd primes and put \(P=\prod_\ell\ell\), taking \(P=1\) for an empty list. First consider an integer box of free \(E\) coordinates whose side lengths are positive multiples of \(P\). For example one may enlarge the outer cube through its two endpoints to such a box, retaining every short witness from (4). Under uniform independent coordinates the residues at all primes are independent and uniform. Run the preceding conditional sampler separately at each prime to obtain \(F_\ell\), optionally retaining \(G_\ell\), and invert (2) modulo \(\ell\). Use CRT coordinatewise and choose independent uniform interval lifts in each resulting residue class. The integer field is exactly uniform over this affine-coordinate box conditioned on passing every local identity. Its reductions are those used by the retained witnesses. The work is a sum of expected polynomial costs across the prime list. Global equality over \(\mathbb Z\) is a further test. On the multiplier cover event the planted global pair meets all these ordinary local conditions.

The same operation applies to the entire coefficient-height box (1) if
\[
                         B\ge100k\max\{A,P(m+1)^2\}.                              \tag{6}
\]
Enlarge \([-U,U]\) to the nearest enclosing integer interval of side length \(S=P\lceil(2U+1)/P\rceil\), adding fewer than \(P\) sites. In any fixed CRT class, at least \((2V+1)/P-1\) sites of the inner interval are available per coordinate, out of \(S/P\) in the proposal. The inside probability is at least \(((2V+1-P)/S)^{k-1}=\Omega(1)\) by the previous side-ratio estimate and \(P/(2U+1)=O(1/k)\). On height failure restart the entire CRT draw, including the local fields. This produces a uniform field in (1) under all the local tests, with constant expected overhead.

Finally, hold the local residues and the other integer coordinates fixed before the height check. The middle coefficient now has \(S/P\) equally likely choices. Count middle coefficients meeting both height and square requirements as above, average over the held coordinates, and divide by the overall height acceptance. This bounds the square probability under the repaired field law by \(O(Pm^2\sqrt{k/B})\). There is also a bound \(O(2^{\omega(P)}m^2(\sqrt{k/B}+P/B))\), where \(\omega(P)\) counts the supplied primes. Each signed endpoint is fixed modulo squarefree \(P\), so its possible nonnegative square roots occupy at most \(2^{\omega(P)}\) classes modulo \(P\). Up to \(\sqrt{(2k+1)B}\) this permits at most \(2^{\omega(P)}(1+\sqrt{(2k+1)B}/P)\) candidates per endpoint. Taking \(B\) large enough for (4), (6), and \(B\ge P^2m^6\) gives \(O(\sqrt k/m)\) even after these local repairs. If \(\log P=o(\log N)\), the maximum of those public lower bounds still gives \(B=N^{o(1)}\), so the original padded height guard also persists. The local sampler and its polynomial expected cost concern this integer field law and its separate finite-field witnesses.

The finite-field multiplicity correction and its linear expected proposal bound were developed with the independent quadratic auditor.
