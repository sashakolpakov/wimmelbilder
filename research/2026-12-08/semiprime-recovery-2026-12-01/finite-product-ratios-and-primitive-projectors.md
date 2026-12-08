# Finite-product ratios and primitive projectors

A finite half-product gives the complete quadratic quotient after order-dependent zero cancellation. Its product of explicit projector factors compresses by gcd strata, which are precisely the information missing from the proposed evaluator. A second comparison comes from q-binomial coefficients: short coefficients admit a public formula under a least-prime promise, and the central coefficient gives the primitive projector modulo two. None of these identities pays for the needed coefficient at quarter cost. [The constant-coefficient target](one-constant-coefficient-for-all-odd-inputs.md)

Let \(N>1\) be odd, use the cyclic ring with \(X^N=1\), and take \(u\) a unit modulo \(N\). Put \(P_u=\sum_{y\bmod N}X^{uy^2}\) and \(R_u=P_u/P_1\). The quotient is defined in the 2-adic ring since \(P_1\equiv1\bmod2\). At a complex root \(X=\xi\) of order \(m\mid N\), the quotient value is \((u/m)\), with value one at \(m=1\). For a divisor \(d\mid N\) write
\[
 D_d=\frac dN\sum_{j=0}^{N/d-1}X^{dj}.
\]
This projector evaluates to one when \(\xi^d=1\) and zero otherwise. In particular \(D_1\) is the trivial-frequency projector and \(D_N=1\). Products satisfy \(D_dD_e=D_{\gcd(d,e)}\).

## A finite product for every order

Put \(K=(N-1)/2\) and take \(r\bmod N\) with \(2r\equiv K(K+1)/2\). Define
\[
 H_u(X,Y)=\prod_{j=1}^K(1-YX^{uj}).
\]
At order \(m\), the first \((N/m-1)/2\) complete blocks of length \(m\) give a factor \((1-Y^m)^{(N/m-1)/2}\) in both \(H_u\) and \(H_1\). The residual product is the half-product for modulus \(m\). Thus \(H_u/H_1\) at \(\xi\) has a removable value at \(Y=1\), obtained by canceling those common factors.

For an explicit ring formula, multiply \(1,\ldots,K\) by \(u\) modulo \(N\). The resulting classes give one of \(k,-k\) for every \(1\le k\le K\). Let \(S_u\) be the set of \(k\)'s occurring with negative sign. At a root \(\xi\), a negative choice contributes \(-\xi^{-k}\) to the ratio at \(Y=1\) when \(\xi^k\ne1\), and contributes one when \(\xi^k=1\). Both cases are represented by \(-X^{-k}(1-2D_{\gcd(k,N)})\). Also
\[
 \sum_{k\in S_u}k\equiv (1-u)r\pmod N.
\]
This follows by summing the signed representatives of the \(u\)-multiples. The sign \((-1)^{|S_u|}\) is the sign of multiplication by \(u\) on the full residue set, because permuting the opposite pairs is even. It equals the Jacobi symbol \((u/N)\).

Consequently the coefficientwise removable value satisfies
\[
 R_u=\left.X^{-(u-1)r}\frac{H_u}{H_1}\right|_{Y=1}
     =(u/N)\prod_{k\in S_u}(1-2D_{\gcd(k,N)}).                    \tag{1}
\]
For the first equality, apply the same signed representative argument at each order \(m\) after removing the full blocks. The half-product phase there is the restriction of \(r\), since \((N^2-1)/8\equiv(m^2-1)/8\bmod m\). The local ratio therefore equals \((u/m)\) after removing the phase. This proves the ring equality by evaluation at all complex roots and hence over the odd-denominator coefficient ring and its 2-adic completion.

The product can be grouped by \(d=\gcd(k,N)\). The sign from the class \(d=N/m\) is the sign of multiplication by \(u\) on \((\mathbb Z/m)^*\), by pairing the units with their negatives. For \(m>1\), this sign is \((-1)^{\varphi(m)/\operatorname{ord}_m(u)}\), as seen by its cycles. If \(m\) has at least two distinct prime factors, its unit group's 2-primary part is a product of at least two nontrivial cyclic factors. An element's order cannot contain the full 2-part of the group size, and the sign is positive. If \(m=p^j\), the group is cyclic and the sign is \((u/p)\). These class signs also give the Jacobi sign on all residues by taking the product over nonzero gcd classes. Since each \(1-2D_d\) is an involution, the grouped formula is
\[
 R_u=(u/N)\prod_{\substack{p^j\mid N,\ j\ge1\\(u/p)=-1}}
                              (1-2D_{N/p^j}).                    \tag{2}
\]

This is a short product once the relevant prime powers are supplied. Its direct enumeration from (1) takes \(\Theta(N)\) visits to the signed representatives and gcd tests; a proper gcd seen on such a visit can already yield a factor. Knowing only the unit class \(d=1\) supplies a trivial-frequency projector. Using the prime-power indexing in (2) requires a way to generate the proper gcd classes. On the other hand, the constant coefficient is readily computed with given prime powers by the existing local rational product, so building dense projector coefficients after finding them is unnecessary.

## Primitive support and compact product tests

The product
\[
 E_N=\frac1N\prod_{j=1}^{N-1}(1-X^j)
\]
is the primitive-frequency projector. At a primitive root the product is \(N\), by differentiating \(Z^N-1\) or multiplying its nontrivial-root differences from one. A proper-order root has a zero factor. Thus \([X^h]E_N=c_N(h)/N\), where \(c_N\) is the Ramanujan sum. Its constant coefficient is \(\varphi(N)/N\), so on distinct-prime semiprimes supplying this coefficient at \(2^k>N\) gives \(p+q=N+1-\varphi(N)\) exactly and hence the factors. Also \(R_u E_N=(u/N)E_N\), so projecting the quotient onto this known spectral class removes its character variation.

The identity \(E_N=\prod_{p\mid N}(1-D_{N/p})\) compresses the product once the prime divisors are supplied. Another product, \(\prod_{j=1}^{N-1}(1+X^j)\), evaluates at order \(m\mid N\) to \(2^{N/m-1}\). Inverting the Fourier transform by exact root order gives
\[
 [X^h]\left(\prod_{j=1}^{N-1}(1+X^j)-E_N\right)
     =\frac1N\sum_{\substack{m\mid N\\m<N}}2^{N/m-1}c_m(h).
\]
The Ramanujan sums are integers and \(N\) is odd. Thus the product agrees with \(E_N\bmod 2^k\) when the least prime factor is greater than \(k\). A doubling orbit \(C\) of nonzero residues gives
\[
                 \prod_{j\in C}(1+X^j)
                   =1+(2^{|C|}-1)D_{\gcd(j,N)} .
\]
Indeed when \(\xi^j\ne1\) the factors telescope by \(1+X^j=(1-X^{2j})/(1-X^j)\), and otherwise they are all two. A unit orbit only gives the trivial-frequency term. At precision \(2^k\) its coefficient can be found by testing its length up to \(k\): if it is longer, \(2^{|C|}\) vanishes. A nonunit representative supplies a proper gcd. The orbit formula therefore gives a short evaluator of a supplied unit packet, and does not generate the missing packets in the primitive projection.

The full product has an expanded degree \(N(N-1)/2\) before cyclic reduction. A direct cyclic computation uses \(N-1\) factors, with length-\(N\) coefficient states. Each factor is a signed shift and addition on the coefficient vector, so even the inexpensive per-factor update takes \(O(Nk)\) bit work at modulus \(2^k\). Simply pairing opposite exponents or canceling the above orbit ratios does not by itself evaluate the coefficient of the primitive projection.

## Gaussian binomial coefficients at all orders

Define
\[
 {\cal A}_N(X,Y)=\prod_{i=0}^{N-1}(1+Y X^i).
\]
At a root of order \(m\mid N\) this equals \((1+Y^m)^{N/m}\). Thus its coefficient at \(Y^a\) evaluates to \(\binom{N/m}{a/m}\) if \(m\mid a\), and to zero otherwise. If \((a,N)=1\), the coefficient is \(\binom Na D_1\), and its constant coefficient can be evaluated in polynomial bit work in \(a+\log N\) by the ordinary binomial product. If \(0<a<N\) has a mixed gcd with \(N\), the index itself supplies a factor. The derivative at \(Y=-1\) is \(NE_N\), but it sums all \(N\) nonconstant \(Y\)-coefficients, including the nonunit indices.

For \(0\le a<N\), remove the \(i=0\) factor and use the defining Gaussian binomial identity
\[
 {\cal A}_N(X,Y)/(1+Y)=
       \sum_{a=0}^{N-1}Y^a X^{a(a+1)/2}{N-1\brack a}_X .
\]
If \(\xi\) has order \(m\) and \(h=\lfloor a/m\rfloor\), this gives the exact specialization
\[
 {N-1\brack a}_\xi
  =\xi^{-a(a+1)/2}(-1)^{a+h}\binom{N/m-1}{h}.
\]
Indeed expansion of \(1/(1+Y)\) gives the partial alternating binomial sum in \(h\), which telescopes to the displayed binomial. It is an identity of polynomial coefficients and does not require division at a root in the variable \(X\).

For \(a\) below the least prime factor, \(h=0\) at every nontrivial order. Consequently the cyclic Gaussian binomial is just
\[
 (-1)^a X^{-a(a+1)/2}
       +\bigl(\tbinom{N-1}{a}-(-1)^a\bigr)D_1 .
\]
This is a paid short evaluation at small \(a\) on the stated promise, and treats every nontrivial order alike. At the central index \(a=(N-1)/2\), one instead has the binary projector identity
\[
 (-1)^aX^{a(a+1)/2}{N-1\brack a}_X\equiv E_N\pmod2 .
\]
For a proper order \(m\), the associated binomial is central with top row \(N/m-1>0\) even and is therefore even. At the primitive order the normalized coefficient is one. The specialization holds over an algebraic closure of the binary field as well, where the \(N\)-th roots are distinct. This gives another initial projector for dyadic lifting. Ordinary q-Pascal coefficient expansion at the central index has degree \(a(N-1-a)\), quadratic in \(N\) before cyclic reduction. Computing an informative coefficient from the implicit central polynomial is the remaining acquisition issue.

## Resultant trace and checks

Introduce a variable \(Z\) with \(Z^2=0\). The resultant identity over the dyadic coefficient ring is
\[
 \frac{\operatorname{Res}(X^N-1,P_1+ZP_u)}
      {\operatorname{Res}(X^N-1,P_1)}
                  =1+ZN[X^0]R_u.
\]
The monic first polynomial makes the numerator the product of its second argument at the roots. Division is permitted since \(P_1\equiv1\bmod2\). The linear term sums \(R_u\) over all roots. The usual resultant on the reduced polynomials is still a degree-\(N\) computation with \(N\) input coefficient positions. This identity does not supply a short resultant computation for the implicit chirp.

The product ratio in (1) was compared to an independent dense Newton inverse of \(P_1\) for 74 toy unit cases on \(N=9,15,21,35,45\), at dyadic precision five. The primitive projector was compared to its Ramanujan coefficients on the same five moduli. Direct subset expansion checked 22 short or central Gaussian binomial cases. The checks verify the finite identities and carry no runtime implication.
