# Compact units and common norms in an explicit quartic order

A small written Pell unit makes principality of a **supplied ideal** polynomial-time in the explicit quartic order below. No maximal-order basis or conductor factorization is used. The same normalization preserves both imaginary-quadratic relative norms. However, a common element gives the same scalar square root modulo the input in both fields. This provides a contractor for held ideals, not a supplier of useful independent norm representations. The order and Pell source were proposed in the archive discussion with ROOT.

## The order and its compact unit

Let \(N>1\) be odd and \(s\ge1\) an integer. Put
\[
 u^2=-sN,\quad v^2=-(s+1)N,\quad w^2=s(s+1),\quad uv=-Nw,
 \qquad L=\mathbb Q(u,v),\quad F=\mathbb Q(w).
\]
The rational number \(s/(s+1)\) is not a square: its relatively prime numerator and denominator would have to be consecutive positive squares. Hence the two imaginary quadratic fields \(K_1=\mathbb Q(u)\), \(K_2=\mathbb Q(v)\) are distinct, \([L:\mathbb Q]=4\), and \(F\) is their real quadratic companion. The free lattice
\[
                         O=\mathbb Z\{1,u,v,w\}
\]
is an actual integral order. Besides the three squares, its multiplication table is
\[
                  uv=-Nw,\qquad uw=sv,\qquad vw=(s+1)u.       \tag{1}
\]
Thus closure is explicit, and every basis element is integral. Its trace Gram matrix is diagonal with entries \(4,-4sN,-4(s+1)N,4s(s+1)\). In particular
\[
                    \Delta_O=256s^2(s+1)^2N^2.               \tag{2}
\]
All field and order data have bit length polynomial in \(\log(2N)+\log(2s)\). The fixed suborders are \(B_1=O\cap K_1=\mathbb Z[u]\), \(B_2=\mathbb Z[v]\), and \(B_F=\mathbb Z[w]\).

The two complex-conjugate pairs give signature \((0,2)\). The explicit element
\[
 \varepsilon=2s+1+2w>1,\qquad
 \varepsilon^{-1}=2s+1-2w\in O,
 \qquad 1<\varepsilon<4s+2                               \tag{3}
\]
is a unit. At the two real embeddings of \(F\) its values are \(\varepsilon,\varepsilon^{-1}\), so its logarithm spans the one-dimensional norm-one logarithmic space of \(L\). This assertion does not require a fundamental unit or the index of the subgroup it generates. If \(\tau_i\) fixes \(K_i\), then \(\tau_i(w)=-w\), and
\[
                         N_{L/K_i}(\varepsilon)=1
                                      \quad(i=1,2).          \tag{4}
\]

## Polynomial principality for a written ideal

Supply a full-rank integral invertible \(O\)-ideal \(J\) by an integer basis, and let \(M=[O:J]\), computed by a determinant. There is a deterministic polynomial-bit algorithm deciding whether \(J\) is principal and returning a generator when it is. Its input size includes the basis of \(J\), \(N\), and \(s\).

If \(J=(\alpha)\), the absolute field norm of \(\alpha\) is \(M>0\). Let \(r_1,r_2\) be its absolute values at the two complex places, so \(r_1^2r_2^2=M\). Multiplication by a suitable integral power of (3) gives another generator with
\[
 M^{1/4}\varepsilon^{-1/2}\le r_i
       \le M^{1/4}\varepsilon^{1/2}\qquad(i=1,2).             \tag{5}
\]
This is rounding one real logarithmic coordinate; the algorithm need not know the original generator or the rounding exponent. The four signed conjugation formulas recover the coefficients in the basis \(1,u,v,w\). Each coefficient has absolute value at most \(\max(r_1,r_2)\), since \(|u|,|v|,|w|\ge1\). The explicit integer cap
\[
                              H=(M+1)(4s+2)                 \tag{6}
\]
therefore covers at least one generator whenever one exists.

List elements of \(J\) within this coefficient cap and of norm exactly \(M\) by dyadic embedding boxes. Put \(R_0=4H(1+sN+(s+1)N+s(s+1))\). Every element within the cap has both absolute values at most \(R_0\); if its norm is \(M\ge1\), each is at least \(R_0^{-1}\). There are therefore polynomially many radius choices. Keep boxes with upper complex radii \(R_1,R_2\) satisfying \(R_1^2R_2^2\le16M\). Every required element belongs to such a box. Every nonzero \(\beta\in J\) satisfies
\[
                  |N_{L/\mathbb Q}\beta|
                    =M[J:(\beta)]\ge M.                    \tag{7}
\]
Consequently each box contains only a constant number of lattice points: subdivide its four real-coordinate intervals into a fixed number of pieces so that a difference within one cell would have norm less than \(M\), contradicting (7). Rational outer approximations preserve this argument after a constant enlargement; the explicit radicals and coefficient cap require only polynomial precision. [Fixed-dimensional integer feasibility](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=2) and binary bisection in the coefficient coordinates enumerate those points in polynomial bit work. The [dyadic norm/index packing proof](ideal-index-bounds-for-large-norms-on-clean-planes.md#the-packing-estimate) applies here directly in the displayed four-element basis; monogenicity is unnecessary for this field-lattice argument.

Test ideal membership and the exact multiplication determinant at output. A retained element of norm \(M\) satisfies \((\alpha)\subseteq J\) with equal indices, hence generates \(J\). This proves completeness and the claimed cost. Using just one balanced box would instead charge its numerical volume \(M\varepsilon^2\); the dyadic product restriction is what removes that unwanted loss. No search through a numerical interval of size \(M\) or \(s\) occurs.

## Common generators have synchronized scalar roots

Write \(\alpha=A+Bu+Cv+Ew\in O\), and let \(\beta_i=N_{L/K_i}\alpha\). Their scalar coefficients are
\[
 \begin{aligned}
 x_1&=A^2-s(s+1)E^2+N((s+1)C^2-sB^2),\\
 x_2&=A^2-s(s+1)E^2-N((s+1)C^2-sB^2).
 \end{aligned}                                               \tag{8}
\]
The other coefficients are \(2AB-2(s+1)CE\) on \(u\), and \(2AC-2sBE\) on \(v\). If \(N_{L/\mathbb Q}\alpha=M\), then \(x_i^2\equiv M\pmod N\), but also
\[
                      x_1-x_2=2N((s+1)C^2-sB^2).             \tag{9}
\]
Thus for \(\gcd(M,N)=1\) these are the same invertible root. The formulas persist for coefficients with a common denominator coprime to \(N\). By (4), the compact-unit normalization preserves both \(\beta_i\) exactly, not merely their common absolute norm.

Every \(O\)-unit has relative norms in \(B_i^\times=\{\pm1\}\), since \(sN,(s+1)N>1\). Equation (9) makes those two signs equal for odd \(N\). Independently changing a quadratic generator by its unit changes only a global sign, so it cannot turn (9) into a useful mixed-sign comparison.

For example, supply a prime \(P\nmid\Delta_O\) and elements \(\beta_i\in B_i\) of norm \(P\). Their degree-one prime ideals define the compatible quartic prime
\[
                            J=\beta_1O+\beta_2O
\]
of index \(P\): modulo \(P\), the two prescribed coordinates select one of the four split points of \(O\). The preceding listing tests principality of this written \(J\); its complete normalized generator list may also be filtered by the two specified relative norms, since (4) preserves those filters. A useful pair of scalar roots cannot come from such a common generator. Acquiring nonprincipal quartic ideals whose relative norms are principal is a different requirement.

## The natural class correction is a real-field transfer

Use invertible ideal representatives coprime to the known discriminant (2). Extension and norm at these primes have their usual unramified identities. They induce the corresponding class maps; principal representatives that are units at the excluded primes have relative norms that are units there as well. Write \(\tau_F=\tau_1\tau_2\), fixing \(F\). For an ideal class \(g\), put \(e_i(g)=\operatorname{ext}_{K_i}N_{L/K_i}g=g\,\tau_i(g)\). The product of all four Galois conjugates is the extension of a rational principal ideal. Hence
\[
 \frac{g^2}{e_1(g)e_2(g)}
       =(\tau_1(g)\tau_2(g))^{-1}
       =g\tau_F(g)
       =\operatorname{ext}_{F}N_{L/F}g.                     \tag{10}
\]
This correction does not supply an independent common-norm class: it is a transfer from the real field. Indeed the extension of a written \(B_F\)-ideal of norm \(m\) has both relative norm ideals equal to \(mB_i\), with the same rational generator \(m\). This gives a synchronized pair, not a useful orientation. Formula (10) asserts no distribution of other classes in the common norm kernel.

Finally, \(\mathbb Z[u,v]\) has index \(N\) in \(O\), because \(uv=-Nw\). The small unit (3) need not lie in that smaller tensor order. The contractor is for the explicitly given \(O\); it does not silently compute a maximal order, preserve an unspecified smaller order, or supply a productive class. No all-input factoring bound or useful-incidence theorem follows from this principality result alone.
