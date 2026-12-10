# Unit-resultant norm planes with every vertical address certified

The unit-resultant construction can retain its residue norm one and arbitrary polynomial-bit input-dependent coefficients while acquiring geometric indecomposability at every horizontal address. The additional setup repairs one explicit polynomial gcd, then varies the already available half-integer slope in one congruence class. A finite exact right-factor menu excludes all bad slopes. This gives a complete vertical contractor at every supplied address, not a useful-address selector or an off-quartic existence assertion. ROOT proposed the pole-involution and slope argument; the parameter reviewer checked it and supplied its explicit gcd repair. [Unit-resultant planes](unit-resultant-clean-norm-planes-with-large-public-coefficients.md) · [Complete vertical searches and their exact right-factor menu](one-clean-norm-plane-with-complete-vertical-searches.md)

## 1. The rigid unit remainder and the remaining slope

Let \(k\ge9\) be odd, \(h=k-2\), \(d=2k\), and put
\[
 P(\xi)=\xi(\xi-1)=Z,\quad w=2\xi-1,\quad \ell=1+4Z=w^2,\quad \delta=-1/4,\quad \eta=2^{-d}.
\]
Suppose \(S\in\mathbb Z[Z]\) is monic of degree \(h\), with \(S(0)=1\) and \(S(\delta)=\delta^h\). A monic degree-\(k\) polynomial \(E\) satisfying
\[
 E\equiv1\pmod S,\qquad E(0)=0,\qquad E(\delta)=\eta
\]
is unique. Explicitly,
\[
 E=1+S T,\qquad T=Z^2+aZ-1,\qquad
                  a=-4^{h+1}-\frac72.                              \tag{1}
\]
Indeed \(T\) is monic quadratic, its constant term is \(-1\), and its value at \(\delta\) is \(4^h-1/16\). Thus a perturbation of \(E\) preserving these conditions is unavailable.

For positive \(N\), a nonzero half-integer \(z_0\), and coordinates \(u,H\), the plane is
\[
 F_{u,H}=E^2+NS^2\ell-z_0^2S^2\ell Z^2
                 +2uS\ell E+HS^2\ell Z.                            \tag{2}
\]
Set \(v=z_0^2\). Its map to the vertical parameter is
\[
 f_{u,v}=-F_{u,0}/(S^2\ell Z)=f_{00}+u b+vZ,\qquad
 f_{00}=-N/Z-E^2/(S^2\ell Z),\quad b=-2E/(SZ).                      \tag{3}
\]
For every complex \(u,v\), the poles are simple at \(0,\delta\), and double at infinity and every root of \(S\), provided \(S\) is squarefree. Their locations and orders do not change: \(N\ne0\), \(E(\delta)=\eta\ne0\), and \(E=1\bmod S\) prevent finite cancellation; the coefficient of \(Z^2\) at infinity is \(-1/4\). The degree is \(d\).

We impose squarefreeness and the explicit guard
\[
 \gcd(S,\mathcal R_h)=1,\qquad
 \mathcal R_h(Z)=4^{h-1}(4Z+1)^{h+1}-Z^{h+1}.
\]
Section 3 repairs this gcd on any acquired clean unit-resultant chart without changing its odd-prime register or excluding any compatible factor pair.

## 2. At most one parameter pair for each right factor

**Intersection lemma.** For a squarefree \(S\) satisfying the guard above and any rational function \(g\in\mathbb C(Z)\) of degree at least two, there is at most one pair \((u,v)\in\mathbb C^2\) for which \(f_{u,v}\in\mathbb C(g)\).

Suppose two distinct pairs exist. If their \(u\)-coordinates agree, their difference puts \(Z\) in \(\mathbb C(g)\), impossible. Otherwise
\[
                         L=b+cZ\in\mathbb C(g)                     \tag{4}
\]
for some complex \(c\). At least one \(f_{u,v}\) also belongs to this field; this extra fact is essential in the following pole argument.

Write \(f_{u,v}=A\circ g\). Its simple pole at \(\delta\) implies that \(A\) has a simple pole at \(g(\delta)\) and \(g\) is unramified there. Every point in the complete fiber of \(g(\delta)\) is a pole of \(f_{u,v}\). Since \(L\) is finite at \(\delta\) and belongs to \(\mathbb C(g)\), it is finite at every point of that fiber. But \(L\) has a simple pole at every root of \(S\). It also has a simple pole at infinity unless \(c=2\). If \(c=2\), direct evaluation of (1) gives
\[
                    L(\delta)=-1,\qquad L(\infty)=-2a\ne-1,         \tag{5}
\]
so infinity still cannot be in the fiber. The fiber is therefore contained in \(\{0,\delta\}\). Both are simple poles of \(f_{u,v}\), so their multiplicities in this fiber are one. It follows that \(\deg g=2\), and the fiber is exactly \(\{0,\delta\}\).

When \(c=2\), cancelling \(Z\) in
\[
                 b+2Z=-2a+\frac{2(S-1)}{ZS}
\]
shows that this rational function has degree \(h\): its denominator is \(S\), and its numerator is nonzero at every root of \(S\). This odd degree cannot be divisible by \(\deg g=2\).

For \(c\ne2\), the quadratic extension \(\mathbb C(Z)/\mathbb C(g)\) has a nonidentity Möbius involution \(\tau\). It exchanges \(0,\delta\) and preserves \(L\). Hence it permutes the simple-pole set consisting of the roots of \(S\) and infinity. It cannot fix infinity, since a function invariant under a quadratic involution has even pole order at a fixed point. Write
\[
 \tau(Z)=\frac{\delta-Z}{1+\gamma Z},\qquad
       \gamma\ne0,\quad 1+\gamma\delta\ne0.                         \tag{6}
\]
This allows arbitrary complex \(\gamma\); no rational descent of the right factor is assumed.

Let \(n=h+1\), and let \(S_h(Z,W)=W^hS(Z/W)\). The binary form
\(\mathcal T(Z,W)=W S_h(Z,W)\) has as its simple zero divisor precisely that pole set. Thus, for some nonzero complex \(\kappa\),
\[
 \mathcal T(-Z+\delta W,\gamma Z+W)=\kappa\mathcal T(Z,W).
\]
At \((Z,W)=(0,1)\), the two sides give \(\kappa=\delta^h\). The matrix in (6) squares to \((1+\gamma\delta)I\), so
\[
                        (1+\gamma\delta)^n=\delta^{2h}.             \tag{7}
\]
The point \(\alpha=\tau(\infty)=-1/\gamma\) is a root of \(S\). Equation (7) gives
\[
 (\alpha-\delta)^{h+1}=\delta^{2h}\alpha^{h+1},
 \qquad \mathcal R_h(\alpha)=0.
\]
The second equality follows by clearing powers of 4. It contradicts the gcd guard. This proves the intersection lemma for arbitrary complex right factors; no descent of the involution to \(\mathbb Q\) is needed.

## 3. Repairing an arbitrary acquired pole polynomial

Start with any held clean chart from the unit-resultant source. Write its already acquired pole polynomial as \(S_*\), including any allowed polynomial-bit input-dependent perturbation. Its reduction modulo the clean prime \(q\) is squarefree and has nonzero values at \(1,-1\); it is monic of degree \(h\), with \(S_*(0)=1\) and \(S_*(\delta)=\delta^h\). For
\[
 0\le t\le h+1,\qquad S_t=S_*+2qN t\,Z\ell,                         \tag{8}
\]
test \(\gcd(S_t,\mathcal R_h)=1\) by exact rational polynomial arithmetic, and choose the first passing value.

The polynomial \(\mathcal R_h\) has degree \(h+1\), coefficient bit lengths \(O(h)\), and
\[
             \mathcal R_h(0)=4^{h-1}\ne0,\qquad
             \mathcal R_h(\delta)=-\delta^{h+1}\ne0.
\]
Every root \(\alpha\) therefore has \(2qN\alpha\ell(\alpha)\ne0\), so it rules out at most one complex value of \(t\). At most \(h+1\) values are excluded. The \(h+2\) integers in (8) contain a passing choice, found in polynomial bit work. Repeated roots of \(\mathcal R_h\), if any, would not affect this upper bound.

The change preserves monicity, both exact evaluations, and the entire reduction modulo \(q\). In particular \(S_t\) is squarefree over \(\mathbb Q\), and its values at \(1,-1\) stay nonzero. Set \(S=S_t\) and reconstruct \(E=1+ST\) from (1). The integral reference factor remains \(1+S(P)Q_4\), with its same clean reduction, endpoint residues and exact midpoint, using the previously acquired integer quartic \(Q_4\). Thus every plant and the unit remainder are retained. The coefficient-bit increase in (8) is polynomial in the written input. All changes to \(S\), including an arbitrary large initial choice, are completed before the slope menu is formed.

## 4. The exact slope certificate and its cost

For the fixed \(S\), put \(\Omega=\{0,\delta,\infty\}\cup\{S=0\}\). Any decomposition \(f_{u,v}=A\circ g\), with both degrees at least two, has an outer function with at least two poles: one outer pole would give order at least two at every composite pole, contrary to the simple poles. Move two outer poles to zero and infinity. The two complete fibers of \(g\) are supported on \(\Omega\), each point with multiplicity at most two. Consequently, up to a nonzero scalar, \(g\) occurs in the menu assigning orders in
\[
                            \{-2,-1,0,1,2\}
\]
to the \(h+3\) points, with total degree zero and common positive/negative degree between 2 and \(d/2\). This gives at most \(M=5^{h+3}\) entries. The menu is acquired in a splitting field of \(S\), of degree at most \(h!\), using the exact uniform construction and bit bounds of the complete-vertical source. Its cost is \(\exp(O(d\log d))\operatorname{poly}(\mathcal S)\), where \(\mathcal S\) is the written input length, including the coefficients of the repaired pole polynomial.

For a menu function \(g=a_g/b_g\), form
\[
 \Gamma_g(X,Y)=a_g(X)b_g(Y)-a_g(Y)b_g(X).
\]
Clear a common denominator in \(f_{u,v}(X)-f_{u,v}(Y)\), obtaining \(M_0+uM_1+vM_2\). Solve the coefficient equations
\[
                         M_0+uM_1+vM_2=\Gamma_g W,                  \tag{9}
\]
with \(\deg W\le2d\). These are affine linear equations over the written splitting field in \(u,v\) and the coefficients of \(W\). Divisibility is equivalent to \(f_{u,v}\in\mathbb C(g)\): on a generic complete fiber it says precisely that the function is constant. The degree bound is sufficient after the common denominator is used. The intersection lemma shows that the consistent system has exactly one parameter pair; inconsistent systems are discarded. Exact linear algebra finds the pair in the same splitting field. Every bad value of \(v\) is therefore among at most \(M\) explicitly acquired algebraic numbers.

The integral quartic lift of the unit-resultant source leaves \(z_0\) in an odd-half-integer congruence class modulo \(q\). More explicitly, changing its free coefficient \(c_1\) by \(qj\) changes the quartic by \(qj\,wZ\), hence changes \(z_0\) to \(z_*+qj\) while leaving the symmetric part, \(E\), endpoints and midpoint unchanged. It preserves its reduction modulo \(q\). Choose
\[
                   z_0=z_*+qj,\qquad 0\le j<4M.                     \tag{10}
\]
It is always a nonzero odd half-integer. Each excluded value of \(v=z_0^2\) rules out at most two integers \(j\); hence at least half the choices pass. Comparison with the list from (9) is exact in the splitting field. Uniform rejection has expected at most two trials; alternatively the finite grid can be scanned. The selected slope has \(O(h+\log q)\) bits beyond the initial lift. There is no conditioning on a later address \(u\).

For every accepted slope and every complex \(u\), the rational map (3) is geometrically indecomposable. This assertion is exact and includes exceptional critical-value configurations; no all-address Morse assertion is needed. The complete setup cost is
\[
               \exp(O(d\log d))\operatorname{poly}(\mathcal S),       \tag{11}
\]
in addition to the already charged clean-register setup. The factorial splitting-field degree is numerical and is included in (11).

## 5. Retained support, full sign kernel and native cost

The repair in (8) and the slope change in (10) preserve the clean odd-prime register. Every compatible odd ordered pair \(UV=N\) still has the integral monic plant
\[
 E+uS\ell+wS(v_0+z_0Z),\qquad
              u=(U+V)/2,\quad v_0=(V-U)/2.
\]
Its endpoints are \(U,V\), its midpoint is \(\eta\), and its plane coordinate is \(H=4u^2-2z_0v_0\). Thus it lies on the designated quartic
\[
                      (4u^2-H)^2=4z_0^2(u^2-N).                     \tag{12}
\]
Every field in (2) is congruent to one modulo \(S\). The absolute norm of each integral global-factor remainder in the order defined by \(S(\xi(\xi-1))\) remains one. The complete bounded-height residue inventory therefore keeps the unit-resultant cost, regardless of the allowed large coefficients of the repaired pole polynomial.

At every fixed complex \(u\), indecomposability gives primitive root monodromy over the vertical parameter. The pole orders at infinity in that parameter are the same as in the complete-vertical source: in the ordered-root local field, \(\ell(\alpha)\) has valuation \(+2\) at the branch approaching \(\delta\), valuation \(-1\) at each of the two escaping branches, and valuation zero elsewhere. Adjoining the square roots gives a pure flip of those two escaping signs. Its conjugates under a primitive root group generate the full even sign kernel. The product is already square because
\[
                  \prod_i\ell(\alpha_i)=4^dF(\delta)=1.
\]
Hence the parity trace components have degree \(2^{d-1}\), and the existing complete selector lists every global-square field on each supplied rational vertical in a written integral height box. Only the pole, primitivity and parity parts of that source are used; its former free-\(E\) perturbation and probability proof are not imported. [Every-address sign and selector proof](one-clean-norm-plane-with-complete-vertical-searches.md#5-primitivity-and-the-full-even-sign-kernel-at-every-address)

For \(L=\log(2N)\), \(Q=(L(\log(2L))^3)^{1/4}\), and native \(d\asymp(L/\log(2L))^{1/4}\), (11) is \(\exp(O(Q))\) when the written coefficients have polynomially many bits. The scalar gcd repair costs polynomial bit work; the slope grid costs at most another exponential in \(d\). Applying this to the complete clean endpoint bank of the unit-resultant source retains its total expected \(\exp(O(Q))\) invoice. All compatible factor pairs remain covered. The field-height bound is recomputed from the actual written \(S,E,z_0\) and the chosen operand bound; it still has polynomially many bits. A complete vertical call has the previously stated factor \(H_F^{1/2^{d-1}}\) and polynomial dependence on the written address and height data.

Thus one acquires, at the same target budget, unit-resultant planes with complete vertical searches at **every** supplied horizontal address. The construction does not identify an address of a proper planted factor, prove an off-quartic split, or replace the missing useful-point search by a count.
