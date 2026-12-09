# Horizontal Bessel contours and whole-box period contraction

This note records an exact bounded-contour representation and a contracted operation on each supplied unit period. The motivating beta-prime discussion supplied the product Bessel kernel; the period contraction uses the already acquired [polynomially marked hard-polygon phase terminal](quadratic-phases-at-the-integer-energy-scale.md). It does not acquire a short aggregate over all periods, and gives no all-input quarter-scale factoring algorithm.

Write \(e(z)=\exp(2\pi iz)\) and \(\psi(z)=J_1(2\sqrt z)/\sqrt z\), with \(\psi(0)=1\). Let \(a>0\) be rational, \(X,Y\ge1\) be integers, and let \(I\subset[X,2X)\cap\mathbb Z\), \(J\subset[Y,2Y)\cap\mathbb Z\) be supplied integer intervals. Empty intervals return zero. Put
\[
 V=|I||J|\le XY,\qquad H=\sqrt{aY/X},\qquad \epsilon=1/(64X),\qquad
 \mathcal S_a=\sum_{x\in I,y\in J}x\psi(4\pi^2axy).
 \tag{1}
\]
Input lengths, including interval endpoints, are denoted by \(\mathcal L\). Accuracy is absolute, with integer \(b\ge1\).

**Finite operation.** A supplied period with integer \(|h|\ge2\) is acquired to error \(2^{-b}\) in work polynomial in
\[
 \mathcal L,b,\quad C_h=1+\frac{aY}{|h|^3}
       +\epsilon\left(2X+\frac{2aY}{h^2}\right).
 \tag{2}
\]
This avoids operand enumeration; the numerical scale \(C_h\) in (2) is charged. Combining it with the explicitly counted periods and the tails below acquires (1) in
\[
 (1+\lceil H\rceil)\operatorname{poly}(\mathcal L,b,1+X/H)
 \tag{3}
\]
bit work. Dependence on the displayed real scale is numerical; rational upper bounds within a constant factor suffice. In particular \(a\asymp N\), \(X\asymp Y\asymp\sqrt N\) gives numerical \(\sqrt N\operatorname{poly}(\mathcal L,b)\) work, not the research target.

## The lower horizontal contour

For every \(x,y,a,\epsilon>0\),
\[
 x\psi(4\pi^2axy)
 =-\frac1{4\pi^2}\int_{\mathbb R-i\epsilon}
       t^{-2}e(xt+ay/t)\,dt.
 \tag{4}
\]
The contour runs left to right. Close it upward by a large semicircle centered at \(-i\epsilon\). The only enclosed singularity is zero, whose residue is
\[
 \sum_{k\ge0}\frac{(2\pi ix)^{k+1}(2\pi iay)^k}{(k+1)!k!}
 =2\pi ix\psi(4\pi^2axy).
\]
The closed integral is therefore \(-4\pi^2x\psi\). On the closing arc the exponentials are bounded by \(e^{2\pi x\epsilon}\exp(O(ay/R))\), and the integral of \(|t|^{-2}\) is \(O(R^{-1})\). This proves the sign and orientation.

For \(t=u-i\epsilon\),
\[
 |e(xt+ay/t)|
 =\exp\left(2\pi x\epsilon-
       \frac{2\pi ay\epsilon}{u^2+\epsilon^2}\right)
 \le e^{\pi/16}.
 \tag{5}
\]
The summed integrand has absolute integral at most \(e^{\pi/16}V\pi/\epsilon\), a magnitude bound with polynomial binary length. Thus the finite geometric factors
\[
 S_I(t)=\sum_{x\in I}e(xt),\qquad S_J(a/t)=\sum_{y\in J}e(ay/t)
 \tag{6}
\]
give a bounded-condition joint integral. Their quotient formulas have removable singularities at integer arguments; the finite sums, evaluated by stable geometric identities or binary doubling, are the definitions.

If \(U>0\) is any random variable and \(K(\xi)=\mathbb E\psi(\xi U)\), replace \(a\) by \(NU\) in (4). Bound (5) is independent of \(U\); Fubini applies. For \(U\sim\operatorname{BetaPrime}(m+2,m-2)\), \(m>2\), averaging first gives the actual Laplace transform \(\mathbb E\exp(-sU)\), with \(s=-2\pi iNy/t\) and \(\Re s>0\). This does not itself price that transform or the outer integral. A closed-circle interchange would encounter growing exponentials against the polynomial tail of \(U\), so this argument would not justify it.

## Contracting a supplied complete period

For integer \(h\), define
\[
 \mathcal I_h=\int_{-1/2}^{1/2}(h+z)^{-2}
       \sum_{x\in I,y\in J}e\left(xz+\frac{ay}{h+z}\right)dv,
 \qquad z=v-i\epsilon.
 \tag{7}
\]
Here \(e(xh)=1\) has been removed exactly. Assume \(|h|\ge2\), and set \(L=x-ay/h^2\). The identity
\[
 \frac{ay}{h+z}=\frac{ay}{h}-\frac{ay}{h^2}z+
              \frac{ayz^2}{h^2(h+z)}
 \tag{8}
\]
factors the integrand into \(e(ay/h)e(Lz)A_h(y,z)\), where
\[
 A_h(y,z)=(h+z)^{-2}
       \exp\left(\frac{2\pi iayz^2}{h^2(h+z)}\right).
\]
On \(|z|\le3/4\), its modulus is at most \(C|h|^{-2}\exp(CaY/|h|^3)\), uniformly for real \(y\in[Y,2Y]\). Its degree-\(D\) Taylor polynomial in \(z\) has coefficients polynomial in \(y\), of degree at most \(D\). On the actual path \(|z|<0.501\), the remainder is bounded by the preceding magnitude times \(C(0.7)^D\). Also \(|e(Lz)|\le\exp(2\pi\epsilon(2X+2aY/h^2))\). Hence \(D=O(b+\log(V+2)+\mathcal L+C_h)\), with a sufficiently large constant, reduces (7) to polynomially many sums of
\[
 A_j(y)e(ay/h)F_j(L),\qquad
 F_j(L)=\int_{-1/2}^{1/2}(v-i\epsilon)^j e(L(v-i\epsilon))\,dv.
 \tag{9}
\]
Rational series arithmetic and polynomially many guard bits for \(2\pi i\) produce the coefficients. Their heights, including monomial conversion, are polynomial in \(D,\mathcal L\).

On the rational polygon \(|L|\le1\), expand the exponential in (9). Degree \(O(b_{\rm piece}+D+\mathcal L)\) suffices because \(|Lz|<1\), where \(b_{\rm piece}\) includes the polynomial coefficient-norm and summation guard bits charged below. On \(|L|\ge1\), use the exact antiderivative
\[
 e(Lz)\sum_{r=0}^j
 \frac{(-1)^rj!\,z^{j-r}}{(j-r)!(2\pi iL)^{r+1}}
 \tag{10}
\]
at \(z_\pm=\pm1/2-i\epsilon\). Their phases, including \(e(ay/h)\), are \(e(ay/h\pm L/2)\), rational linear phases in \((x,y)\), times \(e^{2\pi\epsilon L}\). Split positive and negative \(L\) ranges into dyadic affine slabs with a fixed further subdivision. Reciprocal powers have geometrically convergent Taylor approximations on these slabs; their degrees are polynomial in \(j,b,\mathcal L,C_h\). Polynomialize the real exponential too, since \(\epsilon|L|=O(C_h)\). Factorial coefficients cost \(O(D\log(D+2))\) guard bits. Only \(O(\mathcal L+1)\) slabs occur. Clearing affine denominators, integer-shifted inequalities and separately owned boundary lines make their lattice sets disjoint.

Every resulting sum is a numerical-degree polynomial mark times a rational linear phase over an explicit rational polygon, and is acquired by the cited phase terminal. Charge absolute coefficient magnitudes, the \(V\) sites, and every piece in the precision. No division by a tiny \(L\) occurs on the central slab. This proves (2), including possible cancellation of the signed answer. Rational subinterval endpoints in (7) are also allowed by the same antiderivative; the stated operation uses complete periods.

## Tails, the central period, and the counted inventory

Take an integer
\[
 p=b+\lceil\log_2(2+VX)\rceil+\mathcal L+100,
 \qquad T=\lceil8\max(1,H)\rceil,\qquad U_0=T+1/2.
 \tag{11}
\]
Square comparisons or constant-factor rational bounds compute the needed scale in polynomial bits. The middle horizontal interval is the disjoint union of periods \(-T\le h\le T\). The two infinite horizontal tails deform upward from \(t=\pm U_0-i\epsilon\). Their orientations are opposite: the right tail equals the upward vertical integral, and the left tail equals its negative. Thus one may equivalently use the finite central segment closed by these two upward rays.

For \(t=\pm U_0+i(v-\epsilon)\), \(v\ge\epsilon\),
\[
 \left|e(xt+ay/t)\right|
 =\exp\left[-2\pi(v-\epsilon)
           \left(x-\frac{ay}{|t|^2}\right)\right]
 \le \exp\left[-\pi X(v-\epsilon)\right].
 \tag{12}
\]
Indeed \(ay/U_0^2\le X/32\). For \(0\le v\le\epsilon\) the modulus is bounded by an absolute constant. The horizontal displacement at imaginary height \(R\) tends to zero, since the factor \(e(xt)\) decays exponentially there and \(e(ay/t)\) grows by at most \(\exp(O(ay/R))\). These bounds justify each deformation without crossing zero.

Truncating each vertical ray at \(v=\epsilon+Cp/X\) gives error \(<2^{-b-20}\), with an absolute sufficiently large \(C\). On disks of radius \(1/(128X)\) around the retained ray, \(|\Re t|\ge U_0/2\), and the same argument bounds the geometric products by \(Ve^{O(1)}\) near the base and by a decaying exponential farther up. After rescaling by \(X\), there are \(O(p)\) panels of fixed size and degree \(O(p)\) suffices. Real rational nodes, finite geometric point values, and Taylor or certified polynomial interpolation give both entire tails in polynomial bit work. There is no numerical \(2^b\) tail length or period inventory hidden here.

The central small periods are handled separately. Put \(\rho=H/(1024\sqrt p)\). If \(\rho\ge4\), discard all complete periods with \(|h|\le\lfloor\rho\rfloor-1\). On their union \(|u|\le\rho\), and
\[
 \frac{ay\epsilon}{u^2+\epsilon^2}
 \ge\frac{H^2}{64(\rho^2+\epsilon^2)}\ge c\,2^{14}p
 \tag{13}
\]
for an absolute \(c>0\). Bound (5), together with \(\int|u-i\epsilon|^{-2}du=\pi/\epsilon\), makes their total error \(<2^{-b-20}\). All remaining periods then have \(|h|\ge\rho/2\), so
\[
 \frac{aY}{|h|^3}\le C p^{3/2}\frac XH,
 \qquad \epsilon\left(2X+\frac{2aY}{h^2}\right)\le Cp.
 \tag{14}
\]
An integer cutoff certified below \(\rho\) suffices; exact algebraic square roots are unnecessary.

If \(\rho<4\), retain every period. The three periods \(h=0,\pm1\) are evaluated directly on the original lower line. Their integrands extend to the strip of complex \(u\)-width \(\epsilon/2\), where \(\Im t<0\), \(|t|\ge\epsilon/2\), and their modulus is at most \(CV/\epsilon^2\), independently of \(a\). Therefore \(O(X)\) panels and polynomial degree/precision suffice. This cost is within (3), since \(H<4096\sqrt p\) implies \(X<4096\sqrt p(X/H)\). For the other periods \(|h|\ge2\), their two numerical scales are bounded by \(\operatorname{poly}(p,1+X/H)\): use \(aY=XH^2\) and the same upper bound on \(H\). This avoids invoking (8) at its singular center.

There are \(O(1+H)\) retained or discarded period addresses. Give each retained period error at most \(2^{-b-10}/(2T+1)\); the extra \(O(\log(T+2))\) bits are polynomial in \(\mathcal L\). Together with the two ray and central omission budgets, (4) proves (3).

## What the complete-period calculation does and does not share

The operation integrates a whole supplied period and sums its entire two-dimensional operand box. It does not call a pointwise Bessel oracle on every word or assume a rational-function phase terminal. Integer \(h\) eliminates \(xh\) exactly; (9) handles the conditional affine strip \(x\approx ay/h^2\) without locating a useful integer word.

It does not eliminate the period parameter. Expanding \(a/(H_0+w)\) across a block of integer periods leaves the term \(ayw^2/H_0^3\), cubic in the jointly varying variables \((y,w)\) after the linear part is retained. Its magnitude on a width-\(\Delta\) block is \(O(aY\Delta^2/H_0^3)\). At the balanced scale this only gives polynomial-in-bits block widths by direct bounded-remainder polynomialization. Keeping this term as a phase is outside the cited degree-at-most-two terminal. A new contraction of the reciprocal dependence, or of the associated canonical quotient restrictions, remains necessary to remove the numerical inventory in (3). This statement is a scope limit of these operations, not a lower bound for other algorithms.

The existing [reciprocal-phase block source](consecutive-quotient-readings-by-reciprocal-phase-blocks.md) also charges an explicit quotient inventory \(J=a/H_0\) for its own geometric multipliers, in addition to a reciprocal-phase block cost. It cannot be invoked as an unpriced all-period contractor here. Likewise the apparent poles of the finite geometric quotients in (6) cancel; counting them does not prove an algorithmic lower bound.
