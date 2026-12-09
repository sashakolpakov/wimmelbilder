# Binary-order product resolvents centered anywhere on a dyadic progression

Let \(N\ge1,\ q=2^e\ge1,\ 0\le r<q\) be integers. Let \(h>0\) be rational, \(s\ge3\) a binary-written integer, \(b\ge1\) an integer, and \(g=\gcd(q,r)\), including \(g=q\) when \(r=0\). There is a deterministic algorithm giving absolute error at most \(2^{-b}\) for the complex sum
\[
      S=\sum_{\substack{n\ge1\\n\equiv r\pmod q}}\sigma_1(n)
                     \left(\frac{ih}{n-N+ih}\right)^s .
\]
Its bit work is
\[
  \left(1+\sqrt{q/g}+(N/g)^{1/3}\right)
  \operatorname{poly}\bigl(b,\log(2Nq),\operatorname{bits}(h),\log(2s)\bigr).
  \tag{1}
\]
The same construction applies on a supplied bounded rational polygon of positive integer operand pairs with mark \(x\), charging its description and coordinate bounds. The factor at \(n=N\) is exactly one. The infinite series includes its full coefficient \(\sigma_1(N)\) precisely when \(N\equiv r\pmod q\). The estimate allows cancellation between other terms and gives absolute accuracy. It does not require any factorization of \(N\) or of earlier progression members.

## Finite support and the affine lattices

Unfold \(\sigma_1(n)=\sum_{xy=n}x\) over positive operands. For \(n\ge2(N+h+1)\), the kernel has modulus at most \((2h/n)^3\), uniformly for \(s\ge3\). The sum of \(x/(xy)^3\) over \(x>U\) or \(y>U\) is at most \(4/U\), by comparison of the tails of the two convergent power sums with integrals. Thus \(U=\lceil 2^{b+10}(N+h+1)^3\rceil\) suffices to truncate both operands at \(U\) with error below \(2^{-b-3}\). For a finite polygon use a supplied or computed upper bound instead. Triangulate a nonconvex polygon with disjoint ownership. Rational strict facets can be tightened on integer parameters after clearing denominators.

For \(r\ne0\), write \(g=2^v,\ Q=q/g,\ r'=r/g\). Disjointly choose \(0\le j\le v\) and write the physical operands as \(2^j x,\ 2^{v-j}y\), with \(x,y\) odd. They must satisfy \(xy\equiv r'\pmod Q\). Set \(m=2^{\lceil\log_2(Q)/2\rceil}\), which gives \(Q\mid m^2\). For every odd \(c\bmod m\) take
\[
       x=c+m z,\qquad y=b_0-m r'c^{-2} z+Qw,\qquad b_0=[r'c^{-1}]_Q .
\]
Use the modular inverses modulo \(Q\) and integral representatives. Expanding the product proves the congruence, and the inverse at \(c+m z\) shows that these are all its solutions, each once. Each lattice has determinant \(\Delta=mQ\). The scaled center and height are \(T=N/g\) and \(H=h/g\), and the mark is \(2^j x\). [Affine charts for the dyadic inverse](polynomial-covers-of-a-dyadic-inverse-graph.md)

For \(r=0\), choose \(0\le j<e\), first operand \(2^jx\) with \(x\) odd, and second operand \(2^{e-j}y\) unrestricted. Add the case of first operand \(qx\) and unrestricted second operand \(y\). The corresponding scaled lattices have determinants two and one, and \(T=N/q,\ H=h/q\). For \(q=1\) only the last case occurs. From here \(x,y\) are the scaled positive operands, and the physical mark is at most \(U\) at each site.

## A sign partition with a thin middle strip

Fix one lattice. In each dyadic band \(X\le x\le2X\) partition the band into \(J\) equal rational intervals, where \(J\) is a power of two within a constant factor of \(1+(T/\Delta)^{1/3}\) and satisfies \(T/J^3\le\Delta/4\). Powers of two and rational cube comparisons suffice. Use half-open ownership between intervals and bands. On \([x_0,x_1]\) of width \(w=X/J\), put
\[
   \ell_t(x)=T(2/x_0-x/x_0^2),\qquad
   \ell_s(x)=T(x_0+x_1-x)/(x_0x_1).
\]
They are the left tangent and the secant of \(T/x\). The closed strip between these two lines has area \(Tw^3/(2x_0^2x_1)\le\Delta/8\). A triangle with three noncollinear sites of this affine lattice has area at least \(\Delta/2\). All strip sites are therefore collinear, including after clipping by the input polygon. Find a point, or two distinct sites if they exist, by fixed-dimensional integer linear optimization in \((z,w)\) coordinates (using the corresponding affine parameters in the \(r=0\) cases). Coordinate minima and maxima suffice. Two sites specify the line. A primitive direction in integer parameters gives all its lattice sites in the clipped segment. In particular this construction includes a site at the pole center without finding any divisor first. [Cube-root hyperbola partition](cube-root-evaluation-of-the-fixed-height-product-resolvent.md#exact-polynomial-moments-in-a-clipped-hyperbola-prefix)

Give the two strip boundaries to the strip. The remaining lower and upper regions have the positive margin identities
\[
 \begin{aligned}
    T-xy &= T(x-x_0)^2/x_0^2+x(\ell_t-y) &&(y<\ell_t),\\
    xy-T &= x(y-\ell_s)+T(x-x_0)(x_1-x)/(x_0x_1) &&(y>\ell_s).
 \end{aligned}                                                    \tag{2}
\]
Vertical endpoints of a slab can also be handled as lines. For the two open outer regions let \(z\) denote the positive vertical distance to the appropriate line. Bin each positive quantity \(x,\ x-x_0,\ x_1-x,\ z\) by dyadic magnitude, subdividing each dyadic range into 1024 equal intervals. Assign endpoints once. Exact zeros of distances or endpoint gaps have already been assigned to lines. Each quantity is affine rational and takes at integer sites positive values at least the reciprocal of a written common denominator. Its upper magnitude has polynomial bit length from the domain and the lines. Thus there are polynomially many joint bins per slab, even enumerating the cartesian product of the lists. The admissible ranges of the first three quantities intersect in a single \(x\)-interval. Together with the \(z\)-bin this gives a rectangle in \((x,z)\), clipped by rational linear tests. Degenerate intervals can use one fewer interpolation variable.

At the center of the enclosing rectangle write \(c=xy-T\), using \(y=\ell_t-z\) or \(y=\ell_s+z\). Extend each complex coordinate to the disk of twice its real half-width. Each nonconstant factor on the right side of the corresponding identity (2) then changes by at most \(1/1024\) of its positive midpoint value. Each summand is a product of two factors times a nonnegative constant. Consequently, on the product disks,
\[
                     |\delta|\le |c|/16,\qquad \delta=xy-T-c .  \tag{3}
\]
The common sign in (2) makes this conclusion valid even when the physical sites occupy only part of the enclosing rectangle.

For any line pieces, write \(xy-T\) as a quadratic in the integer line parameter. Split at its real extrema and real zeros, keeping zero sites separately, and on the monotone branches bin its nonzero absolute values by the same subdivided dyadic ranges. A nonzero site value has magnitude at least \(1/g\). Integer endpoints of each bin follow by comparisons with a quadratic and binary search. On the real interval between the first and last retained site the value remains in that bin, by monotonicity. After rescaling this interval to \([-1,1]\), the quadratic difference from its midpoint value has the form \(A u+B u^2\) with \(|A|,|B|\le |c|/1024\), as follows by evaluating at the two endpoints. Thus (3) also holds on \(|u|\le2\). Singletons and constant quadratics can be evaluated directly or summed with their linear mark. This handles crossings of the product level on a line without a two-dimensional curvature assumption below the hyperbola.

## Paying for a binary order

On any of these rectangles or line intervals, let \(d_0=c+iH\) and use the following factorization to separate the real phase from the kernel.
\[
 \left(\frac{iH}{d_0+\delta}\right)^s
 = \exp[-i s\,\Im(1/d_0)\delta]\; B(\delta),\qquad
 B(\delta)=
 \left(\frac{iH}{d_0}\right)^s
 \exp\!\left[-s\Re(1/d_0)\delta
        -s\big(\log(1+\delta/d_0)-\delta/d_0\big)\right].
                                                               \tag{4}
\]
The logarithm is analytic on (3). Put \(a=c^2/(c^2+H^2)\). The log modulus of the center factor is at most \(-sa/2\), since \(\log(1+c^2/H^2)\ge a\). On (3), \(|\Re(1/d_0)\delta|\le a/16\) and \(|\log(1+\delta/d_0)-\delta/d_0|\le a/480\) by the geometric remainder. Hence \(|B|\le1\) on the enlarged disks for every order \(s\). At a zero site the original factor is one.

Use tensor Chebyshev interpolation on the real enclosing rectangle, or ordinary Chebyshev interpolation on a line, for the amplitude \(B\). After rescaling, the enlarged disks contain the fixed Bernstein ellipse of parameter \(3/2\) in each variable. The cosine coefficients are bounded by \(4(3/2)^{-i-j}\) by moving the two contours to these ellipses. Cosine-grid interpolation aliases the omitted coefficients, so degree \(O(p+1)\) in each variable gives uniform error \(2^{-p}\) with absolute constants. Values at real nodes can be obtained by multiplying the original kernel there by the opposite phase in (4). The base of the power has modulus at most one for every real \(\delta\). Binary powering and angle reduction need guard bits polynomial in \(p,\log(2s)\), the logarithmic coordinate bounds, and the input lengths, including \(\log^+(1/H)\). One can bound the power error by \(s\epsilon(1+\epsilon)^{s-1}\) for base error \(\epsilon\), and budget an additional \(O(\log(2s))\) bits for the successive rounded squarings. Use extra \(O(\log(p+2))\) fractional bits for node errors and the finite cosine transform. Round to dyadics before converting the interpolant to ordinary monomials. The rational coordinate substitutions and the resulting coefficient heights are polynomial in the charged sizes, since the interval endpoints have polynomial bit length and the degree is numerical \(O(p+1)\).

The demodulated real phase is a rational quadratic in the two affine parameters times \(1/(2\pi)\) in turns. Replace its coefficients by dyadics to make the change in radians at most \(2^{-p}\) on the piece, using the written bounding box for all parameter monomials. This costs polynomially many bits including \(\log(2s)\). Sum the resulting rational phase and polynomial mark, including the original physical mark, on each actual clipped rational polygon or segment using the polynomial-marked quadratic-character algorithm at energy zero. This step retains the oscillation's binary frequency. [Marked phase terminal](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md#numerical-degree-polynomial-marks-on-a-quadratic-character)

The sum of physical marks in the square is at most \(U^3\). Choose \(p=b+\lceil3\log_2(U+1)\rceil+12\) for pointwise errors and divide an additional summation allowance \(2^{-b-3}\) among the pieces, using their enumerated count or a written upper bound. The logarithm of this count has polynomial size. All absolute errors, including the infinite tail, then sum to less than \(2^{-b}\).

For \(r\ne0\) there are \(m/2\) lattices per valuation choice. Multiplying their number by \(1+(T/(mQ))^{1/3}\) gives \(O(\sqrt Q+T^{1/3})\), since \(m^2/Q\le2\). For \(r=0\) there are at most \(1+\log_2 q\) lattices and each needs \(O(1+T^{1/3})\) slabs per dyadic band. The remaining factors for clipping, valuation choices, bit accuracy and the binary order are polynomial as in (1). The bound depends on the pole's height through its rational description and permits \(N\) anywhere relative to the positive progression.
