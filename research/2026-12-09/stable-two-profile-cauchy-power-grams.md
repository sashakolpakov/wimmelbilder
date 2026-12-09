# A compact stable frame for two high-jet profiles

Two supplied profiles admit a finely acquired, constantly conditioned frame even when their original Gram has an exponentially small eigenvalue. One coefficient remains an **exact binary power**, and its exact zero ray is removed before every signed sum. The native line source then gives verified factor recovery conditional on visibility, with precision cost logarithmic in its reciprocal. No all-input visibility claim is made.

Let \(N\ge4\) be an integer, \(L=\operatorname{bitlen}(N)\), and let \(E\ge N\) be a binary integer. Write integer \(b_{\rm out}\ge1\) for requested accuracy bits, distinct from the profile parameter \(b\). Use the ordered off-diagonal cap \(2\le x<y<N,\ xy\ge N\), optionally intersected with an axis rectangle and a supplied full-rank lattice coset. Put \(s=x+y,d=y-x>0\). For rational \(a,b<((N+1)/(N-3))^2\), define
\[
 q_t=s^2-td^2,\quad f_t=d^{3E}q_t^{-2E},\quad
 z=(s/d)^2,\quad f_t=d^{-E}(z-t)^{-2E}.                       \tag{1}
\]
All denominators are positive. Empty domains return zero. The opposite raw orientation is handled separately; the features agree on swaps but a clipped domain need not. Raw diagonal features are zero. Exponents, logarithmic scales and coefficient encodings are charged.

## The positive source and exact guards

The positive cross weight has inverse gauge
\[
             (f_a f_b)^{-1/(2E)}=d\,[(s/d)^2-a][(s/d)^2-b].  \tag{2}
\]
The bracketed product, as a function of \(u=s/d\), is positive and has second derivative \(12u^2-2(a+b)>0\) on \(u^2>\max(a,b)\). Its perspective is convex and homogeneous of degree one. The important-line proof of the [fine full-cap high-jet source](fine-relative-high-symmetric-jets-on-the-full-product-cap.md) therefore applies. Its one-dimensional sections have the positive linear reading \(d\) and two positive quadratic readings \(q_a,q_b\), all with binary powers. In particular the positive entries
\[
                  A_{ij}(C)=\sum_{w\in C} f_i(w)f_j(w),
                               \quad i,j\in\{a,b\},         \tag{3}
\]
are finely acquired, and each call returns a written collection of integer lines whose omitted weight is at most its requested relative tail tolerance.

Here are the needed guard extensions. For lower rectangle sides \(x\ge A,y\ge C\), retain the physical levels \(A\le x<A(1+8v)\), \(C\le y<C(1+8v)\), where the source uses \(v=T/(2E)\le1/16\). There are \(O(T)\) such levels since \(A,C<N,E\ge N\). On the bulk, scaling by \(e^{-5v}\) preserves the lower sides; upper sides are automatic. For a coset, pull the support-triangle and lattice-free-quarter-copy argument back through its HNF basis. The constant reduced-coordinate width and each univariate arithmetic progression have polynomial bit heights, with no numerical lattice-index factor. The small-gap physical-row argument is unchanged. The branch \(v>1/16\) has the original polynomial direct enumeration.

Weak ratio guards are homogeneous and preserved directly. For a rational ratio ray, clear and primitive-normalize its integer form \(J(x,y)=0\). Its complement is \(J\ge1\) or \(-J\ge1\). On either side retain its single boundary section \(J=1\); on the bulk \(J\ge2\), scaling preserves the threshold because \(2e^{-5/16}>1\). Convex contraction preserves the closed guard as well. Thus exclusion of this ray is paid with coefficient-height cost only. This uses the fixed primitive threshold one, not an arbitrary affine-threshold oracle.

The published [fine cap Gram supplier](semiprime-recovery-2026-12-01/fine-cap-grams-on-prefix-rectangles-and-lattice-cosets.md) gives these rectangle, coset and ratio-guard operations. These facts price (3) to relative \(2^{-q}\) error in polynomial bit work in \(q,L,\log E\), the parameters, and the rectangle/coset encoding. Operand prefixes in an MSB-first order give rectangles. A product bin modulo \(\ell\) is a union of at most \(\ell^2\) operand-residue cosets, whose numerical inventory is explicitly charged.

## A paid weighted median

Write \(f_1=f_a,f_2=f_b\), \(A=\sum f_1^2>0\). Equal parameters give rank one immediately. Otherwise acquire a rational \(u_0\) and put \(z_0=u_0^2\), so that
\[
 \sum_{z<z_0}f_1^2\le\tfrac34 A,
                    \qquad\sum_{z>z_0}f_1^2\le\tfrac34 A.    \tag{4}
\]
The ratio \(u=s/d\) has numerator at most \(2N\), denominator at most \(N\), and lies in \([1,2N]\). Its comparison \(u\le q\) is the affine inequality \(s\le qd\). Thus no fractional oracle is assumed. Estimate \(A\) and each cumulative norm to relative error \(1/100\), and bisect in \(u\). A cumulative estimate between \(0.45\) and \(0.55\) times the estimate of \(A\) supplies (4). Otherwise the retained bracket crosses half mass; its true endpoint cumulative values stay below \(0.46A\) and above \(0.53A\).

Distinct physical ratios differ by at least \(1/N^2\). If no cut is accepted, after \(O(L)\) steps a bracket of width below \(1/(4N^2)\) contains one occupied ratio carrying the jump. Bounded-denominator rational reconstruction finds it; alternatively use affine feasibility with the same bounded-denominator bisection. Its strict sides satisfy (4). The result is either an actual ratio or a dyadic cut of \(O(L)\) bit height, between occupied ratios, so \(z_0-a,z_0-b>0\). No factor-dependent address is supplied.

## Exact compact subtraction

Set
\[
 \beta=\frac{z_0-a}{z_0-b}>0,\qquad c=\beta^{2E},\qquad
                             g=f_2-cf_1.                   \tag{5}
\]
Keep \(c\) exactly as a rational-base/binary-exponent expression, without printing its expanded numerator or denominator. This remains an exact linear combination of the original profiles. Its only zero ratio is \(z_0\), since
\[
 \log\frac{f_2}{cf_1}
 =2E\log\left[\frac{z-a}{z-b}\frac{z_0-b}{z_0-a}\right],
 \qquad \frac{d}{dz}\log\frac{f_2}{cf_1}
             =\frac{2E(a-b)}{(z-a)(z-b)}.                   \tag{6}
\]
The two sides have opposite signs. The zero ray is the affine equation \(s=u_0d\). Set \(g=0\) there symbolically. Off it, evaluate its known sign times
\[
 \max(f_2,cf_1)\left(1-\exp\left[-\left|\log\frac{f_2}{cf_1}\right|\right]\right).
\]
A rounded coefficient applied to the dominant zero ray is not the promised implementation.

If \(B\) bounds rational encoding lengths of \(a,b,u_0\), the explicit conservative value \(\tau=2^{-16(L+B+1)}>0\) satisfies
\[
                   |g|\ge\tau\max(f_2,cf_1)\quad(z\ne z_0). \tag{7}
\]
Distinct physical \(z,z_0\) have gap at least \(2^{-O(L+B)}\), distinct \(a,b\) gap at least \(2^{-O(B)}\), and the positive denominator factors in (6) are bounded above by \(2^{O(L+B)}\) on the intervening interval. Integrating (6), dropping \(2E\ge1\), bounds the absolute log ratio below by \(2^{-O(L+B)}\). Apply \(1-e^{-x}\ge\min(x/2,1/2)\). Concretely, \(|z-z_0|\ge2^{-2L-2B}\), \(|a-b|\ge2^{-2B}\), and the product of the two denominator factors is at most \(2^{4L+2B+6}\). These imply the stated conservative \(\tau\). Numerical \(E\) does not enter this separation exponent. Pole proximity only strengthens the derivative estimate.

If both strict side domains are empty, all words have one ratio and the bank is rank one. Otherwise \(g\) has positive squared norm. Exact convex feasibility tests distinguish these cases.

## Fine residual Grams and conditioning

Let \(D\) be the domain with its zero ray deleted, \(V=\sum_Dg^2>0\), \(C=\sum_Df_1g\). Compute
\[
 V=A_{22}(D)+c^2A_{11}(D)-2cA_{12}(D),\qquad
 C=A_{12}(D)-cA_{11}(D).                                    \tag{8}
\]
There is no zero-ray contribution to either expression. Equation (7) gives
\[
 \sum_D(f_2+cf_1)^2\le4\tau^{-2}V,\qquad
 \sum_D f_1(f_2+cf_1)\le2\tau^{-1}\sqrt{AV}.                 \tag{9}
\]
Relative error \(\varepsilon\) in the positive entries and compact coefficients therefore induces \(O(\varepsilon\tau^{-2})V\) error in \(V\), and \(O(\varepsilon\tau^{-1})\sqrt{AV}\) in \(C\). Taking \(-\log_2\varepsilon=b_{\rm out}+O(L+B+\log E)\) pays fine relative \(V\) and fine normalized additive \(C\). Approximate \(c\) only inside these off-ray combinations; its mathematical representation remains (5). Scientific logarithmic scales and binary-exponent guards suffice. Even if \(V/A\) is exponentially small in numerical \(E\), its scale is acquired through (9), without nearly equal full-domain subtraction.

Under \(\nu(w)=f_1(w)^2/A\), put \(h=g/f_1\). Each sign set has mass at most \(3/4\). If its mean is nonnegative,
\[
 (\mathbb E_\nu h)^2\le(\mathbb E_\nu h_+)^2
       \le\tfrac34\mathbb E_\nu h_+^2\le\tfrac34\mathbb E_\nu h^2;
\]
use the negative part otherwise. Hence \(C^2\le3AV/4\). The Gram of \(f_1/\sqrt A,g/\sqrt V\) has eigenvalues in
\[
                    [1-\sqrt3/2,\ 1+\sqrt3/2].              \tag{10}
\]
Choose positive dyadic scientific scales \(s_1,s_2\) approximating \(\sqrt A,\sqrt V\), and use
\[
                      F_1=f_1/s_1,\qquad F_2=g/s_2.         \tag{11}
\]
The change of basis is exact and compact, using (5) and these written scales. Even constant scale accuracy giving both diagonals in \([1/2,8]\) ensures a lower Gram eigenvalue \((1-\sqrt3/2)/2>1/32\). Fine entry errors thus yield relative spectral error \(2^{-b_{\rm out}}\) for the global Gram with constant additional guards. No original condition-number hypothesis is needed.

For any further supplied clipped domain, keep this global frame and delete the same zero ray before (8). Separation (7) gives fine relative diagonal accuracy and fine covariance accuracy normalized by the clipped diagonal norms. They do not exceed global norms, so the clipped Gram in (11) is acquired to additive operator error \(2^{-b_{\rm out}}\). This is not a relative spectral assertion for every possibly singular clipped Gram. If wanted, a new median frame can be rebuilt on any domain whose positive queries are paid.

For rank one, return \(A\) and the exact compact proportionality \((1,c)\); when \(a=b\), use \(c=1\). This prices a stable two-profile frame, not a general many-term Cauchy-power cancellation bound.

## Verified recovery under a visibility premise

The [finite-precision product-Gram receiver](product-gram-decoding-at-finite-precision.md) requires a positive global Gram lower bound and additive prefix/bin approximations in one fixed frame. Here \(\kappa\ge1/32\) replaces its potentially enormous rational-height bound. Visibility is invariant under the invertible transformation (11). In the chosen MSB-first operand order, physical prefixes are rectangles; its small-prime filters use the explicitly charged operand-residue cosets. Thus this standard receiver already gives work polynomial in the written input and \(1/\eta\) if the two-profile target visibility is at least a supplied \(0<\eta\le1\).

The native line output gives a stronger dependence on \(\eta\). Let \(G_F\) be the global Gram of (11) and \(T_F\) its true-product Gram. Visibility at least \(\eta\) implies \(\operatorname{tr}T_F\ge\eta/32\), while \(\operatorname{tr}G_F\le16\). Therefore at least one coordinate has true squared-energy fraction at least \(\eta/512\).

If this is \(F_1\), call the positive \(f_1^2\) source with omitted-mass tolerance below \(\eta/1024\). Its retained lines must contain a true pair. If it is \(F_2\), apply (7) and positivity to get, on \(D\),
\[
 \frac{\tau^2}{2}(f_2^2+c^2f_1^2)
                 \le g^2\le f_2^2+c^2f_1^2.                \tag{12}
\]
Take the union of retained lines from the positive \(f_1^2,f_2^2\) calls on both strict ratio sides, each with tail tolerance \(\delta<\eta\tau^2/2048\). The omitted \(g^2\) mass is at most \(2\delta\tau^{-2}V<\eta V/1024\), so this union contains a true pair whenever the residual's true fraction is at least \(\eta/512\). The constant coefficient \(c^2\) changes neither source's relative tail guarantee nor its selected lines.

Test the median ray and every returned integer line directly: substitute its primitive integer parametrization into \(xy=N\), solve the resulting integer quadratic (or linear case), and verify proper division and the written domain guards. No expansion of all sites on a line is needed. In a rank-one domain the sole ratio ray is itself tested; for equal parameters use the single positive profile's line source.

The required source precision is
\[
          b_{\rm out}=O(\log(1/\eta)+L+B+\log E),             \tag{13}
\]
so the complete native search is polynomial in the input lengths and \(\log(1/\eta)\). It does not need the maximizing direction or a numerical scan over primes. The median and its line/guard acquisitions are included. Computing the full Gram is available but is not needed for this native witness route.

This is a conditional theorem for **two supplied profiles with the stated visibility**. It neither selects a useful all-input bank nor proves such visibility on arbitrary composites. All arguments are symbolic; no arithmetic target run is used.
