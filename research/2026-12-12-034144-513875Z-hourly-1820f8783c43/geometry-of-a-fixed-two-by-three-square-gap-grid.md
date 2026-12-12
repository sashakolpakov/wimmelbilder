# Geometry of a fixed two-by-three square-gap grid

Local research companion. The surface calculation and low-genus test were developed in the project discussion. This note fixes the coefficients; it does not restrict a construction which chooses new coefficients together with a point.

Let six nonzero rational numbers C_ij, with i=0,1 and j=0,1,2, and a nonzero rational Delta be fixed. Consider

\[
 C_{0j}x_{0j}^{2}=t+2j s^{2},\qquad
 C_{1j}x_{1j}^{2}=t+2j s^{2}+\Delta w^{2}.
 \tag{1}
\]

The variable t has weight two. Eliminating it gives five diagonal quadrics in the eight ordinary projective coordinates (x_00,x_01,x_02,x_10,x_11,x_12,s,w), hence a surface X in P^7. We work in characteristic zero. The open part relevant to a nondegenerate grid is

\[
                   s w\prod_{i,j}x_{ij}\ne0.                 \tag{2}
\]

## The surface and its singularities

Over an algebraic closure the square-root coordinate changes remove the six C_ij. Squaring all eight projective coordinates realizes X as a degree-128 abelian cover of P^2 with coordinates [t:S:W]. Its eight branch lines are

\[
 t+2jS=0,\quad t+2jS+\Delta W=0\quad(j=0,1,2),\qquad S=0,\quad W=0.
 \tag{3}
\]

The covering group is F_2^8 modulo the sum of its eight coordinate generators. Any proper subset of the eight branch generators is independent. Equivalently, the seven ratios of the distinct linear forms to one chosen form are independent modulo squares in the rational function field. This also proves geometric irreducibility and the dimension assertion.

There are two fourfold branch points, [0:0:1] and [-Delta:0:1], and three triple branch points, [-2j:1:0]. All other crossings are ordinary double points. The four lines through either fourfold point have distinct directions. Locally their sign cover is the cone over the smooth intersection of two diagonal quadrics in P^3, a genus-one curve of degree four. There are 128/16=8 points above each such branch point. Thus X has sixteen simple elliptic cone singularities. At a triple crossing the local cover is the cone over a nonsingular plane conic in A^3. There are 128/8=16 above each, giving forty-eight ordinary double points. The cover is smooth above the remaining branch strata.

Blow up the five multiple points of P^2, with exceptional curves E_0,E_1 above the fourfold points and F_0,F_1,F_2 above the triple points. Every exceptional curve is in the branch locus: its inertia is the nonzero sum of the original incident generators. That sum is independent of the generator of each strict-transform line meeting it. The normalized cover of this blowup is therefore smooth, since at a remaining crossing its local map has the form (u,v)=(a^2,b^2).

Write H for the pullback of a line. The total reduced branch divisor B on the blowup has class

\[
       B=8H-3(E_0+E_1)-2(F_0+F_1+F_2).
\]

The elementary ramification formula consequently gives

\[
 K_{\widetilde X}=\pi^*\left(K_Y+\tfrac12B\right)
 =\pi^*\left(H-\tfrac12E_0-\tfrac12E_1\right),
 \qquad K_{\widetilde X}^{2}=128\left(1-\tfrac14-\tfrac14\right)=64.
 \tag{4}
\]

The divisor in parentheses is nef and big. Its intersection with either E_i is 1/2 and with each F_j is zero. The line S=0 through the two fourfold centers has intersection zero. Any other irreducible plane curve of degree d has total multiplicity at those two centers at most d, by intersection with S=0, so its strict transform has positive intersection. Its square is 1/2. Thus the smooth resolution is minimal and of general type. In particular this fixed surface has neither a dominant rational parametrization nor a fibration with general fiber of genus zero or one. This statement does not prohibit its individual rational points.

These local computations are also an explicit instance of the standard abelian-cover ramification construction. See [Pardini, Abelian covers of algebraic varieties](https://doi.org/10.1515/crll.1991.417.191). No existence statement for rational points is being imported from that theory.

## The product of the row curves

On s nonzero, scale to s=1 and put t_0=t and t_1=t+Delta w^2. Define the smooth projective row curve R_i by completing

\[
                        C_{ij}x_j^2=t_i+2j,\quad j=0,1,2.
 \tag{5}
\]

Its map to the t_i-line has degree eight. The branch points are 0,-2,-4,infinity, each with inertia two. Riemann--Hurwitz gives genus one. The quotient of the surface's s=1 chart by w mapping to -w is an open part of R_0 times R_1. The surface is its double cover

\[
                           w^2=(t_1-t_0)/\Delta.               \tag{6}
\]

Every rational map from P^1 to either projective genus-one curve is constant. The quotient map is finite. It follows that no nonconstant rational curve can meet the chart s nonzero, w finite, over an algebraic closure. Rational curves on the resolved projective model are confined to its boundary or exceptional locus.

The same observation rules out a rational-function recipe with these six coefficients fixed and Delta=U an indeterminate. A Q(U)-point with s,w nonzero would give two maps P^1_U to the fixed row curves, hence constant row points. Equation (6) would say U times a nonzero rational square is a nonzero constant, impossible by the valuation at U=0. This concerns a rational-function recipe with fixed coefficients, not arbitrary algorithms on integer values of U, nor families whose C_ij vary with U.

All the row curves have geometric j-invariant 1728. Distinct geometric j-invariants cannot be used here: the equally spaced four branch points give the same elliptic isomorphism class, and changing the C_ij changes its arithmetic twist.

## Disjoint positive coefficients exclude rational elliptic curves in the open part

Put D_i=C_i0 C_i1 C_i2. The explicit map

\[
      X=D_i(t_i+2),\qquad Y=D_i^2 x_0x_1x_2
\]

satisfies

\[
                         Y^2=X^3-4D_i^2X.                    \tag{7}
\]

It has degree four: for a generic t_i there are eight row sign choices and the product sign separates them into two sets of four. Therefore the Jacobian of R_i is Q-isogenous to the elliptic curve E_i in (7), even if R_i itself has no rational point. The curve E_i is the quadratic twist by D_i of E:y^2=x^3-4x.

Assume now that D_0 D_1 is positive and not a rational square. This holds, in particular, if all six C_ij are positive squarefree integers with pairwise disjoint prime supports and at least one is greater than one. Then E_0 and E_1 are not Q-isogenous. Here is a direct check that includes the exceptional j-invariant. The geometric endomorphism ring of E is Z[i]: it contains (x,y) mapping to (-x,iy), and Z[i] is already the maximal order in its quadratic endomorphism algebra. All these endomorphisms are defined over Q(i). After identifying the twists with E over their quadratic splitting fields, Galois over Q(i) acts on any Hom from E_0 to E_1 by the character of D_0D_1. A positive nonsquare rational number is not a square in Q(i). Some such Galois element therefore negates every proposed Hom. A Q-defined Hom must be zero. Isogeny of the row Jacobians is excluded as well.

Suppose a geometrically integral Q-defined curve of geometric genus at most one met (2). Its normalization maps to the two projective row curves. If both maps were nonconstant, genus zero is impossible and genus one would induce Q-isogenies from the source Jacobian to both row Jacobians, a contradiction. If both maps were constant, finiteness of (6) would make the original map constant. It remains to fix exactly one row.

Let the fixed row have t_i=t_*. Since its three coordinates are nonzero, t_* is not 0,-2,-4. On the other row, the function t-t_* has eight distinct simple zeros, and all its poles have order two. Its double cover in (6) is therefore geometrically connected with eight branch points. Its normalization has genus

\[
                     g=2\cdot1-1+8/2=5.                    \tag{8}
\]

No genus-zero or genus-one curve maps nonconstantly to it. Thus **no geometrically integral Q-defined curve of geometric genus at most one meets (2)** under the stated positive nonsquare row-product assumption. This excludes a rational or elliptic parametrization of points in that open part for fixed disjoint coefficients. It is not a finiteness theorem for the rational points of the surface, and is not an algorithmic lower bound.

## What the immediate slices actually cost geometrically

A single horizontal row together with its square step is a genus-one curve, not merely the conic obtained by forgetting that the common difference is twice a square. Having one rational point on that row leaves the genus-five problem (8) for the other row. Fixing the ratio s/w at a general nonzero value instead gives a smooth complete-intersection curve of five quadrics in P^6, with degree 32 and canonical bundle O(3). It has genus 49. Equivalently it is the degree-64 cover of the t-line by six independent square roots, ramified at their six distinct finite zeros and at infinity.

The geometric hypotheses are exact and matter. If the row products have the same positive rational squareclass, the non-isogeny argument does not apply. Over an algebraic closure elliptic curves in the product may be translates of factors or isogeny graphs. When the restricted difference is not identically zero, their inverse image under (6) has genus one only when that difference has even divisor, giving an unramified double cover or a split cover. An odd branch point increases the genus. Boundary choices s=0, w=0, or a vanishing entry also leave the open part (2).

Separate soluble conics and separate locally compatible labels do not supply a rational point of (1). Conversely a construction that chooses six new prime coefficients as an actual integer rectangle already supplies such a point, with x_ij=1; it is not contradicted by these fixed-coefficient statements. The remaining arithmetic task is to price that joint acquisition with the required input law and useful root orientations at the all-input quarter scale.
