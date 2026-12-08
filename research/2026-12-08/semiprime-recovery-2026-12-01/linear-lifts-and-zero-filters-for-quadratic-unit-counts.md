# Linear lifts and zero filters for quadratic unit counts

The inverse witness for a quadratic unit gives an exact count in three integer variables, but its equation is cubic. It also has a polynomial-size linear integer encoding with O(log N) variables and unique auxiliary witnesses. A midpoint argument shows that an encoding preserving the exact square coordinate cannot keep both its lift dimension and its number of convex pieces small. A separate zero-filter calculation prices the numerical degree hidden by one fixed-dimensional weighted-count proposal. None of these statements bounds a direct aggregate evaluator or all succinct representations. [Unit-count source](variable-quadratic-unit-counts-factor-every-input.md)

Let N>1 be odd and let 1<=a<N satisfy gcd(a,N)=1. Define
\[
 K_a(N)=\#\{0\le x<N:\gcd(x^2-a,N)=1\}.
\]
For each accepted x there is exactly one 0<=y<N satisfying
\[
                  y(x^2-a)-Nz=1.                        \tag{1}
\]
Its integer z is unique. Conversely (1) implies the gcd condition. Every such z lies in the safe interval -N<=z<=N^2: the numerator y(x^2-a)-1 lies strictly above -N^2 and below N^3. Thus K_a(N) equals the number of integer solutions of (1) in this explicit three-dimensional box.

The box is a polytope; adding (1) is a nonlinear restriction. Barvinok–Woods Theorem 1.7 takes a rational polytope given by linear inequalities and an integer linear projection, with its input dimension fixed. It does not directly count the cubic slice (1). Replacing x^2 by a new variable adds the quadratic graph equation rather than removing it. [Barvinok and Woods, Definition 1.6 and Theorem 1.7](https://www2.oberlin.edu/faculty/kwoods/research/gf-jams.pdf#page=4)

## An exact linear encoding with logarithmic dimension

Put n=ceil(log_2 N), M=(N-1)^2. All the variables below are integers. Use bits b_0,...,b_{n-1} for x, read from the most significant end. Set r_0=s_0=0, and for 0<=i<n impose
\[
\begin{split}
 0\le b_i\le1,\qquad &0\le r_i\le2^i-1,\\
 0\le w_i\le r_i,\qquad &w_i\le(2^i-1)b_i,\\
 &w_i\ge r_i-(2^i-1)(1-b_i),\\
 r_{i+1}=2r_i+b_i,\qquad&s_{i+1}=4s_i+4w_i+b_i.
\end{split}                                             \tag{2}
\]
Include 0<=r_n<=N-1 and the harmless explicit bounds 0<=s_i<=(2^i-1)^2, with 0<=s_n<=M. Since b_i is zero or one, the inequalities force w_i=r_i b_i uniquely. Induction then gives s_i=r_i^2 and r_n=x. This is a linear integer system: the quantities 2^i-1 and M are known coefficients.

Use bits e_0,...,e_{n-1} for y from the least significant end, and abbreviate y=\sum_j2^j e_j and t=s_n. Impose 0<=e_j<=1, 0<=y<=N-1, and
\[
 0\le v_j\le t,\qquad
 v_j\le M e_j,\qquad v_j\ge t-M(1-e_j).                 \tag{3}
\]
These inequalities force v_j=t e_j uniquely. Finally impose
\[
            \sum_j2^jv_j-a\sum_j2^je_j-Nz=1,
                       \qquad -N\le z\le N^2.           \tag{4}
\]
Equations (2)-(4) and the displayed bounds define a bounded rational polytope in at most 6n+1 integer variables, treating r_0,s_0 as constants and y,t as abbreviations. It has O(n) constraints, coefficient bit lengths O(n), and total written size O(n^2) in sparse inequality notation. The coordinates are the n variables in each of b, r_1,...,r_n, s_1,...,s_n, w, e, v, and the single z.

Each pair x,y has exactly one possible collection of digit and multiplication witnesses; (4) either rejects it or fixes one z. Since accepted x have unique inverses y, this polytope has exactly K_a(N) integer points. Its construction costs polynomial bit work and uses no factorization. Thus a compact linear formulation exists. Its growing dimension is not within the fixed-dimension hypothesis of the cited projection/counting theorem. No running-time claim for growing dimension follows merely from the size of this formulation. Direct gcd scanning still supplies the elementary O(N poly(log N)) exact evaluator.

## A dimension–piece tradeoff when the square coordinate is retained

Here is a restriction on this particular route to linearization. Let P be any convex set in R^d, and let T be an integer affine map into R^2. Suppose
\[
               T(P\cap\mathbb Z^d)
                   \subseteq\{(x,x^2):x\in\mathbb Z\}.   \tag{5}
\]
Then its image has at most 2^d distinct points. Choose one integer preimage for every distinct image point. More than 2^d choices give two preimages u,v with the same coordinatewise parity. Their midpoint is an integer point of P. If their distinct first coordinates are x_1,x_2, its image has coordinates
\[
       \left(\frac{x_1+x_2}{2},\frac{x_1^2+x_2^2}{2}\right).
\]
The second coordinate exceeds the square of the first by (x_1-x_2)^2/4>0, contradicting (5). This proof allows arbitrarily many inequalities, arbitrarily large coefficients, and any multiplicity of witnesses above an image point. It also applies to a convex cell in an affine lattice, after parametrizing that lattice by integer coordinates.

Consequently, if a union of s projected convex integer cells, with lift dimensions d_1,...,d_s, is exactly the graph of x^2 on a finite set A, then
\[
                         |A|\le\sum_{i=1}^s2^{d_i}.     \tag{6}
\]
Every individual image is contained in the graph because this is an ordinary union, with no cancellation. In particular a single convex integer lift of the complete graph on 0<=x<N requires dimension at least ceil(log_2 N).

The same restriction applies even if the square coordinate is retained only at the unit addresses counted by K_a(N). Let the selected primes be those with (a/p)=1, and order them as p_1<...<p_r. The local count gives
\[
 \frac{K_a(N)}N=\prod_{j=1}^r\left(1-\frac2{p_j}\right)
       \ge\prod_{j=1}^r\frac{2j-1}{2j+1}
       =\frac1{2r+1}\ge\frac1{2\omega(N)+1},             \tag{7}
\]
since the j-th distinct odd prime is at least 2j+1. If every lift has dimension at most d, (6)-(7) force
\[
                 s2^d\ge\frac{N}{2\omega(N)+1}.         \tag{8}
\]
Fixed dimension therefore requires a numerical number of pieces for this exact graph-preserving representation; one piece requires log_2 N-O(log log N) dimensions. The construction (2) has the matching logarithmic dimension scale for squaring.

This argument does not apply to a projection retaining x alone, an encoding that avoids an exact square coordinate, alternating quantifiers, signed generating-function cancellations, or an algorithm returning only the total count. It is a constraint on an ordinary union of projected convex integer cells satisfying (5), not a general Presburger or counting lower bound.

## Exact polynomial filters on the natural inverse box

Another proposed use of fixed-dimensional counting puts the nonlinear equation into a polynomial weight. Write
\[
 F(x,y,z)=y(x^2-a)-Nz-1,
\]
on the box 0<=x,y<N, -N<=z<=N^2. Suppose a polynomial H in Q[T] satisfies H(0)=1 and H(F(x,y,z))=0 whenever F is nonzero at an integer point of this box. On the slice y=0 its required distinct roots include
\[
                    -Nz-1,\qquad -N\le z\le N^2.
\]
None is zero because N>1. There are N^2+N+1 of them, so
\[
                         \deg H\ge N^2+N+1.             \tag{9}
\]
Rational coefficients and an integer-valued polynomial convention do not alter this root bound. The weighted lattice-point method used in the earlier notes charges numerical polynomial degree, so this exact residual-only filter on this box is outside the target cost. A short notation for H does not itself price its weighted summation. [Numerical-degree cost of exact value filters](same-record-counts-from-lattice-projections-2026-12-05.md#exact-integer-value-filters-for-the-moment-calculation)

Working directly modulo 2^k does not fix that particular pointwise filter. Let k>=1 and assume 2^k<=N^2. At x=0, let y_0 be the inverse of -a modulo N in 1,...,N-1, and put z_0=(-a y_0-1)/N. Then -N<=z_0<=-1 and F(0,y_0,z_0)=0. The point with z_1=z_0+2^k is still in the box and has
\[
                    F(0,y_0,z_1)=-N2^k\ne0.             \tag{10}
\]
The two residuals agree modulo 2^k. No function of that residual class alone, polynomial or otherwise, can be the pointwise zero indicator on the box. This does not preclude integer preprocessing before reduction, weights using other coordinates, a different carrier, or cancellation after summing.

The earlier planar-restriction method also charges a numerical list of possible congruence quotients. It cannot be applied with that list length silently replaced by its binary length. In (1), the public safe quotient interval already has N^2+N+1 entries; separately treating every quotient would keep that numerical factor. [Bounded-quotient restriction interface](exact-planar-polynomial-restrictions-on-lattice-records-2026-12-05.md#congruences-with-bounded-quotients)

These constructions and restrictions leave open a direct low-precision aggregate source. They supply neither a fixed-dimensional polyhedral count of the inverse relation nor an all-input classical expected L_N[1/4,O(1)] evaluator. Seven fixed toy pairs checked 97 binary square prefixes, 11,664 unique multiplication-gate constraints, 2,087 inverse pairs, 59 accepted unit rows, and 44 dyadic residual collisions. No growing-input counting operation was performed.
