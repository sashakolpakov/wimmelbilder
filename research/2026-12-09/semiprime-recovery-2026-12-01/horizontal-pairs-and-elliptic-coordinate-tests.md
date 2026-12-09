# Equal ordinates on an elliptic curve and a source that enforces them

Retain the balanced inputs, \(T,u\), charged operations, two-point acquisition, and the local estimate (2) of [Two sampled points](two-marked-elliptic-curves-and-integer-masks.md). There are two consequences.

* For the two-point source obtained by interpolating the curve through four independent coordinates, allow a direct gcd comparison of the ordinates of **any** two finite stored integer linear combinations, including collinear combinations. The same pointwise upper \(\exp[-(1/2-o(1))u\log u]\) holds.
* A polynomial-cost source can instead enforce equality of the two input ordinates. On this correlated source there is a genuine stage-one factor trial with balanced-pair average success at least \(\exp[-(1+o(1))u\log u]\). The same pointwise upper holds for group comparisons and the group law's gcd exits on this source.

## The curve of unequal points at a common ordinate

Work first over an algebraic closure in characteristic \(r>3\). Fix a nonsingular model \(E:y^2=x^3+ax+b\) with \(a\ne0\). The finite equal-ordinate locus in \(E\times E\) is the diagonal together with the branch
\[
 C:\quad x^2+xz+z^2=-a,\qquad y^2=x^3+ax+b,\qquad
              (P,Q)=((x,y),(z,y)).
\]
The projective conic in the first equation is smooth. Its degree-two map to the \(x\)-line has finite branch polynomial \(-3x^2-4a\). A common root \(x\) of this polynomial and the cubic would give \(a=-3x^2/4,\ b=-x^3/4\), forcing \(4a^3+27b^2=0\). The three simple zeros of the cubic thus give six simple zeros on the conic. The conic has two distinct points at infinity and \(x\) has a simple pole at each. Hence the double cover has eight branch places, is geometrically integral, and its smooth projective normalization has genus three by Riemann–Hurwitz. The finite excluded locus where \(x=z\) has bounded cardinality. Consequently over \(\mathbb F_r\) the number of finite ordered points with \(x\ne z\) is \(r+O(\sqrt r)\), with an absolute constant, by the Hasse–Weil bound. [Hasse–Weil for curves, Poonen, Corollary 7.2.1](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220)

Use \(C\) also for the closure of its image in \(E^2\). Each projection to \(E\) has degree two: \(x\) has degree four on the normalization and degree two on \(E\), and the equations are symmetric in \(x,z\). Thus \(C\) has degree twelve for the Segre embedding of the two plane cubic models. A translate in \(E^2\) has the same degree since translation on each elliptic factor preserves degrees of line bundles.

For every finite subgroup \(H\subset E^2(\overline{\mathbb F}_r)\) one has
\[
                     |C\cap H|\le\sqrt{146|H|}. \tag{1}
\]
To prove this, take the elements of \(H\) stabilizing \(C\) under translation. Their action lifts to the normalization and is free, since a nonzero translation has no fixed image point. The quotient by this finite group is an unramified cover quotient; Riemann–Hurwitz gives \(4=|K|(2g'-2)\), hence \(|K|\le2\). For every other \(h\in H\) the two irreducible image curves \(C,C+h\) are distinct and Bézout bounds their finite intersection by \(12^2\). Counting pairs of elements of \(C\cap H\) by their difference gives \(|C\cap H|^2\le 2|H|+144|H|\). The estimate also holds for a coset of \(H\) by the same difference argument.

## Additional measurements on the interpolated pair

On the independent uniform reference pair in \(G^2,\ G=E(\mathbb F_r)\), any pair \((V,W)\) of integer linear combinations is uniform on a subgroup \(H\subset G^2\). If \(V\) has nonzero formal vector \(v\) with content \(g\), then \(|H|\ge |gG|=m/|G[g]|\) where \(m=|G|\). When the part of \(m\) supported on the primes dividing \(g\) is below \(\sqrt r\), (1) bounds the chance of a nondiagonal equal-ordinate reading by \(O(r^{-1/4})\). In the remaining case the actual good-curve mass is at most \(\exp[-(1/2-o(1))u\log u]\) by the earlier support estimate. Passing from uniform \(G^2\) to its actual unequal-\(x\) subset costs a factor \(1+O(1/r)\). The models with \(a=0\) have raw mass \(O(1/r)\).

A diagonal coincidence with distinct formal operands is already charged to their nonzero difference. For identical formal operands equality is predetermined. A signed ordinate comparison reduces to the same argument after negating one operand. Probes use affine operands, with infinity tested by the group operations first. Along the formal computation path an additional direct ordinate equality for distinct vectors has generic answer false, and a first exceptional answer is charged locally. The \(O(T)\) union and the checks at acquisition give the claimed pointwise bound. This reasoning uses degrees twelve and three determined by the measurement, independently of the integer coefficients of \(V,W\).

## An actual correlated source

Draw \(x,z,y\) uniformly modulo \(N\) and set
\[
               a=-(x^2+xz+z^2),\qquad b=y^2-x^3-ax.
\]
Check \(x-z,\ a,\ 4a^3+27b^2\) by gcd. Return a proper divisor if found, and discard a globally zero gate. The bad local probability is \(O(1/r)\): the displayed polynomials are nonzero of bounded degree, including the discriminant whose \(y^4\) coefficient is \(27\). Each good ordered finite unequal-\(x\) point of \(C_E(\mathbb F_r)\) has raw mass \(r^{-3}\). Thus a fixed good model has raw mass \(r^{-2}(1+O(r^{-1/2}))\). This gives polynomial-cost admission \(1-O(1/p+1/q)\) under exact uniform sampling. A one-shot fixed-bit implementation loses only a constant. The two points and their joint law are acquired from three public residues. The initial equality of ordinates holds at both primes.

For group tests on these points, a word of content \(g\) has kernel \(K\subset G^2\) of size \(m|G[g]|\). Divide (1) applied to \(K\) by \(\#C_E^\circ(\mathbb F_r)\asymp r\). The conditional zero probability is \(O(\sqrt{|G[g]|/r})\). The good-model marginal still satisfies the per-order bound (1) in the two-point note since it is within a constant factor of uniform on good affine models. Treat \(|G[g]|\le s<\sqrt r\) and the complementary order event separately as before, giving the same upper for all the group operations. This upper allows the original forced ordinate equality and the \(x\) and gated \(y\) gcds inside group operations. It does not assert an upper for arbitrary later ordinate probes on this correlated source.

## A factor lower bound for the correlated source

Take \(B=\lfloor T/(\log N)^2\rfloor\), so the group-operation count fits \(T\) and \(\log B\sim\log T\). Use the odd part of the stage-one killing scalar for bound \(B\), including enough powers of each odd prime up to \(B\) to cover its valuation in any order at the smaller prime. Then double the residual point successively up to \(O(\log N)\) times. These operations and their denominator checks take \(B\,\operatorname{poly}(\log N)\) bit work. One local infinity paired with one finite result supplies a proper divisor through affine pseudo-addition. Before that happens, arithmetic agrees with both local group laws.

At the smaller prime \(p\), every smooth group order in the central Hasse interval kills the odd-order part of the first point. The order of its residual point is \(2^j\) with \(j\ge0\). The raw good-model law is comparable with the ordinary model law. Lenstra's Proposition 1.9(b), including its two exceptional orders, and the [reverse count over prime centers](ecm-at-quarter-cost-on-balanced-prime-pairs.md) give average \(p\)-mass \(\gg\rho(u)/\log X\) for this event of smooth model order. Shifting the center from the prime to the prime plus one changes the smooth count by at most one per prime, which is negligible in the average. Omitting \(a=0\) costs \(O(1/p)\) in model mass. This conclusion involves no assumed independence of the points.

At the larger prime \(q\), the first point has even order on a fixed positive fraction of raw seeds. To verify this, count seeds with a marked rational root \(s\) of \(f(X)=X^3+aX+b\). Write \(\xi=x-s,\ \zeta=z-s,\ \eta=-x-z-s\). These coordinates recover \(s,x,z\) uniquely for \(q>3\), and \(f(s)=0\) is equivalent to \(y^2=\xi\zeta\eta\). Choose \(\xi\) a nonsquare, \(\zeta\ne0\) freely, and the character of \(\eta\ne0\) to make the product a square. This gives \((q-1)^3/2\) marked choices including both \(y\)'s. Each raw seed occurs at most three times. After the input gates a fraction at least \(1/6-O(1/q)\) remains. Translating the root \(s\) to zero writes the curve as \(Y^2=X(X^2+3sX+3s^2+a)\). The abscissa of any finite double of a point away from the two-torsion is the square
\[
                 \left(\frac{X^2-(3s^2+a)}{2Y}\right)^2.
\]
The nonsquare \(\xi\) therefore precludes divisibility of the first point by two, so it has even order.

The first point also has odd order on a constant fraction of raw seeds. The number of irreducible monic cubics of degree three is \((q^3-q)/3\) by counting elements of degree three over \(\mathbb F_q\). Translation of the variable gives exactly \(q\) monic cubics per depressed cubic, so \((q^2-1)/3\) depressed cubic models have no rational root. Their groups have odd order. Aside from the \(O(q)\) models with \(a=0\), each has the same \(q^{-2}(1+O(q^{-1/2}))\) raw weight as above.

If \(j=0\) at \(p\), use the positive even-order mass at \(q\); the odd killing scalar keeps a nonzero two-primary component there. If \(j>0\), use the odd-order mass at \(q\). Its residual point either vanishes before the residual at \(p\), or stays nonzero through all doublings. CRT makes these choices at \(q\) independent of the draw at \(p\). Thus on smooth \(p\)-orders the trial yields a genuine factor with probability bounded below at the other prime. The balanced-pair average lower follows. This is an average over inputs and tapes; it does not give an all-input quarter-time algorithm.
