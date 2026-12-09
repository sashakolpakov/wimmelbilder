# Predicting a factor sum from linear residues of the product

Let \(p_1,p_2\) be independent uniform primes in prescribed intervals \(I_1,I_2\). Each interval has length comparable to \(X\) and lies in \([cX,CX]\) for fixed \(0<c<C\). Write \(n=p_1p_2\). Given \(n\), form \(r\) fractional parts \(u_i=\{\theta_i n\}\), with arbitrary real slopes fixed on this population. A prediction can be any real root in \(w\) of a prescribed polynomial \(P(n,u_1,\ldots,u_r,w)\), monic of positive degree in \(w\). This includes ordinary polynomial predictions \(F(n,\boldsymbol u)\) by taking \(P=w-F\). The slopes, coefficients and intervals may change with \(X\).

For each fixed \(r\), if the total degree \(D\) and the tolerance \(E+1\) are \(X^{o(1)}\), then the probability that **any** root lies within \(E\ge0\) of \(p_1+p_2\), conditional on \(p_1\ne p_2\), is at most
\[
 X^{-\gamma_r+o(1)},\qquad \gamma_0=\tfrac12,\qquad
 \gamma_r=\frac{\gamma_{r-1}}{8(r+3)}.
 \tag{1}
\]
The bound is uniform in real coefficient heights and slopes. One can take a union over \(X^{o(1)}\) predeclared options with common subpower degree and tolerance bounds, even when the input determines which option and which root to use. The restriction is on the resulting equation. Choosing a fresh equation as an arbitrary function of the input is a different readout.

For distinct primes the divisor sum satisfies \(\sigma_1(n)=n+1+p_1+p_2\). Subtracting the public \(n+1\) reduces its prediction to (1). The proof bounds the **number of integer pairs** with an admissible root by \(X^{2-\gamma_r+o(1)}\). The prime number theorem gives \(\asymp X^2/\log^2 X\) ordered prime pairs in these intervals, including at most \(O(X)\) diagonal pairs. This proves the probability statement from the integer count. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

## Volume and boundary of the allowable region

First allow \(\boldsymbol u\) to range independently over \([0,1]^r\). In the box of \(x\in I_1,\ y\in I_2\) take the set where some real root of \(P(xy,\boldsymbol u,w)\) lies in \([x+y-E,x+y+E]\). Use normalized coordinates \(x/X,y/X\) for volumes and grid cells. The volume in these coordinates, including all \(\boldsymbol u\), is
\[
 O\!\left(D\sqrt{(E+1)/X}\right).
 \tag{2}
\]
Indeed, at fixed \(n\) and \(\boldsymbol u\) there are at most \(D\) centers. The Jacobian in \((n,x)\) gives \(dx\,dy=dn\,dx/x\). On either monotone side of \(x+n/x\) its variation on a segment of length \(h\) is at least a fixed multiple of \(h^2/X\), since its second derivative is \(2n/x^3\gg1/X\) throughout the allowed range. Each center therefore uses \(O(\sqrt{X(E+1)})\) length. Integration over \(O(X^2)\) possible product length and division by \(X^2\) give (2).

Replace \(P\) by the product \(P_0\) of its distinct irreducible factors, scaled to be monic in \(w\). Each leading coefficient is a nonzero constant since their product is a nonzero constant. The specialized root sets agree for every argument, and the discriminant of \(P_0\) over the rational function field in \((n,\boldsymbol u)\) is nonzero. In the interior of the box the boundary is contained in the union of its discriminant at \(n=xy\) and the two zero sets
\[
               P_0(xy,\boldsymbol u,x+y\pm E)=0 .
\]
Here and below a discriminant used as a boundary denotes its zero set. Outside this union real simple roots continue locally and none can cross the endpoints. The displayed polynomials are nonzero because \(xy\) and \(x+y\) are algebraically independent, as are these two together with the independent \(\boldsymbol u\). For example the Jacobian in \((x,y)\) is nonzero off the diagonal. Total degrees after substitution and after including the box faces are \(O_r((D+1)^2)\), from the Sylvester determinant. Rescaling the two physical coordinates preserves this degree bound.

For clarity, in a box of fixed dimension \(s\) with \(G\) subdivisions per axis, a nonzero polynomial of degree \(d\) meets at most \(O_s((d+1)^{O(s)}G^{s-1})\) closed grid cells by its zero set. In dimension one count roots. In higher dimension, if the zero set meets the interior but no face of a cell, an entire connected component lies inside. The number of these cells is bounded by the number of components of the full real hypersurface, at most \(d(2d-1)^{s-1}\) for \(d\ge1\). For each orientation at most \(d\) grid hyperplanes can have identically zero restriction, since each contributes a different linear factor. Count all faces of those hyperplanes. For each of the other \(O(G)\) hyperplanes apply the lower-dimensional bound to its restriction. Every resulting small face borders at most two cells in that orientation. Nonzero constants contribute no cells. This argument includes isolated points and tangencies. Covering the allowable set by all grid cells whose closures meet it thus enlarges its normalized volume by \(O_s((D+1)^{O(s)}/G)\), since every extra cell meets its boundary. [Milnor, *On the Betti numbers of real varieties*, Theorem 2](https://www.math.uchicago.edu/~shmuel/QuantCourse%20/Milnor,%20betti%20numbers%20of%20real%20varieties.pdf#page=1)

For \(r=0\), use \(G=\lceil X\rceil\). Each grid cell contains \(O(1)\) integer pairs, and its normalized area is comparable to \(X^{-2}\). Equation (2) and the boundary count give \(O(D X^{3/2}\sqrt{E+1}+(D+1)^{O(1)}X)\) pairs. This is the base case.

## A short integer relation or cancellation on boxes

Suppose the integer count holds for \(r-1\). Set
\[
 \delta=\gamma_{r-1}/4,\qquad \eta=\delta/2,\qquad
 H=\lfloor X^\eta\rfloor,\qquad Q_0=\lfloor X^{2-\delta}\rfloor .
\]
For each nonzero integer vector \(\boldsymbol l\) with \(\|\boldsymbol l\|_\infty\le H\), put \(t=\boldsymbol l\cdot\boldsymbol\theta\). Dirichlet approximation gives coprime \(a,d\), \(1\le d\le Q_0\), with \(|dt-a|\le 1/Q_0\). This follows by pigeonholing the fractional parts of \(0,t,\ldots,Q_0t\) and reducing the resulting fraction.

If any such approximation has \(d<X^\delta\), fix one such vector and approximation for the whole population. With \(\beta=dt-a\), every integer product satisfies
\[
         d\boldsymbol l\cdot\boldsymbol u=\beta n+k,\qquad
         k\in\mathbb Z,\qquad |k|\ll_r dH+X^\delta .
 \tag{3}
\]
This follows by subtracting \(d\sum_i l_i\lfloor\theta_i n\rfloor\) from \(dtn\). For each of \(O_r(X^{\delta+\eta})\) possible integers \(k\), eliminate one register with nonzero coefficient in (3). Substitution is affine in \(n\) and the remaining registers. It preserves total degree and monicity in \(w\). Dropping the range restriction on the eliminated coordinate only enlarges the count. The induction hypothesis on each equation gives \(X^{2-\gamma_{r-1}+\delta+\eta+o(1)}\) pairs in total, within (1). Only \(k\) was enumerated.

In the other case every frequency in the stated range admits a reduced approximation with \(X^\delta\le d\le X^{2-\delta}\). Write \(t=a/d+\epsilon\). Then \(|\epsilon|X^2\le X^2/(dQ_0)=O(1)\). For subintervals \(I,J\) of the physical intervals, and \(e(z)=\exp(2\pi i z)\), orthogonality gives
\[
 \left|\sum_{x\in I\cap\mathbb Z}\sum_{y\in J\cap\mathbb Z}e(axy/d)\right|
 \ll X\sqrt d(1+X/d)\ll X^{2-\delta/2}.
 \tag{4}
\]
Indeed Cauchy bounds the square by \(O(X)\) times the sum over \(x\) of the squared inner sums. Each \(x\) residue occurs \(O(1+X/d)\) times. Completing that nonnegative sum over a full period gives \(d\) times the number of pairs \(y\equiv y'\pmod d\), which is \(O(X(1+X/d))\). The two separate terms in (4) use the upper and lower bounds on \(d\), respectively. Two-dimensional partial summation restores \(e(\epsilon xy)\) at cost \(O((1+|\epsilon|X^2)^2)\). This follows by integrating the absolute first derivatives along the edges and the mixed derivative over the rectangle. The bound is uniform on every partial rectangle.

On any such rectangle apply Erdős–Turán–Koksma to the multiset of the \(r\) fractional parts attached to each integer pair. The exponential sum at \(\boldsymbol l\) is the sum just bounded, since integer parts drop out. The cutoff term is \(O_r(X^2/H)\), and the sum of the frequency weights \(\prod_i\max(1,|l_i|)^{-1}\) is \(O_r((1+\log H)^r)\). Thus on every axis box in the joint normalized \((x/X,y/X,\boldsymbol u)\) coordinates the count differs from \(X^2\) times its volume by \(O_r(X^{2-\eta}(1+\log X)^r)\). Replacing the number of physical integer pairs in the main term by physical area costs \(O(X)\); boxes with empty physical sample satisfy the same bound. Arbitrary register boxes follow also by inclusion-exclusion from boxes based at zero. [Hofer and Kritzer, Theorem 3.2, Erdős–Turán–Koksma inequality](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/F5266171164F1F38D8A72C711A18D24F/S0004972711002395a.pdf/on-hybrid-sequences-built-from-niederreiter-halton-sequences-and-kronecker-sequences.pdf#page=10)

Take \(G=\lceil X^{\eta/(r+3)}\rceil\). Use a disjoint half-open grid, with the physical upper faces assigned to their last cells, and select every cell whose closure meets the allowable region. Internal faces are included in the boundary estimate even for a data point lying exactly on a face. The sum of box errors divided by \(X^2\) is at most \(G^{r+2}X^{-\eta+o(1)}\). The volume is bounded by (2) plus \(X^{o(1)}/G\). Both extra terms are \(X^{-\eta/(r+3)+o(1)}\), proving the induction. No estimate of exponential sums restricted to primes enters the argument.

## The two simultaneous cusp readings

In the input band \(U<n\le2U\), take \(X=\sqrt U\), choose the two prime intervals so that their entire product rectangle lies in this band, and use the two factored families of the linked construction. Their common even modulus is \(q=2W(K+v)\), where \(W=M_1M_2\), \(v=\{\alpha n/W\}\), and \(W,K,\alpha\) are fixed on the band. The two actual partial sums are each computable in polynomial bit work to absolute error \(2^{-10m}\), \(m=\lceil\log_2(2U)\rceil\), and each has positive real part of order \(X\sqrt m/\log m\). On balanced prime pairs the small prime divisors of \(W\) do not divide \(n\), for sufficiently large \(X\). [Two simultaneous resonances, including the precision and size estimates](two-simultaneous-resonances-at-a-free-even-modulus.md)

The same two sums admit low-degree polynomial descriptions in \(n,v\) to this accuracy up to an absolute constant factor. To see the dependence, freeze the numerator \(y=[(q/2)h]_c\) and the physical offset \(\xi=1-2y/c\). The projector in the two families is \(e(-j_i y/c)\) with \(j_i=1,-1\). The normalized elementary term is
\[
 \frac{e(-j_i y/c)}{12}
 \exp\bigl(2\pi(V-i\xi)n/q\bigr)
 \left(\frac1q-\frac{6i}{\pi(\xi+iV)}
                  -\frac{q}{c^2(\xi+iV)^2}\right),\qquad V=9m .
\]
It is analytic on fixed-radius complex polydisks about real \((n/U,v)\in[1,2]\times[0,1]\): \(K>2\), \(|q|\asymp Um\), and \(|n/q|=O(1/m)\) there. Each absolute contribution is \(O((Um)^{-1}+m^{-1}+U/(mc^2))\). The elementary sum over the frozen arrays has polynomial-in-\(U\) supremum by the site count, so on a fixed finite cover by smaller rectangles tensor Taylor expansion gives a polynomial of degree \(O(b+m)\) with error \(2^{-b}\). The real and imaginary parts have real polynomial approximants. At actual inputs the remaining nonconstant Fourier modes, whose numerators can depend on \(n\), have summed absolute value below \(2^{-10m-3}\) by the construction's explicit transformed height \(Y>100m\). This last bound specifies the usable accuracy for the **full** readings. [Elementary modular term](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md#variation-as-the-input-changes)

Consequently any fixed bounded linear combination of their real and imaginary parts, with any fixed affine calibration in \(n\), predicts \(\sigma_1(n)\) to error \(E=X^{o(1)}\) on at most an \(X^{-1/64+o(1)}\) fraction of these distinct prime pairs. Subtract \(n+1\), insert the approximants, enlarge \(E\) by one, and take the union over the fixed finite cover in (1) with \(r=1\). The same argument permits \(X^{o(1)}\) predeclared choices under uniform bounds. An implicit readout composed with approximate cusp values requires a precision check of its own. The monic-equation argument transfers when substitution perturbs its value at every candidate root by at most one, using the resultant with the conjugate polynomial to include the real parts of nearby roots. In that argument the formal parameters can be \((n,\boldsymbol u)\); it requires subpower resulting degree and enough accuracy in the actual readings. [Precision and resultant for an implicit readout](balanced-prime-pairs-and-algebraic-readouts-of-frozen-cusp-values.md#removing-the-need-to-track-a-root-numerically)

This application tests the signed partial readings themselves as predictors. A calculation of the omitted addresses, or an arithmetic use of \(n\) outside the specified equations, requires a separate analysis.
