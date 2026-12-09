# Individual divisor mass and windows on downhill arcs

Let \(N>1\). Intersect a bounded convex set in the positive physical \((x,y)\) plane with a supplied affine integer lattice. Count every resulting site \(z\) once with weight \(f(z)=W(z)|P(z)|^2\), of finite positive total \(Z\). Assume the superlevel sets of \(W\ge0\) are convex in the physical domain and \(P\) is a complex polynomial of total degree at most \(d\). A bound on its degree on every real line also suffices. A site is true if \(xy=N\) and \(x,y>1\). If the **total** mass at true sites is at least \(\eta Z\), \(0<\eta\le1\), then a single ordered proper pair has mass at least
\[
                 \gamma Z,\qquad
                 \gamma=\frac{\eta^2}{2^{21}(d+1)^4}.            \tag{1}
\]
The statement is uniform in the lattice index, the number of divisors, and the ratio between the envelope values. The proof does not require \(W\) to be monotone along the divisor curve.

For the search consequence take \(W=e^{-Q}\), with \(Q\) quasiconvex on a supplied convex polygon. Suppose a decomposition into intervals of monotonicity of \(g(x)=Q(x,N/x)\) on the admitted real curve is available at charged cost. We give a deterministic list of search windows from these interval endpoints, including all attempts. Neither the coefficients of \(P\) nor the values of \(Q\) off the curve are needed by the search. In particular different quasiconvex energies agreeing on the curve have the same list. The proof uses chords of a sublevel set; bounds on a general function's values on the curve alone would not justify the same interior comparison.

## From total visibility to one heavy pair

Write \(D=d+1\). For an interval of \(k\) consecutive integer arguments of a degree-\(d\) complex polynomial \(p\), every argument in the interval satisfies
\[
               |p(i)|^2\le\frac{64D^2}{k}\sum_{j}|p(j)|^2 .
\]
Indeed a rotated real part attains the maximum modulus on the real interval. Markov's derivative inequality leaves at least \(k/(16D^2)\) sites at half this maximum when \(k\ge16D^2\); smaller grids use the single-site bound. This applies after an affine parametrization of any chord. [Consecutive-grid estimate with constants](factor-windows-along-polynomial-center-trajectories.md#monotonicity-on-rows-and-columns)

Take a prime \(m\) with \(512D^2<m<1024D^2\), which exists by Bertrand's postulate. It is used only in the proof. In rank two write each site as \(z=z_0+Bu\) with integer \(u\in\mathbb Z^2\) and nonsingular integer \(B\). Form \(F(u)=x(u)y(u)-N\), and divide by the positive gcd of its integer coefficients. This is a nonzero primitive polynomial of degree at most two. It stays nonzero as a formal polynomial modulo \(m\), regardless of divisibility of the original determinant or content. In two variables such a polynomial has at most \(2m\) zero pairs modulo \(m\): if its degree in the second variable is \(j\), the leading coefficient has degree at most \(2-j\) in the first, so at most \(2-j\) exceptional lines contribute \(m\) points each and the others at most \(j\) each. Color the true sites by their two lattice-index residues modulo \(m\). At most \(2m\) colors occur.

In one color order the targets by decreasing base weight \(W\), breaking ties arbitrarily. For an earlier target \(B_1\) and a later target \(A_1\), all \(m-1\) interior points \(z_j=(1-j/m)A_1+(j/m)B_1\) are legal lattice sites and have \(W(z_j)\ge W(A_1)\). Applied at both endpoints, the grid estimate shows that together they take at most \(128D^2/(m+1)\) of the chord's unweighted squared-polynomial sum. The interior retains at least three quarters. Consequently
\[
                  f(A_1)\le\frac{128D^2}{m}
                                  \sum_{j=1}^{m-1} f(z_j).       \tag{2}
\]
This comparison uses the endpoint with the smaller envelope, even when its polynomial amplitude is larger.

For fixed \(\lambda=j/m\in(0,1)\), each physical \(z=(s,t)\) has at most two ordered preimages among pairs of distinct points on the positive divisor hyperbola. If their first coordinates are \(a,b\), then \(s=(1-\lambda)a+\lambda b\) and \(t/N=(1-\lambda)/a+\lambda/b\). Substituting \(b=(s-(1-\lambda)a)/\lambda\) gives a quadratic in \(a\) with nonzero quadratic coefficient \(-(1-\lambda)t/N\). Each root gives at most one \(b\). This multiplicity counts across all colors.

Let \(H_c\) be the true mass in color \(c\), \(H=\sum_c H_c\), and \(f_*=\max_{\rm true} f\). Summing (2) gives \(\sum_{c,i}(i-1)f_{c,i}\le256D^2 Z\) in the indicated order. In each color \(\sum_{i<j} f_{c,i} f_{c,j}\le f_*\sum_j(j-1)f_{c,j}\) and \(\sum_i f_{c,i}^2\le f_* H_c\). Thus
\[
 \frac{H^2}{4m f_*}-\frac H2
 \ \le\ \sum_c\left(\frac{H_c^2}{2 f_*}-\frac{H_c}{2}\right)
 \ \le\ 256D^2 Z.
\]
Using \(H\ge\eta Z,\ H\le Z,\ m<1024D^2\) proves (1). In rank zero there is just one site. A rank-one lattice lies on a nonconstant line and contributes at most two true points, since a line cannot lie in \(xy=N>0\); testing the integer roots gives them directly.

## From a heavy pair to an interval endpoint

It suffices to consider both orientations with smaller operand first, recomputing the lattice coordinates after swapping if necessary. The heavy pair \((p,q)\) from (1) belongs to one of them, \(p\le\sqrt N,\ q=N/p\). Clip this orientation to \(x\le y\) and proper ranges \(x,y\ge2\). Use its original weight; its total is at most \(Z\). Under a swap the trace of the energy on the hyperbola is obtained by composing with \(x\mapsto N/x\). Write the oriented lattice in row Hermite form
\[
   x=x_0+a u,\qquad y=y_0+s u+Bv,\qquad a,B>0,\quad u,v\in\mathbb Z .
\]
Use \(K=\lceil128D^2/\gamma\rceil\). If \(K+1\) lattice points lie on a ray in arithmetic progression starting at \((p,q)\), all legal with \(W\ge W(p,q)\), the grid bound gives \(f(p,q)\le64D^2Z/(K+1)<\gamma Z\). We show that a sufficiently long downhill arc would supply such a ray.

Include both endpoints of every legal monotonicity interval in the catalog. A heavy pair exactly at an endpoint is already covered. In an interval interior choose the direction along which \(g\) does not increase from \(p\); a flat interval allows either. For now suppose \(p>2^{16}Ka\) and \(q>2^{16}KB\). Set
\[
                w=32\left(Ka+\sqrt{KB}\,\frac p{\sqrt q}\right);
                    \qquad  w<p/2.                              \tag{3}
\]
If the available downhill distance exceeds \(w\), the arc from \(p\) to \(p\pm w\) and its convex hull are legal with envelope at least \(W(p,q)\). The end of this arc can be chosen strictly inside the interval. Between the hyperbola and its secant, every point is a convex combination of the graph point and the secant point of the same abscissa.

Take \(\Delta=a\lfloor w/(2Ka)\rfloor\), so \(w/(4K)\le\Delta\le w/(2K)\). For a rightward arc choose the per-step decrease \(v'\) of \(y\) in
\[
          \frac{q\Delta}{p+w}\le v'\le\frac{q\Delta}{p+K\Delta}.
\]
The first bound keeps the ray below the secant, the second above the hyperbola at every step \(j=1,\ldots,K\). For a leftward arc use the per-step increase with \(q\Delta/(p-K\Delta)\le v'\le q\Delta/(p-w)\). Each interval has length at least \(q w^2/(18Kp^2)>B\), by (3). Choose \(v'\equiv-s\Delta/a\bmod B\). Then all steps \((\Delta,-v')\), or their negatives on the left, are lattice differences. This contradicts the heavy-site bound. Thus either the downhill endpoint is within \(w\) of \(p\) or one of the two small-coordinate alternatives excluded before (3) holds. The ray is used only to prove this assertion.

## Paying for every divisor window

Use exact preprocessing for even inputs and perfect squares. Let \(L=\operatorname{bitlen}N\). In the band \(X=2^h\le p<2X,\ p\le\sqrt N\), put \(W_h=2^{\lfloor h^2/L\rfloor}\). One has \((2X)^{3/2}/\sqrt N\le 8W_h\), since \(h\le L/2,\ h^2/L\ge3h/2-L/2\), and \(N\ge2^{L-1}\). Hence \(p/\sqrt q=p^{3/2}/\sqrt N\le8W_h\). Use around every endpoint an outward-rounded physical interval of radius \(32(Ka+8\sqrt{KB}\,W_h)+2\), intersected with the band. An endpoint enclosure of width at most one suffices. Also search the complete band whenever \(X\le2^{16}Ka\) or \(N/(2X)\le2^{16}KB\). These public checks include both small-coordinate alternatives, with their failures charged.

For an ordinary integer grid the aligned small-root blocks each cover \(W_h\) positions at polynomial bit cost, uniformly in divisor length and including composite divisors. For general Hermite data the existing unfactored-period solver gives the following local invoice. If \(aB\ge N\), its planar Gauss reduction checks constantly many lines per band directly. If \(aB<N\), it processes \(\gcd(N,aB)>1\) as a proper divisor. Otherwise the reduction either rules out the lattice or computes parameters \(b,V\) of a progression and a residual monic quadratic. Its mixed lattice blocks cover at least a constant times \(\sqrt V W_h\) consecutive progression indices of step \(b\), with \(S=b\sqrt V\ge\max(a,\sqrt B)\). A physical interval of length \(\ell\) in the band therefore costs \(O(1+\ell/(S W_h))\) polynomial-bit block tests. This is the mixed divisor-and-congruence guarantee, including its preprocessing; taking a known first-coordinate residue alone would give only the stride \(a\). [Ordinary aligned window, including finite length bounds](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md) · [Unfactored-period reduction and exact mixed blocks](divisor-search-in-an-affine-lattice-with-unfactored-period.md)

Each endpoint interval costs \(O(1+K/W_h+\sqrt K)\) blocks. The same holds for a complete band selected by either small-coordinate test: in the first case \(X\le2^{16}Ka\); in the second, \(X/\sqrt B\le 2^8\sqrt K\,X\sqrt{2X/N}=O(\sqrt K W_h)\). These bounds apply even in a band containing no divisor. For \(J\) endpoints across the orientations, the invoice is \(O((J+1)L(1+K+\sqrt K))\) block tests, each polynomial in the written lattice, operand and window data. Include the cost of generating all cells and endpoint enclosures, all prior operations, exact root and divisibility checks, and the numerical dependence of \(K\) on \(d,\eta^{-1}\). A verified incidental divisor is also a valid factor output.

For a rational polygon each facet meets the positive divisor hyperbola in at most two points, found by a degree-at-most-two equation. These cuts isolate the legal arcs; add all stated changes of monotonicity and singletons. When the trace is a written rational function, poles and zeros of its derivative can be isolated using univariate rational polynomial arithmetic, accounting for numerical degrees and bit heights. A constant trace requires only the geometric endpoints. Open boundaries cause no extra hypothesis on the limiting value, since the comparison uses an interior arc. The chords compare physical weights on the full convex polygonal lattice support. Additional holes, or an energy promise that holds only at the true pairs, require their own argument. The acquisition of a visible input-specific weight and an affordable monotonicity catalog remains a separate question.
