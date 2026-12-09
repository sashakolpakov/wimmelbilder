# Factor-sum predictions from a full table of product residues

Let \(X=\sqrt U\) tend to infinity. Fix two intervals whose endpoints and lengths are comparable to \(X\), with every product in \([U,2U]\). Draw a prime from each interval independently and uniformly, conditioning on distinct primes \(p,r\). Set \(n=pr\). A predictor may read **all of \(n\bmod J\)**, for one modulus \(J=X^{1+o(1)}\), and use a different algebraic relation between \(n\) and the proposed factor sum for every entry of the table.

For each unit \(R\bmod J\), prescribe an arbitrary real polynomial \(P_R(n,w)\) of total degree at most \(D=X^{o(1)}\), monic in \(w\) of positive \(w\)-degree. Give the predictor all real roots of \(P_{[n]_J}(n,w)\) as candidates. Even allowing automatic success on the nonunit classes, the probability that a candidate comes within \(E\) of \(p+r\) is at most
\[
                         X^{-1/3+o(1)},\qquad 0\le E,\quad E+1=X^{o(1)}. \tag{1}
\]
The coefficient sizes and the amount of work used to prepare the entire table are unrestricted. The choices of the modulus and table are fixed before the draw. A union bound permits the best result from \(X^{o(1)}\) such tables, including different moduli, with uniform bounds on their parameters.

## Counting a single residue on small rectangles

For fixed unit \(R\) and intervals \(I,K\) of at most \(J\) consecutive integers, the number of solutions to \(xy\equiv R\bmod J\) in \(I\times K\) is
\[
   \frac{\varphi(J)|I||K|}{J^2}+O(J^{1/2+o(1)}).                       \tag{2}
\]
The error is uniform in the residue, shifts, and lengths, including composite moduli. This is the classical modular-hyperbola rectangle estimate. [Shparlinski, *Modular hyperbolas*, Theorem 13, equation (10)](https://arxiv.org/pdf/1103.2879)

For completeness, expand each interval indicator in additive characters, normalized by \(1/J\). Its coefficient has modulus at most one at zero and \(O(1/|u|)\) at a centered nonzero frequency \(u\). The complete graph contributes \({\rm Kl}_J(u,Rv)\), of size at most \(J^{1/2+o(1)}(u,v,J)^{1/2}\). At \((u,v)=(0,0)\) its value is \(\varphi(J)\). For \(uv\ne0\), dominating the gcd factor by \(\sum_{d\mid(u,v,J)}\sqrt d\) gives a total coefficient weight \(O(\log^2(2J)\sum_{d\mid J}d^{-3/2})\). On either punctured axis the corresponding bound is \(O(\log(2J)\sum_{d\mid J}d^{-1/2})=J^{o(1)}\). These give (2).

## Area and boundary for a frozen table entry

For fixed \(R\), let \(\mathcal T_R\) be the subset of the real operand rectangle for which some real root of \(P_R(xy,w)\) lies in \([x+y-E,x+y+E]\). Normalize area by \(X^2\). At a fixed \(n=xy\) there are at most \(D\) roots. On either monotone side of \(x+n/x\), an interval of length \(l\) has variation at least a constant times \(l^2/X\), since \(2n/x^3\gg1/X\). Each root therefore retains \(O(\sqrt{X(E+1)})\) length on the \(x\) axis. Changing variables by \(dx\,dy=dn\,dx/x\) gives the uniform area estimate
\[
                        A_R\ll D\sqrt{(E+1)/X}.                           \tag{3}
\]

Use \(G\) equal subdivisions per side. At most \(D^{O(1)}G\) closed cells meet the boundary, replacing \(D\) by \(D+1\) throughout this bound. To see this, take the product \(P_0\) of the distinct irreducible factors of \(P_R\). Each factor can be chosen monic in \(w\), so specialization preserves the set of roots. Its discriminant in \(w\) is nonzero. In the interior of the rectangle the boundary is contained in the zeros of that discriminant at \(n=xy\) and of \(P_0(xy,x+y\pm E)\). Each endpoint polynomial is nonzero by algebraic independence of \(xy\) and \(x+y\). Away from these zeros simple roots vary continuously without crossing an endpoint. Include the four edges of the rectangle. The resulting plane algebraic set has degree \(O((D+1)^2)\).

For a plane curve of degree \(s\), remove the factors consisting of entire grid lines, which meet \(O(sG)\) cells. The remaining curve meets grid lines in \(O(sG)\) points by univariate root counting. Any further occupied closed cell contains an entire connected component. The polynomial bound in \(s\) for the number of real components then accounts for those cells as well, including isolated points. This argument also applies for \(E=0\). Cells meeting \(\mathcal T_R\) away from its boundary have their full area available in (3). Thus the number of cells needed for the entry \(R\) is \(O(A_RG^2+(D+1)^{O(1)}G)\). [Full grid argument and component bound](fixed-linear-registers-and-factor-sums-on-balanced-prime-pairs.md#volume-and-boundary-of-the-allowable-region)

Taking \(G=\lceil X^{1/4}\rceil\) already gives \(X^{7/4+o(1)}\) successful integer pairs with unit product. Indeed, each of the \(J\) entries uses \(X^{1/4+o(1)}\) cells, and both the density bound and the discrepancy in (2) are \(O(X^{1/2+o(1)})\) per cell.

## A Fourier estimate for the whole region

The stronger exponent in (1) comes from applying the complete sum bound to one smoothed region per residue. Tile the operand rectangle by intersecting it with half-open \(J\)-by-\(J\) squares aligned with the integer lattice. There are \(X^{o(1)}\) tiles. Rescale each square to the unit torus and let \(S\) be the successful region in the clipped tile. We may include its closure in an upper bound. Include all seams in the boundary inventory. On an \(R\)-by-\(R\) grid at most \(C_D R\) closed cells meet the boundary or seams, with \(C_D=(D+1)^{O(1)}\), by the same plane-curve argument.

Take the union of cells meeting \(S\), add one surrounding layer of cells in the torus sup norm, and let \(f\) be its indicator. Then \(\int f\le |S|+O(C_D/R)\) and its total horizontal and vertical interface length is \(O(C_D)\). Every added exterior cell and every box edge on an interface is within a bounded number of grid steps of a boundary cell or seam. Each such cell has area \(1/R^2\) and total edge length \(4/R\). This also covers a set of zero area.

Let \(F_R(v)=R^{-1}|\sum_{j=0}^{R-1}e(jv)|^2\). This positive kernel has integral one, Fourier coefficients at most one and zero coefficients at frequencies \(|j|\ge R\). It has a fixed positive integral on \([-1/(2R),1/(2R)]\), by the sine formula. Every point of \(S\) has that coordinate neighborhood in both axes inside the enlarged mask up to sets of measure zero. Thus \(1_S\le C(f*(F_R\otimes F_R))\) for an absolute \(C\).

On each shell \(T\le\max(|u|,|v|)\le2T\), the Fourier coefficients of \(f\) satisfy
\[
                   \sum_{\mathrm{shell}}|\widehat f(u,v)|^2\ll C_D/T .  \tag{4}
\]
Indeed, translating by \(1/(8T)\) in either axis changes \(f\) on an area \(O(C_D/T)\), using the interface lengths and that \(f\) is an indicator. Parseval for the two differences gives (4), since a coordinate of size between \(T\) and \(2T\) has difference multiplier bounded below by an absolute constant. On this same shell
\[
       \sum_{\mathrm{shell}}\gcd(u,v,J)
       \ \ll\!\sum_{\substack{d\mid J\\d\le2T}}\varphi(d)(T/d)^2
       \ \ll T^2\log(2J).
\]
The origin is excluded and each common divisor is at most \(2T\), so the count of multiples includes both punctured axes at the same price. Cauchy–Schwarz and the complete Kloosterman bound now give total nonzero-frequency error \(J^{1/2+o(1)}\sqrt{C_D R}\) after summing the dyadic shells. The zero-frequency upper bound is \(C\varphi(J)(|S|+O(C_D/R))\). This constant in front of the area is allowed for the small-set upper bound.

Take \(R=\lceil J^{1/3}\rceil\). Over the tiles for one residue, the contribution of the original area is \(O(\varphi(J) X^2 A_R/J^2)\), and the smoothing and Fourier errors cost \(J^{2/3+o(1)}\) per tile. Summing over at most \(J\) residues gives at most \(X^{5/3+o(1)}\) successful **unit-product integer pairs**. For nonunit prime products only \(O(1)\) primes comparable to \(X\) divide \(J=X^{1+o(1)}\), adding \(O(X)\) possible pairs. The prime number theorem supplies \(\asymp X^2/\log^2 X\) distinct ordered prime pairs in the sample space. This proves (1).

If the monic relations are imposed even for nonunit products, the same \(X^{5/3+o(1)}\) integer-pair bound holds across **all** residues. Write \(g=(x,J)\), \(x=gz\), \(J'=J/g\). In a full tile, \(z\) has one period modulo \(J'\) and \(y\) has \(g\) subtiles of length \(J'\). For \(n\bmod J=g r'\), \(r'\bmod J'\), the relevant complete graph is \(z\) a unit and \(y\equiv r'/z\bmod J'\). Its Fourier sum has an extra factor at most \(\sqrt{(r',J')}\) in the bound above, by the gcd estimate for \({\rm Kl}_{J'}(u,r'v)\). Affine rescaling of each subtile preserves all polynomial boundary degree bounds. Choose \(R=\lceil(J')^{1/3}\rceil\). The total error for fixed \(g\) costs \(X^{o(1)}g(J')^{5/3}\) per original tile since \(\sum_{r'\bmod J'}\sqrt{(r',J')}\le J'\sum_{d\mid J'}d^{-1/2}\). The case \(J'=1\) uses the trivial one-site bound on each subtile. For each \(g,r'\) the sum of original-area terms is bounded by \(O(X^2A_{g r'}/(gJ'))\), since each rescaled unit square has physical area \(g(J')^2\). Summing the areas over \(g,r'\) costs \(X^{3/2+o(1)}\) and summing the errors over \(g\mid J\) gives the claimed estimate.

## Application to a whole class of divisor-weighted modes

Fix the band \([U,2U]\), taking \(M=H^2=9^h\) to be the first power of nine above \(512U\lceil\log_2(4U)\rceil\), \(q=2M\), \(m=\lceil\log_2q\rceil\), \(V=9m\), \(W=8\sqrt m\), and \(t=2\pi V/q\). Then \(H=X^{1+o(1)}\) and the size guard in the Gaussian row holds throughout the band for large \(U\). Use a unit \(y\bmod H\) and the residue \(r_0=[ny^{-2}]_H\), taking \(3\nmid n\). Supply integers \(d\ge1,a_0\) with \(k=dy-a_0H\), \(d+|k|=X^{o(1)}\). Necessarily \(k\ne0\) since \(d<H\) and \(y\) is a unit. The source evaluates the signed contribution \(Z(r_0)\) of every positive mode in that class, with the full divisor weight, to any requested binary precision. Define its physical normalization \(Y(n)=2e^{tn}Z(r_0)/(qC_0)\), with \(C_0=\sqrt{2\pi}W/3\). [Whole-class evaluator and normalization, equation (6)](whole-residue-classes-of-modes-in-a-large-gaussian-cusp-row.md#a-commensurate-even-modulus-and-an-input-defined-class)

For the positive sign choose a fixed unit lift \(u\) of \(y^{-1}\bmod H\), and put \(j=(ku-d)/H\). Its phase carrying the projector input factors exactly as
\[
      e(nu/M)=e(nd/(kM))e(nj/(kH)),\qquad e(z)=\exp(2\pi i z).           \tag{5}
\]
As \(n\) moves by multiples of \(H\), the second factor has period \(\kappa_y=|k|/\gcd(|k|,j)\) in those steps. Changing the lift changes \(j\) by a multiple of \(k\). Use the opposite lift for the negative sign. On a fixed class modulo \(J=H\kappa_y\), both residual phases and the index progression \(B\equiv r_0\bmod H\) are fixed. In each stationary root term the remaining dependence on \(n\) is \(e(\pm nd/(kM))e(-ns/q)e^{tn}\), where \(s\) ranges over the odd integer offsets. The \(B\)-dependent phase uses the chosen inverse lift modulo \(M\) and is fixed for the entire progression of inputs.

Keep that residue frozen and continue the remaining factors to a complex argument \(w\). On disks of radius \(U/2\) about real centers in \([U,2U]\), their moduli are bounded by \(\exp(O(1+d/(|k|m)+|s|/m))\). The absolute \(B\)-series is bounded by \(\sum_{B\ge1} B^2e^{-\lambda B}\ll(1+\lambda^{-1})^3\), with \(\lambda^{-1}=M(s^2+V^2)/(4\pi V)\). All stationary and rational prefactors are bounded by a power of \(U\) on real offsets. The Gaussian \(e^{-s^2/(2W^2)}\) absorbs \(\exp(O(|s|/m))\) and the polynomial in \(s\). The resulting series is normally convergent on each disk with supremum at most \(U^{O(1)}\exp(O(d/(|k|m)))\). Taylor expansion on the concentric half-radius real interval approximates either real component of \(Y\) by a real polynomial of degree \(O(1+b+\log U+d/(|k|m))\) to absolute error \(2^{-b}\). A constant number of intervals covers the whole band. This use of Taylor approximation is an existence bound uniform over the table entries.

Consequently a direct reading of either real component, with any per-residue additive polynomial calibration of subpower degree, has probability at most (1) of estimating \(\sigma_1(pr)=pr+1+p+r\) within \(E=X^{o(1)}\). Take \(b\) constant, add the approximation error to \(E\), subtract \(n+1\), and use the monic linear relation in \(w\) for each polynomial candidate. Use the union bound over the constant number of panels. This includes \(y=d=k=1\), for which the priced progression contains **the input index \(B=n\)** and the entire table is indexed by \(n\bmod H\).

For a sum of \(X^{o(1)}\) such readings, coefficients may be fixed arbitrarily on each residue class with \(\log(2+\sum|\text{coefficients}|)=X^{o(1)}\). The same proof applies when the periods \(\kappa_y\) all divide some \(L=X^{o(1)}\), using \(J=HL\) and the corresponding accuracy guard in Taylor approximation. The choice of slopes and weights can vary between entries of this common table, subject to the same bounds. In particular \(\max |k|=o(\log X)\) suffices since \(\log\operatorname{lcm}(1,\ldots,K)=O(K)\). Alternatively, testing the individual predictions from a subpower list costs just the union bound, regardless of their joint period. Operations combining readings with large joint periods or decoding their bits by general arithmetic are outside this census. The signed contribution of the other mode classes remains relevant to the full divisor sum.
