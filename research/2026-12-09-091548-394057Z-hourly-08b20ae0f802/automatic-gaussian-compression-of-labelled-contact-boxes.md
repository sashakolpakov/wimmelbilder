# Gaussian compression of labelled prime-contact boxes

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), where \(R\ge1\) is a written rational bound. Suppose \(s_0^2=-1\bmod n\) is supplied and verified. Write
\[
 \phi(a+ib)=a+s_0b\bmod n,\qquad
 V=\left\lfloor\frac{n^{1/8}}{32R^{1/4}}\right\rfloor .
\]
One may first replace \(R\) by \(\min(R,n)\). The Gaussian tile theorem lists, in polynomial bit time, every \(z\in\mathbb Z[i]\) with \(|z|\le V\) and \(\gcd(B+\phi(z),n)>1\), for any integer \(B\). We use its supplied-root version. A contact of a physical address \(u\) means \(\gcd(u,n)>1\). A failure means \(u\in S_n\), where \(0<u<n\) and \(n\nmid\binom{2u}{u}\binom{2(n-u)}{n-u}\). Brackets \([\,\cdot\,]_n\) give the representative in \([0,n)\). [Gaussian tile theorem and its constants](gaussian-tiles-for-semiprime-contacts-in-two-coordinates.md) · [Failure criterion](factoring-from-failures-of-a-reflected-binomial-product.md)

Polygon counts below use closed rational half-planes. A simple polygon given by its boundary can be triangulated in polynomial bit time and partitioned into disjoint triangle interiors, open edges, and vertices. After clearing denominators, a strict integer inequality becomes an ordinary weak inequality by changing the bound by one. All counts then sum over polynomially many pieces. For the line-width selection one can use the convex hull.

## Finding the Gaussian multiplier

Consider labels \((x,y)\) with \(|x|\le X,\ |y|\le Y\) and address \(u=[A+x+s y]_n\). Here \(X,Y\) are positive integers, the slope \(s\) is arbitrary, and the domain may be restricted to the integer points of a supplied bounded rational polygon inside the box. Translations of its integer center are absorbed in \(A\). There is a polynomial bit-time test for the existence of a nonzero pair \((\alpha,\beta)\in\mathbb Z[i]^2\) satisfying
\[
 \phi(\beta)=s\phi(\alpha),\qquad
 U(\alpha,\beta)=\max\{|X\alpha+Y\beta|,|X\alpha-Y\beta|\}\le V.       \tag{1}
\]
In particular \(X|\alpha|+Y|\beta|\le V\) suffices. The maximum in (1) is the exact radius for the whole centered box, since the norm, convex in each real label coordinate, attains its maximum at a vertex.

The single linear congruence in four integer coordinates defines a full-rank lattice. Its basis is obtained by solving for \(\operatorname{Re}\beta\) modulo \(n\) with the other three coordinates free. Scale the first two coordinates by \(X\), the last two by \(Y\). For a scaled vector \(v\),
\[
 U^2=\|v\|_2^2+2XY|\operatorname{Re}(\alpha\bar\beta)|,\qquad
 \|v\|_2\le U\le\sqrt2\,\|v\|_2.
\]
Apply ordinary LLL with parameter \(3/4\) to this rank-four lattice, obtaining a first vector \(b_1\). Every minimizer of \(U\) lies within the Euclidean ball of radius \(\sqrt2\|b_1\|\). Enumerate the lattice points in this ball by descending Gram–Schmidt coordinates. The orthogonal lengths obey \(\|b_j^*\|\ge2^{-(j-1)/2}\|b_1\|\), so each integer coefficient, with later coefficients fixed, ranges over an interval of bounded length. Dimension four gives a constant number of candidates. Rational squared bounds suffice throughout, as does an integer comparison of \(U^2\). Discard zero and take the minimum. All basis entries and intermediate exact comparisons have polynomial bit length.

When (1) holds, \(\alpha\ne0\). Otherwise \(\phi(\beta)=0\) and \(0<|\beta|\le V<\sqrt n\) would violate \(n\mid|\beta|^2\). For any nonzero Gaussian integer \(\eta\) with \(r\mid\phi(\eta)\), \(r=p,q\), the identity \(s_0^2=-1\bmod r\) gives \(r\mid|\eta|^2\). Thus \(|\eta|\ge\sqrt r\). In (1), \(|\alpha|\le V<\sqrt p\), so \(h=\phi(\alpha)\) is a unit. In fact \(2V<\sqrt p\) by \(p\ge\sqrt{n/R}\). Each prime therefore contributes at most one Gaussian point to a translated tile, since the difference of two such points has norm divisible by that prime. The two prime lists can overlap at a point of address zero.

Call the tile theorem with \(B=[hA]_n\). Every relevant label gives \(z=\alpha x+\beta y\) in the disk and satisfies \(hu=B+\phi(z)\bmod n\). For each returned \(z\), intersect the original polygon with the two integer-linear equations \(\alpha x+\beta y=z\). Count this fiber exactly, including the case of linearly dependent columns where many labels can have the same image. The system has two real coordinate equations. It can be handled by integer linear algebra and interval clipping, or by fixed-dimensional lattice-point counting. The physical site is \([h^{-1}(B+\phi(z))]_n\). A nonzero contact gives the two factors by gcd, and their factorial valuations decide membership in \(S_n\). Give address zero failure weight zero. Distinct \(z\)'s in the disk have distinct physical sites, since their difference in \(\ker\phi\) would have absolute value at least \(\sqrt n\).

Consequently one obtains the full list of distinct contact sites in the domain, their label multiplicities, and exact counts of failing sites or failing labels. To draw a uniform failing label, choose a retained fiber with probability proportional to its count and unrank a uniform integer point in it. Coordinate bisections with additional rational bounds implement unranking in polynomially many count calls. Uniform integer ranks take expected polynomially many random bits. An empty list is detected. The dependence is polynomial in all written bit lengths, independent of how many times a returned site occurs. If (1) fails the test certifies the absence of a multiplier with the indicated centered-box radius. A smaller polygon can still admit another certificate.

For example, take \(5\nmid n\), \(\alpha=2+i,\ \beta=1+2i\), and \(s=(1+2s_0)/(2+s_0)\bmod n\). The denominator is a unit since its Gaussian norm is 5. For \(V\ge2\sqrt5\), the positive radii \(X=Y=\lfloor V/(2\sqrt5)\rfloor\) meet (1), and the two columns are independent over the reals. Any nonzero ordinary integer pair \(d,e\) with \(e=ds\bmod n\) gives \(d\beta-e\alpha\in\ker\phi\). This Gaussian integer is nonzero since \(\beta/\alpha=(4+3i)/5\). Hence \(\sqrt5(|d|+|e|)\ge\sqrt n\). This includes the case \(d=1\), so the slope itself can only have large signed integer representatives. The construction uses the supplied \(s_0\). For a unit \(s\), (1) requires both \(X\le V\) and \(Y\le V\), since both Gaussian coefficients are nonzero.

## Verifying coverage on a labelled polygon

More generally, let \(P\) be a bounded rational polygon with an integer-affine address \(u=[A+b x+c y]_n\). Given \(h,B\) with \(\gcd(h,n)=1\), take any supplied axis-aligned integer-coordinate square \(E\) contained in \(|z|\le V\). This last inclusion is checked at the corners. An offset of the tile center can also be absorbed into \(B\). The following test decides exactly whether every label has a representative \(z\in E\) with \(\phi(z)=hu-B\bmod n\).

Count integer solutions in variables \(x,y,z_1,z_2,k\) to
\[
 (x,y)\in P,\quad (z_1,z_2)\in E,\quad
 h(A+b x+c y)-B-z_1-s_0 z_2=nk .
\]
Use integer representatives for every modular coefficient. All variables are bounded, including \(k\) by the equality, and dimension is fixed. For a given label at most one \(z\) works because \(2V<\sqrt n\), and then \(k\) is unique. Thus this count is exactly the number of covered labels. Comparing it with \(\#(P\cap\mathbb Z^2)\) certifies coverage or gives the precise number omitted. With full coverage, run the Gaussian list at \(B\), restrict it to \(E\), and fix each listed \(z\) in the same counting problem to get its label multiplicity. The preceding inversion, count and sampling rules apply. With partial coverage they apply to the covered portion. This test prices a supplied \(h,B,E\). The search in (1) separately constructs a multiplier and a disk certificate for the two-generator box. [Barvinok's fixed-dimensional counting theorem](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Barvinok/barvinokpolytime.pdf)

## Long tiles on primitive lines

There is a second search on \(P\) with the same physical addresses that needs no \(s_0\). Choose a primitive nonzero integer covector \((l,m)\) and take the integer levels \(l x+m y=t\) between its extrema on \(P\). Let \(J\) be the number of candidate levels and \(H_t\) the number of integer labels on a level. Extended gcd gives an integer point on each line. Its integer translates by \((m,-l)\) are all the integer points on that line, and clipping to the polygon leaves a consecutive index interval. Write \(w=bm-cl\) for the common address step.

If \(w\) is a unit modulo \(n\), the search costs
\[
 O\!\left(\left(1+J+
  \frac{\sum_t H_t}{1+\lfloor n^{1/4}/(32\sqrt R)\rfloor}\right)
  \operatorname{poly}(L)\right),
\]
where \(L\) is the total bit length. Use the linear hidden-multiple lattice on consecutive index tiles of radius \(\lfloor n^{1/4}/(32\sqrt R)\rfloor\), using singletons at radius zero. Its monic translate is formed with the inverse of \(w\bmod n\). The proof applies to wrapped addresses as prime divisibility depends only on their residues. Test every listed index with its physical representative, including the zero check. Each tile has a polynomial-size list, giving exact counts and uniform nonempty failure draws with the same expected invoice. For fixed \(R\), a bounded number of lines with \(O(n^{1/4})\) labels per line costs polynomial bit work. [Linear tile proof for both semiprime factors](translated-progressions-of-reflected-binomial-product-failures.md)

If \(w=0\bmod n\), all labels on each line have the same site, which is tested once by gcd and, on a proper split, factorial valuations. Otherwise a nonunit \(w\) already factors \(n\). For completeness, given the split the entire polygon admits an \(O((1+R)\operatorname{poly}(L))\) failure count and an exact uniform draw with the same expected work. For \(r\in\{p,q\}\) put \(s'=n/r=a r+d,\ 0\le d<r\). Failure at \(r\) means \(u=r v,\ 1\le v<s'\), with both \(v,s'-v\) digitwise at most \((r-1)/2\) in base \(r\). Such a pair adds without a carry. Write \(v=j r+e\) and enumerate \(0\le j\le a\le R\), retaining \(j,a-j\) when both are digitwise low. Then \(e\) ranges from \(\max(0,d-(r-1)/2)\) to \(\min(d,(r-1)/2)\). For each resulting interval of \(v\), clip to \(1\le v<s'\) and count labels with \(A+b x+c y-rv=nk\) using the bounded variables \(v,k\) alongside \(x,y\). A label determines \(v,k\) uniquely and the two prime components are disjoint. Restricted polygon counts give the uniform draw. This branch charges the numerical ratio bound.

The line direction can itself be chosen in polynomial bit work to minimize the real width. For a full-dimensional polygon with rational vertices \(v_i\), the condition on an integer covector \(z\) is \(z\cdot(v_i-v_j)\le T\) for all \(i,j\). This is a bounded rational polygon in the covector plane, since the vertex differences span it. Count its integer points and test whether there is one besides zero. Binary search \(T\) between zero and the width in the first coordinate, on the grid obtained by clearing the vertex denominators. All grid points and the bound have polynomial bit length. Coordinate bisection recovers a minimizing nonzero covector, necessarily primitive since a proper integer multiple would have larger width. A rational segment already supplies an integral normal by clearing denominators. An empty domain or a point is direct. The minimum-width direction minimizes the number of candidate levels up to an additive constant. The final contact and carry tests determine whether the covered domain has a failure.
