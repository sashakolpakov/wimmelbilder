# Coherent angular mass on nearby guarded product pairs

Let \(N\ge2,\ (N,M)=1,\ K\ge1\) be integers. On ordered positive pairs with \(xy\equiv N\bmod M\), use the nonnegative weight
\[
 W(x,y)=m(x,y) w(xy),\qquad
 m(x,y)=\lambda_0+\lambda_1x+\lambda_2y,\qquad
 w(n)=[4e^{-hn}(1-e^{-hn})]^K,\quad h=\log(2)/N ,
\]
where the three coefficients are nonnegative. In particular \(w(N)=1\). Fix positive strides \(S_x,S_y\) with \(M\mid S_xS_y\). One may restrict the allowed residue pairs \((x\bmod S_x,y\bmod S_y)\) to any subset. On each allowed residue pair take an arbitrary coherent combination
\[
             f(x,y)=\sum_{i=1}^s P_i(x,y)e(\alpha_i x+\beta_i y),
             \qquad  e(t)=\exp(2\pi i t).                                \tag{1}
\]
The frequencies are real, the polynomial coefficients may be complex, and each polynomial has degree at most \(D\) in each variable. The frequencies, polynomials and coefficients may depend on \(N\) and on the residue pair. All that is required uniformly is \(s,D\). Put \(r=s(D+1)^2\) and \(T=M/\gcd(M,S_x,S_y)\). Write \(Z=\sum W(x,y)|f(x,y)|^2\) on the allowed graph. This sum is finite by exponential decay in \(xy\), since there are finitely many residue pairs and the marks grow at most polynomially.

For every allowed true pair \((p,q)\), meaning \(p,q\ge1,\ pq=N\), one has
\[
         m(p,q)|f(p,q)|^2
          \ \le\ \min\!\left(1,\frac{512\,r K\,S_xS_y T}{N}\right) Z.    \tag{2}
\]
No separation, coefficient-size estimate or conditioning assumption on the frequencies is required. For a subset of \(R\) allowed true pairs, multiply the second term inside the minimum by \(R\). In particular one can use \(R=\tau(N)\) for all ordered true pairs, or \(R=2\) for the ordered proper pairs of a semiprime with distinct prime factors. The bound is uniform in the factor sizes.

## Nearby points with comparable weight

Write \(b_x=p/(16\sqrt K)\), \(b_y=q/(16\sqrt K)\). Form the finite rectangle of integer offsets
\[
 \mathcal B=\{(a,b):0\le a\le\lfloor b_x/S_x\rfloor,\
                         0\le b\le\lfloor b_y/S_y\rfloor\}.
\]
Group its sites by \(qS_x a+pS_y b\bmod M\). There are at most \(T\) possible values, since each is a multiple of \(\gcd(M,S_x,S_y)\). Some group \(U\) therefore has
\[
  |U|\ \ge\ \frac{(1+\lfloor b_x/S_x\rfloor)(1+\lfloor b_y/S_y\rfloor)}{T}
           \ \ge\ \frac{N}{256K S_x S_y T}.                             \tag{3}
\]
The first bound can be retained when one side contains a single offset. Both inequalities include the zero offset in the original rectangle; the chosen group need not be its group.

For every \(u,z\in U\), define \(x=p+S_x(z_1-u_1)\), \(y=q+S_y(z_2-u_2)\). Their cross term \(S_x S_y(z_1-u_1)(z_2-u_2)\) is divisible by \(M\), and their linear terms sum to zero modulo \(M\) by the definition of \(U\). The resulting pairs satisfy the product guard and retain both operand residues. For each fixed \(u\) they are distinct as \(z\) varies. They have \(|x-p|\le b_x,\ |y-q|\le b_y\), so \(x\ge15p/16>0,\ y\ge15q/16>0\), and \(m(x,y)\ge(15/16)m(p,q)\). These statements remain valid when \(p\) or \(q\) is one.

The relative change in \(xy\) from \(N\) has magnitude at most \(33/(256\sqrt K)\). With \(v=(xy/N-1)\log 2\), the estimate \(|e^{-v}-1|\le |v|e^{|v|}\le1/(2\sqrt K)\) gives
\[
          w(xy)=[1-(e^{-v}-1)^2]^K\ge (1-1/(4K))^K\ge3/4 .
\]
Hence the weight of every point in the translated set is at least \(45m(p,q)/64\). This calculation uses the actual integer graph and the stated physical bump.

## A common evaluation space for all translations

On the finite set \(U\), use the space spanned by \(z_1^a z_2^b e(\alpha_i S_x z_1+\beta_i S_y z_2)\) for \(0\le a,b\le D\) and the \(s\) frequencies of the residue pair of \((p,q)\). Its dimension is at most \(r\), even if frequencies coincide. For every \(u\in U\), the function
\[
                   z\longmapsto
     f\bigl(p+S_x(z_1-u_1),q+S_y(z_2-u_2)\bigr)
\]
belongs to this same space. Translation changes each exponential by a constant factor and expands the polynomial in the displayed monomials. Let \(\Pi\) be the orthogonal projector onto the space in ordinary counting measure on \(U\). The sum of its diagonal entries is its rank, so there is \(u\in U\) with \(\Pi_{uu}\le r/|U|\). For every member \(g\) of this space, \(|g(u)|^2\le\Pi_{uu}\sum_{z\in U}|g(z)|^2\) by Cauchy–Schwarz applied to the projected evaluation vector. Apply this to the translated function for this \(u\). Its value there is exactly \(f(p,q)\). The preceding weight comparison and injectivity give \(m(p,q)|f(p,q)|^2\le(64/45)(r/|U|) Z\). Equation (3) implies (2), and the bound by \(Z\) itself follows from nonnegativity. Summing the individual inequalities gives the assertion for \(R\) points, regardless of overlaps among the translated sets. The trace argument also applies when different members of a supplied bank are combined with arbitrary complex coefficients. [The corresponding one-dimensional projector argument](divisor-windows-from-translation-invariant-row-spaces.md)

## Hard cutoffs and the square-root modulus

With a hard support \(x>A_x,\ y>A_y\), take any true pair strictly above both cutoffs and replace \(b_x,b_y\) by
\[
        \min\{p/(16\sqrt K),(p-A_x)/2\},\qquad
        \min\{q/(16\sqrt K),(q-A_y)/2\}.
\]
Every translated pair is still strictly inside the support. With \(Z\) restricted to that same support, the proof gives the factor \((64/45)rT/[(1+\lfloor b_x/S_x\rfloor)(1+\lfloor b_y/S_y\rfloor)]\). In particular (2) itself holds whenever \(p\ge2A_x,\ q\ge2A_y\) and the true pair is in the support. For a highly unbalanced pair one can alternatively hold one operand fixed. For instance, varying only \(x\) by multiples of \(\operatorname{lcm}(M,S_x)\) gives a one-dimensional evaluation space of dimension at most \(s(D+1)\). The identical argument yields the factor \((64/45)s(D+1)/(1+\lfloor b_x/\operatorname{lcm}(M,S_x)\rfloor)\). Interchanging the axes gives the other bound.

In the heat-bump source let \(M=dH,\ H=3^j\asymp\sqrt N\), and take \(S_0=d\,3^{\lceil j/2\rceil}\). Then \(S_0\mid M,\ M\mid S_0^2\). For \(S_x=S_y=S_0\) the factor \(S_xS_y T=M S_0\le\sqrt3\,d^2H^{3/2}\). Thus all actual true pairs together carry at most
\[
             O\!\left(\tau(N)\,s(D+1)^2 d^2 K N^{-1/4}\right) Z.         \tag{4}
\]
It is permissible here to choose different amplitudes and frequencies on every pair of residues modulo the full \(S_0\). For additional operand masks modulo \(k_x,k_y\), take \(S_i=\operatorname{lcm}(S_0,k_i)\). The loss in (4) is at most \(\prod_{i=x,y} k_i/\gcd(k_i,S_0)\), and the exact \(S_xS_y T\) in (2) may improve this. For a common \(k\mid M\) the loss is exactly \(\operatorname{lcm}(S_0,k)/S_0\) in that geometric factor. In particular there is no loss when both \(k_i\) divide \(S_0\). [Individual residue measurements](individual-operand-residues-in-a-positive-divisor-heat-bump.md) · [Rational angular measurements](rational-additive-operand-marks-in-a-divisor-heat-bump.md)

The familiar bound \(\tau(N)=N^{o(1)}\) follows by absorbing the finitely many primes smaller than \(2^{1/\varepsilon}\) into a constant and using \(j+1\le2^j\le p^{\varepsilon j}\) for the larger primes. Hence for \(s,D+1,d,K=N^{o(1)}\) and subpower additional losses the true fraction in this positive squared-amplitude law is at most \(N^{-1/4+o(1)}\) when \(Z>0\). This comparison concerns direct physical true-word energy. Signed subtractions of several scalar measurements, fine readings of small energies, and recovery from an operand residue that contains a factor address have different success criteria.

The square-root stride has an exact explanation for a set using both signs of every difference. If \(3^j\mid M\) and \((p+a,q+b),(p-a,q-b)\) both obey the product guard, adding and subtracting the two congruences modulo \(3^j\) yield \(ab=0\) and \(qa+pb=0\) there, since 2 is invertible. As \(p,q\) are units, \(a^2=b^2=0\bmod 3^j\). Both offsets must therefore be multiples of \(3^{\lceil j/2\rceil}\). This explains the stride used for the ternary part in this construction.

## Grouping by the linear change in the product

In (2) one can replace \(512K\) by \(1152 K^{3/4}\). Start with the larger rectangle having \(b_x=p/(16K^{1/4})\), \(b_y=q/(16K^{1/4})\). For \((a,b)\) in this rectangle let \(L(a,b)=qS_xa+pS_yb\). In addition to \(L(a,b)\bmod M\), group by \(\lfloor L(a,b)/\Delta\rfloor\), where \(\Delta=N/(16\sqrt K)\). The values of \(L\) lie between zero and \(N/(8K^{1/4})\), so the number of real bins is at most \(1+2K^{1/4}\le3K^{1/4}\). A single resulting group has
\[
        |U|\ \ge\ \frac{(1+\lfloor b_x/S_x\rfloor)(1+\lfloor b_y/S_y\rfloor)}
                           {T(1+2K^{1/4})}
               \ \ge\ \frac{N}{768\,S_x S_y T K^{3/4}} .              \tag{5}
\]
For any two of its sites, the physical product at the translated point differs from \(N\) by the sum of \(L(z)-L(u)\), of magnitude at most \(\Delta\), and a cross term of magnitude at most \(b_x b_y=N/(256\sqrt K)\). The relative error is at most \(17/(256\sqrt K)\). Both operands remain at least \(15/16\) of their original values. The same \(45/64\) weight comparison and projector proof apply. Since \(768\cdot64/45<1152\), (5) gives the claimed constant.

For a hard cutoff, intersect the new \(b_x,b_y\) with \((p-A_x)/2,(q-A_y)/2\), respectively, and retain the first bound in (5). If \(p\ge2A_x,\ q\ge2A_y\), the full tangential widths are available. All preceding residue-mask and nonnegative-mark statements carry through. For example, for a square-root modulus and \(d,s,D+1=N^{o(1)}\) with subpower additional mask losses, the unrestricted true fraction at \(K=N^{\kappa+o(1)}\) is at most \(N^{-1/4+3\kappa/4+o(1)}\); this gives power decay for every \(0\le\kappa<1/3\).

### Counting true points within a single residue pair

Every translated set stays in the same residue pair \(R=(p\bmod S_x,q\bmod S_y)\) as its true center. In each pointwise inequality one may therefore use \(Z_R\), the total energy of that residue pair with the same hard cutoff if applicable. In the square-root-modulus setting both strides are multiples of \(S_0\). Every first operand of a true pair in \(R\) is a divisor of \(N\) in the single class \(p\bmod S_0\). With \(L=\operatorname{bitlen}(N)\), the number of such divisors of **all** sizes is
\[
               R_{\max}=O\!\left(L^2(1+N^{1/4}/S_0)\right)=O(L^2).
\]
Indeed \(S_0\mid M,\ (S_0,N)=1\). In each exact-length band the consecutive-interval divisor listing proof uses \(O(1+N^{1/4}/S_0)\) progression blocks. A block has at most eight subintervals, each listing roots of a nonzero polynomial of degree less than \(4L\), or testing a constant number of sites. There are \(O(L)\) bands and each divisor gives just one ordered pair with that first operand. This count also covers even \(N\). [Listing the marked divisors of a retained product](sharp-divisor-heat-sums-in-supplied-operand-residues.md#listing-the-marked-divisors-of-a-retained-product)

Sum first within \(R\), using the pointwise bound times \(R_{\max} Z_R\), and then use \(\sum_R Z_R=Z\). In (4) and its tangential improvement \(\tau(N)\) can consequently be replaced by \(\min(\tau(N),R_{\max})\). The same multiplicity bound holds for every buffered subset on hard support. This uses a cardinality estimate for each potential class and requires no enumeration of the classes.

### Size of a noncollinear set with all signed differences

Suppose a finite set \(V\) of physical integer offsets lies in one pair of residues modulo \(S_x,S_y\), with \(M\mid S_x S_y\). Assume that for every \(z,u\in V\), the positive pair \((p,q)+(z-u)\) obeys the product guard and has \(w(xy)\ge3/4\). Both orientations of every difference thus satisfy the assumptions. If \(V\) is noncollinear, then
\[
                 |V|\ \le\ 2+O\!\left(\frac{N}
                                      {K^{3/4}S_x S_y T}\right).       \tag{6}
\]
To see the real constraint, \(w(n)\ge3/4\) implies \(|2^{1-n/N}-1|\le\sqrt{\log(4/3)/K}\), which is bounded away from one uniformly for \(K\ge1\). Taking logarithms gives \(|n/N-1|\le t=C/\sqrt K\) for an absolute \(C\). For a difference \((p\xi,q\zeta)\), the two orientations have relative residuals \(\pm(\xi+\zeta)+\xi\zeta\), giving \(|\xi+\zeta|\le t,\ |\xi\zeta|\le t\). Thus \(|\xi|^2\le t+t|\xi|\), so \(|\xi|\le t+\sqrt t=O(\sqrt t)\) because \(t\le C\). Relative to any one fixed site, the full set lies in the parallelogram \(|\xi|\le C'\sqrt t,\ |\xi+\zeta|\le t\), of physical area \(O(Nt^{3/2})\).

All differences belong to the lattice of \((S_x a,S_y b)\) with \(q S_x a+p S_y b=0\bmod M\), since the quadratic cross term vanishes modulo \(M\). This lattice has determinant exactly \(S_xS_y T\). Here \((N,M)=1\) makes both \(p,q\) units, hence the image of the linear form has order \(M/\gcd(M,qS_x,pS_y)=T\). Triangulate the convex hull with all sites as vertices, allowing boundary subdivisions. At least \(|V|-2\) nondegenerate triangles occur, each of area at least half the lattice determinant. Comparison with the parallelogram proves (6). For a pure ternary modulus the preceding two-sign argument already forces the required square-root coordinate strides without assuming them separately. The bound concerns a noncollinear set all of whose pivot-relative differences retain a fixed positive fraction of the peak. Collinear sets, or constructions with some low-weight differences, can have different bounds.
