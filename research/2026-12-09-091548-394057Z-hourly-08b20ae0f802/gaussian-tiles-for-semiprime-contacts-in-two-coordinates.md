# Gaussian integer tiles for semiprime contacts in two coordinates

Let \(n=pq\) for distinct odd primes, \(p<q\le Rp\), with \(R\ge1\) a supplied rational bound. Put \(\mathcal O=\mathbb Z[i]\) and \(\mathrm N(z)=z\bar z\). There are two deterministic local searches, with different inputs and physical addresses.

* Given \(s^2\equiv-1\pmod n\) and any integer \(A\), list every pair \((x,y)\) in the disk \(x^2+y^2\le V^2\) for which \(\gcd(n,A+x+s y)>1\), where \(V=\lfloor n^{1/8}/(32R^{1/4})\rfloor\).
* Given any Gaussian integer \(a\), list every pair in that disk for which \(\gcd(n,\mathrm N(a+x+i y))>1\), now with \(V=\lfloor n^{1/16}/(32R^{1/8})\rfloor\). This requires no modular square root.

Both algorithms cost polynomial time in the input bit length \(L\), including verification of the list. Integer disk centers can be absorbed into the translate. For \(V\ge1\), a rectangle of \(X\) by \(Y\) consecutive indices costs \(O((1+X/V)(1+Y/V)\operatorname{poly}(L))\) by tiling. For example use at most \(\max(1,\lfloor V/2\rfloor)\) consecutive indices per side of a tile and recenter it at an integer index. At \(V=0\) use singleton tests. The first search handles two varying coordinates even for a large residue \(s\). For fixed \(R\), its disk can contain order \(n^{1/4}\) distinct addresses. The proof specializes the ideal form of the univariate small-root method and gives explicit constants and root listing in this field. [Cohn and Heninger, *Ideal forms of Coppersmith's theorem*](https://arxiv.org/abs/1008.1284)

## One polynomial over the Gaussian integers

Take \(R\leftarrow\min(R,n)\), \(\ell=\lceil\log_2(n+1)\rceil\), \(t=\ell+2\). In either search let \(f(Z)=Z+a\) for a specified \(a\in\mathcal O\). Given a nonzero Gaussian modulus \(\nu\) and \(d>t\), form the rows
\[
 \nu^{t-j} f^j\quad (0\le j<t),\qquad
 Z^j f^t\quad(0\le j<d-t).
\]
For \(V\ge1\) substitute \(VZ\) for \(Z\). Embed each coefficient as its real and imaginary integers, and take as lattice rows both each resulting vector and its multiple by \(i\). The basis has real rank \(2d\). Increasing complex degrees give triangular diagonal blocks. Multiplication by a Gaussian integer \(b\) on \(\mathbb Z^2\) has determinant \(\mathrm N(b)\), so the real covolume is
\[
       \mathrm N(\nu)^{t(t+1)/2} V^{d(d-1)} .
\]
LLL gives a nonzero Gaussian polynomial \(G(VZ)\) in the lattice, and unscaling gives \(G\in\mathcal O[Z]\). For \(|z|\le V\), Cauchy–Schwarz for its \(d\) complex coefficients gives
\[
 |G(z)|\le\sqrt d\,2^{(2d-1)/4}
                 \mathrm N(\nu)^{t(t+1)/(4d)} V^{(d-1)/2}.              \tag{1}
\]
Indeed, the Euclidean norm of the \(2d\) integer entries is exactly the Hermitian coefficient norm, and the vector of powers of \(z/V\) has norm at most \(\sqrt d\). If a Gaussian prime \(\pi\) divides both \(\nu\) and \(f(z)\), every unscaled row at \(z\) belongs to \((\pi^t)\). An upper bound in (1) strictly below \(|\pi|^t\) therefore implies \(G(z)=0\).

To find all Gaussian integer zeros, factor the nonzero polynomial \(G(Z)\bar G(Z)\) over \(\mathbb Q\), with conjugation applied to coefficients only. Its coefficients are rational integers. A Gaussian integer root \(b+i c\) is either a rational integer or has rational minimal polynomial \(Z^2-2bZ+b^2+c^2\). Examine the linear and quadratic factors, recover both possible signs of \(c\) by exact square tests, then verify the disk, \(G(z)=0\), and the original gcd. Output each pair once. This argument uses a univariate polynomial over a field; a common curve of zeros of two rational bivariate polynomials creates no root-listing assumption. Degrees, coefficient bit lengths, lattice reduction, rational factorization, and all of these exact tests have polynomial bit complexity in the two applications below.

## A supplied slope of square \(-1\)

Check the congruence for \(s\). The evaluation map \(\phi:\mathcal O\to\mathbb Z/n\), \(b+i c\mapsto b+sc\), is a surjective ring map. Its kernel is \((n,i-s)\): subtract \(c(i-s)\) from \(b+i c\) to get the integer \(b+sc\). Gaussian Euclidean division computes a generator \(\nu=\gcd_{\mathcal O}(n,i-s)\). The kernel has additive index \(n\), hence \(\mathrm N(\nu)=n\). Likewise reduction to either \(\mathbb F_r\), \(r=p,q\), has prime kernel \((\pi_r)\) with \(\mathrm N(\pi_r)=r\), and \(\pi_r\mid\nu\). In particular \(\pi_r\mid A+x+i y\) precisely when \(r\mid A+x+s y\). Only \(\nu\) is needed in constructing the lattice. Different points of the disk have different residues modulo \(n\) under \(\phi\), since any nonzero kernel vector has absolute value at least \(\sqrt n>2V\).

Use \(a=A,\ d=2t\). A contact supplies \(|\pi_r|^t=r^{t/2}\ge(n/R)^{t/4}\). The ratio of (1) to the latter lower bound is at most
\[
  \sqrt{2t}\,2^{(4t-1)/4}\,32^{-t+1/2}\, n^{1/16}R^{1/8}<1 .
\]
Here \(R\le n<2^{t-2}\) and \(\sqrt{2t}\le 2^{t/2}\) for \(t\ge2\). This proves the first list, including both prime components. Checking \(s\) and computing its kernel use only the written residue. Acquiring such a residue for an arbitrary input is a separate operation.

## A norm address without choosing a slope

Now take \(\nu=n\), of Gaussian norm \(n^2\). If an odd prime \(r\mid n\) divides \(\mathrm N(f(z))\), at least one Gaussian prime \(\pi\) above \(r\) divides \(f(z)\). Indeed a Gaussian prime above \(r\) dividing \(f(z)\bar f(z)\) divides one factor, and conjugation handles the second possibility. For such a prime \(\pi\mid n\) one has \(\mathrm N(\pi)\ge r\): the finite field \(\mathcal O/(\pi)\) has characteristic \(r\). This includes the primes \(r\equiv3\pmod4\) which stay prime in \(\mathcal O\).

Take \(d=4t\), so (1) now has the factor \(n^{(t+1)/8} V^{2t-1/2}\). Divide by \(|\pi|^t\ge (n/R)^{t/4}\) and use the second stated radius. The ratio is at most
\[
  \sqrt{4t}\,2^{(8t-1)/4}\,32^{-2t+1/2}\, n^{3/32}R^{1/16}<1,
\]
using \(n<2^{t-2}\), \(R\le n\), and \(\sqrt{4t}\le 2^t\). Thus the second list is acquired directly. The test returns contacts at either conjugate prime. For a general proposed linear slope \(s\), \(r\mid A+x+s y\) implies \(\mathrm N(A+x+i y)\equiv(1+s^2)y^2\pmod r\); this identifies precisely why a norm test does not supply the original linear addresses for every slope.

If one verified square root \(s\) is available and \(a=b+i c\), the norm factors modulo \(n\) as
\[
    \mathrm N(a+x+i y)\equiv
       (b+sc+x+s y)(b-sc+x-s y)\pmod n .
\]
Taking the union of the two supplied-slope lists, followed by verification and deduplication, therefore gives the norm list at the larger first radius. A representation \(n\mid b_0^2+c_0^2\), \(\gcd(c_0,n)=1\), suffices to construct \(s=b_0/c_0\bmod n\).

For either physical address, reduce to the representative \(u\in[0,n)\) and discard \(u=0\). Every remaining contact yields the factor \(\gcd(u,n)\); with the resulting split, digit carries test whether \(n\nmid\binom{2u}{u}\binom{2(n-u)}{n-u}\). Conversely every reflected failure is a contact, as the lowest digits of \(u,n-u\) are nonzero opposites at any prime of \(n\) coprime to \(u\). Thus the list gives an exact failure count and a uniform draw from nonempty failures in the disk, counting coordinate labels when physical addresses repeat. One can count on disjoint rectangular tiles and unrank across them. These local algorithms require no lower bound on the number of failures inside a queried box. Finding an inhabited box at the stated radii remains a distinct task. [Reflected binomial product failure criterion](factoring-from-failures-of-a-reflected-binomial-product.md)
