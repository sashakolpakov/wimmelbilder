# Exact sampling of spinor kernels by products of squares

Let \(R=\mathbb Z/d\), with \(d>1\) odd, and let \(G\) be a nonsingular symmetric matrix of rank \(r\ge1\) over \(R\). There is an exact uniform sampler for the kernel of the unit squareclass spinor norm on \(H=\mathrm{SO}(G,R)\), in expected bit work polynomial in \(r,\log d\). It needs neither a factorization of \(d\) nor a hyperbolic plane. It also samples the fiber of any supplied representative and a uniformly random pair of matrices with equal spinor class.

The finite-group argument uses an exact uniform sampler for \(H\), obtained here from the regular orthogonal construction. Its exact correction uses the polynomial-time matrix membership test for \(H\). Both requirements will be explicit in the general construction. [Uniform special orthogonal matrices](special-orthogonal-sampling-modulo-unfactored-integers.md)

## A pointwise bound for products of uniform squares

For any finite group \(H\) let \(K=\langle x^2:x\in H\rangle\). This is normal, and \(H/K\) is abelian of exponent at most two, since in that quotient \(ab=(ab)^{-1}=ba\). Let \(\mu_k\) be the law of the product of \(k\) independent squares of uniform elements of \(H\), and \(u_K\) the uniform measure on \(K\), extended by zero to \(H\). Then
\[
                   \max_{g\in H}|\mu_k(g)-u_K(g)|\le 2^{-k},
                             \qquad k\ge1.                         \tag{1}
\]
Indeed, for an irreducible unitary representation \(\rho\) of dimension \(n_\rho\) and character \(\chi_\rho\), the matrix \(\mathbb E_x\rho(x^2)\) is scalar by conjugation invariance. Its trace is the Frobenius–Schur indicator \(\varepsilon_\rho=|H|^{-1}\sum_x\chi_\rho(x^2)\), which lies in \(\{-1,0,1\}\). One way to see the bound is to identify this trace with the difference of the invariant dimensions in the symmetric and alternating squares of \(\rho\). By Schur's lemma their sum is at most one. Thus the scalar is \(\varepsilon_\rho/n_\rho\). [Brian Conrad, *Frobenius–Schur indicator*, Definition 1.2 and Theorem 2.1](https://math.stanford.edu/~conrad/210BPage/handouts/realrep.pdf)

The irreducibles trivial on \(K\) are the one-dimensional characters with values in \(\{\pm1\}\); their scalar is one. For any other one-dimensional character it is zero by summing a nontrivial character square. For all irreducibles of dimension at least two its modulus is at most \(1/2\). The Fourier transform of \(u_K\) is projection onto the \(K\)-invariants, which is zero or the identity by normality and irreducibility. Inverting the difference of the transforms, using \(|\chi_\rho(g)|\le n_\rho\) and \(\sum_\rho n_\rho^2=|H|\), proves (1). Both distributions are supported in \(K\).

## A rare exact correction

More generally suppose \(H\) is a subgroup of \(\mathrm{GL}_r(R)\) with an exact uniform sampler, a polynomial-bit membership test and ordinary matrix arithmetic. Let \(V=d^{r^2}\), the number of ambient matrices, and put
\[
     e=\lceil\log_2 V\rceil,\qquad B=10+8e,\qquad
     \delta=2^{-B},\qquad k=B+e+2 .
\]
The parameters have polynomial bit cost, and \(k=O(r^2\log d)\). With \(h=|K|\), the error in (1) is at most \(\delta/(4V)\le\delta/(4h)\). Therefore \(\mu_k\) is strictly positive on all of \(K\), and \((1-\delta)\mu_k\le u_K\) pointwise.

Choose the exceptional branch with probability \(\delta\) using \(B\) fair bits. On the ordinary branch return the product of \(k\) independent uniform squares. On the exceptional branch enumerate the \(V\) matrices and retain the members of \(H\). Compute integers
\[
    n_0(g)=[g=1],\qquad n_{i+1}(g)=\sum_{x\in H}n_i(gx^{-2}),
    \qquad n(g)=n_k(g),\qquad M=|H|^k .
\]
The table can equivalently be filled by sending \(n_i(y)\) to entry \(yx^2\) for every pair \(x,y\in H\). Now \(\mu_k(g)=n(g)/M\). Its support is exactly \(K\) by (1), so this table determines \(h\) without a kernel membership test. Draw an element of its support with integer weight
\[
               w(g)=2^B M-(2^B-1)h\,n(g).                         \tag{2}
\]
These integers are nonnegative by pointwise domination and sum to \(hM\). An exact uniform integer below \(hM\), drawn by binary rejection, and cumulative sums implement this distribution. The unconditional output mass at \(g\in K\) is \((1-\delta)n(g)/M+\delta w(g)/(hM)=1/h\).

The exceptional path may have exponential time and space in the input length. All its counters have \(O(B+k\log V)\) bits. Even with linear scans of tables to locate entries, the exceptional path takes \(O(V^3\operatorname{poly}(r,\log d))\) expected bit work; the only unbounded loop needed on this path is exact uniform-integer rejection of mean at most two trials. Since \(\delta\le 2^{-10}V^{-8}\), its unconditional contribution is polynomial. The total expected work includes the \(k\) ordinary group draws at their stated expected cost. Expected workspace is polynomial as well, bounded by expected work in a bit model. The exhaustive branch is essential to the stated implementation's exact law. The endpoint reviewer supplied this correction to the squared-product mixing argument.

## The local spinor kernel is generated by squares

At an odd prime power \(p^j\parallel d\), define the unit spinor squareclass by reducing the isometry modulo \(p\) and taking the finite-field spinor norm. The natural map from unit squareclasses modulo \(p^j\) to those modulo \(p\) is bijective, by unit square-root lifting. In particular a reflection \(R_v(x)=x-2B(x,v)v/Q(v)\) of unit norm contributes the class of \(Q(v)\), where \(B(x,y)=x^tGy,\ Q(x)=B(x,x)\). The finite-field norm is a homomorphism by the reflection definition of the spinor norm. The product of these characters under CRT defines \(\operatorname{sn}:H\to R^\times/(R^\times)^2\). [Miranda and Morrison, Chapter I, §10](https://web.math.ucsb.edu/~drm/manuscripts/eiqf.pdf#page=37)

Over the local ring every isometry is a product of unit-norm reflections. Split off a unit orthogonal basis vector \(v\) and put \(w=gv\). Since \(Q(v-w)+Q(v+w)=4Q(v)\) is a unit, either \(R_{v-w}\) carries \(v\) to \(w\), or \(R_wR_{v+w}\) does. Undo the transporter and repeat on the unit complement. A special orthogonal element uses an even number of reflections. If its spinor class is trivial, the number of reflections of nonsquare norm is also even, hence the number of square-norm reflections is even.

Reorder the types by interchanging adjacent reflections using \(R_vR_w=R_{R_vw}R_v\). This preserves the individual norm classes and makes equal types adjacent in pairs. For any such pair \(R_wR_v\), multiply one defining vector by a unit so that \(Q(w)=Q(v)\); the ratio is a square in the local ring, and the reflection is unchanged. Choose \(S=R_{v-w}\) or \(R_{v+w}\) with unit norm as above. It takes \(v\) to \(w\) or \(-w\). Thus
\[
                 R_wR_v=(S R_v)^2,\qquad S R_v\in\mathrm{SO}.
\]
Conversely every square has trivial class. This proves the local equality, including the trivial group in rank one. For the CRT product, the subgroup generated by squares is the product of those local subgroups: a square in one component can be embedded with identities in all others. Hence \(K=\ker\operatorname{sn}\) globally. This proof uses the local prime labels only to identify the subgroup. The squared-product sampler uses its ordinary Haar calls and the exceptional count table. It does not need to construct this local decomposition of a reflection word.

If \(C\in H\) is supplied, return \(CZ\) for an independent uniform \(Z\in K\); this is uniform on the fiber of \(\operatorname{sn}(C)\). For matched pairs, return \((X,XZ)\) with \(X\) uniform on \(H\) independently of \(Z\). Every ordered pair with identical spinor class has one preimage and probability \(1/(|H|h)\).

## Prescribing a unit class using a supplied summand

Suppose the input supplies a hyperbolic plane or an ordinary three-square orthogonal summand in \(G\), with basis and unit Gram determinant. There is then an exact expected-polynomial construction \(D(t)\in H\) of class \([t]\) for every supplied unit \(t\bmod d\). Extend each indicated map by the identity on the orthogonal complement; the complement and its projection follow by inverting the supplied summand Gram matrix.

* In a hyperbolic basis \(e,f\) with \(B(e,f)=1\), multiply \(e,f\) by \(t,t^{-1}\). This is the product \(R_{e+f}R_{e+tf}\), which has spinor class \([4t]=[t]\).
* On the ordinary ternary summand identify the basis with \(i,j,k\), the pure Hamilton quaternions. Lift \(t\) to \(1\le t_0<d\) and obtain an integral quaternion \(q\) of norm \(t_0\) by the four-square algorithm. On pure vectors use \(v\mapsto qv\bar q/t\) modulo \(d\). This preserves the norm. At each odd \(p\mid d\), choose over \(\mathbb F_p\) a pure vector \(w\) of nonzero norm perpendicular to the imaginary part of \(q\). Such a vector exists because in a nondegenerate three-dimensional space a two-dimensional subspace cannot be totally isotropic. Now \(w^{-1}q\) is pure and has nonzero norm. Conjugation by a nonisotropic pure \(v\) acts on pure vectors as \(-R_v\), fixing its axis and negating its perpendicular. Thus conjugation by \(q=w(w^{-1}q)\) is a product of two reflections with norm product \(\operatorname{N}(q)\equiv t\bmod p\). Its determinant is one at every prime and hence at each full odd prime power, since an orthogonal determinant squares to one. Its global class is \([t]\). The proof's auxiliary \(w\) need not be found. [Full four-square sampling at an arbitrary positive norm](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md)

Given a target unit \(c\), the coset draw \(D(c)Z\) now applies. There is also a direct method using a single uniform element \(X\) of \(H\). It first computes some unit \(a\) representing \(\operatorname{sn}(X)\) without deciding a quadratic-residuosity predicate. To do this, use an orthogonal basis with unit diagonal entries as in the regular sampler. In each residual rank at least two, take the first basis vector \(v\) and its current image \(w\). On the components where \(Q(v+w)\) is a unit, the transporter \(R_wR_{v+w}\) contributes the norm representative \(Q(w)Q(v+w)\). On the complementary components \(Q(v-w)\) is a unit; use \(R_{v-w}R_{v'}\) with another unit basis vector \(v'\perp v\), contributing \(Q(v-w)Q(v')\). Split these two whole prime-power supports by \(\gcd(d,g^L\bmod d)\), where \(g=\gcd(d,Q(v+w))\), \(L=\operatorname{bitlen}(d)\). CRT combines the two transporters and their representatives. Undo the transporter and restrict to the complement; rank one leaves the identity. The product of the stage representatives is \(a\). This takes polynomial expected bit work, including the initial unit basis. [Reflection transport and gcd splitting](special-orthogonal-sampling-modulo-unfactored-integers.md)

Choose a uniform unit \(u\bmod d\) by ordinary gcd rejection, of mean \(d/\varphi(d)\le1+\omega(d)\), and put \(t=(a/c)u^2\). Return \(X D(t)^{-1}\), using fresh independent randomness in any construction of \(D(t)\). Conditional on the class of \(X\), the variable \(t\) is uniform on the corresponding coset of \((R^\times)^2\) divided by \(c\), independently of the particular \(X\). This follows because the squaring map on units has equal-sized fibers, so the conditional law of \(t\) is the same for every \(X\) and every representative of that class. Given the class and \(D(t)\), right multiplication by \(D(t)^{-1}\) therefore takes a uniform \(X\) in its fiber bijectively onto the requested fiber. This proves exact uniformity of the direct method.

These operations accept an actual matrix representative or, under the summand hypotheses, an ordinary unit encoding a squareclass. A prescribed CRT vector of local signs without an evaluated representative is a different input. In particular a uniformly random scalar in \(\mu_2(R)\) gives a proper factor by \(\gcd(\lambda-1,d)\) with probability \(1-2^{1-\omega(d)}\). Neither a matched pair nor a uniform sample of the spinor kernel outputs that scalar. The local reflection argument and the masking construction were developed in the frame and spinor discussion; the exact finite-group correction above is due to the endpoint reviewer.
