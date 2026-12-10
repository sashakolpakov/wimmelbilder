# An exact integer square at the critical value of a quadratic norm

Put \(P(X)=X^2-CX\), \(C=2s+1\), \(b=s(s+1)\), \(t_0=-b\), and \(c=C^2=4b+1\). Its critical value is \(y_*=-c/4=t_0-1/4\). If a degree-\(d\) monic integer polynomial \(F\) has the global identity \(F(P(X))=G(X)G(C-X)\), then
\[
             \mathcal H(F):=4^d F(y_*)=(2^dG(C/2))^2
\]
is an integer square. At the native radix one can sample a uniform field from the **entire coefficient-height box** subject to this integer square, its fixed binary reduction, and the original exact evaluation \(F(t_0)=N\). The sampler returns the positive integer square root with the field, and takes expected polynomial bit work. It can also keep the local factor condition at a supplied odd prime on the very same field. The construction was developed with ROOT and the independent quadratic auditor. [Consecutive-evaluation norm and ambient field law](consecutive-evaluations-in-an-exact-quadratic-norm-field.md)

## Two integral coordinate systems

Use the binary target \(f_h\) of the linked construction, its even degree \(d=2k\ge4\), and the public feasible point \(F_0\) of height \(A_0\le4b+3\). Thus every admissible monic field before the height cutoff occurs once as \(F=F_0+2(Y-t_0)E\), with \(\deg E\le R=d-2\). Given the integer height bound \(B\), set
\[
 U=\left\lfloor\frac{B+A_0}{2(b-1)}\right\rfloor,\qquad
 V=\left\lfloor\frac{B-A_0}{2(b+1)}\right\rfloor .
\]
The cube of radius \(U\) contains every height-eligible \(E\), and the cube of radius \(V\) consists of height-eligible points. Write \(q=1\) for the integer condition alone, or \(q=\ell\) for one supplied odd prime. Sufficient public size guards are
\[
 b\ge100d,\qquad U\ge100d\max(c^2,q c),\qquad \sqrt{U c^R}\ge 16q.                 \tag{1}
\]
They apply, for example, with \(q=O((\log N)^4)\) at the native radix and with a sufficiently large height of order \(d^2b^3+dq b^2\), or any larger height required for a planted witness. If \(b,d,q\) have subpower size in \(N\) under these native choices, these height increases have subpower size as well.

The coefficient of \(Y^{d-1}\) in \(f_h\) is zero. Indeed a binary root has the form \(\zeta^2+\zeta\) of full degree \(d\), whose absolute trace is zero. The two highest terms give \(H_0=\mathcal H(F_0)\equiv c^d+4([Y^{d-1}]F_0)(-c)^{d-1}\pmod8\), so \(H_0\equiv1\bmod8\) since \(c\) is an odd square. Also
\[
 |H_0|\le c^d\left(1+A_0\frac4{c-4}\right)\le7c^d .
\]
For every field in the fiber,
\[
 \mathcal H(F)=H_0-8\,\mathcal L(E),\qquad
 \mathcal L(E)=4^R E(-c/4)=\sum_{i=0}^R E_i\,4^{R-i}(-c)^i .
\]
In particular every integral square here has one positive odd root \(t\). For such a \(t\) put \(w=(H_0-t^2)/8\). The outer weights \(4^R,(-c)^R\) are coprime, so Bézout gives an integral solution of \(\mathcal L(E)=w\). All solutions differ by \((c+4Y)Z\), \(\deg Z\le R-1\), by the rational root theorem and Gauss's lemma.

Compute a particular solution \(E_{\rm can}(t)\) with small coefficients below its leading position. The real solution \(E_{\rm real}= wY^R/(-c)^R\) is rational. Divide an integral solution minus \(E_{\rm real}\) by \(c+4Y\), round the quotient coefficients to nearest integers with fixed tie breaking, and subtract the resulting integral multiple from the integral solution. The rounding errors give
\[
 |[Y^i]E_{\rm can}|\le(c+4)/2\le c\ (i<R),\qquad
 \left|[Y^R]E_{\rm can}-w/(-c)^R\right|\le2 .
\]
Bézout coefficients have \(O(R\log c)\) bits before multiplication by \(w\), and rational division and rounding have polynomial bit cost. Every field of the desired kind is now uniquely specified by its positive root \(t\) and an integer vector \(Z\), via \(E=E_{\rm can}(t)+(c+4Y)Z\).

## A uniform proposal with constant acceptance

Set \(T=\lceil4\sqrt{Uc^R}\rceil\). If \(\|E\|_\infty\le U\), then \(|\mathcal L(E)|\le Uc^R/(1-4/c)\). This bound and \(|H_0|\le7c^{R+2}\) show that \(t\le T\) under (1). For the \(R\) coordinates of \(Z\) use outer and inner radii
\[
 U_Z=\left\lfloor\frac{U+c}{c-4}\right\rfloor,\qquad
 V_Z=\left\lfloor\frac{V-c}{c+4}\right\rfloor .
\]
At an index \(i<R\) where \(|Z_i|\) is maximal, the equation \(E_i-[Y^i]E_{\rm can}=cZ_i+4Z_{i-1}\), with \(Z_{-1}=0\), proves the outer bound for every eligible solution. Conversely, if \(\|Z\|_\infty\le V_Z\), then \(|E_i|\le V\) for \(i<R\). At the remaining index,
\[
 |E_R|\le |w|/c^R+2+4V_Z .
\]
Every \(t\le\sqrt{Uc^R}\) satisfies \(|w|/c^R\le U/4\) by (1). Here \(V\ge3U/4\) and \(4V_Z+2\le U/4\), so the entire inner root range and inner cube pass the field height check.

For \(q=1\), draw \(t\) uniformly from the positive odd integers through \(T\) and each \(Z_i\) uniformly in \([-U_Z,U_Z]\). Return \(F,t\) exactly when the resulting field meets its height bound. All successful representations have the same probability. The inner root range occupies a constant fraction of the available ranks. For the cube, the definitions and \(A_0\le4b+3\) give \(U-V=O(U/b+1)\), hence \(V/U=1-O(1/d)\). Also
\[
 2U_Z+1=(2U/c)(1+O(1/d)),\qquad 2V_Z+1=(2U/c)(1+O(1/d)).
\]
Here the errors come from \(4/c\), \(c/U\), and the previous side ratio. With (1) each side ratio is bounded away from zero even for the smallest allowed degree. Raising to the \(R\)-th power therefore costs only an absolute factor. Both the cube and root ranks are sampled by binary arithmetic, including integer square roots. This proves the expected work bound independently of the numerical sizes of \(T,U_Z\).

## Retaining the condition at an odd prime

Suppose a sampler gives a uniform eligible reduction \(F_\ell\) of the exact evaluation fiber, together with a monic witness \(G_\ell\) for \(F_\ell(P(X))=G_\ell(X)G_\ell(C-X)\). Write \(a_\ell(F_\ell)\) for the number of square roots of \(\mathcal H(F_\ell)\) in the prime field. They are precisely the distinct values \(\pm2^dG_\ell(C/2)\). Accept a local draw with probability \(a_\ell(F_\ell)/2\), then choose one of the distinct roots \(t_\ell\) uniformly. This gives equal probability to every local pair \((F_\ell,t_\ell)\). In the clean-prime construction \(G_\ell\) is irreducible of degree greater than one, so \(a_\ell=2\) for every eligible field. [Local factor condition for the original input](removing-trivial-factors-from-consecutive-evaluation-norms.md)

For this pair, combine \(t_\ell\) with odd parity modulo \(2q\). Enlarge \(T\) to \(2q\lceil T/(2q)\rceil\) and take a uniform positive root rank of that class. Its number of slots is independent of the class. Invert \(F_\ell=F_0+2(Y-t_0)E_\ell\) over the prime field by polynomial division. For this \(t\), the equality of squared critical values implies
\[
                      E_\ell-E_{\rm can}(t)=(c+4Y)Z_\ell
\]
for a unique polynomial of degree at most \(R-1\), since the difference vanishes at \(y_*\bmod\ell\) and 4 is invertible. This argument permits \(\ell\mid C\) as well. Enlarge the outer coordinate interval to the integer interval starting at \(-U_Z\) of length \(q\lceil(2U_Z+1)/q\rceil\). Draw the required coordinate residues there with uniform ranks. On height failure redraw the local pair, the integer root and all the coordinates. Every admissible integer polynomial determines one set of local choices, one positive root and one integer lift vector. Their common slot counts give exact uniformity.

Guard (1) makes \(q/U_Z=O(1/d)\). Thus in every local coordinate class the inner cube again occupies an absolute positive fraction, and \(\sqrt{Uc^R}\ge16q\) gives a positive constant inner fraction in every root class. The work is polynomial in the written lengths and degree, plus a constant expected number of local sampler calls. A planted global witness automatically satisfies this integral condition. If it has an eligible reduction, its field remains in the joint support, and any verified global-factor readout from the held field is preserved.

There is also a quantitative comparison with the ambient field law. Fix one eligible reduction \(F_\ell\), or take \(q=1\) with one odd root class. Before the integral-square condition there are \(\Theta((2U/q)^{R+1})\) fields over this reduction by the inner and outer \(E\)-cube bounds. For each root class the common integer slots number \(\Theta(\sqrt{Uc^R}/q)\), and the coordinate slots number \(\Theta((2U/(cq))^R)\), with absolute constants after all dimensions by (1). The inner estimates give the matching lower counts. There are at most two root classes. The proportion already satisfying the integral-square condition is therefore
\[
                      \Theta\!\left(c^{-R/2}/\sqrt U\right)
\]
uniformly for the held local class, and also after averaging eligible reductions. In particular this proportion is \(N^{-1+o(1)}\) in the unpadded native regime \(b^k=N\exp(O(k))\) with \(k\to\infty\), \(k=o(\log N)\) and subpower \(B\). The sampler acquires this necessary condition in expected polynomial bit work. The probability of a global split under the new law is a separate question.
