# Dyadic square roots in a reciprocal coefficient box

Let \(F\in\mathbb Z[X]\) be monic reciprocal of degree \(d=2k\ge4\), with fixed irreducible reduction \(h\) modulo two. Take the monic reciprocal zero-one lift \(H\) of \(h\) and define the integral polynomial \(F_H\) by \(F_H(Z^2)=H(Z)H(-Z)\). If \(\alpha\) is the class of \(X\) in \(K=\mathbb Q_2[X]/F\), then
\[
 \alpha\in K^{\times2}\quad\Longleftrightarrow\quad F\equiv F_H\pmod4
 \quad\text{coefficientwise}.
\]
Within this single congruence class, \(F(-1)\bmod8\) distinguishes the two reciprocal symmetries of the square root. Both tests have exact uniform samplers in the native and fixed-radix height boxes below. A sampled field can return a compatible polynomial witness at every subsequent precision. This construction was developed with ROOT and the independent quadratic auditor.

## The trace obstruction vanishes

The reduction \(h\) is separable, so \(K\) is unramified of degree \(d\) with integer ring \(\mathcal O=\mathbb Z_2[\alpha]\) and residue field \(\mathbf F_{2^d}\). If \(\beta^2=\alpha\) in \(K\), its residue is the unique square root of \(\bar\alpha\), a Frobenius conjugate of \(\bar\alpha\). Hence its monic minimal polynomial \(G\) has degree \(d\) and reduces to \(h\). The conjugate products give \(F(Z^2)=G(Z)G(-Z)\). Writing \(G=H+2D\), the cross term \(D(Z)H(-Z)+H(Z)D(-Z)\) vanishes modulo two. Thus \(F\equiv F_H\pmod4\).

Conversely, choose by simple-root Hensel lifting the root \(w\) of \(H\) with residue \(\sqrt{\bar\alpha}\). We have \(F_H(w^2)=0\). If the coefficient congruence holds, then \(F(w^2)\equiv0\pmod4\), and the uniqueness of the root of \(F\) modulo four with residue \(\bar\alpha\) gives \(w^2\equiv\alpha\pmod4\). Write \(\alpha/w^2=1+4c\). The constant coefficient of \(F\) gives \(N_{K/\mathbb Q_2}\alpha=1\). The square of the odd unit \(Nw\) is one modulo eight, hence
\[
 1\equiv N(1+4c)\equiv1+4\operatorname{Tr}_{K/\mathbb Q_2}(c)\pmod8 .
\]
Consequently \(\bar c\) has absolute trace zero. The map \(x\mapsto x^2+x\) on the residue field has kernel \(\mathbf F_2\) and image the trace-zero subspace. Each of its two solutions at \(\bar c\) lifts uniquely to a solution of \(x^2+x=c\), since the derivative is odd. This gives both dyadic square roots \(\pm\beta\) as \(w(1+2x)\). In particular precision four already decides existence at every higher precision. [Unramified dyadic square-root computation](https://flintlib.org/doc/algorithms/p-adic/unramified-extensions.html)

Reciprocity induces \(\sigma(\alpha)=\alpha^{-1}\), the unique involution of \(K\), reducing to \(\operatorname{Frob}^k\). Its sign \(\epsilon=\beta\sigma(\beta)\in\{1,-1\}\) is the same for both roots. Their minimal polynomials satisfy \(Z^dG(\epsilon/Z)=\epsilon^kG(Z)\). For \(\epsilon=1\), writing \(G(Z)=Z^k g(Z+Z^{-1})\) gives \(F(-1)=g(0)^2\) over \(\mathbb Z_2\). For \(\epsilon=-1\), evaluation at one gives \((-1)^kF(1)=G(1)^2\). Both endpoint values are odd.

To separate the two tests, write \(F(X)=X^k f(X+X^{-1})\). Its binary trace polynomial \(\bar f\) is the minimal polynomial of \(u=\bar\alpha+\bar\alpha^{-1}\), of degree \(k\) and constant coefficient one. Indeed inversion is the nontrivial Frobenius involution, and \(\bar\alpha\) is quadratic over \(\mathbf F_2(u)\). The irreducibility of \(Z^2+uZ+1\) there implies \(\operatorname{Tr}(1/u^2)=\operatorname{Tr}(1/u)=1\). Summing reciprocals of the roots of \(\bar f\) now shows that its linear coefficient is one. It follows that
\[
 (-1)^kF(1)-F(-1)=(-1)^k(f(2)-f(-2))\equiv 4\pmod8.
\]
An odd dyadic square is one modulo eight. Thus among square units the ordinary sign \(\epsilon=1\) is equivalent to \(F(-1)\equiv1\pmod8\), and the twisted sign to \(F(-1)\equiv5\pmod8\).

## Finite witnesses and compatible lifts

Fix a precision \(a\ge1\) and write \(\mathcal O_a=\mathcal O/2^a\). A monic degree-\(d\) polynomial \(G\bmod 2^a\) satisfying the product identity corresponds bijectively to a solution \(b^2=\alpha\) in \(\mathcal O_a\). Indeed \(G\bmod2=h\) by the product identity. Its root with residue \(\sqrt{\bar\alpha}\) is unique in \(\mathcal O_a\), and its square is the unique \(F\)-root with residue \(\bar\alpha\). Conversely, form the characteristic polynomial of multiplication by \(b\), equivalently the product over its \(d\) Frobenius conjugates. Their residues are distinct and give all the roots of \(G\). Signed reciprocal type \(\epsilon'\) means \(b\sigma(b)=\epsilon'\), equivalently the signed polynomial identity above with the corresponding constant coefficient \((\epsilon')^k\). The equivalence follows since \(\epsilon'/b\) has the same residue as \(\sigma(b)\).

Modulo two there is one polynomial, \(h\). For \(a\ge2\) the congruence criterion decides whether the fiber is empty. When it holds, the counts are
\[
\begin{array}{c|c|c|c}
 \text{modulus} & \text{all monic witnesses} & \text{type }\epsilon & \text{type }-\epsilon\\ \hline
 4 & 2^{2k} &2^k&2^k\\
 2^a,\ a\ge3 & 2^{2k+1} & 2^{k+1} &0 .
\end{array}
\]
For modulus four the roots are \(b=\beta(1+2z)\) with arbitrary residue \(z\in\mathbf F_{2^{2k}}\). Their relative norms are \(\epsilon(1+2(z+\sigma z))\bmod4\). The relative trace onto \(\mathbf F_{2^k}\) is surjective and has kernel of size \(2^k\), giving the two signed counts at trace zero and one. For \(a\ge3\), the valuations of \(b/\beta-1\) and \(b/\beta+1\) sum to at least \(a\) and their minimum is one, by their difference of two. Thus all solutions are the two disjoint sets \(b=\pm\beta(1+2^{a-1}z)\), with arbitrary residue \(z\). Only \(z+\sigma z=0\) preserves signed reciprocity, and modulo four the type already agrees with \(\epsilon\). These formulas give direct uniform finite-witness sampling in each nonempty column.

For compatible replies over successive precisions choose one of the two exact branches once, by a fair bit if desired. Solve the residue equations by binary linear algebra in the power basis and apply simple-root Hensel lifting to \(H(w)=0\) and \(x^2+x=c\). Computing \(w\) and \(\alpha/w^2\) with two extra binary digits suffices for division by four. Polynomial arithmetic in \(\mathcal O_a\) and a characteristic polynomial then give the root or polynomial witness with bit work polynomial in \(k,a\) and the input coefficient lengths. Reduction of that branch answers later lower precisions. At \(a\ge2\) just two finite witnesses extend to exact branches, so uniformity over all finite witnesses and uniformity over the two compatible branches have different distributions.

## Uniform field sampling on the original evaluation

At the native even square radix \(m=s^2\), \(4\mid m\), use the feasible point \(F_0\) and full integral coordinates
\[
 F=F_0+2XQ_m E,\qquad Q_m=(X-m)(mX-1),\qquad X^{2k-4}E(1/X)=E(X).
\]
Here \(F(m)=T\) and \(F\bmod2=h\). Modulo four, \(2XQ_mE\equiv2X^2E\). Thus \(F\equiv F_H\pmod4\) specifies one parity for each of the \(k-1\) free coordinates of \(E\), provided the coefficient of \(X\) agrees modulo four. Its reflected coefficient is the same and the outer two are one. Writing \(h_j=[Z^j]H\in\{0,1\}\) gives \([X]F_H=2h_2-h_1^2=2h_2-h_1\). Since \(m^2\equiv0\pmod{4m}\), compatibility on the evaluation fiber is exactly
\[
 T\equiv1+m(2h_2-h_1)\pmod{4m},
\]
which the supplied multiplier enforces on every draw. Write \(E=E_*+2D\) with these fixed parities. Varying \(D\) changes \(F(-1)\) from its value at \(D=0\) by \(-4(m+1)^2D(-1)\), which modulo eight is four times the middle coefficient of \(D\). Either sign therefore imposes just one additional residue modulo four on the middle coefficient of \(E\).

In the native height box, draw each free coordinate of \(E\) in its prescribed class in the outer interval \([-U,U]\), then reject on the actual height. The inner interval \([-V,V]\) in every coordinate guarantees acceptance. For periods at most four the relative volume is bounded below by an absolute constant under \(m\ge100k\), \(B\ge100k\max(\|F_0\|_\infty,m^2)\) and \(V\gg k\), since each side ratio is \(1-O(1/k)\). The exact law is uniform, with no rejection cost for the prescribed parities. At fixed radix four the two-ended carry table for the entire height box instead restricts each candidate coefficient to its required residue modulo four. One additional accumulator holds \(F(-1)\bmod8\), adding both reflected positions once per pair and the middle once. The table counts and samples either nonempty signed family, or certifies emptiness. Its work is polynomial in \(k\) and numerical height \(B\), polynomial in the original input length at the fixed-radix source's \(B=O(k)\). The deterministic fixed-radix construction supplies an ordinary integral witness for each sufficiently large admissible input. In the native source an ordinary integral witness survives on the multiplier's cover event at its stated witness height. [Native height brackets and witness](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#integral-coordinates-and-an-exact-height-cutoff) · [Fixed-radix source and exact carry counts](a-fixed-alphabet-source-for-reciprocal-global-square-candidates.md#exact-counting-from-the-two-ends)

Finally, the native sampler can impose the literal integer condition \(F(-1)=((m+1)t)^2\) from the endpoint construction as well. Select the specified parities on the noncentral \(E\)-coordinates before ranking the positive odd roots \(t\). The middle parity holds automatically because the chosen target \(F_H(-1)\) is an odd integer square, hence one modulo four, and the middle coefficient changes \(F(-1)\) by two modulo four. All accepted fields have ordinary dyadic orientation by the mod-eight test. At any supplied odd local primes away from \(m+1\), combine those noncentral parities with the old local classes modulo \(P\) into classes modulo \(2P\). The root class remains modulo \(2P\), and its slot count is unchanged. Enlarge the outer side to a multiple of \(2P\). The symmetry and variance proof applies with the enlarged coordinate spacing if \(V\ge4096k(2P)^2\), giving the same \(O(k^{1/4})\) expected global proposals. The field count loses at most \(\exp(O(k))\) in its lower bound through the noncentral ranks, so the fixed-evaluation upper bound \(N^{-3/2+o(1)}\) on global-square incidence still holds at the earlier height, degree and prime-product guards. At fixed radix the exact endpoint can also be imposed by keeping its signed integer sum in the carry table, with \(O(kB)\) possible values. [Exact integer endpoint sampler and incidence bound](exact-square-endpoints-in-a-reciprocal-coefficient-box.md)
