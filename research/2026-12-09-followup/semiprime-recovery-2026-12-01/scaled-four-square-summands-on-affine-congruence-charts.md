# Scaled four-square summands on affine congruence charts

Let \(G\) be a positive-definite integral Gram matrix of rank \(r\), \(N\ge0\) a binary integer, and \(B=2^b\), \(b\ge0\). The desired shell is
\[
 \mathcal S_B=\{(z,x)\in\mathbb Z^r\times\mathbb Z^4:
                    z^TGz+B\|x\|^2=N\}.                       \tag{1}
\]
Replacing four unit squares by \(B\) times four squares requires the actual congruence \(N-z^TGz\equiv0\pmod B\). This note acquires (1) when that congruence has an explicit small affine cover. It does not infer a source from local solvability.

The dependency is [flatness and exact uniform shells with four free squares](flatness-and-uniform-shells-with-four-free-squares.md), frozen at 16782 bytes /159 lines / SHA256 5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa. Its geometric tree and exact random-bit primitives are used unchanged; the adjustment to its Jacobi coin is proved here.

## 1. Fixed-divisor transfer

Suppose the prefix domain is a written disjoint union of \(C\) injective affine lattices \(z=a_i+A_i u\), \(u\in\mathbb Z^{s_i}\), \(s_i\le r\). On every chart require
\[
                   B\mid m_i(u)=N-(a_i+A_i u)^TG(a_i+A_i u)
                         \quad\hbox{for all }u\in\mathbb Z^{s_i}.       \tag{2}
\]
This condition is decidable in polynomial bit work: expand the integer-valued quadratic in \(1,u_j,\binom{u_j}{2},u_j u_k\), and test divisibility of all its Mahler coefficients by \(B\). These coefficients are its value, first differences, full second differences, and mixed differences at zero. Necessity follows by taking differences of integer values, and sufficiency from the expansion. No factorization or residue enumeration is involved. Disjointness of supplied affine lattices is likewise decidable by integer linear algebra. Coverage of the desired domain is a separate promise unless obtained by one of the constructions below.

Run the dependency's disjoint flatness tree separately on these charts. Further affine restriction preserves (2). At a positive-dimensional thick leaf, let \(a_2\) be the minimum 2-adic valuation of the residual's Mahler coefficients. Then \(a_2\ge b\). In the dependency's notation let \(R^2\) be the continuous maximum residual and put \(W=R^2/2^{a_2}\). Its mod-4 counting lemma proves \(W\ge1\) and supplies a positive fraction of points with
\[
                  m\ge R^2/(2s),\qquad v_2(m)=a_2.             \tag{3}
\]
For a positive integer residual write \(m=2^v o\), \(o\) odd. Since \(v\ge b\), Jacobi gives
\[
 r_4(m/B)=8c_{v-b}\sigma(o),\qquad
 c_j=\begin{cases}1&j=0,\\3&j>0.\end{cases}                    \tag{4}
\]
Choose \(j\) uniformly from \(0,\ldots,L-1\), \(L=\lceil\log_2(N+1)\rceil+1\), and \(D\) uniformly in \([2^j,2^{j+1})\). Require \(D\mid o\), then accept with probability
\[
                 \frac{c_{v-b}o}{3W}\frac{2^j}{D}.             \tag{5}
\]
Here \(o\le W\), so this is a valid rational coin. Its mean is exactly \(r_4(m/B)/(24LW)\). For \(m=0\), use \(1/(24LW)\). Point leaves use \(W=o\) for positive residual and \(W=1\) for zero, as in the dependency.

Choose all leaves jointly with rational weights \(W\widehat E\), use the \(E/\widehat E\) coin and exactly one expanded-ball proposal, and then (5). On acceptance complete with a uniform four-square representation of the integer \(m/B\). Every full point of the chart-restricted shell has the same probability in one attempt. The acceptance lower bound \(1/(384L\max(1,r))\) survives: (3) still gives \(o\ge W/(2s)\), and every \(c_{v-b}\ge1\). Empty charts are discarded; if all charts disappear the restricted shell is empty.

Let \(H'\) include the encoding and ordinary coefficient heights of \(G\) and the full written chart family. Then \(C\) disjoint charts give an exact uniform sampler, or an emptiness decision, in expected
\[
               C^{O(1)}(r+1)^{O(r)}\operatorname{poly}(H',L,b) \tag{6}
\]
bit work, including exact chart selection and completion. The numerical value \(B\) does not enter this invoice. All output coordinates and the written chart family are charged. In particular, if (2) already holds on the entire prefix lattice, \(C=1\).

## 2. Scalar quadratic congruences, including singular roots

Suppose a written affine integer form \(\ell(z)\) and an integer polynomial \(f(T)=aT^2+cT+d\) satisfy the coefficient identity
\[
                     N-z^TGz\equiv f(\ell(z))\pmod{2^b}.       \tag{7}
\]
The identity is verified by expansion and modular coefficient tests. All scalar roots of \(f\) modulo \(2^b\) are a disjoint union of at most four residue classes, whose moduli may be smaller than \(2^b\). The classes and their preimages under \(\ell\) are acquired in polynomial bit work in \(b\) and the written heights.

Here is a complete root procedure. For \(b=0\), every integer is a root. Otherwise remove the common 2-adic content of the three coefficients, reducing the modulus accordingly; if all coefficients vanish modulo \(2^b\), again every integer is a root. At the reduced modulus \(2^e\), at least one coefficient is odd.

If \(c\) is odd, the derivative \(2aT+c\) is odd. Test both residues modulo 2, then lift each surviving residue uniquely one bit at a time: of \(t\) and \(t+2^j\), precisely one is a root modulo \(2^{j+1}\). This gives at most two classes modulo \(2^e\). If \(c\) is even and \(a\) is even, the constant is odd and there are no roots. In the remaining case \(a\) is odd and \(c\) even, use the invertible affine change
\[
 (aT+c/2)^2\equiv (c/2)^2-ad\pmod{2^e}.                        \tag{8}
\]
It remains to solve \(Y^2\equiv n\pmod{2^e}\).

If \(n\equiv0\pmod{2^e}\), all roots are exactly \(Y\equiv0\pmod{2^{\lceil e/2\rceil}}\), one residue class. Otherwise let \(v_2(n)=h<e\). Odd \(h\) gives no roots. If \(h=2t\), every root has exact valuation \(t\), and writing \(Y=2^t U\) reduces to
\[
 U^2\equiv n/2^{2t}\pmod{2^{e-2t}},\qquad U\ \hbox{odd}.        \tag{9}
\]
There are at most four odd roots modulo the reduced modulus: for exponent 1 or 2, inspect its at most four residues; at exponent at least 3 there are no roots unless the odd right side is 1 modulo 8, in which case there are four roots. Bit lifting acquires them while retaining at most four candidates at every level. Each resulting root \(U=u_0\pmod{2^{e-2t}}\) describes exactly the class
\[
                         Y\equiv2^t u_0\pmod{2^{e-t}}.         \tag{10}
\]
The classes are distinct; their free high bits account for all singular roots. The familiar four-root count can also be checked directly: if odd \(U,V\) have equal squares modulo \(2^k\), the even factors \(U-V,U+V\) have gcd of 2-adic valuation one, forcing \(V\equiv\pm U\pmod{2^{k-1}}\).

Undo the affine change in (8), whose coefficient is odd. Preimages of the resulting classes under \(\ell\) are linear congruence systems. Smith/Hermite form gives each preimage as an affine lattice or proves it empty; no primitivity assumption on \(\ell\) is needed. Distinct scalar classes have disjoint preimages. Equation (7) proves coverage of exactly the valid congruence prefixes, so Section 1 samples the whole shell (1), not just a promised subset. This includes scalar-square congruences and uses at most four charts.

There is another inexpensive singular case. If a verified identity gives
\[
                  N-z^TGz\equiv\ell_1(z)\ell_2(z)\pmod{2^b},
\]
partition the zero-product solutions by \(j=v_2(\ell_1(z))<b\), or by \(j=b\) meaning divisibility by \(2^b\). For \(j<b\), impose
\[
 \ell_1(z)\equiv2^j\pmod{2^{j+1}},\qquad
 \ell_2(z)\equiv0\pmod{2^{b-j}}.
\]
For \(j=b\), impose only \(\ell_1(z)\equiv0\pmod{2^b}\). These are \(b+1\) disjoint affine congruence systems. Each is acquired by integer linear algebra, giving another complete source with no numerical-\(B\) enumeration.

## 3. Large scaling and the remaining general congruence

For the quarter-scale choice \(r=O(Q_N/\log\log(N+3))\), where \(Q_N=(\log(N+3))^{1/4}(\log\log(N+3))^{3/4}\), one has \((r+1)^{O(r)}=\exp(O(Q_N))\). Thus the constructions above fit that budget when \(b\), all written heights, and the chart count are polynomial in \(\log(N+3)\). They supply exact shell samples; they give no useful factor or isometry success rate.

If \(B>N\), every feasible residual on a chart satisfying (2) is zero. Hence the acquired sample has \(x=0\) and is an exact sample from the chart's original lattice shell. This does not silently solve arbitrary hidden shell acquisition. Such a chart of rank \(s\) contains at most \(2^s\) feasible points: two distinct points with the same parameter parity would have an integer midpoint in the chart, with strictly smaller squared norm by positive definiteness. Its residual would lie in \((0,N]\), contradicting (2). In particular a \(C\)-chart description with \(B>N\) certifies at most \(C2^r\) shell points. The tree cannot stop at a thick leaf in this case, since (3) would give a positive residual; it acquires these points through its finite thin branches. This is a verified special representation of a sparse shell, not an arbitrary-shell premise.

For a general quadratic residue condition, a smooth 2-adic root branch need not be an affine lattice. The short-cover hypothesis can genuinely fail for this particular method, even in rank two. Let \(B=2^b\), \(b\ge8\), and require \(x^2+y^2\equiv1\pmod B\). If an entire affine lattice coset lies in this congruence, every difference \(h=(h_1,h_2)\) in its lattice satisfies \(2(h_1^2+h_2^2)\equiv0\pmod B\), by evaluating at a point and its translates by \(\pm h\). If \(t=\min(v_2(h_1),v_2(h_2))\), then \(v_2(h_1^2+h_2^2)\le2t+1\). Thus every difference is divisible coordinatewise by
\[
                  S=2^{\lceil(b-2)/2\rceil}.                   \tag{11}
\]
Each such coset has only one coordinate residue modulo \(S\).

There are at least \(S/4\) distinct residues modulo \(S\) among actual solutions in \([0,B)^2\). To see this, take the even integers \(u\) in \([0,S/2)\) and define, modulo \(B\),
\[
 x=(1-u^2)(1+u^2)^{-1},\qquad y=2u(1+u^2)^{-1}.
\]
The denominators are odd, the square sum is 1, and
\[
 y(u)-y(v)=\frac{2(u-v)(1-uv)}{(1+u^2)(1+v^2)}
\]
has valuation \(1+v_2(u-v)\), so these \(y\)-residues are distinct modulo \(S\). Taking \(N=2B^2+1\) makes all their canonical representatives feasible prefixes. Any cover by affine cosets on which the congruence holds identically therefore needs at least \(S/4=2^{\Omega(b)}\) members.

This last calculation is only an inventory bound for an identically valid affine-coset cover. It is not a sampling lower bound and does not exclude nonlinear parameterizations or other joint operations. What remains unacquired by the present transfer is an affordable normalized intersection of a general nonlinear 2-adic root graph with the actual real ellipsoid. Merely sampling a local residue root, or certifying its existence, does not perform that intersection.

ROOT posed the scaled-summand test. The convex-integer reviewer supplied the fixed-divisor transfer, singular root charts and the restricted affine-cover audit. The frozen unscaled source is unchanged. No arithmetic target or experiment was run.
