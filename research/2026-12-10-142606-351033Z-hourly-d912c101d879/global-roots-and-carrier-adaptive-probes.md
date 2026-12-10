# Global roots and two concrete carrier-adaptive probe tests

This audit tests two proposed uses of the acquired number-field sources in Gaussian carrier slates. Compositing a field without quadratic subfields with a known quadratic-radical tower does not supply new square roots of constants from that tower. In a held native field, selecting a unit after seeing the carrier also does not enlarge the already acquired finite unit-mark image. These are exact interface statements. They do not exclude carrier-dependent fields, genuinely nonunit square roots, or a new arithmetic probe formula involving the current carrier.

The inputs and costs come from [local characters for circuit squareclasses](local-characters-for-circuit-squareclasses.md), [the complete absolute-unit image](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md), and [growing orders for supplied principal relations](growing-orders-and-polynomial-rank-principal-relations.md). The constant-field strengthening arose in paired discussion with ROOT; the fixed-menu consequence was checked against the actual acquired unit-image contract.

## 1. Constant square roots do not appear in the compositum

Let \(K/\mathbb Q\) be a number field with no quadratic subfield. If \(L/\mathbb Q\) is a finite Galois extension with a two-group as its Galois group, then
\[
                         K\cap L=\mathbb Q.                 \tag{1}
\]
Indeed, if the intersection is nontrivial, its fixing subgroup in \(\operatorname{Gal}(L/\mathbb Q)\) is proper. A proper subgroup of a finite two-group lies in a maximal subgroup of index two. The fixed field of that maximal subgroup is a quadratic field contained in \(K\cap L\), a contradiction. Since \(L/\mathbb Q\) is Galois, (1) gives linear disjointness. This is the compositum degree formula of [Milne, Proposition 3.19 and Corollary 3.20](https://www.jmilne.org/math/CourseNotes/FT.pdf#page=40).

Suppose \(F/\mathbb Q\) is obtained by a finite tower of quadratic adjunctions. The normal closure of \(F\), and of any further quadratic extension \(F(\sqrt a)\), is a Galois two-extension: take the conjugate quadratic adjunctions at each stage. Linear disjointness therefore gives
\[
             a\in F^\times,\quad \sqrt a\in KF
                  \quad\Longrightarrow\quad \sqrt a\in F.
                                                               \tag{2}
\]
Equivalently the map \(F^\times/F^{\times2}\to(KF)^\times/(KF)^{\times2}\) is injective. No normal closure needs to be constructed for this conclusion. It is valid even if the choice of \(K\) depends on the carrier, provided the resulting \(K\) still has no quadratic subfield.

In particular take \(F=\mathbb Q(i)\). There is also a direct proof. Write a proposed square root as \(x+iy\), with \(x,y\in K\), and suppose
\[
                         (x+iy)^2=a+ib,\qquad a,b\in\mathbb Q.
\]
Then \(x^2-y^2=a\), \(2xy=b\), and
\[
                         (x^2+y^2)^2=a^2+b^2\in\mathbb Q.
\]
An element of \(K\) whose square is rational is rational, since otherwise it generates a quadratic subfield. Thus \(c=x^2+y^2\in\mathbb Q\), whence \(x^2=(c+a)/2\) and \(y^2=(c-a)/2\) are rational. The same argument gives \(x,y\in\mathbb Q\). Every square root of a Gaussian rational constant in \(K(i)\) was already in \(\mathbb Q(i)\).

This is not a statement about arbitrary elements of \(K\). The local-character contractor can find new square relations among genuinely \(K\)-valued leaves. Equation (2) only identifies what happens when all the values being tested remain in the known constant field \(F\).

## 2. The exact Cayley half and its missing marked branch

Let \(A>1\) be odd and \(n=A^2\). The Gaussian carrier source can retain a unit residue \(u\bmod n\) from which its raw torus carrier is formed. Choose its written lift \(u=x+iy\in\mathbb Z[i]\), with
\[
 D=u\bar u=x^2+y^2>0,\qquad \gcd(D,n)=1,\qquad
                        a_0=u/\bar u\bmod n.              \tag{3}
\]
The same Gaussian rational expression has the formal half
\[
                  H=\frac{u}{\sqrt D},\qquad
                  H^2=\frac{u}{\bar u},\qquad H\bar H=1.    \tag{4}
\]
Here conjugation fixes the positive real square root of \(D\).

A square root of \(u/\bar u=u^2/D\) belongs to \(\mathbb Q(i)\) if and only if \(D\) is a rational square. Indeed such a root gives \(\sqrt D\in\mathbb Q(i)\), and a positive rational number has a square root in \(\mathbb Q(i)\) only when it is a rational square. By (2), the same criterion holds in \(K(i)\). Thus adjoining the native no-quadratic field does not make the generic half in (4) available. If \(D\) is a square, its integer square root and the two Gaussian rational halves are already computed in polynomial bit work from \(x,y\).

One can instead explicitly adjoin \(\sqrt D\). That makes (4) an acquired global element in a field of degree at most four. It does not select its reduction in the original Gaussian residue ring. A conjugation-compatible reduction extending the fixed map on \(\mathbb Z[i]\) must send \(\sqrt D\) to a scalar
\[
                     r\in(\mathbb Z/n)^\times,\qquad r^2=D.
                                                               \tag{5}
\]
The scalar requirement follows because the elements fixed by Gaussian conjugation modulo odd \(n\) are exactly the scalars. Given (5), the reduction of (4) is \(u/r\), and all verification is polynomial. Without (5), the directly constructed quotient is the rank-two algebra
\[
                ((\mathbb Z/n)[i])[X]/(X^2-D),              \tag{6}
\]
with its written involution fixing \(X\); it is not a chosen scalar branch.

Keeping all branches in (6), or computing its basis, does not choose (5). If \(r\) and \(r'\) are two acquired scalar branches, their ratio is a scalar square root of one. A non-global ratio then gives a proper gcd with \(A\). This is the precise additional modular operation at this interface. There is no claim that every \(D\) in (3) has such a scalar branch, or that every acquired branch would be productive.

A related rational twist has the same normalization problem. Suppose the native involution is \(\iota\), \(\varepsilon\iota\varepsilon=1\), \(c>0\) is rational, and \(\gamma^2=c\varepsilon\) in \(K\). Then
\[
             (\gamma\iota\gamma)^2=c^2.
\]
At the complex place where \(\iota\) is conjugation, \(\gamma\iota\gamma\) is positive. Hence \(\gamma\iota\gamma=c\), and
\[
                         \gamma/\iota\gamma=\varepsilon.  \tag{7}
\]
This operation returns the original relative unit, not its half. Dividing \(\gamma\) by \(\sqrt c\) would produce a half, but a nonsquare rational \(\sqrt c\) is absent from \(K\). If \(c\) is a rational square, the operation is simply an ordinary square-root test for \(\varepsilon\), already included in the held unit saturation.

## 3. A held field supplies a fixed finite mark menu

Fix a native field and its parameter before drawing the fresh carrier. The published absolute-unit source computes, in
\[
                (4h)^{O(h)}\operatorname{poly}
                       (\log(2A)+\log(2k))                 \tag{8}
\]
work, either a factor or the entire canonical character image of \(\mathcal O_K^\times\). Its exponent divides \(4h\). After the source's gcd tests, the no-factor image is cyclic of order at most \(4h\): it injects into \(\mathbb F_p^\times\) for every \(p\mid A\). For squarefree \(A\) this character is the actual maximal-order ring reduction. For general \(A\), retain the canonical group-character contract rather than asserting a maximal-order ring map.

A root in \(K\) of an integral unit is again an integral unit, with integral inverse. Therefore arbitrary later global unit-root computations in this same field cannot produce a mark outside the acquired image. Choosing which root test to perform, which unit to select, or which unit expression to return after observing \(a_0\) does not change that set. Relative-unit marks are sharper: on the no-factor branch their complete exponent-two image consists only of the global signs.

Let a fixed, public conversion \(\Phi\) turn each eligible scalar mark into a norm-one Gaussian probe. For example choose the canonical integer lift \(r\) of a mark and use
\[
                           \Phi(r)=\frac{1+ir}{1-ir}\pmod n,
                                                               \tag{9}
\]
provided \(\gcd(1+r^2,A)=1\). A proper gcd gives a factor immediately; an everywhere nonunit denominator is excluded. This produces at most \(4h\) fixed probes. The same conclusion holds for any fixed finite list of such conversion formulas, with the corresponding list-size factor.

An adaptive choice from this precomputed menu is bounded by the event that at least one menu member succeeds. It need not be statistically independent of the carrier. Consequently the [fixed-probe bound](fixed-probes-and-factor-probability-in-common-carrier-slates.md) applies by its menu union bound. For the original common-carrier law, with \(J=m+1\), a completed slate and a menu of size \(R\) give
\[
 \Pr(\text{new useful word from some menu probe})
       \le 32R\sum_{j=1}^{J}
            \prod_{p^e\parallel A}
              \frac{\gcd(2j,p^{e-1}(p-(-1/p)))}
                   {p^{e-1}(p-(-1/p))}.                  \tag{10}
\]
The public \(j=0\) mixed-root checks are performed first, as in that source. For \(A=pq\), (10) is at most \(288RJ^3/A\). The statement also permits adaptive selection from a fixed bank of held fields; sum their menu sizes. It does not permit replacing that bank by an unbounded collection of fields selected from the current carrier.

There is one sampling guard in using (10). A completed slate for each fixed probe has carrier density at most \(8/3\) relative to the raw uniform carrier. If the probe is selected adaptively before prime acquisition, the uniform favorable-carrier argument still gives a completion lower bound: the mandatory classes are favorable with probability one half, and one of \(h,h+a\) is favorable for every selected \(h\) on that event. The capped acquisition therefore still succeeds with probability at least \(3/8\). Its returned carrier has the same density bound. Thus adaptive menu selection does not create an uncharged conditioning step.

The direct-axis law has a different carrier distribution and potentially large carrier exponents. Equation (10) is not transferred to it. There the same finite-menu observation merely leaves the published [fixed-target modular-power analysis](fixed-target-modular-power-hits-and-factor-extraction.md) applicable to the union of the written targets. No new high-yield statement follows.

## 4. What is genuinely outside these two tests

The original native marking is not a Gaussian-angle embedding. Its equation satisfies \(\mu(1+T)=T^d+A B(T)\). Every homomorphism from the original order into \((\mathbb Z/p)[i]\), for \(p\mid A\), therefore sends \(U\) to one: the target is reduced and the only root of \((U-1)^d\) is one. Involution-compatible relative units can consequently contribute scalar signs; an arbitrary nonreal carrier is not the image of \(U\) under this marking.

A new, genuinely \(K\)-valued nonunit root is not covered by the fixed unit menu. The local-character algorithm can test its exact field squareclass with its stated expected \(\exp(O(d\log d))\operatorname{poly}(S)\) invoice, where every rational coefficient denominator and numerator norm is included in the written support bound. But neither that kernel nor the Gaussian constant construction proves the existence of such a root with a useful mark.

The supplied-principal-relation algorithm has an exact additional input at this point: a full-rank binary relation matrix with verified principalizers on the named ideal support. Its growing-order square tests saturate that supplied lattice; they do not generate the missing odd ideal periods. Feeding a carrier-dependent leaf or a known square does not by itself supply a new supported principal relation of the required profile.

The remaining concrete escape is therefore a paid carrier-dependent field or nonunit family with proved useful-root incidence, or a new formula involving the carrier that is not selection from a held finite mark menu. None is acquired by the two constructions above. This conclusion is a composition audit of specified sources, not a lower bound on adaptive arithmetic algorithms.
