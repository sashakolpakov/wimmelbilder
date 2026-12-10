# Tangent-frame direction banks for exact global-square searches

The known trivial-factor fibers supply explicit integer frames adapted to their norm map. Small grids in these frames give a paid, state-independent enlargement of the certified line search. The construction does not prove that a certified line contains a proper-factor state. Its purpose is to replace an arbitrary coefficient grid by structured directions without assuming short coordinates for an unknown divisor presentation.

We use the state spaces, complete selectors and exact transition law of [reversible global-square updates](reversible-global-square-line-updates-and-divisor-fibers.md). ROOT proposed the structured-family test; the tangent formulas, saturation and cost were checked with the parameter-height auditor. The integer-kernel and Smith-form interface is the one already used in the [blocked affine sections](blocked-radix-affine-sections-for-consecutive-norm-fields.md). No experiments are performed.

## 1. Known anchors and direction coordinates

Keep \(N,s,b=s(s+1),C=2s+1,t_0=-b,c=-C^2/4,d=2k\), the binary orientation \(h\), and the \(q=1\) equal-size canonical divisor fibers of the linked source. No extra local class truncates those fibers. Let \(T\) be the two trivial fibers, with endpoints \((1,N)\) or \((N,1)\). Their common free-coordinate bound is \(M_0\). In the variable-critical version,
\[
 |T|=2(2M_0+1)^{d-2};
\]
in the signed-critical-unit version it is \(2(2M_0+1)^{d-3}\). Every anchor in \(T\), including its actual oriented factor
\[
 G(X)=A(P(X))+XB(P(X)),\quad P(X)=X^2-CX,
 \quad F=A^2+CAB-YB^2,                                      \tag{1}
\]
is constructed without factoring \(N\). A uniform anchor is also acquired directly by choosing its trivial endpoint pair and free coordinates uniformly.

For the variable-critical search the allowed direction lattice is
\[
 \mathcal L_0=2(Y+b)\mathbb Z[Y]_{\le d-2},\qquad r=d-1.     \tag{2}
\]
For the fixed critical unit it is
\[
 \mathcal L_1=2(Y+b)(4Y+C^2)\mathbb Z[Y]_{\le d-3},
                                      \qquad r=d-2.         \tag{3}
\]
Use the displayed quotient coefficients to identify either lattice with \(\mathbb Z^r\). All frames below are expressed in these coordinates. The common field-height bound must still contain every canonical divisor fiber; changing the direction frame does not change that state space.

## 2. A codimension-one tangent lattice

At a known anchor (1), put
\[
                 L_1=2A+CB,\qquad L_2=CA-2YB.                \tag{4}
\]
Perturb the factor within its fixed endpoint fiber by
\(\delta G=2(P+b)(U(P)+XV(P))\), where \(\deg U,\deg V\le k-2\). Differentiating the norm gives
\[
                 \delta F=2(Y+b)(L_1U+L_2V).                \tag{5}
\]
Thus the \(d-2\) vectors \(L_1Y^i,L_2Y^i\), \(0\le i\le k-2\), are written integral tangent directions in the coordinate lattice of (2).

They are independent. The polynomial \(F\) is irreducible and squarefree. A common root of \(L_1,L_2\) away from \(c\) would force \(A=B=0\), since the determinant of their defining matrix is \(-(C^2+4Y)\); this would give a repeated root of \(F\). At \(c\), \(L_1(c)^2=4F(c)\ne0\). Therefore \(\gcd(L_1,L_2)=1\). Both polynomials have degree \(k\): their leading coefficients are \(2\) and \(C-2[Y^{k-1}]B\), respectively, the latter being nonzero because it is odd. A relation \(L_1U+L_2V=0\) forces \(L_1\mid V\); the degree bound forces \(U=V=0\).

For the fixed signed critical unit, the allowed factor perturbations instead have the form
\[
 \delta G=2(P+b)(2X-C)(U(P)+XV(P)),\quad
                      \deg U\le k-2,\quad\deg V\le k-3.
\]
Their norm derivative is exactly
\[
             \delta F=2(Y+b)(4Y+C^2)(AV-BU).                  \tag{6}
\]
For example, reducing the factor perturbation in the basis \(1,X\) gives
\(\delta A=2(Y+b)(-CU+2YV)\) and
\(\delta B=2(Y+b)(2U+CV)\), which prove (6). Here \(\gcd(A,B)=1\), again because a common root would make \(F\) have a repeated root. Therefore \(AV-BU=0\) implies \(A\mid U\), and the degree bound forces both variables to vanish. These are \(d-3=r-1\) independent integral vectors in (3). Equivalently, the differential of the norm is injective on these factor perturbations: \(G\) and its reflection are coprime, and \(\deg\delta G<d\).

## 3. Two explicit full frames

In either case the tangent vectors have rank \(r-1\). Two different completions are useful, and both are paid.

First retain the RAW tangent vectors. Rational row reduction finds a coordinate unit vector outside their span. Adjoining that vector gives an invertible integral \(r\)-column matrix \(E_G\). It is a full rational frame; it need not generate all of \(\mathbb Z^r\). This causes no problem for a line update, which uses its actual integer direction and retains the full coset for that direction.

Alternatively compute the saturation
\[
 \mathcal K_G=\operatorname{span}_{\mathbb Q}
          \{\text{tangent vectors}\}\cap\mathbb Z^r .          \tag{7}
\]
It is a primitive rank-\(r-1\) sublattice. Smith form supplies an integral basis of (7) and completes it to a unimodular basis \(E_G^{\rm sat}\) of \(\mathbb Z^r\). Concretely, find a primitive integer normal row for the tangent span, then a unimodular transformation taking this row to a coordinate row. The zero-coordinate columns span (7); the remaining column is a transverse complement. This is exact polynomial-bit work. It requires no divisor of \(N\).

All entries in both frames have polynomial written length in the degree, coefficient lengths of the anchor and \(\log(C+1)\). Saturation can enlarge numerical coefficients, and the raw and saturated versions are therefore retained separately. Neither a full frame nor a valid geometric certificate implies that its line has a nonzero feasible integer parameter inside the height box.

## 4. A fixed structured direction law and complete frontier search

Choose an anchor \(G\) uniformly from \(T\), choose uniformly among the identity, raw tangent and saturated tangent frames, and choose a coefficient vector \(z\) uniformly from a fixed small cube. Including the identity retains the original direction grid. Use
\[
                         R=E_Gz                              \tag{8}
\]
as the direction coordinates in (2) or (3). For the variable-critical version use \(z_i\in[-2d,2d]\); for the fixed-critical version use \(z_i\in[-40d^2,40d^2]\). The choice of anchor and frame depends only on the public trivial-fiber law, not on the CURRENT field. Duplicated directions are harmless: retain their fixed proposal multiplicities, or deduplicate with those exact weights.

For every fixed frame the coordinate change in (8) is invertible over \(\mathbb Q\). Consequently the variable-critical certificate remains a nonzero polynomial of degree at most \(2d-1\) in \(z\); the fixed-critical Morse guard remains nonzero of degree at most \(10d^2\). The grid arguments of the base source therefore give at least one-half geometric certification for every current state, even when the selected frame was built from a different anchor. Choose once, test the exact certificate, and STAY on failure. On success use the complete signed feasible interval, the full global-square postfilter and the canonical-fiber membership test from that source. State-independent proposal weights and line-invariant certificates give exactly the same reversible uniform law. No normalization over the set of good frames is introduced.

There is no need to enumerate the whole bank merely to sample an update: draw the public anchor and compute its frame as above. When \(M_0\) is polynomial in \(L=\log N\), the full labeled bank has
\[
          |T|\exp(O(d\log d))
                 =\exp(O(d\log L+d\log d))                  \tag{9}
\]
directions, all of polynomial bit height. Thus it can also be constructed explicitly within the target budget. Pair each possible current trivial state with every anchor-frame-grid choice. The number of pairs is at most
\[
                    |T|^2\exp(O(d\log d)).                  \tag{10}
\]
For each certified line the complete-list invoice is unchanged: its integer parameter satisfies \(|j|\le2H\), the trace bound depends only on the public field height, and the newly written slope coefficients have polynomial bit length. At \(d\asymp(L/\log L)^{1/4}\), (10) times the complete line cost is \(L_N[1/4,O(1)]\) in expected bit work.

The exact output is a verified factor if any retained canonical member has a proper endpoint, or a proof that the specified structured-bank chain has no transition from any canonical trivial state to a helpful state. This is an actual enlargement of the earlier finite frontier procedure. If a crossing edge exists, write \(K\) for the common coordinate-grid cardinality. The uniform-trivial restart argument gives escape probability at least \(1/(6|T|^2K)\): one anchor-frame-grid label has probability \(1/(3|T|K)\), and its crossing line contributes at least \(1/(2|T|)\). Hence the conditional expected work is still at the target. The construction has not proved that any such edge exists.

## 5. What a covering claim would still need

An invertible public basis represents every direction over \(\mathbb Q\), and a saturated frame represents every integral coordinate vector over \(\mathbb Z\). Neither statement bounds the coordinates of a difference to an unknown proper-factor field. A proof that one useful difference is a nonzero integer multiple of a direction whose frame coordinates lie in one of the small cubes (8), with the required selector certificate, would supply the missing incidence statement. Replacing that proof by an enumeration of all coordinates up to the numerical radix is not within (9).

There is also an elementary reason not to demand that a target-size complete bank cover EVERY divisor fiber on every input. A bank with target total complete-list work can output only \(\exp(O(Q))\) distinct fields, where \(Q=L^{1/4}(\log L)^{3/4}\); each oriented field supplies one divisor label. There are squarefree odd inputs with far more labels and no small prime. For an integer \(a\), choose by Bertrand's theorem one prime in each disjoint interval \((2^{a+i},2^{a+i+1})\), \(0\le i<a\), and take their product \(N\). Then \(\log N=\Theta(a^2)\), its least prime is at least \(2^a\), and \(\tau(N)=2^a=\exp(\Theta(\sqrt L))\). This exceeds \(\exp(O(Q))\).

The count only excludes an all-divisor covering claim for a universally supplied, completely enumerable target-size bank without an earlier factor exit. It is not a lower bound for finding one factor. The sufficient target remains one useful certified connection, and that condition is open for both the raw and saturated tangent-frame banks.
