# Exact reversible line updates among global-square norm fields

This note supplies complete, reversible updates on a finite set of fields already having a global square. A public trivial-factor field initializes both the unrestricted and critical-unit versions. An explicit refinement gives every ordered divisor pair the same number of states, so its uniform stationary law has proper-factor mass at least one half on composite nonsquares. A useful-neighbor probability or mixing bound is still missing. The acquired transition does not yet give an all-input \(L_N[1/4,O(1)]\) factoring algorithm.

The variable-critical certificate and transition were developed with ROOT and the parameter-height auditor. The fixed-critical Morse certificate was supplied by the independent reviewer and checked jointly. The complete point contractor is the [full-sign affine selector](complete-square-parameter-searches-on-reciprocal-padding-lines.md), its [even-sign counterpart](complete-square-searches-on-norm-preserving-replacement-field-pencils.md), and the underlying [unequal-box curve listing](semiprime-recovery-2026-12-01/unequal-box-plane-curve-listing-2026-12-05.md). We verify the particular line certificates below instead of assuming that an arbitrary line inherits their hypotheses.

## 1. A finite state space with exact witnesses

Let \(N>1\) be odd, \(s\ge2\) even, \(b=s(s+1)\), \(t_0=-b\), \(C=2s+1\), and
\[
 P(X)=X^2-CX,\qquad c=t_0-\tfrac14=-C^2/4,\qquad d=2k\ge6.
\]
Fix the admissible irreducible binary target \(f_h\) of the [consecutive-evaluation construction](consecutive-evaluations-in-an-exact-quadratic-norm-field.md), and an integer coefficient bound \(H\ge1\). The main finite state space is
\[
 \Omega=\{F\in\mathbb Z[Y]: F\text{ monic of degree }d,\ F(t_0)=N,
 F\bmod2=f_h,\ \|F\|_\infty\le H,\ F(P(X))\text{ reducible over }\mathbb Q\}.       \tag{1}
\]
Every such \(F\) is irreducible. Its last predicate is equivalent to \(C^2+4\alpha\) being a square in \(\mathbb Q(\alpha)\), where \(F(\alpha)=0\). Exact rational polynomial factorization supplies the two monic degree-\(d\) factors \(G(X),G(C-X)\); it is a polynomial-bit postfilter and witness procedure. No integer factorization of a polynomial value is required. The field is counted once, independently of its trace witnesses or the two factor orientations.

One may further fix a coefficient residue class modulo \(\mu=2q\), for any written positive integer \(q\), provided it reduces to \(f_h\) modulo two. Replace all directions below by the indicated \(q\)-multiples and supply a starting state in that class. Additional fixed, polynomial-bit predicates can likewise be applied to every listed state. The main public initializer uses \(q=1\). In particular, a clean local class excluding trivial factors is not asserted to come with a known global-square starting state.

The fixed-critical version restricts (1) to
\[
                  \Omega_t=\{F\in\Omega:4^dF(c)=t^2\},\qquad
                         t\in\mathbb Z\setminus\{0\}.             \tag{2}
\]
Here only the squared value is fixed. Both parity sectors of possible global square roots must be retained by the selector.

## 2. Variable-critical directions from a small grid

Independently of the current field, choose each coefficient of a polynomial \(R\) of degree at most \(d-2\) uniformly from \([-2d,2d]\cap\mathbb Z\), and put
\[
                         B(Y)=2q(Y-t_0)R(Y).                       \tag{3}
\]
The zero direction gives a self-loop. For a nonzero direction compute the exact certificate
\[
 E(Y)=B(c)F(Y)-F(c)B(Y),\qquad
                \Gamma_F(B)=B(c)\operatorname{Disc}_Y E.          \tag{4}
\]
If it vanishes, stay at \(F\). A successful certificate gives the parameter \(j_c=-F(c)/B(c)\) at which the monic polynomial \(F+j_cB=E/B(c)\) is squarefree with a simple root at \(c\). The root moves nontrivially, since \(B(c)\ne0\). Also \(F,B\) are coprime over \(\mathbb C\): the irreducible rational polynomial \(F\) cannot share a root with a lower-degree rational \(B\). Thus \(F+jB\) is geometrically irreducible over \(\mathbb C(j)\) by the primitive linear-pencil argument. The simple-zero fiber and transitivity supply independent Kummer signs for \(4(\alpha_i-c)\), exactly as required by the full-sign selector.

The certificate is a nonzero polynomial in the \(d-1\) coefficients of \(R\), of total degree at most \(2d-1\). For a concrete rational witness, take
\[
              Q(Y)=(Y-c)\big((Y-t_0)^{d-1}+4N\big).              \tag{5}
\]
It is monic, \(Q(t_0)=N\), and squarefree. Its root \(c\) is simple because \((-1/4)^{d-1}+4N\ne0\); the other roots are distinct. Hence \(\widehat B=F-Q\) belongs to the rational direction space (3), \(\widehat B(c)=F(c)\ne0\), and the corresponding \(E=F(c)Q\) is squarefree. This proves the asserted nonvanishing without locating a good integer direction. The polynomial grid bound now gives
\[
 \Pr\{\Gamma_F(B)=0\}\le\frac{2d-1}{4d+1}<\tfrac12             \tag{6}
\]
uniformly in the state. Named-direction testing uses polynomial bit work; the entire grid has \(\exp(O(d\log d))\) points but need not be enumerated.

For every integer \(a\), the certificate is literally unchanged under \(F\mapsto F+aB\), since the two added terms in (4) cancel. Good directions are therefore line-invariant. The direction is drawn ONCE; a failed certificate gives STAY. Resampling until a certificate succeeds would introduce a potentially state-dependent normalizer and is not the transition proved here.

## 3. Fixed-critical directions and a paid even-sign certificate

For (2), put \(W(Y)=(Y-t_0)(4Y-4c)\), which has integral coefficients. Choose independently and uniformly the coefficients of \(R\), \(\deg R\le d-3\), from \([-M,M]\cap\mathbb Z\), where \(M=40d^2\), and set
\[
                     B(Y)=2qW(Y)R(Y),\qquad e=2d-2,
                     D_B(j)=\operatorname{Disc}_Y(F+jB).         \tag{7}
\]
The exact success conditions are
\[
 [Y^{d-3}]R\ne0,\quad\operatorname{Disc}_Y B\ne0,\quad
 \operatorname{Res}_Y(F,B)\ne0,\quad [j^e]D_B\ne0,\quad
                         \operatorname{Disc}_j D_B\ne0.          \tag{8}
\]
A failed condition again gives STAY. They can be tested by ordinary polynomial resultants with polynomial bit work. Their product is a polynomial of total degree at most \(10d^2\) in the coefficients of \(R\): the coefficients of \(D_B\) have degree at most \(e\), and its discriminant has degree at most \(e(2e-2)\). The remaining factors fit within the stated coarse bound.

Here is a nonvanishing proof valid for every state, not a generic-field assumption. Work over \(\mathbb C\) in the affine space of coefficients of \(R\). Outside \(Y=t_0,c\) and \(j=0\), a triple root at \(x\) of \(F+jB\) imposes three independent linear Hermite conditions on \(R\). The moving variables \(x,j\) contribute only two dimensions, so the image of this bad incidence has codimension at least one. Two distinct double roots \(x,y\) at the same parameter impose four independent conditions, with only three moving variables \(x,y,j\). Surjectivity of these Hermite evaluations holds because \(\deg R\le d-3\) permits degree at least three and \(W(x)W(y)j\ne0\). The excluded sites cannot be roots, since their values under \(F+jB\) are the fixed nonzero \(N,F(c)\); \(j=0\) is excluded by separability of \(F\).

The additional generic requirements that \(R\) have full degree, that \(B\) have simple roots, and that it be coprime to \(F\) are nonempty open conditions. Under them the rational map \(-F/B\) has degree \(d\), simple poles including infinity, and thus no ramification over infinity. Outside the bad incidences all its \(2d-2\) critical points are simple with distinct finite values. This proves that (8) defines a nonempty open set and its product polynomial is nonzero. Consequently at least half of the displayed fixed grid succeeds, uniformly in \(F\).

For a successful direction the geometrically irreducible cover \(F+jB\) has transitive root group. All its branch permutations are transpositions, and they generate that group; hence the root group is \(S_d\). At \(j=\infty\), its \(d\) branches are individually unramified. One approaches each of the \(d-1\) distinct roots of \(B\), and one escapes to infinity. For \(\delta_i=4(\alpha_i-c)\), exactly the branch approaching \(c\) has valuation \(+1\), and the escaping branch has valuation \(-1\), in local parameter \(1/j\). Every other \(\delta_i\) is a unit. Over the completed ordered-root field all units are squares, so Kummer inertia flips precisely these two signs. Its conjugates under \(S_d\) generate all even sign changes. No odd change is possible because
\[
                           \prod_i\delta_i=4^dF(c)=t^2.
\]
Thus the sign kernel is exactly the even subgroup of size \(2^{d-1}\). The two integral parity resolvents and their exponential-cost cosh/sinh construction from the linked even-sign selector apply. This argument uses neither a presumed full symmetric group nor a finite zero fiber incompatible with the fixed nonzero norm.

All conditions (8) are invariant on the same line: replacing \(F\) by \(F+aB\) translates \(D_B(j)\) to \(D_B(j+a)\), and leaves the pole, leading and common-root conditions unchanged. This is the invariance needed for the transition, not just a positive probability of finding some good direction.

## 4. Complete signed fibers and their actual cost

For either direction type, intersect the integer inequalities
\[
                    -H\le f_i+jb_i\le H\quad(0\le i<d)          \tag{9}
\]
using exact ceilings and floors with the sign of each nonzero \(b_i\). Zero coefficients impose no further restriction because the current field is feasible. This gives the FULL finite integer interval \(I(F,B)\) containing zero. Since a nonzero integral \(B\) has a coefficient of absolute value at least one, \(|j|\le2H\) on that interval. Negative parameters are retained. A symmetric truncation around the current state would generally give a different transition and is not used.

For a certified direction clear the square test by
\[
                    P_j(Z)=4^dF_j((Z-C^2)/4),\qquad F_j=F+jB.    \tag{10}
\]
This is a monic integer degree-\(d\) pencil, affine in \(j\). Its roots are \(4(\alpha_i-c)\). For every feasible \(j\), a safe coefficient and trace bound is
\[
 C_P=4^d(d+1)H(1+C^2)^d,\qquad Y_*=d(1+C_P).                   \tag{11}
\]
Indeed each coefficient of (10) is bounded by the first quantity. If its root is a square in the degree-\(d\) field, the square root is an algebraic integer; its integer trace has absolute value at most \(d\sqrt{1+C_P}\le Y_*\).

Use the full-sign curve of degree \(D=2^d\) in section 2, or both parity curves of degree \(D=2^{d-1}\) in section 3. The supplied certificates prove their absolute irreducibility and distinct signed sums. The actual \(Y^D\) monomial has coefficient one. Complete unequal-box listing in \(|j|\le2H, |Y|\le Y_*\) therefore has scale at most \(\max(2,2H)^{1/D}\). Retain projective directions with absolute third coordinate one, normalize their simultaneous sign to third coordinate \(+1\), and enforce the original signed box. Include singular parameter specializations. Deduplicate parameters, test (9) and any fixed additional state predicates, and perform the exact factorization test of \(F_j(P(X))\). Integer trace candidates alone are not declared squares.

The resulting list contains exactly the distinct states on \(\{F+jB:j\in\mathbb Z\}\) lying in the chosen state space. It is nonempty because it contains the current field. Draw one uniform integer rank in this completed list. The expected bit cost per step, including all postfilters and output, is
\[
 \max(2,2H)^{1/D}\exp(O(d))\operatorname{poly}
 \big(d,\log(H+1),\log(N+1),\log(s+2),\log(q+1)\big),          \tag{12}
\]
with the stated \(D\). This imports the cited Las Vegas point-listing and rational polynomial routines, not an oracle for useful points. The small slope grids contribute only polynomial written length. Any incidental discovered factor can be cached; to retain the exact transition law, it does not replace the unfinished redraw by a different distribution.

Writing \(L=\log N\) and \(Q=L^{1/4}(\log L)^{3/4}\), choose admissible \(k\asymp(L/\log L)^{1/4}\), for example a nearest power of three. If all displayed logarithmic heights are polynomial in \(L\), (12) is \(\exp(O(Q))\). The bound is uniform over states, so a bounded \(K\) steps cost at most \(K\) times it in expectation. The analogous bound for a stopping time follows by conditional expectation when its expected number of steps is separately supplied. No such bound is obtained here for hitting a useful factor.

## 5. Reversibility, initialization, and the factor check

Fix a sampled direction \(B\). For any two states \(F,F'=F+aB\), the success certificate agrees, and
\[
                    I(F',B)=I(F,B)-a.                            \tag{13}
\]
Thus both states redraw uniformly from the identical finite list of actual polynomials. Each off-diagonal transition probability for this fixed direction is the reciprocal of that list's cardinality, and is symmetric. A failed certificate gives only a self-loop. The direction law is independent of the state; summing over it preserves detailed balance. Therefore the uniform law on the chosen finite state space is stationary. Nonprimitive directions cause no problem: the lattice coset \(F+\mathbb ZB\) is the same from every state on that coset. This does not assert that all states communicate.

For an explicit public start in (1), choose \(b^k\ge N\) and use the consecutive-evaluation interpolation with the KNOWN pair \(U=1,V=N\). Starting from the zero-one binary lifts, the signed radix \(-b\) procedure gives integral \(A,B_0\) with
\[
 A(t_0)=(s+1)-sN,\quad B_0(t_0)=N-1,\quad
 \|A\|_\infty\le4(s+1)b,\quad\|B_0\|_\infty\le4b.
\]
Its norm \(F=A^2+CAB_0-YB_0^2\) has the required binary reduction and the known global factor \(G=A(P)+XB_0(P)\). Take \(H\) at least
\[
       (k+1)\big((4(s+1)b)^2+C(4(s+1)b)(4b)+(4b)^2\big).       \tag{14}
\]
The same proof of the source's interpolation bound applies because both endpoint magnitudes are at most \(b^k\); its usefulness assumption \(U,V>1\) is not used in that interpolation. The starting factor pair is deliberately trivial.

A public start at \(t=1\) is also available without a clean prime. Use \(k=3^j\ge9\) and the preceding trivial pair. Apply the exact critical-value repair of [the norm-one-unit construction](norm-one-units-in-consecutive-evaluation-fields.md) with its local modulus set to one. Concretely, \(S_0=2^dG(C/2)\equiv1\pmod4\), \(w=(S_0-1)/4\), and \(m=k-2\). Put \(\mathcal L(D)=4^mD(c)\), choose \(e\in\{0,1\}\) with \(e\equiv w\pmod2\), take \(D_B=eY^m\), and solve
\[
                  \mathcal L(D_A)=(w-Ce(-C^2)^m)/2.
\]
The outer weights \(4^m,(-C^2)^m\) are coprime. Its rounded Bézout construction is polynomial-bit work. Adding \(2(Y+b)D_A,2(Y+b)D_B\) to \(A,B_0\) changes \(S_0\) by exactly \(-4[2\mathcal L(D_A)+C\mathcal L(D_B)]\), producing \(S_0=1\). It preserves both trivial endpoints and the binary data. The source's explicit estimates, with \(q=1\), fit for example \(H=10^{14}(k+1)^3b^7\). Its clean-prime endpoint exclusion is not imposed. This is a known square state in \(\Omega_1\), not an initial draw from its uniform stationary law.

For every retained state, compute an actual degree-\(d\) factor \(G\) and evaluate it at \(s,s+1\). Their integer product is \(N\). A proper \(\gcd(G(s),N)\) is a verified factor of the original input; the other orientation gives the complementary check. Otherwise continue. The exact factor check is polynomial written work. Starting with a trivial pair, finding a proper one requires a genuine move between endpoint-factor types. Stationarity, the probability of a valid geometric certificate, and the existence of planted useful states do not supply its probability.

## 6. Equal-size divisor fibers give a useful stationary law

There is a stronger choice of state space than the entire height box. ROOT and the independent external ROOT/abundance discussion derived this equal-fiber construction independently; the paired audits verified its exact membership and costs. Set \(q=1\), fix a nonnegative integer \(M_0\), and make every tie in the radix and Bézout algorithms above deterministic. For each positive ordered pair \(uv=N\), let \(G_{uv}\) be its canonical signed-radix seed, with reduction \(h\). Define the fiber by
\[
 G=G_{uv}+2(P+b)\big(Z_A(P)+XZ_B(P)\big),\quad
 \deg Z_A,\deg Z_B\le k-2,\quad
                  \|Z_A\|_\infty,\|Z_B\|_\infty\le M_0.        \tag{15}
\]
Every member remains monic of degree \(d\), reduces to \(h\), and has endpoints \(u,v\). Its norm field is in (1) once a common height bound is chosen. Multiplication by the nonzero kernel and the unique representation in the basis \(1,X\) over \(\mathbb Z[P]\) show that each pair has exactly
\[
                              (2M_0+1)^{d-2}                   \tag{16}
\]
distinct polynomials \(G\). They also give distinct \(F\). Indeed the irreducible degree-\(d\) field \(F\) has exactly two rational factors of \(F(P)\), and their binary reductions \(h,h(X+1)\) distinguish the chosen orientation. Thus different pairs or coordinates cannot collide as fields.

Membership is acquired without enumerating divisors. After the complete line list supplies a global \(F\), factor \(F(P)\), select its \(h\)-factor, read \(u=G(s),v=G(s+1)\), and require both positive. Recompute the canonical seed for those actual endpoints, divide the difference by \(2(P+b)\), recover its unique \(Z_A(P)+XZ_B(P)\) representation, and test integrality, degrees and the common box. These are polynomial-bit operations. A uniform public field-height bound follows by replacing the seed bounds in (14) by
\[
          A_*+2(b+1)M_0,\qquad B_*+2(b+1)M_0,
 \quad A_*=4(s+1)b,\ B_*=4b.                                  \tag{17}
\]
Apply the complete line update with this additional membership predicate. Its feasible states on a line need not form an interval: (9) first provides the containing interval, and the exact membership postfilter retains every qualifying state. The detailed-balance proof uses the resulting identical list and is unchanged.

There is an equally sized fixed SIGNED-critical-unit version. Retain the compatible \(k=3^j\ge9,h\) setting of section 5. Use the canonical repaired seed \(G^1_{uv}\) with \(2^dG^1_{uv}(C/2)=1\), and let
\[
 G=G^1_{uv}+2(P+b)(2X-C)\big(Z_A(P)+XZ_B(P)\big),\quad
 \deg Z_A\le k-2,\quad\deg Z_B\le k-3,\quad
                         \|Z_A\|_\infty,\|Z_B\|_\infty\le M_0. \tag{18}
\]
The increment has degree at most \(d-1\), vanishes at both endpoints and the center, and preserves \(h\). Each pair now has exactly \((2M_0+1)^{d-3}\) states, with the same injectivity and membership proof. The actual \(h\)-factor verifies the positive signed critical value; a trace candidate alone does not. In norm coordinates its increment is
\[
 \Delta A=2(Y+b)(-CZ_A+2YZ_B),\qquad
 \Delta B_0=2(Y+b)(2Z_A+CZ_B),
\]
so both heights increase by at most \(2(b+1)(C+2)M_0\). A uniform bound on the canonical repaired seed heights is supplied by section 5. Alternatively compute a deliberately coarse one directly: bound \(|S_0|\) by
\(S_*=4^k(d+1)(A_*+CB_*)(1+C^2)^k\), use
\(\|D_A\|_\infty\le C^2+S_*+C(C^2)^{k-2}+3\) and \(\|D_B\|_\infty\le1\), then apply the norm-height formula (14). Its logarithm is polynomial in the written input lengths; it does not require knowing any divisor pair. The fixed-critical update of section 3, followed by (18)'s membership filter, is therefore paid at (12).

The common height must cover the WHOLE coordinate box for every pair. No extra local or height filter truncating those boxes is applied in the following count. Let \(\tau(N)\) be the number of positive divisors, used only in this proof. Either union of fibers has exactly \(\tau(N)\) equally sized endpoint classes. Its uniform stationary law consequently has
\[
           \Pr\{1<G(s)<N\}=\frac{\tau(N)-2}{\tau(N)}\ge\tfrac12
                  \quad\text{for composite nonsquare }N.        \tag{19}
\]
No evaluation of \(\tau(N)\), divisor enumeration, or factor-biased sampling is used by the transition. Both spaces are initialized by their known \((1,N)\) seed with zero kernel coordinates. This resolves stationary useful mass for these particular laws, rather than transferring a density statement about uniform ambient fields. It does not prove that the starting component contains that mass, or that the chain mixes rapidly. A separately proved total-variation distance at most \(1/4\) from this stationary law would give a proper-factor probability at least \(1/4\), but such a convergence estimate is not supplied here.

## 7. A complete target-cost test of the unhelpful frontier

Let \(T\) be the union of the two trivial endpoint fibers. A fresh uniform state of \(T\) is paid by choosing its endpoint pair fairly and its common-box coordinates uniformly, even for a large binary \(M_0\). For a fixed direction, its lattice cosets partition the state space; retain the certified cosets in the sum below, and write \(t_\ell,g_\ell\) for their trivial and helpful counts. The exact probability of escaping \(T\) in one update is
\[
 e_B=\frac1{|T|}\sum_{\ell\text{ certified}}
                  \frac{t_\ell g_\ell}{t_\ell+g_\ell}.
\]
Average over the fixed direction law to obtain \(e\). Independent fresh trials then have expected work equal to their mean work divided by \(e\), if \(e>0\), even when a trial's cost and outcome are correlated. This identity alone does not prove \(e>0\). If any certified crossing line exists, then its positive integers \(t_\ell,g_\ell\) satisfy \(t_\ell g_\ell/(t_\ell+g_\ell)\ge1/2\). For a uniform direction grid \(\mathcal D\), it follows that \(e\ge1/(2|T|\,|\mathcal D|)\). When \(M_0=\operatorname{poly}(L)\), the independent-restart procedure thus has target expected cost CONDITIONAL on the existence of a crossing line; that existence is not inferred.

For the equal-fiber spaces, mixing is not needed to test whether ANY certified transition can leave the entire set of unhelpful states. Take \(M_0\) constant or polynomial in \(L\). The unhelpful endpoint pairs are exactly \((1,N)\) and \((N,1)\), and their \(2(2M_0+1)^r\) states are explicitly enumerable, where \(r=d-2\) in (15) and \(r=d-3\) in (18). No hidden divisor is needed for either seed. Enumerate these states and every direction in the corresponding fixed grid. On each certified line run the complete selector and equal-fiber membership test. Return any proper factor read from a retained helpful state.

If no such state occurs, the computation certifies that the whole unhelpful subset is closed under this particular chain. Indeed every possible departing transition from any of its states has been listed; invalid directions are self-loops. Hence this chain can never reach a proper-factor state from an unhelpful start. This is a finite exact statement about the specified state space and grids, not a claim about other samplers or directions.

The number of inspected state-direction pairs is \(\exp(O(d\log L+d\log d))\), and each complete line costs (12), uniformly. At the target parameters their product is still \(L_N[1/4,O(1)]\) in expected bit work. The output is therefore either a verified factor or a complete no-edge certificate for these chains. No arithmetic execution of this enumeration is made here. The missing all-input statement is now particularly concrete: a proof that at least one certified small-grid line connects an unhelpful canonical state to a helpful one would make this exhaustive procedure succeed within the target budget. Neither the positive stationary mass nor the geometric certificate probability proves that edge exists.

## 8. The size of the direction grid matters

There is a precise counting bound for a DIFFERENT, much larger direction law. In the variable-critical case at the native \(b^k\asymp N\), \(H=b^{3+o(1)}\) scales, the published [global-split census](counting-global-splits-after-a-critical-square-and-local-norm-tests.md) gives \(|\Omega|\le N^{1/2+o(1)}\). For a current \(F\) and another state \(F'\), put
\[
                  V=(F'-F)/(2q(Y+b))\in\mathbb Z[Y]
\]
when the fixed residue class permits this, and let \(g(V)\) be the positive gcd of its nonzero coefficients. If \(F'=F+j\,2q(Y+b)R\), then \(j\mid g(V)\), so at most \(2\tau(g(V))\) integer directions can lead to this state. Moreover
\[
                     g(V)\le\|V\|_\infty\le H/[q(b-1)].
\]
For the uniform coefficient grid \([-M,M]^{d-1}\), the probability that its line contains ANY other global state is therefore at most
\[
 \frac{2(|\Omega|-1)\max_{1\le g\le H/[q(b-1)]}\tau(g)}
                  {(2M+1)^{d-1}},                              \tag{20}
\]
with zero numerator if no such positive integer exists. Certificate failures only decrease the probability of moving. With \(q=1\) and \(M\asymp H/b=b^{2+o(1)}\), (20) is \(N^{-7/2+o(1)}\). This follows from the global numerator and \((2M+1)^{d-1}=N^{4+o(1)}\), not from a mixing assumption.

In contrast, the grids actually used in sections 2 and 3 have only \(\exp(O(d\log d))\) points. Formula (20) is vacuous for those small grids, and the preceding numerical immobility estimate is NOT asserted for either acquired transition or for arbitrary heights of the equal-fiber spaces. A polynomial family of norm factors with product of endpoint values fixed to \(N\) has constant endpoint factors, as shown in the [planted-family audit](adjacent-planted-factors-and-square-selector-components.md); that statement likewise does not rule out isolated global-square parameters on a line. No cross-endpoint movement mechanism or useful-hit bound for the small-grid chains has yet been proved.
