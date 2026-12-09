# Averaging a common slope in joint dyadic readings

Let \(M=2^m,\ m\ge1\), let \(N\) be odd, and fix a dyadic \(H\mid M\) and residue \(b\bmod H\). Count each pair \((y,\beta)\) once, with \(y\) an odd canonical residue modulo \(M\) and \(\beta\) any canonical lift of \(b\bmod H\). Put \(x=[N/y]_M\). Supply integer offsets \(\Delta_i\), with \(\Delta_0=0,\ 0\le i<J\). On the same pair read
\[
                 c_i=[x+(\beta+\Delta_i)y]_M.
\]
The joint distribution of the **physical canonical \(y\)** and all \(J\) folded labels has \(O(1+\sqrt H)\) bounded affine lattice charts, independent of the numerical offsets. The chart dimension is at most \(J+1\). In particular with \(H=1\) one affine domain suffices. Eligible weights can depend jointly on these coordinates and on supplied parameters computed from the full \(N\). After an exact word draw the actual base slope is recovered as well.

## One modular equation at the frozen precision

For fixed odd \(y\), multiplication by \(y\) permutes the lifts modulo \(M\). The map \((\beta,y)\mapsto(c_0,y)\) is a bijection onto
\[
 c_0\equiv N/y+by\pmod H,\qquad 0\le c_0,y<M,\quad y\ {\rm odd}.
\]
Its inverse is \(\beta=[(c_0-[N/y]_M)/y]_M\). The other coordinates have the linear conditions \(0\le c_i<M,\ c_i-c_0\equiv\Delta_i y\bmod M\). Thus each represented chart site has multiplicity one. For \(H>1\) split the odd \(y\)'s by their residues \(r\) modulo \(S=2^{\lceil(\log_2 H)/2\rceil}\). Since \(H\mid S^2\), on each residue
\[
                    N/y\equiv N/r-Nr^{-2}(y-r)\pmod H.
\]
Inverses in this formula are modular inverses of odd numbers. This produces the claimed charts, with ordinary intervals in \(y\) or affine inequalities in the retained coordinates as direct clips. At \(H=1\) omit the inverse condition. The algorithm sums over the base slope. A prescribed single slope corresponds to \(H=M\), where a label-only aggregate can instead use the earlier compiler and the denominator of the slope differences. Retaining canonical \(y\) in a weight or a clip still requires its own source. [Joint labels at prescribed slopes](compiling-joint-folded-labels-at-arbitrary-dyadic-slopes.md)

For even base slopes there is a complementary free pair of coordinates. At fixed even \(\beta\), \(y\mapsto c_0\) permutes the odd residues, since for odd \(y,y'\) the difference factor \(\beta-N/(yy')\) is odd. Thus the marginal \((\beta,c_0)\) alone has unit multiplicity on the Cartesian grid of admitted even slopes and odd labels. Any eligible weight in these two coordinates has a direct planar source. To recover the actual word, solve \(\beta y^2-c_0y+N=0\bmod M\) one bit at a time. Its derivative is odd at every odd \(y\). This gives a different choice of retained coordinates. An even-slope restriction in the first construction can also be imposed by \(H\ge2,\ b\) even, or by \(c_0\) odd.

## Retaining low bits of both omitted quantities

Let \(A,C\mid M\) be dyadic and additionally retain \(\xi=[x]_A\) and \(\gamma=[\beta]_C\), with modulus one for an omitted coordinate. Set \(C'=\max(C,H)\) and \(V=\max(A,C')\). Choose the dyadic stride
\[
             S=\max\big(2^{\lceil(\log_2 V)/2\rceil},\ C'/H\big).
\]
For \(S=1\) all the modular readings here are vacuous and the one-domain description applies. Otherwise fix one odd \(r\bmod S\). Linearize \(N/y\) as above modulo \(V\), impose \(\xi\) by reducing that expression modulo \(A\), and write \(\beta\bmod C'=b+Ht,\ 0\le t<C'/H\) with \(0\le b<H\). Now
\[
 c_0\equiv N/r-Nr^{-2}(y-r)+by+Hrt\pmod {C'},\qquad
              \gamma\equiv b+Ht\pmod C .
\]
The dropped term \(Ht(y-r)\) is zero modulo \(C'\). Given \(c_0,y\) satisfying the frozen condition, there is exactly one \(t\) in the displayed range, since \(y\) is odd. Conversely the chart conditions ensure that the reconstructed full slope has those low bits. This proves the joint price
\[
           O\!\left(1+\max\{\sqrt{\max(A,C,H)},\,C/H\}\right)
\]
in fixed-dimensional charts. A supplied pin \(y=r_0\bmod Y\) for dyadic \(Y\mid M\) needs only the compatible classes, at most \(O(1+S/Y)\). The unpinned count charges all of them. Even a sparse list of permissible full slopes must be measured under its actual restriction if it replaces the full set of lifts.

Linear normal form, fixed-dimensional polynomial lattice summation and the previously established fine positive measurement and sampling results now apply. Charge numerical degrees, coefficient heights, chart construction, input and precision bits, and the actual regularity certificate of each admitted weight on every domain used. The extra coordinates increase dimension by at most three when kept as written. Global leverage sampling uses the same pivot frame across charts. Exact positive sampling presumes positive total and charges expected precision. A growing \(J\) must pay the dimension dependence. Another option when the signed representatives of the offsets are small is to partition the \((y,c_0)\)-plane by all wrap lines \(c_0+\Delta_i y=kM\). There are \(O(\sum_i(1+|\Delta_i|))\) lines and quadratically many cells including faces. On each cell with disjoint ownership of boundaries, all \(c_i\) are affine. This option pays the *numerical* line inventory and keeps at most a constant number of other reading coordinates. [Fixed-dimensional measurements](joint-folded-labels-at-slopes-with-a-common-dyadic-factor.md#bit-costs-and-eligible-weights) · [Uniform dimension invoice](semiprime-recovery-2026-12-01/explicit-dimension-costs-for-joint-folded-label-sources.md)

## Complete additive characters

A sparse written list of characters admits another exact operation. For one term use integer frequencies and \(e_M(z)=\exp(2\pi i z/M)\), with phase
\[
     \lambda y+(M/A)g x+\sum_i a_i c_i+(M/C)h\beta .
\]
These frequencies mean the same for canonical low readings as for their full lifts. Set \(U=\sum_i a_i,\ K=\sum_i a_i\Delta_i,\ v=(M/C)h\). Orthogonality over the base lifts makes the sum zero except on \(Uy+v=0\bmod M/H\), with a surviving multiplicative factor \(M/H\). The full unnormalized sum, restricted to the surviving odd \(y\)'s, is
\[
 (M/H)e_M(bv)\sum_y e_M\big((U+(M/A)g)N/y+(\lambda+K+bU)y\big).
\]
The linear congruence is empty or one dyadic class after intersecting oddness. The established restricted dyadic Kloosterman calculation prices this complete character in polynomial bit work, in a compact sum of roots of unity. In brief, strip common powers of two from the phase coefficients and charge the period lifts within the given class. At the reduced modulus \(2^l\), if the class is narrower than a class modulo \(2^{\lceil l/2\rceil}\), its inverse linearizes and a geometric sum suffices. Otherwise sum each fine class by the same linearization. Only base residues with stationary derivative zero modulo \(2^{\lfloor l/2\rfloor}\) survive. Primitive coefficients give a unit-square equation with at most four roots at that precision, and at most two lifts of each to the fine precision. A constant phase just counts the admitted class. Sum a written list term by term, with coefficient bits and desired absolute-error guard bits charged. This uses cancellation in a complete character and makes no positivity assumption. [Restricted complete character source](semiprime-recovery-2026-12-01/complete-character-batches-for-a-dyadic-affine-feature.md)

## What a sampled slope and its word tell us about a divisor

Write a true pair as \((q,p)\) with \(pq=N,\ 1<p,q<N\). The physical operands may exceed \(M\). For an actual word drawn by this compiler, the joint label is successful exactly when all the readings of some such pair agree with it modulo \(M\). For even \(\beta\), agreement is equivalent to \(p=y\bmod M\). For odd \(\beta\) put \(r=[N/(\beta y)]_M\). Primary label agreement is equivalent to
\[
                        (p-y)(p-r)=0\pmod M,                  \tag{1}
\]
because \(y,r\) are the two known roots of the monic form of \(\beta p^2-c_0p+N\). The extra readings require \(p=y\bmod D\) for \(D=M/\gcd(M,\Delta_0,\ldots,\Delta_{J-1})\). In particular any odd offset forces \(p=y\bmod M\) for the whole tuple. These identities use the arithmetic partner \(q=N/p\) only in proving the success condition.

For odd \(\beta\) let \(t=\nu_2(y-r)\), taking \(+\infty\) for \(y=r\). If \(2t<m\), (1) is precisely the union of the two classes \(p=y,r\bmod 2^{m-t}\). Indeed if one difference has valuation below \(t\) both do, and if both have valuation \(t\) their product is still short of the threshold. Otherwise the lower valuation is \(t\), and the larger must be at least \(m-t\). If \(2t\ge m\), the two roots agree modulo \(2^{\lceil m/2\rceil}\) and precisely that one class solves (1). The two classes in the first formula can merge into a single class of smaller period. Intersect with \(p=y\bmod D\) as needed. Thus returning at random one of the two named residues \(y,r\bmod 2^{\lceil m/2\rceil}\) gives a divisor-residue proposal with hit probability at least half that of the successful labels. This implication concerns residue agreement. Exact division checks any candidate obtained by the progression-completion routine.

Finally, within a common **odd** frozen phase \(b\bmod H\), the public critical pretest can be shared by all draws. Fix any dyadic \(2\le K_0\le H\). Search the at most two compressed root progressions \(bp^2=N\bmod K_0\) using the published divisor completion, at cost \(O(1+N^{1/4}/K_0)\) times polynomial bit work. If it finds no divisor, then for *every* proper \(p\) and *every* selected high-bit completion \(\beta\), \(\nu_2(\beta p^2-N)<\log_2 K_0\). Each successful primary label consequently has multiplicity at most \(K_0\) by the label-hit theorem. Reject any higher multiplicity; complete the others at cost \(O(1+N^{1/4}/\max(D,M/K_0))\) times polynomial bit work per trial. The same original proof now holds for independently repeated samples with word-dependent \(\beta\), or with a lower successful-label probability conditional on every prior failure. The sequence must retain the specified frozen low bits. At \(H\ge\sqrt{M\delta}\) a threshold within a constant factor of \(\sqrt{M\delta}\) gives the fixed-slope tradeoff for successful mass \(\delta\), subject to the small-modulus branches in that proof. The preparation and per-draw work of the present source remain charged, including its dependence on \(H\). [Modular-label successful mass and completion costs](semiprime-recovery-2026-12-01/factor-recovery-from-modular-label-hits.md)

This yields actual globally normalized laws on families of slopes and words. The even-slope law selects a single divisor residue per draw, and the odd-slope law can select a second residue through (1). An affordable all-input lower bound on a useful hit probability still needs an arithmetic selection argument.
