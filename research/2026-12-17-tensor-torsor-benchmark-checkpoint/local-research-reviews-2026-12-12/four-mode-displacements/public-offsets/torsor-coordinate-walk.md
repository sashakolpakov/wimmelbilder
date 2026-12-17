# A genus-one torsor meeting the factor hyperbola

Let $N=pq$ for distinct odd primes. Reserve $x,y$ for integer factor candidates satisfying $xy=N$, and set $R=\mathbb Z/N\mathbb Z$. Write $u,v$ for the auxiliary torsor coordinates and $X,Y$ for elliptic coordinates. Choose units $b,d\in R$ with Jacobi symbols $+1,-1$ respectively, and consider the family

\[
 C:\quad F(u,v)=(1-a u^2)v^2+cuv+b u^2-d=0 .
\]

For this intersection experiment, explicitly identify the auxiliary plane over $R$ with the reduction of the factor plane by $(\bar x,\bar y)=(u,v)$. Under this identification the reduction of $xy=N$ pulls back to $uv=0$. For fixed $b,d$, every member has the same intersection scheme with $uv=0$, since $F(u,v)\equiv v^2+bu^2-d\pmod{uv}$.

At $u=0$ one needs $v^2=d$, and at $v=0$ one needs $u^2=d/b$. Each of these two squares exists at exactly one native prime. When $b$ is a nonsquare at both primes, the two axes occur on opposite sides. There are exactly four CRT intersection points, each with a proper coordinate gcd. When $b$ is square at both primes, there is no full intersection. A hit on either individual axis at one prime already exposes a proper divisor. The two cases for $b$ have equal probability under uniform Jacobi-positive sampling. [Conic proof, all-choice census and powered norm benchmark](norm-torsor-intersection.md)

For a modulus-only start, choose uniform units $u_0,v_0$ and set $c=(d-bu_0^2-v_0^2+a u_0^2v_0^2)/(u_0v_0)$. This supplies a marked point for each member compared at the same $b,d,u_0,v_0$. Fixed $u$ and fixed $v$ each give a quadratic equation. Exchanging its two roots successively gives the two involutions

\[
 (u,v)\longmapsto (u,-v-cu/(1-a u^2)),\qquad
 (u,v)\longmapsto (-u-cv/(b-a v^2),v).
\]

Both preserve $C$ by Viète's identities. At each half step the affine implementation checks the denominator, evaluates the new point, checks the equation, and tests both coordinate gcds. A denominator can already separate the primes. Record this event separately from visiting an axis. With $a=0$ the equations describe a conic. With $a,b,d$ units, put $A=c^2-4(b+ad)$. On the chart where $A^2-64abd$ is a unit, the smooth projective $(2,2)$ curve has genus one. Indeed $w=2(1-a u^2)v+cu$ gives $w^2=4ab u^4+A u^2+4d$, a double cover with four simple branch points. The marked point makes its Jacobian action accessible.

## Evaluating a binary clock

There is a single explicit elliptic curve for the quotient by the simultaneous change $(u,v)\mapsto(-u,-v)$. Define

\[
 E: Y^2=X(X^2+A X+16abd),\qquad
 \phi:C\longrightarrow E,\qquad
 Z=\phi(u,v)=(X,Y)=(4abu^2,4abuw),\quad T=(0,0),\quad B=(4ad,4acd).
\]

The quartic identity verifies the elliptic equation. The map from the smooth projective model of $C$ to $E$ has degree two. Away from the exceptional affine charts, its two preimages have opposite $u,w$. The two $u=0$ points above an algebraic closure map to $T$, and the two $v=0$ points to $B$. These account for the entire fibers by degree. Thus a registered axis hit can be detected from the elliptic point. Restriction of $\phi$ to the registered intersection gives a map from that incidence scheme to $E$. A map from the whole factor hyperbola to $E$ would require a separately supplied correspondence defined on that hyperbola. For good reduction at a native prime the test for $B$ includes its ordinate.

The fixed-$u$ involution sends $Z$ to $-Z$. The fixed-$v$ involution commutes with simultaneous negation and descends to a nonidentity involution on $E$ fixing $B$. It is nonidentity since a generic horizontal pair has different squared abscissas for $c\ne0$. When $c=0$ the horizontal flip also acts as negation on $E$ and $2B=0$. Translating $B$ to the origin gives an order-two elliptic automorphism $\alpha$. The endomorphism ring has no zero divisors and $(\alpha-1)(\alpha+1)=0$, so this nonidentity automorphism is negation in odd characteristic. Therefore the horizontal flip sends $Z$ to $2B-Z$. After $k$ complete pairs of flips the exact position is

\[
                         Z_k=Z_0+[2k]B .
\]

Computing the coordinate chart step by step costs $2k$ flips. Evaluating this quotient point costs $O(1+\log(1+k))$ modular group operations. On mixed exceptional charts a nonunit can itself separate the primes. Projective comparisons with $T,B$ retain affine axis hits across intermediate poles. This prices a prescribed remote position; testing every intermediate position has a separate cost.

For fixed $b,d,a,c$ at a prime, let $H=\langle 2B\rangle$. During a full period a marked origin visits exactly the points of $Z_0+H$, each once. The exact axis frequency is

\[
            \frac{|(Z_0+H)\cap\{T,B\}|}{|H|}.
\]

There is also a useful limit on arbitrarily large prewritten clocks. Conditional on these coefficients, the compilation of $c$ makes $(u_0,v_0)$ uniform on the finite affine curve points having both coordinates nonzero. Each such point has a simultaneous opposite on this set, and the pair maps to one $Z_0$. If there are $m$ distinct quotient images, translation by any prescribed multiple of $B$ takes each target back to at most one possible $Z_0$. Thus $J$ clocks fixed before reading the origin hit either axis with probability at most $2J/m$. This bound permits clocks chosen from the coefficients. A curve selection that shrinks this conditional image can raise the rate. So can an affordable origin-dependent choice that puts $Z_0+[2k]B$ at a target at one prime.

The projective jump was checked at every point of 7,008 smooth finite-field models (91,872 points). For $N=14017$ it returns 107 from the $v=0$ fiber at half step 35. The jump also evaluated both prescribed half steps at $k=2^{127}-1$ on the 928-bit control and corrected ARSE-470 using 1,010 cached division-polynomial values per initial program. Both large inputs had unit gcds at all four coordinate fibers on those clocks. [Projective implementation](torsor-coordinate-jump.py) · [Independent affine and projective checks](torsor-coordinate-jump.json)

## Odd multiplication centered on an entire axis fiber

There is another action on the actual genus-one torsor. Write $\pi:\operatorname{Jac} C\to E$ for the isogeny induced by $\phi$. Choose a target $A_0=T$ or $B$ and an **odd** positive integer $m$. The two geometric preimages of $A_0$ differ by the nonzero kernel point $\kappa$ of order two. If $D_0$ is either preimage, set

\[
                   P'=D_0+[m](P-D_0).
\]

Changing the preimage changes this expression by $(1-m)\kappa=0$. The map therefore descends even at the native prime where neither preimage is rational. More generally the same argument works on a torsor mapped by an isogeny with finite étale kernel of exponent $e$ whenever $m\equiv1\pmod e$: translating the center by any kernel element leaves the map unchanged. Its quotient is $A_0+[m](Z-A_0)$, so the specified axis is hit precisely when $[m](Z-A_0)=O$. For the $u=0$ center, the actual quotient is simply $[m]Z$, since $T$ has order two. One can check both physical axes on this *single* program by comparing $[m]Z$ with $T$ and $B$ separately. A second program centered on $B$ compares $[m]Z$ with $[m]B$ for its own $v=0$ event.

At a good prime $r$, $H=\pi(\operatorname{Jac} C(\mathbf F_r))$ has index two in $E(\mathbf F_r)$. Indeed the isogeny has rational kernel of order two and the two elliptic curves have the same finite-field point count. With a rational start, $\Sigma=\phi(C(\mathbf F_r))$ is a coset of $H$. If $A_0\notin\Sigma$, odd $m$ preserves the nontrivial coset of $Z-A_0$ and the axis cannot be reached. If $A_0\in\Sigma$, a uniform projective start reaches its axis with probability $|H[m]|/|H|$. Thus the Jacobi-negative axis condition forces the other prime to miss even when its elliptic order is also smooth.

For the actual uniform-unit starts given the coefficients, remove the represented members of $\{T,B,O,B+T\}$, accounting for zero and infinite coordinates. If $e$ distinct images are removed and $\nu$ lie in $A_0+H[m]$, the active-prime probability becomes $(|H[m]|-\nu)/(|H|-e)$. This makes a quantitative distinction between selecting a large multiplication kernel and translating an origin by a large fixed clock.

With $m$ the least common multiple of odd integers at most 256, the $T$-center found a proper divisor from the public modulus on 18/18 inputs in the first panel and 18/18 in its disjoint repeat. At the same multipliers the unshifted infinity test $[m]Z=O$ gave 14/18 and 11/18. The equivalent scalar test $[m](Z-T)=O$ reproduced every $T$-center gcd. Counting the eligible affine starts on the grading primes predicted totals of 32.55 and 40.68 seed hits, versus 35 and 42 observed. An independent group-law calculation verified all 284 regular native outcomes. On case05, $N=13231$, seed 1, the **same** quotient $[m]Z$ reached $T$ modulo 131 and $B$ modulo 101. The unshifted infinity gcd was 1. The two large inputs gave unit axis gcds in all eight programs. This separates the effect of choosing the target from the computational cost of its elliptic evaluator. [Modulus-only solver](torsor-centered-power.py) · [All three elliptic comparisons](torsor-centered-power.json) · [Native affine replay after division](torsor-centered-power-grade.json)

For a fresh compiled curve on a fixed $N$, exactly one prime supports the $u=0$ target. Let $\eta_N$ be the mean of the affine hit probability above over the induced curve coefficients at that prime, with a rejected singular program assigned zero. Let $C_N$ be the mean bit cost of a trial, including coefficient selection, scalar construction and every failed test. Independent trials until the first axis hit cost $C_N/\eta_N$ in expectation. Setup factors can shorten the run. The $L_N[1/4,O(1)]$ target calls for a modulus-only selection giving that bound on this ratio. An axis that always separates on arrival resolves only the purity part of the calculation.

The first two panels have distinct moduli but share seven tiny prime factors. To test transfer beyond that prime pool, we then ran the unchanged solver on all 12 archived products g12–g23 with 16-bit prime factors. The $u=0$ target and the direct infinity comparator each split 7/12; four inputs were unique to each. Using both axis centers split 8/12 and uses an extra point multiplication. One held-out example was $2271894953=37013\cdot61381$ on seed 3, which had unit unshifted infinity gcd. The same rule independently recovered 42641 on the collaborating thread’s $2627069369$ control. [Public-modulus holdout and per-input comparisons](torsor-centered-power-holdout.json)

## Modulus-only comparison and repeat

Four written seeds and 64 alternating half steps per seed were allowed for each curve. Both curves used the same starting coordinates and square classes. Each walk stopped on its own first axis or chart event. The first 18 and next 18 small controls were consecutive disjoint parts of the existing CM control file. The two large inputs were the first independently generated challenge-size balanced control (928 bits) and the corrected ARSE-470 (1,559 bits). The run read their decimal moduli. These are step caps; the two curves have different per-step costs. [Executable](torsor-coordinate-walk.py) · [Every coordinate hit, divisor and transition count](torsor-coordinate-walk.json)

| Cohort | Inputs | Genus-one axis hit | Conic axis hit | Genus-one denominator split |
|---|---:|---:|---:|---:|
| First small panel | 18 | 14 | 18 | 18 |
| Disjoint repeat | 18 | 17 | 18 | 18 |
| Two large inputs | 2 | 0 | 0 | 0 |

A modulus can have both an axis hit and a denominator split on different seeds. Across the two large inputs the pair of models completed 1,024 affine half steps. The conic reached the axes on every small input. Those tests establish the modulus-only implementation and put the burden of a larger incidence on the selection of the orbit or its clock.

Over the **integers**, first fix integer lifts of the coefficients and explicitly register the plane identification $u=x,\ v=y$. Under this identification, simultaneous incidence with $xy=N$ requires $F(x,N/x)=0$. Since $x\ne0$, this is equivalent to
\[
 b x^4+(cN-aN^2-d)x^2+N^2=0.
\]
Thus the restriction depends on $b$ and $D=d+aN^2-cN$. Holding these two values fixed preserves this registered intersection. Applying the statement to the actual pair $(p,q)$ requires the additional incidence $F(p,q)=0$. Integer coefficient lifts matter to this equation even when their reductions modulo $N$ agree. For another map or correspondence from torsor coordinates to the factor plane, substitute that explicitly supplied map into $xy=N$, retaining its domain and denominator conditions. A modular point with $uv=0$ has integer coordinate lifts whose product is a multiple of $N$. Equality to $N$ is a separate integer condition.

For the general intersection criterion, base-change the factor hyperbola to a characteristic-zero field $K$ with $N\ne0$. Under the same registered identification its coordinate ring is
\[
 K[x,y]/(xy-N)\simeq K[x,x^{-1}],\qquad y=N/x.
\]
Additional equations $F_i(u,v)=0$ restrict to Laurent polynomials $g_i(x)=F_i(x,N/x)$. This ring is a PID, so their common zero scheme is defined by their Laurent-polynomial gcd $g$. If every $g_i$ vanishes identically, the whole hyperbola survives. If $g$ is a unit, the intersection is empty. Otherwise write $g=x^jP(x)$ with $P\in K[x]$ and $P(0)\ne0$. The intersection is finite, with coordinate algebra of $K$-dimension $\deg P$, and is nonempty over an algebraic closure. Its $K$-rational points require a separate check. This proves the criterion directly by eliminating $y$ and observing that powers of $x$ are units. The modular fiber at a prime dividing $N$ instead has equation $xy=0$ and the two axis components used above.

A supplied characteristic-zero fixture illustrates the distinction between the curve and its registered intersection. Take $N=6$ and $u=x,\ v=y$. The conic $F_0(u,v)=v^2+u^2-13$ and the genus-one equation $F_1(u,v)=(1-u^2)v^2+6uv+u^2-13$ satisfy
\[
 F_1-F_0=-uv(uv-6).
\]
For $F_1$, the smoothness expression is $A^2-64abd=(-20)^2-64\cdot13=-432\ne0$. Both curves restrict to
\[
 x^4-13x^2+36=(x^2-4)(x^2-9),
\]
so both meet $xy=6$ at $(2,3),(3,2),(-2,-3),(-3,-2)$. Adding the independent section $F_2(u,v)=v^2+2u^2-17=0$ gives restricted polynomial $2x^4-17x^2+36$. Its gcd with the first is $x^2-4$, leaving $(2,3)$ and $(-2,-3)$. Adding $u-2=0$ leaves $(2,3)$. These are supplied algebraic fixtures with all coefficients and points written explicitly.

There is also a precise rigidity test for a supplied hyperbola mark. Fix $b\in K^\times$ and $t\in K^\times$, and register $(u_0,v_0)=(t,N/t)$ using the same plane identification. Compiling $d$ so that this mark lies on $C$ gives
\[
 d=bt^2+N^2/t^2-aN^2+cN,\qquad D=bt^2+N^2/t^2,
\]
whence
\[
 bx^4-Dx^2+N^2=(x^2-t^2)(bx^2-N^2/t^2).
\]
Holding $N,b,t$ fixed while changing $a,c$ and compiling $d$ through that same mark therefore preserves the registered intersection scheme. If $b$ is nonsquare in $K$, its only $K$-rational points are $\pm(t,N/t)$. If $b=\beta^2$ with $\beta\in K^\times$, the additional candidates are $\pm(N/(\beta t),\beta t)$. These coincide with the first pair exactly when $bt^4=N^2$, in which case the two surviving geometric points have multiplicity two. The statement concerns the supplied mark and its registered plane coordinates.

The Jacobian, induced dynamics and cost of reaching the preserved intersection may vary with $a,c$. An efficiency claim therefore requires a separate analysis of the action and its sampling law.

One can vary both the source curve and the elliptic quotient while preserving this intersection. Fix \(N,a,b\in K^\times\) and \(D\in K\), and let
\[
 d(c)=D-aN^2+Nc,\qquad
 A(c)=c^2-4\bigl(b+ad(c)\bigr),\qquad
 \Gamma(c)=16abd(c).
\]
Every member has the same registered quartic \(bx^4-Dx^2+N^2\). The smoothness condition is \(d(c)(A(c)^2-4\Gamma(c))\ne0\). Its excluded polynomial has degree five, so at most five geometric parameter values are excluded. For the quotient \(E_c:Y^2=X(X^2+A(c)X+\Gamma(c))\), the Weierstrass invariants are
\[
 \begin{aligned}
 c_4(E_c)&=16\bigl(A(c)^2-3\Gamma(c)\bigr),\\
 \Delta_E(c)&=16\Gamma(c)^2\bigl(A(c)^2-4\Gamma(c)\bigr),\\
 j(E_c)&=\frac{256\bigl(A(c)^2-3\Gamma(c)\bigr)^3}
 {\Gamma(c)^2\bigl(A(c)^2-4\Gamma(c)\bigr)}.
 \end{aligned}
\]
These follow by substituting \(a_1=a_3=a_6=0\), \(a_2=A(c)\) and \(a_4=\Gamma(c)\) in the cubic invariants. The leading terms of \(A(c)\) and \(\Gamma(c)\) are \(c^2\) and \(16abNc\). Hence \(j(E_c)\) has a pole of order six at infinity, with leading Laurent term \(c^6/(a^2b^2N^2)\). Its image on the smooth parameters is infinite, giving infinitely many geometrically nonisomorphic elliptic quotients with the same registered intersection. [J. S. Milne, *Elliptic Curves*, II.2.1 and II.7](https://www.jmilne.org/math/Books/ectext6.pdf#page=84)

The source curves can be classified separately through their Jacobians. Write \(h=4ab\), \(k=4d\), so \(\Gamma=hk\) and \(\Delta=A^2-4\Gamma\). Over \(K(s)\), where \(s^2=k\), the quartic \(C:w^2=hu^4+Au^2+k\) has the birational map
\[
 \begin{aligned}
 X'&=A+\frac{2s(w+s)}{u^2},&Y'&=\frac{2sX'}{u},\\
 u&=\frac{2sX'}{Y'},&w&=\frac{(X'-A)u^2}{2s}-s
 \end{aligned}
\]
to \(E':Y'^2=X'(X'^2-2AX'+\Delta)\), on the dense open charts where the displayed denominators are nonzero. Substitution verifies the equations and inverses, which extend to the smooth projective curves. Replacing \(s\) by \(-s\) changes the map by
\[
 (X',Y')\longmapsto\left(\frac{\Delta}{X'},-\frac{\Delta Y'}{X'^2}\right),
\]
the translation by \((0,0)\) on \(E'\). Translations act trivially on \(\operatorname{Pic}^0(E')\), so the induced Jacobian isomorphism descends to \(K\). Thus \(\operatorname{Jac}(C)\simeq_K E'\), and the cubic invariants give
\[
 j\bigl(\operatorname{Jac}(C)\bigr)
 =\frac{16(A^2+12\Gamma)^3}{\Gamma(A^2-4\Gamma)^2}.
\]
In the family above this has a pole of order three at infinity, with leading Laurent term \(c^3/(abN)\). It therefore proves infinitely many geometric isomorphism classes of the source genus-one curves as well. This conclusion uses the source Jacobian invariant explicitly. [Milne, *Elliptic Curves*, IV.7.19 and its proof](https://www.jmilne.org/math/Books/ectext6.pdf#page=148). For integral \(N,a,b,D,c\), one has \(d(c)\equiv D\pmod N\), so the modular axis restriction is preserved. Parameters \(c\) congruent modulo \(N\) give the same reduced coefficients and modular models. Independence of finite-prime samples and efficiency of the induced actions require separate arguments.

Two supplied sections give an exact further restriction. Write
\[
 q_i(x)=b_i x^4-D_i x^2+N^2,\qquad
 \delta_b=b_2-b_1,\qquad \delta_D=D_2-D_1
\]
in \(R=K[x,x^{-1}]\). Equal pairs \((b_i,D_i)\) define the same scheme. If \(\delta_b=0\) and \(\delta_D\ne0\), their common intersection is empty because \(q_2-q_1=-\delta_Dx^2\) is a unit. If \(\delta_b\ne0\), put \(r=\delta_D/\delta_b\). The common ideal is \((x^2-r)\) precisely when
\[
 b_1\delta_D^2-D_1\delta_D\delta_b+N^2\delta_b^2=0,
\]
and is the unit ideal otherwise. Indeed, subtracting the equations gives \(q_2-q_1=x^2(\delta_bx^2-\delta_D)\). Since \(x\) is a unit, this forces \(x^2=r\). The remaining constant \(q_1\bmod(x^2-r)\) is \(b_1r^2-D_1r+N^2\). Multiplication by \(\delta_b^2\) gives the displayed condition. That condition forces \(r\ne0\), so the surviving scheme is reduced in characteristic zero, has two geometric points, and has \(K\)-rational points exactly when \(r\) is a square in \(K\). The criterion is conditional on acquiring sections containing the desired target. Their acquisition and its cost remain to be supplied.

Tensor powers distinguish a section's zeros from a space's common zeros. The registered section is \(f_{b,D}=bx^2-D+N^2x^{-2}\in R\), whose zero scheme agrees with \(q=x^2f_{b,D}\). For a nonzero section \(f\), the power \(f^m\) preserves zero support and multiplies every zero multiplicity by \(m\). A product \(fg\) has the union of the two zero supports. Their common intersection has ideal \((f,g)\), while their scheme union has ideal \((f)\cap(g)\). At common zeros the product ideal \((fg)\) adds multiplicities, whereas the scheme union takes their maximum.

Let \(\mathcal S\subset R\) be a nonzero finite-dimensional section space, let \(I(\mathcal S)\) be the ideal generated by its sections, and let \(\mathcal S^{(m)}\) span all products of \(m\) members, for \(m\ge1\). Multiplying generators proves
\[
 I\bigl(\mathcal S^{(m)}\bigr)=I(\mathcal S)^m.
\]
Thus the common base support stays fixed and its positive multiplicities are multiplied by \(m\). In particular, for \(\mathcal V=\langle x^2,1,x^{-2}\rangle_K\),
\[
 \mathcal V^{(m)}=\langle x^{2j}:-m\le j\le m\rangle_K,
 \qquad\dim_K\mathcal V^{(m)}=2m+1.
\]
The graded multiplication algebra \(\bigoplus_{m\ge0}\mathcal V^{(m)}\) is \(K[Z_+,Z_0,Z_-]/(Z_+Z_--Z_0^2)\), with the abstract degree-one generators mapping to \(x^2,1,x^{-2}\) in degree one. The relation follows from multiplication, and the degree-\(m\) dimensions show that it generates the kernel. On the compactification \(H_N\simeq\mathbb G_m\subset\mathbb P^1\), the complete space
\[
 H^0\!\left(\mathbb P^1,\mathcal O(2m[0]+2m[\infty])\right)
 =\langle x^j:-2m\le j\le2m\rangle_K
\]
has dimension \(4m+1\), including odd powers. It is larger than this multiplication image. Individual linear combinations of supplied sections can have additional zeros, even though their common base support is fixed. In the supplied \(N=6\) fixture, \(q_1=x^4-13x^2+36\) and \(q_2=2x^4-17x^2+36\) have gcd \(x^2-4\), while \(q_1+q_2=(x^2-4)(3x^2-18)\) also vanishes at the new points \(x=\pm\sqrt6\).

A paired pilot tested these distinctions on five fresh balanced semiprimes: two with 16 decimal digits, two with 50 and one with 100. Work over \(\mathbb Z/N\mathbb Z\), with a common unit origin \((u_0,v_0)\), \(t_0=u_0v_0\), and fixed \(b,d\) for each input and seed. Set \(c_0=(d-bu_0^2-v_0^2)/t_0\). Then \(c(a)=c_0+at_0\) places the origin on every curve and gives
\[
 F_{a_i}(u,v)-F_{a_j}(u,v)=(a_i-a_j)uv(t_0-uv).
\]
When \(a_i-a_j\) is a unit, these differences reuse the same zero support. On the quotient use weighted projective coordinates \((X_p:Y_p:Z_p)\), with \(X=X_p/Z_p^2\), \(Y=Y_p/Z_p^3\), and put
\[
 \rho=Y_p-cX_pZ_p,\qquad
 \eta=2aZ_p(4bZ_p^2-X_p).
\]
Substitution in \(\phi\) gives \(uv=\rho/\eta\) on the chart where \(\eta\) is a unit. The pilot tested \(\rho-kt_0\eta\) for \(k=1,2,3\), and
\[
 Q_k=(\rho-kt_0\eta)^2-dt_0^2\eta^2,\qquad k=0,1.
\]
Here \(d\) is the same torsor coefficient, chosen with Jacobi symbol \((d/N)=-1\). On the valid chart, \(Q_k=0\) requires \((uv/t_0-k)^2=d\), so it can occur only at the native prime where \(d\) is a square. This eligibility statement supplies no success probability for the origin-dependent target \(t_0\). The sections \(\rho^2\), \(Q_0^2\) and \(\rho(\rho-t_0\eta)\) were controls for powers and products. Their zero supports are those already counted by their factors.

For comparison with the integer factor plane, fix curve and section coefficient lifts over a characteristic-zero field \(K\), with \(N\ne0\), in the smooth locus above. Write \(\widetilde Q_k\) for the lifted projective section and \(\widetilde d,\widetilde t_0\) for its coefficient lifts. The registration \(K[u,v]\to K[x,x^{-1}]\), \(u\mapsto x\), \(v\mapsto N/x\), sends every polynomial \(P(uv)\) to the constant \(P(N)\). In particular,
\[
 \begin{aligned}
 q_k(u,v)&=(uv-k\widetilde t_0)^2-\widetilde d\,\widetilde t_0^2,\\
 q_k(x,N/x)&=(N-k\widetilde t_0)^2-\widetilde d\,\widetilde t_0^2.
 \end{aligned}
\]
On \(U=(C\cap H_N)\cap\phi^{-1}(\eta\ne0)\), the normalized pullback is \(\phi^*(\widetilde Q_k/\eta^2)=q_k\). Its zero scheme therefore equals all of \(U\) if the displayed constant vanishes, and is empty otherwise. A section depending only on \(uv\) adds no constraint that distinguishes the \(x\)-coordinates of this registered intersection. The quotient map here has domain \(C\), and only its restriction to \(U\) is used. Distinct \(Q_k\) can still select different modular orbit fibers, without implying a sampling law. The all-or-none conclusion uses the field \(K\): over a composite residue ring a nonzero constant can be a nonunit.

Origins used SHAKE256 of the ASCII string `torsor-axis-walk-v1/N/seed/counter`, replacing the fields with decimal integers and starting the counter at zero. Each big-endian word used \(\lceil\operatorname{bitlength}(N)/8\rceil+8\) bytes, with rejection of the upper incomplete residue block. The first accepted units with Jacobi symbols \(+1,-1\) supplied \(b,d\), followed by two unrestricted units \(u_0,v_0\). The same origin was retained across \(a=1,2,3,5\). The frozen order was seeds \(0,\ldots,7\), then these \(a\)-values, then the five inputs in increasing size order. Each curve computed \([M_L]\phi(u_0,v_0)\) for the three clocks \(M_L=\operatorname{lcm}\{1,3,5,\ldots,L\}\), for \(L=255,2047,8191\), before the next 300-second threshold check. There was no stop on a divisor. Each cell evaluated the five candidate sections above, the two axis sections, scalar infinity, \(\rho\) and the three power/product controls. Integer lifts used \(d_{\mathrm{lift}}=d-aN^2+cN\), hence \(D=d\), but incidence of an unknown integral factor pair on \(H_N\) was not asserted.

The run closed normally after 201 of the planned 480 cells, comprising 67 complete three-bound groups. Each 16-digit input received 42 cells and each larger input 39. The other 279 cells were unstarted. All completed cells passed the model and projective regularity checks, with 188 unit \(\eta\)-charts. Proper divisors occurred only on the two 16-digit controls: 13 cells gave scalar infinity together with a chart-denominator divisor, and nine gave the \(u=0\) section. The \(\rho\), \(\rho^2\) and product controls repeated those nine section hits. The shifted returns and both quadratic candidates gave no proper divisor. Neither 50-digit input nor the 100-digit input split. An independent grade checked all 67 saved models, 2,412 section gcds and 62 witness records, with 68 native-field scalar replays on selected rows. These finite observations do not establish independent samples or a complexity improvement.

The recorded interval took 302.725 seconds wall time and 137.594514 seconds process CPU. The threshold was checked between complete curve groups, so 300 seconds was not a hard deadline. The CPU interval excludes imports, clock preparation, calibration and freeze writing, and ends before final row hashing and summary serialization. Cell costs summed to 135.443895 seconds, already including origin/model setup, multiplication and all section checks. Origins were charged once per input and seed, model/cache setup once per curve, and the increasing bounds shared a scalar cache. Thus their per-bound costs are incremental. All twelve section checks were timed jointly, so individual marginal section costs were not measured.

Pilot records: [frozen protocol](small-arse-curve-section-20261217/pilot-freeze.json), [terminal rows](small-arse-curve-section-20261217/pilot-rows.jsonl), [terminal summary](small-arse-curve-section-20261217/pilot-summary.json), [independent arithmetic grade](small-arse-curve-section-20261217/pilot-independent-grade.json), and [independent cost audit](small-arse-curve-section-20261217/independent-cost-grade.json).
