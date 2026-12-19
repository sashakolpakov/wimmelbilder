# Exceptional coefficients with a bounded polynomial multiplier

Fix four distinct rational integer nodes $a_i$, their monic quartic $L(x)=\prod_{i=1}^4(x-a_i)$, and a monic $f_0\in\mathbb Z[x]$ of degree 18 with $f_0(a_i)=N^2$. Put $\kappa=288N$ and $f_C=f_0+\kappa C L^2$. All $C$ have the same node values and first derivatives. Suppose $f_0$ was initialized with the binary, ternary and original derivative conditions of the four-anchor source. The algorithm below constructs every admissible **integer** $C$ admitting the global identity

$$
 H^2-cLG^2=\lambda f_C q^2,\qquad
 c,\lambda\in\mathbb Q^\times,\quad H,G,q\in\mathbb Q[x],\quad
 G\ne0,\quad\deg G\le4,\quad 0\ne q,\quad\deg q\le1.
$$

It uses at most 480 rational candidates for $C$ and polynomial bit work in the written input. This degree bound on $G$ is measured in the original coordinate $x$. The unrestricted Riemann–Roch identity allows degree eight there, by clearing the denominator of the birational change $u=1/(x-a_1)$. [Four-anchor initialization](simultaneous-original-anchors.md) · [Riemann–Roch identity](elliptic-global-admission.md)

**What information is already fixed at infinity?** At any node with $q(a_i)\ne0$, evaluation yields $\lambda=(H(a_i)/(Nq(a_i)))^2$. Absorb this rational square into $q$, then scale $H,G,q$ by the same rational scalar to make $q$ monic. Thus take $\lambda=1$ and either $q=1$ or $q=x-r$. Since $\deg(cLG^2)\le12$, $H$ has degree $9+\deg q$ and leading coefficient $\pm1$. Choose the monic sign for $H$. There is a unique monic degree-nine $S$ with $\deg(f_0-S^2)\le8$. Compute its nine lower coefficients in descending order by matching degrees 17 through 9. This same $S$ works for all $f_C$ because $\deg L^2=8$. Consequently

$$
 (H-Sq)(H+Sq)=q^2(f_C-S^2)+cLG^2,\qquad
 \deg(H-Sq)\le3-\deg q.
$$

For each of the sixteen sign patterns $\sigma_i\in\{\pm1\}$ interpolate the unique polynomial $T$ of degree at most three satisfying $T(a_i)=\sigma_iN-S(a_i)$. Every identity has $H-Sq\equiv qT\pmod L$ for at least one such pattern, including when $q$ vanishes at a node.

**Which linear multipliers survive?** When $q=1$, the only possible $H$ for this pattern is $S+T$. When $q=x-r$, the cubic coefficient of $\operatorname{rem}_L((x-r)T)$ must vanish. Write

$$
 \beta=[x^3]T,\qquad \alpha=[x^3]\operatorname{rem}_L(xT).
$$

For $\beta\ne0$ take $r=\alpha/\beta$ and $H=Sq+\operatorname{rem}_L(qT)$. If $\deg T=2$, then $\beta=0$ and $\alpha\ne0$, giving no $r$. If $\deg T\le1$, then $H=q(S+T)$. Whenever $q\mid H$, divisibility of the norm identity by $q^2$ implies $q\mid G$ because $L$ is squarefree. Division by $q^2$ reduces this case to $q=1$ and decreases $\deg G$. This also handles $q(a_i)=0$ since then $H(a_i)=0$. In the remaining linear cases, $q\nmid H$ and $r$ is distinct from every node. Thus each sign pattern yields at most two pairs $(H,q)$ for the search.

**How can one list the exceptional $C$?** For each pair form

$$
 J=(H^2-q^2f_0)/L,\qquad W=Lq^2.
$$

The four exact node identities justify polynomial division. The degree estimates above give $\deg J\le8$; here one uses $\deg(H-Sq)\le3-\deg q$ and $\deg(f_0-S^2)\le8$. The remaining equation is $J-\kappa C W=cG^2$. Put $D=\max(\deg J,\deg W)\in[4,8]$. Over $\mathbb Q(C)$ the degree-$D$ polynomial $J-\kappa C W$ is squarefree. Indeed, every root shared by $J,W$ is a simple root of $W$: for a primitive linear case $J(r)=H(r)^2/L(r)\ne0$. Removing their common monic gcd $g$ leaves coprime $U,V$. The generic fiber $U-\kappa C V$ has no zero at a root of $g$: there $V$ is nonzero, and $C$ is transcendental. If $U/V$ is nonconstant, a multiple root would give a zero of the nonzero fixed polynomial $U'V-UV'$. Such a zero is algebraic over $\mathbb Q$, and hence cannot have $U/V=\kappa C$. In the constant case $U,V$ are both constants and the generic polynomial is a nonzero scalar times $g$.

For $q=1$ the actual derivative law implies $\gcd(J,L)=1$ directly. The recursion for $S$ divides only by two and the interpolation for $T$ divides only by node differences. As $N$ is odd and the differences are units, $H$ is integral at the primes of $N$. Differentiating $H^2-f_0=LJ$ at $a_i$, where $H(a_i)=\pm N$, gives $J(a_i)\equiv-f_0'(a_i)/L'(a_i)\pmod N$, a unit.

Take the discriminant in $x$ over $\mathbb Q[C]$. It is nonzero of degree at most $2D-2\le14$ because the discriminant is homogeneous of that degree in the coefficients and each coefficient is affine in $C$. Include also the at most one zero of the generic leading coefficient. For every other rational $C$ the specialization retains degree $D\ge4$. A scalar times a square of that degree has a multiple root, so each solution appears in the list. Factor this univariate polynomial over $\mathbb Q$ to extract all its rational roots.

Filter each candidate by integrality, the original source conditions, and the exact polynomial-square test. For the last test put $P_C=J-\kappa C W$, reject zero, and take $c$ to be its leading coefficient. Exact polynomial square root of $P_C/c$ either returns the monic $G$ or rejects. An integer $C$ preserves the mod-32 and mod-9 data and the prescribed derivatives since the added term is $288NC L^2$. Positivity on $\mathbb R$ can be verified by a rational Sturm test since $f_C$ is monic of even degree; impose any additional preassigned bounds on $C$ explicitly. In a retained irreducible degree-18 field, $G(\alpha)q(\alpha)\ne0$ and $H(\alpha)/G(\alpha)$ squares to $cL(\alpha)$. This certificate uses only public data and therefore preserves the private root fibers.

The list bound is $16\cdot2\cdot(14+1)=480$ before deduplication. Interpolation, discriminants and divisions use bounded-degree rational polynomial arithmetic and give polynomial coefficient bit lengths. The univariate rational factorization and Sturm computations therefore have polynomial bit cost. This constructs the exceptional values in the stated class even when the initial derivative prescriptions are independent. It does not prove that a surviving candidate exists for every input or at any specified rate.

As an exact check of the linear-multiplier and degree-drop branches, use the degree-18 example with $N=95$ in the elliptic certificate, and take $f_0=f-7\kappa L^2$. For the all-positive interpolation signs, the cubic coefficient equation returns $r=4$. The discriminant in $C$ has degree nine. At $C=7$ the residual $J-7\kappa W$ is the constant $24$, giving $G=1$. These particular nodes and exact derivatives constitute an algebraic example. [Polynomial defining the check](elliptic-global-admission.md)

**How often can this bounded certificate occur under the canonical coefficient law?** Suppose the nodes and auxiliary coefficient residues are independent of the fresh private tags $h_i$, and the compiler uses its prescribed least nonnegative CRT lifts. Conditional on the geometry, this particular source satisfies

$$
 \Pr(\text{some integral }C\text{ has a witness with }\deg G\le4)\ll N^{-1}.
$$

The bound includes all positivity-admissible $C$ and allows the choice of $C$ to use the entire public tag tuple. For $q=1$ the bound is $O(N^{-2})$. Both concern witnesses of the given degree.

Indeed, the four-anchor initialization writes $f_0=N^2+L H_0$ and has

$$
 H_0(x)\equiv x^{14}+T_R(x)\pmod N,\qquad \deg T_R<4,\qquad
 T_R(a_i)=R_i^{-1}/L'(a_i)-a_i^{14}\pmod N .
$$

The coefficients of $H_0$ of degree at least four are fixed as integers before the tags: the modulo-$N$ prescription at these degrees is fixed, the auxiliary residues are independent of the tags, and the least CRT lift is deterministic. The final congruence correction at 3 changes only the constant of $H_0$. Consequently the coefficients of $f_0$ of degree at least eight, the polynomial $S$, all interpolants $T$ and all the at most 32 pairs $(H,q)$ are independent of $R$. This reasoning concerns the stated canonical lift law.

Fix a candidate and a prime $s\mid N$. The coefficients of $S$ and $T$ are integral at $s$ by the oddness and difference gates. Multiply $H,q,G$ by a common rational scalar so that $q$ is integral at $s$ with a nonzero reduction. The formula $H=Sq+\operatorname{rem}_L(qT)$ makes $H$ integral at $s$ as well. As $L$ is monic, the exact quotient $(H^2-N^2q^2)/L$ is integral there. A witness gives the polynomial equality over $\mathbb F_s$

$$
 \overline{cG^2}=U-\bar q^2\bar T_R,\qquad
 U=\overline{(H^2-N^2q^2)/L}-\bar q^2 x^{14}.
$$

Indeed the $C$ term vanishes since $s\mid\kappa$ and $C\in\mathbb Z$. The fixed polynomial $U$ is independent of the tags. The left side is integral before reduction. Rescale $G$ to have integral coefficients with at least one unit, absorbing the inverse square scaling into $c$. Its square then has nonzero reduction, so integrality of the product forces the adjusted scalar to be integral. The reduced product is zero or a scalar times a polynomial square.

There are $((s-1)/2)^4$ equally likely polynomials $\bar T_R$ by interpolation at the four distinct nodes and independent uniform unit squares $R_i\bmod s$. Multiplication by the nonzero $\bar q^2$ is injective. In $U-\bar q^2\bar T_R$ all coefficients of degree at least six are fixed and the degree is at most eight. If this fixed high part vanishes, a nonzero scalar square has degree zero, two or four, with $O(s^3)$ possibilities by counting a scalar and a monic root. If the highest fixed degree is six, the scalar is fixed and the monic cubic root has at most $s^3$ possibilities. In degree eight the scalar and the degree-seven coefficient prescribe the cubic coefficient of the monic quartic root, leaving at most $s^3$ possibilities. Odd highest degree gives none. Thus the event costs $O(1/s)$ probability. For $q=1$ all coefficients of degree at least four are fixed. A vanishing high part then gives $O(s^2)$ scalar squares; a nonzero high part with top degree $2k$ for $2\le k\le4$ fixes the leading scalar and successively the first $\min(k,2k-4)$ lower coefficients of the monic root. At most $s^2$ roots remain, giving $O(1/s^2)$ probability. The inclusion of the zero polynomial changes neither estimate.

The necessary reduction events at $p$ and $q$ depend only on their respective CRT tag components once the candidate and geometry are fixed. Those components are independent. Multiplication of the two bounds and the union over the candidate pairs prove the assertions, without any hypothesis on the distribution of global squareclasses.

**Does the probability estimate continue to degree five?** Yes. Under the same source law, the necessary conditions at $p,q$ give $O(1/N)$ for all $\deg G\le5$ and $O(1/N^2)$ if $q=1$. This extension concerns the probability bound. Over $\mathbb Q$ a degree-five numerator leaves two free parameters after the node interpolation, so the 480-value global enumeration above is proved through degree four.

To handle arbitrary rational denominators in the new parameters, fix $s\mid N$ and scale $H,G,q$ together to make $q$ primitive over $\mathbb Z_s$. Use the Gauss valuation $v$ on $\mathbb Q_s(x)$ with $v(s)=1$ and residue field $\mathbb F_s(x)$. The right side $f_C q^2$ has valuation zero. If the two terms on the left had a negative minimum valuation, their valuations would be equal and their initial forms would cancel. Dividing by $G^2$ and scaling by powers of $s$ would then make $\bar L$ a nonzero scalar times a rational-function square, contrary to its four distinct simple roots. Thus $H$ and $cG^2$ are integral. Reduction of the latter as above gives a nonzero scalar $a$ times a square $g^2$: if it reduced to zero, $\bar f_C$ would be a rational-function square, impossible at the simple root $a_i$ where its derivative is $R_i^{-1}$. Denote the reduced multiplier and numerator of the norm by $q_s,h$, with $0\le j=\deg q_s\le1$ and $\deg g\le5$. Normalize $q_s$ to be monic. We have

$$
 h^2-a\bar L g^2=\bar f_C q_s^2,
 \qquad \bar f_C=\bar L(x^{14}+\bar T_R).
$$

The leading term on the right has degree $18+2j>14$, so after a sign choice $h$ is monic of degree $9+j$. Also $h(a_i)=0$ at each node. Let $S_s$ be the monic polynomial part of $\sqrt{\bar f_C}$ at infinity, computed from the coefficients in degrees at least nine, all fixed by the geometry. For $\deg g=5$ we can write $h=S_s q_s+D$ with $\deg D\le5-j$ by subtracting squares at infinity. The four congruences give $D\equiv-S_s q_s\pmod{\bar L}$. For $j=0$ this leaves at most $s^2$ choices of $D$. For $j=1$ there are $s$ possible monic $q_s$ and at most $s$ choices of $D$ for each. Fixing this pair fixes every coefficient of $a g^2$ in degrees at least $4+2j$, because only $-q_s^2\bar T_R$ can vary. In degree ten with $j=0$ these coefficients successively fix the scalar and all five lower coefficients of a monic $g$. For $j=1$ they fix the scalar and four of the lower coefficients, leaving at most $s$ choices. Injectivity in $\bar T_R$ gives $O(s^2)$ tag polynomials with $j=0$ and $O(s^3)$ with $j=1$.

If $\deg g\le4$, the degree-four interpolation proof applies directly over $\mathbb F_s$, taking the cubic interpolation data to be $-S_s(a_i)$ since $h(a_i)=0$. In its linear case $q_s\mid h$ implies $q_s\mid g$ from the equation and squarefreeness of $\bar L$; cancellation reduces to the constant case. Otherwise there is at most one linear multiplier given by the cubic-coefficient equation. The preceding tag counts remain $O(s^2)$ for $j=0$ and $O(s^3)$ altogether. Divide by $((s-1)/2)^4$ and use the two independent CRT components to obtain the stated bounds.

**What changes at the unrestricted degree?** For fixed $c$ and generic $C$ over an algebraic closure, the separable polynomial $f_C$ has eighteen distinct roots away from $L$. There are $2^{18}$ possible lifts $Z$ obtained by choosing one of two points at each root of $f_C$. For each choice with nonzero trace, the inverse trace has four halves on the elliptic curve. These give the possible doubled residual points of the degree-20 norm certificate. For trace zero, the residual linear system is the degree-two system of the map to the $u$-line. A whole fiber in the residual divisor contributes a common factor to both polynomial coefficients of the function and can be cancelled, leaving the degree-18 certificate with constant residual. The same cancellation applies at a double branch fiber. Thus the geometric choices modulo common factors and scalar normalization have finite generic fibers over the coefficient line. The components dominating that line have dimension one. Rational points on those components can supply exceptional coefficients. Finite fibers over each fixed geometric coefficient do not bound the number of rational coefficients or guarantee a rational point over the required input. [Elliptic parameter and norm certificate](elliptic-global-admission.md)
