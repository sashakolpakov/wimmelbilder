# A degree-six multiplier on four independent tags

Let $N=pq$ with distinct primes greater than five. Use four independent uniform unit squares $R_i$ and four nodes chosen independently of them, with all node differences invertible modulo $N$. Write $L=\prod_{i=1}^4(x-a_i)$. Consider the four-anchor lift $f_C=f_0+288NC L^2$ for integer $C$. The probability of any rational identity

$$
 H^2-cLG^2=f_C Q^2,\qquad c\ne0,\quad G\ne0,\quad
 \deg G\le6,\quad 0\ne Q,\quad\deg Q\le1
$$

is $O(1/N)$ under the following residue prescription at $s=p,q$:

$$
 f_C\equiv L(x)(x^{14}+T(x))\pmod s,\qquad
 \deg T<4,\qquad T(a_i)= R_i^{-1}/L'(a_i)-a_i^{14}\pmod s .
$$

This includes adaptive integer choice of $C$. The constant is absolute. The argument uses only the displayed reductions, so changes to integer coefficient lifts preserving these reductions have the same bound. A rational scalar on the right is absorbed into $Q$ by evaluation at a node where $Q$ is nonzero. The unrestricted Riemann–Roch certificate allows $\deg G\le8$. [Degree-18 certificate](elliptic-global-admission.md) · [Degree-five reduction and Gauss valuation](bounded-multiplier-exceptional-values.md)

**Which four parameters remain after reduction?** At $s$ the interpolants $T$ have $((s-1)/2)^4$ equally likely values. Make $Q$ primitive over $\mathbb Z_s$ by common scaling. Negative Gauss valuations cannot cancel on the left, because $L$ has four distinct simple roots modulo $s$ and therefore is not a scalar square in $\mathbb F_s(x)$. Thus $H$ and $cG^2$ have integral coefficients. The latter reduces to a nonzero scalar times a square; vanishing would make $L(x)(x^{14}+T)$ a rational-function square despite its simple roots $a_i$. Normalize the reduction $q$ of $Q$ to be monic, set $j=\deg q\in\{0,1\}$, and take the reduced polynomial $g$ monic. The new case is $\deg g=6$. Lower degrees have $O(s^3)$ admissible tag polynomials by the finite-field degree-five argument. All further polynomials are over $\mathbb F_s$.

Let $S$ be the monic polynomial part of $\sqrt{Lx^{14}}$ at infinity, of degree nine, so that $\deg(S^2-Lx^{14})\le8$. The reduced $h$ can be chosen monic with $\deg h=9+j$ because $\deg(Lg^2)=16<18+2j$. All $a_i$ are roots of $h$. Subtraction of squares gives $\deg(h-Sq)\le7-j$. Therefore write

$$
 h=h_0+LW,\qquad h_0=Sq+\operatorname{rem}_L(-Sq),\qquad
 \deg W\le3-j .
$$

For $j=0$ there are four coefficients of $W$. For $j=1$ there are three and the root $r$ of $q=x-r$. Define

$$
 J=(h^2-Lx^{14}q^2)/L
   =J_0+2h_0W+LW^2,\qquad J_0=(h_0^2-Lx^{14}q^2)/L .
$$

These are polynomials since $L\mid h_0,h$. A solution requires $J=a g^2+q^2 T$. Its degree is twelve, with $a=2[x^{3-j}]W\ne0$. The coefficients in degrees 12 through 6 determine the monic $g$ uniquely, recursively dividing by $2a$. They are independent of $T$ because $\deg q^2 T\le5$. Its coefficients are rational functions of the four parameters, of uniformly bounded degrees, with denominators powers of $2a$. The recurrence has six steps. Each admissible parameter tuple therefore determines at most one $T$.

**What does evaluation at the denominator root impose?** For $j=1$, write $W=w_2x^2+w_1x+w_0$. Evaluation at $x=r$ requires

$$
 h(r)^2=2w_2 L(r)g(r)^2.
$$

This cannot be an identity in $\mathbb F_s(r,w_0,w_1,w_2)$. The $w_0$ coefficient of $h(r)$ is $L(r)\ne0$, while $2w_2L(r)$ has odd valuation along $w_2=0$. Clearing the bounded powers of $2a$ yields a nonzero polynomial of bounded total degree. Its zero set contains all valid tuples, including those with $r=a_i$, and has cardinality $O(s^3)$ by the elementary polynomial zero bound.

**Which constraint survives without a denominator?** For $j=0$, set $z=1/x$ and form the power series

$$
 (J/(a x^{12}))^{1/2}=1+\sum_{i\ge1}b_i z^i
$$

by successive coefficient comparison with constant one. Since $\deg T\le3$, a solution requires $b_8=0$: modulo $z^9$ the series equals $g/x^6$, which has degree six in $z$. To prove nonvanishing over the parameter field specialize $W=t x^3$, with $t$ an indeterminate. The normalized radicand is exactly

$$
 h_0/x^9 + (t/2)z^2(L/x^4) + (1/(2t)) z^{12}J_0 .
$$

The first summand has constant one and is independent of $t$. The positive $t$ term starts with $(t/2)z^2$, and the inverse $t$ term starts at degree at least four in $z$ since $\deg J_0\le8$. In the unique square root the coefficient of $t^4 z^8$ is therefore $\binom{1/2}{4}/2^4=-5/2048$, nonzero for $s>5$. Indeed four positive-$t$ factors already require degree eight, so no nonconstant term of either other summand contributes. This fourth coefficient follows by squaring the truncated power series and uses only powers of two as denominators. Hence $b_8$ is a nonzero rational function of the four original coefficients of $W$. Clearing powers of $2a$ gives another polynomial zero set of bounded degree and cardinality $O(s^3)$.

Thus both cases lose at least one power of $s$ against the four independent input tags. The necessary events at $p$ and $q$ depend only on their respective reductions and the fixed geometry. CRT independence gives $O(1/p)O(1/q)=O(1/N)$. The stronger $O(1/N^2)$ bound for a constant multiplier was proved through degree five. Degrees seven and eight in the full certificate, and changes to the residue prescription itself, require further arithmetic estimates.
