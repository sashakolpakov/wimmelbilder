# A degree-20 certificate for four original anchors

Let $a_1,\ldots,a_4$ be the distinct nodes of the simultaneous-anchor construction, $L(x)=\prod_i(x-a_i)$, and $f\in\mathbb Z[x]$ the monic irreducible polynomial of degree 18 with $f(a_i)=N^2$. Set $K=\mathbb Q(\alpha)$, $f(\alpha)=0$. Global admission means $L(\alpha)\in\mathbb Q^\times K^{\times2}$. [Four original anchors](simultaneous-original-anchors.md) · [Decision and extraction for a given product](rational-twist-admission.md)

**Which elliptic divisor must exist?** For $c\in\mathbb Q^\times$, let $E_c$ be the smooth completion of $y^2=cL(x)$ and take the branch point $O=(a_1,0)$ as its group origin. Over the degree-18 point $(f)$ of the $x$-line the fiber has algebra $K[y]/(y^2-cL(\alpha))$. A root in $K$ gives two closed points of degree 18 on $E_c$, each mapping isomorphically onto $(f)$. Otherwise the fiber is one closed point of degree 36. Thus admission is equivalent to a degree-18 lift for at least one rational $c$.

**What do the four norm values prove?** Suppose that $Z$ is one such lift, viewed as an effective rational divisor of degree 18. The class $S=[Z-18O]$ in $E_c(\mathbb Q)$ is twice a rational point. Indeed, for $j=2,3$, let $h_j=(x-a_j)/(x-a_1)$ and $T_j=(a_j,0)$. One has $\operatorname{div}(h_j)=2T_j-2O$, and the $T_j$ form a basis of the rational two-torsion. These functions give the two Kummer coordinates on good degree-zero divisors, up to choice of basis. In the cubic coordinate $u=1/(x-a_1)$ they are scalar multiples of the usual linear functions vanishing at $T_j$. Their constant factors cancel on degree-zero divisors. [Elliptic two-descent with full rational two-torsion, §10](https://math.mit.edu/~poonen/f01/weakmw.pdf#page=8)

Choose rational $b$ away from all nodes and roots of $f$. The degree-two fiber $\pi^*(b)$ is linearly equivalent to $2O$ because $a_1$ is a branch value. On the divisor $Z-9\pi^*(b)$ the two coordinates are

$$
 \frac{f(a_j)}{f(a_1)}h_j(b)^{-18}=h_j(b)^{-18},\qquad j=2,3.
$$

Both are rational squares. Injectivity of the Kummer map on $E_c(\mathbb Q)/2E_c(\mathbb Q)$ gives $S=2T$ for some $T\in E_c(\mathbb Q)$. This calculation starts with $Z$. The identities $f(a_j)=N^2$ furnish its norm evaluations conditional on a lift.

**How small a polynomial identity suffices?** Set

$$
 u=\frac{1}{x-a_1},\quad v=\frac{y}{(x-a_1)^2},\quad
 P_3(u)=\prod_{i=2}^4(1+(a_1-a_i)u),\quad
 F_{18}(u)=u^{18}f(a_1+1/u)/N^2.
$$

Then $E_c$ has cubic equation $v^2=cP_3(u)$ with origin $O$ at infinity. The polynomial $F_{18}$ is monic and irreducible because $f(a_1)=N^2\ne0$ and the change of variable generates the same degree-18 residue field. Admission holds **if and only if** there are $c,\lambda\in\mathbb Q^\times$ and $H,G,\ell\in\mathbb Q[u]$ with

$$
 H^2-cP_3 G^2=\lambda F_{18}\ell^2,\qquad
 \deg H\le10,\quad \deg G\le8,\quad 0\ne\ell,\quad \deg\ell\le1.
$$

For necessity, $S=2T$ implies that $Z+2(-T)-20O$ is a principal rational divisor, where $(-T)$ denotes the point inverse to $T$. A rational function with that divisor can be chosen over $\mathbb Q$ since the divisor is rational and the curve has a rational point. If $T=O$, use $Z-18O$. The functions $u,v$ have respective pole orders 2 and 3 at $O$. Riemann–Roch gives a basis of $\mathcal L(20O)$ consisting of $1,u,\ldots,u^{10}$ and $v,vu,\ldots,vu^8$. Write the function as $H+vG$. Its norm to $\mathbb Q(u)$ has zeros at $(F_{18})$ with multiplicity one and at $u(-T)$ with multiplicity two when $T\ne O$. This follows by pushing the divisor to the line, also when $T$ is a two-torsion point. Thus one can take $\ell=u-u(T)$ or $\ell=1$. Conversely, irreducibility and odd valuation at $F_{18}$ exclude $G=0$. Its degree bound gives $G\ne0\bmod F_{18}$, and $v=H/G\bmod F_{18}$ provides a lift. Recover $y=v/u^2$ at $x=\alpha$.

**Can the certificate itself be recovered with bounded work?** For the supplied $f$ and $L(\alpha)$ the quadratic-subfield algorithm decides admission and returns $c,y$ with $y^2=cL(\alpha)$ on admission. Express $v=u^2 y$ by its residue $V(u)$ of degree less than 18, using rational linear algebra between the two power bases. Now impose $H+VG\equiv0\bmod F_{18}$ on the 20 coefficients of $H,G$. This space equals $\mathcal L(20O-Z)$, of dimension two by Riemann–Roch for a degree-two divisor on a genus-one curve. Compute its basis by rational elimination. Parameterize the pencil by $[s:t]$; reduction modulo $F_{18}$ makes the following division exact for every member:

$$
 (H_{s,t}^2-cP_3G_{s,t}^2)/F_{18}
       =A(s,t)u^2+B(s,t)u+C(s,t).
$$

Each coefficient is a binary quadratic form. A nonzero member has nonzero norm, since $cP_3$ has simple roots and is nonsquare in $\mathbb Q(u)$. The residual polynomial is a rational scalar times a square of degree at most one precisely when $B^2-4AC=0$, including the constant case. The trace argument gives a rational projective zero of this binary quartic. Test $[1:0]$, and factor its dehomogenization over $\mathbb Q$ to find a rational zero if needed. If the quartic is identically zero, any rational parameter works. The input conversion, fixed-size linear elimination, polynomial division and univariate rational factorization have polynomial bit cost in the written input and returned certificate of the quadratic-subfield algorithm. This gives the bounded Riemann–Roch identity for each admitted field. [Polynomial-bit quadratic-subfield test](rational-twist-admission.md)

For an exact example with a nonconstant multiplier, take $a_i=0,1,2,3$, $N=95$, $c=24$ and $B(x)=95(x-4)+L(x)(1-5(x-4)+(x-4)^6)$. The polynomial $f=(B^2-24L)/(x-4)^2$ is monic of degree 18, has irreducible reduction modulo 199 and has $f(a_i)=9025$. Here $H=u^{10}B(1/u)$, $G=u^8$ and $\ell=1-4u$ satisfy the identity with $\lambda=9025$. Rational elimination gives a two-dimensional pencil, whose residual discriminant has four rational projective zeros. This example checks the bounded polynomial identity with a linear residual factor. Its nodes and polynomial were chosen independently of the simultaneous derivative source.

**Which Jacobian class governs admission before the lift is known?** On the different curve $X:Y^2=f(x)$ of genus eight, monicity gives two rational points $\infty_+,\infty_-$ above infinity. Take $P_i=(a_i,N)$ and put

$$
 D=[\textstyle\sum_i P_i-4\infty_+],\qquad B_\infty=[\infty_--\infty_+]
 \quad\text{in }J_X(\mathbb Q).
$$

The $x-T$ map to $K^\times/(K^{\times2}\mathbb Q^\times)$ sends $D$ to $[L(\alpha)]$ because it evaluates to $a_i-\alpha$ on $P_i$ and kills a rational point at infinity. Poonen–Schaefer's Theorem 11.3 applies to the smooth double cover of characteristic zero unramified above infinity with a rational degree-one class $\infty_+$. Their $\phi$ acts as doubling for a double cover, and their fiber divisor $\mathbf m$ is $\infty_++\infty_-$. Thus the kernel on $J_X(\mathbb Q)/2J_X(\mathbb Q)$ is generated by $[\mathbf m-2\infty_+]=B_\infty$. This generator is allowed to vanish modulo doubling. In particular,

$$
 L(\alpha)\in\mathbb Q^\times K^{\times2}
 \quad\Longleftrightarrow\quad
 D\in2J_X(\mathbb Q)\quad\text{or}\quad D-B_\infty\in2J_X(\mathbb Q).
$$

[Poonen–Schaefer, Proposition 5.1](https://math.mit.edu/~poonen/papers/descent.pdf#page=8) · [Theorem 11.3](https://math.mit.edu/~poonen/papers/descent.pdf#page=23)

One rational function is supplied by the construction. Write $f-N^2=LH_0'$ with $\deg H_0'=14$, and let $Z_H$ be the divisor of its residual roots at $Y=N$, counted with multiplicity. Then

$$
 \operatorname{div}(Y-N)=\sum_i P_i+Z_H-9(\infty_++\infty_-).
$$

The resulting relation in $K$ is $L(\alpha)H_0'(\alpha)=-N^2$. It exchanges the original product for the degree-14 residual up to rational squareclass. The outstanding fixed-input probability is that $D$ or $D-B_\infty$ has a rational half under the actual derivative and coefficient law.
