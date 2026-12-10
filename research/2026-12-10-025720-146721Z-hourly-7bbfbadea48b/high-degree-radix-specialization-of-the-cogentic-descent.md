# A high-degree radix specialization of the Cogentic coefficient sampler

**Scope.** This note checks one proposed specialization and its interface with the published descent algorithm. It neither certifies nor refutes the manuscript's full claimed factoring theorem. No arithmetic experiments were used. The radix proposal and the support audit were developed in discussion with the parent research agent.

## 1. Primary source and scope

The primary source is Cogentic's [*Unconditional Integer Factorization in Time L_N[1/3,O(1)]*](https://github.com/google-research/google-research/blob/4a7bc8ab0bc770e71a259b7966c500496b99010a/cogentic_research_papers/integer_factorization/paper.pdf), pinned to Google Research commit `4a7bc8ab0bc770e71a259b7966c500496b99010a` (25 November 2026). The PDF has 54 pages, 1,072,968 bytes, and SHA-256

```
9ac07593ca90c0f315af0b0214320823a43e7c905e6700948261ebb09a4d537d
```

Page references below are the PDF page numbers, which agree with the printed page numbers. The local `round13_sources/cogentic_audit.md` concerns the different `deterministic_factoring_l34` paper; it is not a certification of this source.

The independently checked elementary input is Proposition 2.2 and its Appendix A proof, pp. 8–9 and 49–50, together with the lattice-box portion of Lemma 4.2(2), pp. 29–30. The latter produces an approximate truncated Laplace law, with stated total-variation error $L_N[2/3,-1/2]$; only its internal uniform lattice-box draw is exact. The additional interfaces examined here are the hybrid weight in Definition 3.4 and Lemma 3.5(1), pp. 18–19; the child ladder in Definition 2.7, p. 12; and Definition 4.5/Lemma 4.6, pp. 38–40. Their general analytic estimates and the final factoring theorem are not certified by this audit.

## 2. An explicit radix basis really improves the sampler

Let $m\ge2$, write $N=\sum_{i=0}^d \nu_i m^i$ with $0\le\nu_i<m$, and allow leading zero digits if a larger $d$ is wanted. Put
\[
 \Lambda=\{c\in\mathbb Z^{d+1}:\sum_{i=0}^d c_i m^i\equiv0\pmod N\}.
\]
For $0\le i<d$, set $u_i=m e_i-e_{i+1}$, and set $v=(\nu_0,\ldots,\nu_d)$. Taking these vectors as matrix columns, we have
\[
 \mathcal B=(u_0,\ldots,u_{d-1},v)\quad\text{is a basis of }\Lambda,
 \qquad |\det\mathcal B|=N. \tag{1}
\]
Indeed, the integer evaluation map $c\mapsto\sum_i c_i m^i$ is surjective. Its kernel has basis $u_i$, by repeated division by $X-m$, and $v$ maps to $N$. Thus the displayed span is exactly the inverse image of $N\mathbb Z$, proving both assertions.

Every row of this basis matrix has absolute row sum at most $2m$. Consequently its centered half-open fundamental cell satisfies
\[
 \mathcal P=\mathcal B[-1/2,1/2)^{d+1}\subset[-m,m]^{d+1}. \tag{2}
\]
The bound is independent of the numerical dimension. This avoids the generic $2^{d/2}G$ cell bound in Proposition 2.2; its hypothesis $g_1^d>N/2$ cannot simply be invoked when $g_1=1$.

For a written affine residue $r\bmod N$, choose $c_0=r e_0$. To sample uniformly from
\[
 (c_0+\Lambda)\cap\prod_{i=0}^d[-R_i,R_i],
\]
draw an integer $x$ uniformly in the box expanded by $m$, reduce $x-c_0$ into $\mathcal P$ using the exact rational matrix $\mathcal B^{-1}$, and accept its affine-lattice representative precisely when that representative belongs to the original box. Each retained representative has exactly $N$ integer preimages in its cell. Thus the accepted distribution is exact uniform. If $R_{\min}\ge C(d+1)m$ for a sufficiently large absolute $C$, elementary cell tiling gives a positive absolute lower bound on acceptance. All matrix arithmetic, random integer draws, and comparisons have cost polynomial in the written dimension and bit lengths. No factorization of $N$ is used.

The paper's layer-cake construction can then be used with this smaller cell. In one coordinate, for $0<\zeta<1$, its radius weights are
\[
 \pi(R)=\zeta^R-\zeta^{R+1}\ (R<W),\qquad \pi(W)=\zeta^W,
 \qquad q(R)\propto(2R+1)\pi(R). \tag{3}
\]
The survival sum has the explicit formula on p. 30, so its radii can be sampled to prescribed dyadic accuracy in time polynomial in their binary descriptions. Mixing exact lattice-box samples cancels the box-volume factors up to their cell-boundary errors. For exact $\zeta=e^{-\alpha}$, deleting radii below $R_0$ replaces the pointwise weight by the capped weight, with
\[
 e^{-(d+1)\alpha R_0}\le
 \frac{\prod_{i=0}^d\zeta^{\max(R_0,|c_i|)}}{\prod_{i=0}^d\zeta^{|c_i|}}
 \le1. \tag{3a}
\]
This holds on the affine lattice itself, so there is no additional factor of $N$ from conditioning. The two analytic losses are therefore $O((d+1)m/R_0)$ and $O((d+1)\alpha R_0)$, besides controllable dyadic rounding errors. This is an approximate Laplace sampler, not an assertion of exact normalized Laplace sampling. For example, take $R_0=\lceil C(d+1)m/\varepsilon\rceil$, $\alpha=\Lambda_0/W$, and $W\ge C\Lambda_0(d+1)R_0/\varepsilon$, with $\Lambda_0\ge1$ polynomial in $d$ and $\log(1/\varepsilon)$; a sufficiently large absolute $C$ pays both analytic errors. Radius CDF errors are made $O(\varepsilon/((d+1)W))$, requiring only $O(\log W+\log d+\log(1/\varepsilon))$ accuracy bits. Choosing $W$ at that scale keeps coefficient bit length $\log m+O(\log d+\log(1/\varepsilon))$. Extra logarithmic factors may be included for concentration. The congruence and the entire coefficient vector are retained jointly.

## 3. The attractive inner norm calculation

Write $L=\log N$ and $Q=L^{1/4}(\log L)^{3/4}$. The proposal is to use
\[
 \log m=\Theta(Q),\qquad d=\Theta(L/Q),\qquad
 \max_i|c_i|=\exp(O(Q)). \tag{4}
\]
Equation (2) makes these coefficient sizes compatible with the sampler. For primitive arguments $|a|,|b|\le d^C$, an elementary bound gives
\[
 \log\max(2,|f(a,b)|)\le O(Q+d\log d)
   =O\bigl(L^{3/4}(\log L)^{1/4}\bigr). \tag{5}
\]
**Conditionally on a validated all-input $L_X[1/3,O(1)]$ factoring algorithm**, factoring one such nonzero norm would cost
\[
 \exp\!\left(O\bigl((\log X)^{1/3}(\log\log X)^{2/3}\bigr)\right)
 =\exp(O(Q)). \tag{6}
\]
This calculation is correct. It is not a validation of that algorithm, nor does it bound the number or support of prime-ideal rows produced by many factorizations. Sign changes in the rational form $a-mb$ would also require adjustments to the paper's positive-integer guards; that bookkeeping does not resolve the support issue below.

## 4. What the descent actually does with the factors

Definition 3.4 uses the positive weight
\[
 \widetilde w_{y,u}(z)=\frac{1}{(4u)!}
 \#\{(m_1,p_1,\ldots,p_{4u-1}):
       m_1\in(y/2,y],\ p_i\text{ prime in }(y/2,y],
       m_1p_1\cdots p_{4u-1}=z\}. \tag{7}
\]
Its support consists only of $y$-smooth integers. Lemma 3.5(1) gives polynomial-time exact evaluation **from a complete factorization of $z$**. Definition 4.5 explicitly calls `FactorPos` before evaluating the weight; those calls are charged in the theorem's final runtime accounting, pp. 48–49.

At an algebraic node $q\in I_j=(Y_{j+1},Y_j]$, the two cofactors $C_\iota=f_\iota(a,b)/q$ and $C_{\iota'}=f_{\iota'}(a,b)$ are accepted with a product of such weights. Their tuned smoothness parameters are at most
\[
 y(j)=Y_{\min(j+2,J)}. \tag{8}
\]
Only after acceptance are the relevant odd-valuation primes above $B$ made into child nodes. Therefore those children lie in $(B,y(j)]$, two ladder rungs lower. At the root, the rational cofactor must pass the $B$-smooth support test and the first algebraic value must pass the $Y_2$-smooth weight.

This does recursively eliminate permitted large-prime rows; it does **not** take an arbitrary completely factored value and append or eliminate all its prime factors at no additional cost. A value outside the support has acceptance weight zero. Merely knowing all its factors does not change that fact. The bounded relation system is obtained using these support restrictions and the other order/character machinery, not from a bound on the cost of individual integer factorizations alone.

In Lemma 4.6, p. 40, the backward step uses the conditional estimate
\[
 \sum_{a\in\mathcal A_{\rm clean}}
       \frac{2}{\mu_t}\,\mathbb E[X_a\mid\text{earlier evaluation values}]<3. \tag{9}
\]
It prevents repeated conditioning losses from multiplying along a descent path. The algorithm still performs the rejection trials in Definition 4.5, and still factors their input integers. Its stated per-node trial budget is $L_N[1/3,2.05]$, charged explicitly on p. 49. Equation (9) is not a normalized sampler for the positive-support set and does not remove the acceptance test (7).

## 5. A deterministic obstruction for the proposed small old arguments

Let $q\nmid b_0$ be a prime dividing $f(a_0,b_0)$, with primitive $v=(a_0,b_0)\ne0$, and let $r=a_0b_0^{-1}\bmod q$. Its root lattice is
\[
 \Lambda_{q,r}=\{(a,b)\in\mathbb Z^2:a\equiv rb\pmod q\}.
\]
It contains $v$, so $\lambda_1(\Lambda_{q,r})\le\|v\|_2$. Lemma 3.6(2), p. 24, defines non-skewness by $\lambda_1\ge\sqrt q/S_{\rm skew}$; Definition 4.5 rejects a skewed node. Hence an accepted descendant reached from this old vector necessarily satisfies
\[
 q\le S_{\rm skew}^2\|v\|_2^2. \tag{10}
\]
In the primary parameter choice, $S_{\rm skew}=\lceil\exp(\tfrac12\widehat\Lambda_{1/3})\rceil$, p. 12. Under a proposed quarter-budget replacement $S_{\rm skew}=\exp(O(Q))$, polynomial-size old arguments therefore cannot support an arbitrary prime as large as the upper norm size in (5). Any such prime violating (10) fails the node's entry guard. This is a necessary inequality for a particular child, not a claim that every useful relation contains a prime near its support cap.

There is also an exact long-direction statement. If $w\in\Lambda_{q,r}$ is independent of primitive $v$, then its integer determinant with $v$ is a nonzero multiple of $q$, and therefore
\[
 q\le|\det(v,w)|\le\|v\|_2\|w\|_2,
 \qquad \|w\|_2\ge q/\|v\|_2. \tag{11}
\]
The known short vector is the old relation. Taking its multiples gives no new primitive direction. For the paper's guarded coefficient class, Lemma 4.2(1), pp. 29–30, proves $M a^d(1-K_\xi^{-1})\le f(a,b)\le M a^d(1+2K_\xi^{-1})$ on its evaluation box, where $a\ge3b>0$. This lower bound is not asserted for every radix-sampled polynomial. Within that guarded class and box, a new long-direction argument raises the logarithmic norm to $\log M+d\log a+O(1)$. If it is used on a prime with $\log q=\Theta(d\log d)$ coming from polynomial-size old arguments, (11) forces $\log a\ge\log q-O(\log d)$ whenever that direction lies in this box. The resulting logarithmic norm is then $\Omega(d^2\log d)$, which exceeds $\log N$ for (4). The promised shrinking recursive input bound is lost on that branch.

Thus the explicit radix basis provides a real sampler gain, and (6) provides a real conditional per-value cost calculation. The missing step is a paired or long-direction construction that supplies sufficiently many independent relations with the required shrinking prime support and non-skew entry conditions at quarter cost. Neither recursive factorization of short-argument values nor backward telescoping supplies that step. No general lower bound on other descent constructions, and no all-input quarter-time factoring algorithm, is inferred.
