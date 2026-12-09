# Singular series of saturated quaternion kernels

Status: reviewed research source, 9 December 2026.

This note acquires the arithmetic local-density product for an actual saturated codimension-four lattice. It includes primes dividing an unfactored discriminant and targets of arbitrarily high prime valuation. For rank at least twelve, every nonzero product is bounded above and below by absolute constants. The numerical cutoff for absolute or relative $2^{-b}$ precision is only $2^{O(b/d)}$, where $d$ is the lattice rank. This is a local-density operation, not an estimate of the individual theta coefficient or a normalized short-shell sampler.

## 1. Input and output

Let $L\subset\mathbb Z^{d+4}$ be a supplied saturated rank-$d$ lattice, $d\ge12$, with an integral basis matrix $K$. Put $G=K^tK$, $Q(z)=z^tGz$, and let $h\ge1$ be a binary integer. Saturation can be checked by Smith normal form. In the quaternion application, $L=\ker_{\mathbb Z}A_U$, where $A_U$ is the rank-four integer matrix for $H(\cdot,U)$ and $U\ne0$. An integer kernel basis is acquired by integer linear algebra. No factors of $\Delta=\det G$ are supplied or computed. Let $B$ denote the total written bit length of $K,h$, or of a supplied constraint matrix from which $K$ is computed.

For a prime $p$, define

$$
R_p(a)=\#\{z\bmod p^a:Q(z)\equiv h\pmod{p^a}\},\qquad
\sigma_p=\lim_{a\to\infty}p^{-a(d-1)}R_p(a),\qquad
\mathfrak S=\prod_p\sigma_p. \tag{1}
$$

For every integer precision $b\ge1$, there is a deterministic algorithm which either certifies $\mathfrak S=0$, or returns a positive rational $M_b$ satisfying both

$$
|M_b-\mathfrak S|\le2^{-b},\qquad |M_b/\mathfrak S-1|\le2^{-b}, \tag{2}
$$

in $Y\operatorname{poly}(d,B,b)$ bit operations, where one may take

$$
Y=\max\left(4,\;2^{\left\lceil 2(b+8)/(d-8)\right\rceil}\right). \tag{3}
$$

The zero case occurs exactly when every diagonal entry of $G$ is even and $h$ is odd. Otherwise

$$
\frac12<\mathfrak S<3. \tag{4}
$$

Thus this result has no unpriced small singular-series denominator. At $b=O(d\log\log N)$, the numerical prime cutoff is polynomial in $\log N$; the polynomial dependence on $d$ is explicit in the counting terminal below.

## 2. A rank bound at every prime

Saturation lets an integral basis of $L$ extend to a basis of $\mathbb Z^{d+4}$. Therefore the columns of $K\bmod p$ span a $d$-dimensional subspace $W_p\subset\mathbb F_p^{d+4}$ at every prime. The ambient dot product is nondegenerate, also at $p=2$, and $\dim\operatorname{rad}(W_p)=\dim(W_p\cap W_p^\perp)\le4$. Consequently

$$
\operatorname{rank}(G\bmod p)\ge d-4. \tag{5}
$$

This statement does not require $p\nmid\Delta$, a primitive quaternion coordinate, or a bound on the valuations of $\Delta$. Set $k=d-4\ge8$ and $\kappa=k/2-1=(d-6)/2\ge3$.

For every $a\ge1$, finite additive orthogonality, grouped by the conductor of the additive character, gives

$$
p^{-a(d-1)}R_p(a)=1+\sum_{j=1}^{a} A_{p^j},\qquad
A_{p^j}=p^{-jd}\sum_{t\bmod p^j}^{*}e(-th/p^j)
                  \sum_{z\bmod p^j}e(tQ(z)/p^j). \tag{6}
$$

For odd $p$, (5) splits off a unimodular $k$-dimensional quadratic block over $\mathbb Z_p$. Its complete quadratic sum at a unit character has absolute value $p^{jk/2}$. Bound the other $d-k$ variables trivially. Hence

$$
|A_{p^j}|\le p^{-j\kappa},\qquad
|\sigma_p-1|\le\frac{p^{-\kappa}}{1-p^{-\kappa}}. \tag{7}
$$

Every odd local factor is positive. This bound includes all unknown discriminant primes and all target valuations.

## 3. The prime two and absolute lower bounds

For a unit $t\bmod2^j$, write $S_j(t)=\sum_z e(tQ(z)/2^j)$. Differencing and orthogonality yield

$$
|S_j(t)|^2\le 2^{jd}\#\{u\bmod2^j:2Gu\equiv0\pmod{2^j}\}.
$$

At least $k$ Smith invariant factors of $G$ are odd by (5). The cardinality on the right is at most $2^{j(d-k)+k}$. For $j\ge2$, summing over the $2^{j-1}$ unit characters therefore gives

$$
|A_{2^j}|\le 2^{-(j-1)\kappa}. \tag{8}
$$

At conductor two, $Q(z)\bmod2=\sum_i G_{ii}z_i\bmod2$. Thus $A_2=0$ if some $G_{ii}$ is odd; otherwise $A_2=(-1)^h$. In the latter case an odd $h$ has no representation at any level and $\sigma_2=0$. In all other cases, (8) gives

$$
\frac67\le\sigma_2\le\frac{15}{7}. \tag{9}
$$

For odd primes put $\delta_p=p^{-\kappa}/(1-p^{-\kappa})$. Since $\delta_p\le1/26$,

$$
\sum_{p\ge3}|\log\sigma_p|
\le\frac{26}{25}\sum_{p\ge3}\delta_p
\le\frac{27}{25}\sum_{n\ge3}n^{-3}
\le\frac1{10}. \tag{10}
$$

The last inequality uses $\sum_{n\ge3}n^{-3}\le1/27+\int_3^\infty x^{-3}dx=5/54$. Equations (9)–(10) imply (4). They prove absolute convergence as well as the claimed exact parity test.

## 4. Exact finite counts, with no determinant valuation

The following stabilization guard applies to every integral symmetric $G$ and nonzero target $h$, independently of (5). Fix $p$, put $e=v_p(2h)$, and take

$$
a_p=2e+3. \tag{11}
$$

Then $\sigma_p=p^{-a_p(d-1)}R_p(a_p)$. To see this, partition $\mathbb Z_p^d$ into balls modulo $p^{e+1}$. If a ball contains a solution modulo $p^a$, $a\ge a_p$, the identity $z\cdot\nabla Q(z)=2Q(z)$ shows that its gradient valuation $s=\min_i v_p((2Gz)_i)$ is at most $e$. This valuation is constant on that ball. For a representative $z_0$, write

$$
Q(z_0+p^{e+1}y)-h
=Q(z_0)-h+p^{e+1+s}\left(c\cdot y+p^{e+1-s}Q(y)\right),
\qquad c=p^{-s}(2Gz_0). \tag{12}
$$

Some entry of $c$ is a unit. A contributing ball must have $p^{e+1+s}\mid Q(z_0)-h$. After division by this power, the polynomial in (12) has a unit partial derivative everywhere. Ordinary nonsingular lifting then multiplies its solution count by $p^{d-1}$ per further digit. The free unused digits in $y$ have constant multiplicity. Thus the normalized contribution of each ball is constant for $a\ge a_p$, proving (11). Balls with no solutions at that level never contribute later. This argument includes $p=2$, since the quadratic remainder in (12) has a coefficient divisible by $p$.

Dubey–Holenstein's [full primary version, Theorem 24](https://arxiv.org/pdf/1404.0281) counts all solutions modulo a supplied $p^a$ in

$$
O\bigl(d^{1+\omega}\log a+d a^3+d\log p\bigr)
$$

ring/integer operations. Their block diagonalization and valuation-symbol dynamic program include the dyadic binary blocks. Their §5.6 also supplies the alternative safe guard $a=1+v_p(8h\det G)$; (11) avoids that determinant valuation. We need only exact counting, not the randomized sampling extension. Counts have at most $da\log_2p+1$ bits, and modular entries at most $a\log_2p$ bits. Thus the displayed algorithm has polynomial bit cost here, without exponential or ineffective rank constants.

## 5. Prime cutoff and precision

Sieve the primes $p\le Y$, evaluate each $\sigma_p$ exactly by (11), and multiply the resulting rational numbers. If the parity test fails, return zero immediately. Otherwise define

$$
M_Y=\prod_{p\le Y}\sigma_p.
$$

All valuations in (11) are obtained by division by these listed primes. For $p>Y\ge3$, (7) gives the certified bound

$$
\left|\log\frac{\mathfrak S}{M_Y}\right|
\le \eta_Y:=\frac{2}{\kappa-1}Y^{1-\kappa}. \tag{13}
$$

This uses the convergent sum over all integers above $Y$, not information about which such primes divide $h\Delta$. The same bounds as (9)–(10) give $1/2<M_Y<3$. The chosen $Y$ ensures $\eta_Y\le2^{-b-8}$. Thus the explicitly rational interval

$$
M_Y(1-2^{-b-6})\le\mathfrak S\le M_Y(1+2^{-b-6}) \tag{14}
$$

is valid, also when $d$ is odd. Returning $M_b=M_Y$ satisfies both inequalities in (2), with spare constant bits. The exact product's denominator length is at most $(d-1)\sum_{p\le Y}a_p\log_2p$, and each individual factor has $\operatorname{poly}(d,B,b)$ bits. A balanced product tree with fast integer multiplication forms the unreduced numerator and denominator in $Y\operatorname{poly}(d,B,b)$ bit operations; reduction is unnecessary. Together with sieve work and exact counting, this proves the stated invoice. Feasibility and the lower bound are uniform in every supplied kernel, so no distributional assumption on $U$ enters.

## 6. What remains at the actual short height

The usual positive-definite real factor $\pi^{d/2}h^{d/2-1}/(\Gamma(d/2)\sqrt\Delta)$ can also be evaluated to written precision. Multiplying it by (1) does not price the individual coefficient $\#\{w\in L:|w|^2=h\}$. Browning–Dietmann's [primary Proposition 1 and Theorem 5](https://arxiv.org/pdf/math/0603358) give a weighted circle-method error, for entry height $H=\max|G_{ij}|$, of scale

$$
O_{d,\epsilon}\!\left(H^{d/2+\epsilon}h^{(d-1)/4+\epsilon}\right),
$$

against a main term of scale $\mathfrak S h^{d/2-1}/\sqrt\Delta$. Even optimistically suppressing epsilon losses and treating the rank-dependent constants as paid, the displayed sufficient threshold has scale $(\Delta H^d)^{2/(d-3)}$. Hadamard's inequality $\Delta\le d^dH^d$ makes this threshold at least $\Delta^{4/(d-3)}/\operatorname{poly}(d)$. When $\Delta\asymp N^4$, this is $N^{16/(d-3)}$ up to rank factors, beyond the current height $h\asymp N^{4/d}$. This compares the stated sufficient certificate, not the true error or other algorithms.

Jones's [2025 weighted theorem](https://link.springer.com/article/10.1007/s40687-025-00544-4), Theorem 1.1, retains substantial level and coefficient dependence, including $\ell^{d/2}$ in its displayed errors; its unweighted Corollary 1.6 again permits the implied constant to depend on the form. Neither source supplies a growing-rank normalized sampler at this height. An average over the actually acquired $U$-law would be a different theorem, not invoked here.

Local modular solution sampling does not impose the real short-shell constraint, and a precise local product does not yield pointwise theta cancellation. This operation removes the unknown-large-prime local-density inventory. Archimedean error, fine integer-count precision where required, and correct global normalization remain separate work. The actual laws and heights being tested are those in [the radius-dependent reverse source](stationary-reverse-enumeration-without-a-free-completion-block.md) and [the spherical-average refinement](spherical-averaging-for-quaternionic-reverse-enumeration.md).

Review receipt: the complete 10,284-byte draft (SHA-256 `94d1aff43db70fc5ae3017d9be4619c0c434c5315ce554a463526f96a6ff9a07`) passed author, ROOT, and independent structured-frame reviews. The independent reviewer also opened all three cited primary theorem sections; ROOT separately checked the exact-count theorem. Publication changes only this status and receipt. No experiments or heuristic local-density assumptions were used.
