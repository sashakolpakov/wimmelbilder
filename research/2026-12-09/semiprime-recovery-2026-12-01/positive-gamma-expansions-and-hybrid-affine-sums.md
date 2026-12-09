# Positive Gamma expansions with binary powers

This note supplies a uniform positive exponential expansion of $(1+x)^{-m}$ for $x\ge0$, with polynomial dependence on precision and $\log m$. It composes with the existing two-dimensional Gaussian acquisition theorem, including hard polygon and lattice restrictions. A hybrid with real positive affine factors uses the bounded-cell Taylor construction in [the companion's real-affine polygon theorem](../fine-relative-grams-for-real-affine-powers-on-lattice-polygons.md). The normalization is explicit and can be enormously worse than the actual joint maximum, including for factor pairs in the concentrated arithmetic bank. No all-input factoring source is claimed.

## 1. A uniform positive expansion

Given a binary integer $m\ge1$ and $p\ge1$, one can construct positive rational weights $w_j$ and positive rational nodes $r_j$, with $\sum_jw_j=1$, such that
\[
 \sup_{x\ge0}\left|(1+x)^{-m}-\sum_jw_j e^{-\pi r_jx}\right|\le2^{-p}. \tag{1}
\]
The list length, bit lengths, and deterministic work are polynomial in $p+\log(m+1)$. Zero rounded weights may be discarded. This is absolute uniform approximation, not relative accuracy in the far tail.

Use the probability measure
\[
 d\mu_m(t)=\frac{t^{m-1}e^{-t}}{(m-1)!}\,dt,
 \qquad (1+x)^{-m}=\int_0^\infty e^{-xt}\,d\mu_m(t). \tag{2}
\]
Set $P=p+12$ and $q=P+4$. The normalized $q$-node Gauss–Laguerre rule has positive weights of total one; its monic degree-$q$ orthogonal polynomial has squared norm $q!(m)_q$, where $(m)_q=m(m+1)\cdots(m+q-1)$. See [DLMF §3.5(v), (3.5.27)](https://dlmf.nist.gov/3.5#E27). The estimates below supply the binary-parameter uniformity, rather than assuming a quadrature oracle.

If $m\ge64q$, the Jacobi matrix has diagonal $m+2j$, $0\le j<q$, and off-diagonals $\sqrt{j(m+j-1)}$, $1\le j<q$. This follows from the Laguerre recurrence, also directly checkable from its polynomial coefficients; see [DLMF Table 18.9.1](https://dlmf.nist.gov/18.9.T1). Every node is at least
\[
 m-2\sqrt{q(m+q)}\ge m/2. \tag{3}
\]
For $x\ge4(P+1)/m$, both the true transform and positive rule are at most $e^{-2(P+1)}$: use $\log(1+u)\ge u/2$ at the threshold $u\le1$, and (3). For $0\le x\le4(P+1)/m$, Hermite interpolation at the Gaussian nodes gives error at most
\[
 \frac{x^{2q}q!(m)_q}{(2q)!}
 \le\left[\frac{16(P+1)^2(m+q)}{m^2(q+1)}\right]^q<(0.26)^q. \tag{4}
\]
Here $q!/(2q)!\le(q+1)^{-q}$, $(m)_q\le(m+q)^q$, and $P+1\le q$. The derivative bound is $|(d/dt)^{2q}e^{-xt}|\le x^{2q}$. Integrating the Hermite remainder uses the squared nodal norm $q!(m)_q$, so unbounded support causes no difficulty. The two regions give error less than $2^{-P}$, with slack.

No factorial of size $m$ is formed in this branch. The monic recurrence has integer coefficients of polynomial bit length in $q+\log(m+1)$. Isolate its simple positive roots and refine them by rational polynomial algorithms. The normalized weights follow from interpolation formulas using only the moments $(m)_j$, $0\le j<q$. Polynomial coefficient and root-separation bounds give polynomial bit acquisition, including weight evaluation. Only degree-$q$ polynomials are involved.

If $m<64q$, its numerical value is $O(P)$. Set $\rho=2^{-P-10}$ and $T=4(m+P+10)$. Omitted lower mass is at most $\rho^m/m!\le\rho$. The upper mass is at most $2^m e^{-T/2}<2^{-P-10}$, by $\mathbb E e^{t/2}=2^m$. These bounds control every $e^{-xt}$, $x\ge0$. Partition $[\rho,T]$ into dyadic panels $[a,\min(2a,T)]$. Their parameter-$2$ Bernstein ellipses lie in $\Re z>0$ and satisfy $|z|\le2T$. Uniformly in $x\ge0$ the integrand in (2) has modulus at most $B=(2T)^m$ there. On each panel use Gauss–Legendre with $d+1$ nodes, where
\[
 d=\left\lceil P+\log_2(B(T+1))+12\right\rceil.
\]
Ellipse polynomial approximation and positive quadrature weights give total error at most $8TB2^{-d}<2^{-P-8}$. Both the number of panels and $d$ are polynomial in $P$. Multiply each positive quadrature weight by the Gamma density at its node. The resulting weights are positive and independent of $x$; their total is within the same small error of one, by setting $x=0$. Here computing $(m-1)!$ is affordable because $m=O(P)$.

Finally round all data. Nodes are at least $m/2$ in the first branch and at least $\rho$ in the second. Uniformly for $x\ge0$,
\[
 \sup_x x e^{-xt}=\frac1{et},\qquad t>0. \tag{5}
\]
Approximate each node by $\pi r_j$, $r_j>0$ rational, with sufficiently small relative error to make the total transform error less than $2^{-P}$. Approximate weights by nonnegative rationals with total error below $2^{-P}$, discard zeros, and divide by their rational sum. The sum is within $O(2^{-P})$ of one; since $0\le e^{-xt}\le1$, renormalizing changes all transforms by $O(2^{-P})$. The slack $P=p+12$ proves (1). Certified elementary functions, root refinement, and weight calculations need polynomial precision: the logarithmic reciprocal of the smallest node is polynomial. All final data are rational with the asserted bit cost.

## 2. The acquired Gaussian terminal

Supply a bounded rational polygon $\mathcal P\subset\mathbb R^2$, a rational quadratic phase $Q$, and a globally nonnegative quadratic $R=\sum_\nu\lambda_\nu\ell_\nu^2$ written as positive rational multiples of rational affine squares. Then
\[
 Z(s)=\sum_{w\in\mathcal P\cap\mathbb Z^2}
 e^{-\pi R(w)}e^{2\pi i(Q(w)+s\cdot w)}                       \tag{6}
\]
is acquired to absolute $2^{-b}$ in polynomial bit work in the written data, rational $s$, and $b$.

This follows directly from the existing [Gaussian-mask construction, §6](../wimmelbilder/notes/gaussian-mask-quadratic-acquisition.md) and [rational Gaussian evaluator](../wimmelbilder/notes/rational-gaussian-theta-acquisition.md). The hard polygon mask has certified whole-lattice absolute error; multiplying by $e^{-\pi R}e^{2\pi iQ}$ does not increase it. Add $R$ to the sum of positive squares in every expanded mask term. Coordinate-mask Gaussians keep each matrix positive definite, even if $R$ is semidefinite. Mask terms have fixed-degree polynomial prefactors and polynomial coefficient heights, exactly as required by the saved evaluator. Many-facet polygons use the paid triangle/segment decomposition with boundary correction already in §6. This acquires a sum on the same points, not a Gaussian or theta oracle.

An explicit injective affine lattice parametrization is allowed: substitute it into the inequalities, affine squares, and phase first. Dimension stays at most two, including lower-dimensional domains. Arbitrary nonlinear or congruence guards require their own paid decomposition; no large residue panel is implicit.

Growing numerical polynomial degree is also paid on this finite domain, without changing the saved infinite-theta fixed-degree theorem. Acquire a coordinate bound $B_0\ge1$ and point-count bound $V\ge1$. All real derivatives of (6) through order $D+1$ have modulus at most
\[
                         V(2\pi B_0)^{D+1}.                 \tag{7}
\]
Real forward differences at rational dyadic step $h$ recover each derivative with error at most $D h$ times (7). For multi-index $\alpha$, there are $(\alpha_1+1)(\alpha_2+1)$ sample values, with total difference coefficient norm $2^{|\alpha|}h^{-|\alpha|}$. Choose $\log_2(1/h)$ polynomial in $b$, coefficient heights, and $D\log(B_0+2)+\log(V+1)$. After dividing by $(2\pi i)^{|\alpha|}$, this recovers each weighted monomial. Sample precision grows by $D\log_2(1/h)+O(D)$, still polynomial. There are polynomially many monomials in dimension two. Thus every written rational polynomial weight of numerical degree $D$ is acquired in $\operatorname{poly}(D,b,\text{input})$ work using only fixed-degree mask calls at changed rational phases.

## 3. Positive quadratic factors and a real-affine hybrid

Fix the number $k$ of quadratic factors. Supply $Q_i=q_i+R_i$, with positive rational $q_i$ and $R_i$ a written rational sum of positive multiples of affine squares. The global decomposition is essential. For positive binary $m_i$, put
\[
               H(w)=\prod_{i=1}^k(q_i/Q_i(w))^{m_i}\in(0,1]. \tag{8}
\]
Apply (1) with accuracy $2^{-p}$ to $x=R_i(w)/q_i$. Tensoring the probability lists gives positive weights of total one and Gaussians $e^{-\pi\sum_i r_{ij}R_i/q_i}$. Exact and approximate factors are all in $[0,1]$, so pointwise product error is at most $k2^{-p}$ on all real $w$. With point bound $V$, take $p=b+\lceil\log_2(kV+1)\rceil+O(1)$. The terminal (6) acquires the polygon sum of $H$ to absolute $2^{-b}$. The term count is $\operatorname{poly}(p+\text{input})^k$; fixed $k$, not only fixed physical dimension, is used. A polynomial mark adds its coordinate bound and the numerical-degree terminal of §2.

For a genuine hybrid, supply a physical bounding rectangle containing all admitted sites, and let $F=\prod_j A_j^{-e_j}$, with rational real affine $A_j$ positive at its corners and binary $e_j\ge1$. Tighten coordinate bounds to their integer endpoints (return zero if empty), then translate by the integer lower corner to $[0,n_1]\times[0,n_2]$. Keep the Taylor panels in these physical coordinates, where positivity is known. For a lattice coset, intersect each physical panel with the physical domain first, and pull back only its Gaussian/polynomial sum to the supplied lattice coordinates as in §2. No positivity in an enclosing lattice-coordinate rectangle is needed. Acquire $U$ with $\log\max_{\text{corners}}F\le U\le\log\max F+1/8$ on the tightened physical box by [the real-affine supplier](binary-power-real-affine-sums-by-midpoint-abel-plana.md). Then the polygon/coset sum of
\[
                              e^{-U}F(w)H(w)                \tag{9}
\]
is acquired to absolute $2^{-b}$ in polynomial work for fixed $k$. This does not apply Abel–Plana directly to a Gaussian, which can grow on vertical lines.

Here is the hybrid step, using the companion's bounded-cell Taylor construction. Partition each coordinate's integers into boundary singletons and bilateral dyadic intervals: on the left intersect $[2^j,2^{j+1}-1]$ with $[1,\lfloor n/2\rfloor]$; on the right reflect under $x\mapsto n-x$ and retain $x>\lfloor n/2\rfloor$. Each nonsingleton interval has center $c$, radius $r$, and disk $|z-c|\le2r$ strictly inside the real-part bounds. The normalized affine product is bounded by one on products of these disks. In normalized coordinates its Taylor coefficients have modulus at most $2^{-a-b}$. Keeping both coordinate degrees at most $d=b+\lceil\log_2 V\rceil+O(1)$ gives a uniformly small error independent of numerical $e_j$.

Acquire those jets by multiplying truncated binomial series $(1+\alpha u+\beta v)^{-e_j}$ through total degree $2d$, then multiplying by the normalized center value. Binomials $\binom{e_j+a-1}{a}$ have $O(d\log(e_j+2d))$ bits. There are only $(d+1)^2$ retained monomials and polynomial coefficient heights. The center value is computed through guarded real logs, with safe underflow after allowing for the coefficient-height bound. Intersect the disjoint panels with the supplied polygon/coset; multiply each polynomial jet by each Gamma Gaussian and use §2. Since both normalized affine and quadratic factors are at most one, the uniform errors add. All lists, panels, phase calls and precision guards are charged. Polynomial marks require their additional value bound and numerical degree.

## 4. The normalization invoice and the actual bank

For the unnormalized product $F\prod_iQ_i^{-m_i}$, the scale removed from (9) is
\[
                             C=e^U\prod_iq_i^{-m_i}.          \tag{10}
\]
Original absolute error $2^{-b}$ requires normalized precision at least $b+\max(0,\lceil\log_2 C\rceil)+O(1)$. Although $\log C$ has a short binary representation, its numerical value can be exponential in the input. Relative original error instead requires a lower bound on the normalized total. For example, if an admitted point simultaneously attains the affine corner maximum and every $R_i=0$, that total is at least $e^{-1/8}$. This is a sufficient structural case, not a presumed property of an arithmetic bank.

The loss can occur while the actual product is bounded by one. For rational $\delta>0$, let
\[
 Q_\pm(z)=(1\pm\delta z)^2+(\delta z)^2
 =\tfrac12+2\delta^2\bigl(z\pm(2\delta)^{-1}\bigr)^2.
\]
Both global minima are $1/2$, but
\[
 Q_+(z)Q_-(z)=1+4\delta^4z^4,\qquad
 W(z)=(Q_+Q_-)^{-m}\le1,\qquad W(0)=1.                       \tag{11}
\]
The individual normalization (8) yields $4^{-m}W$. A constant-accuracy original reading from this certificate needs $\Theta(m)$ precision bits, even though the joint maximum is one. These positive-quartic pairs occur in [the explicit binary-power bank](binary-powers-of-affine-factors-and-product-concentration.md). Its remaining real affine factors are handled by the hybrid, but their separate corner scale is charged too. Thus the note does not acquire that bank's single weighted factoring scalar at the desired cost.

The Gamma/Feynman identity alone does not control a jointly centered parameter integral or its relative precision. The source proved here is a positive subclass and a hybrid with actual hard-domain access. Equation (11) identifies the normalization failure of this construction, not an impossibility theorem for every shared-mixture algorithm, approximate representation, or direct scalar evaluation.
