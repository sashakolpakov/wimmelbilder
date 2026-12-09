# Uniform quaternion frames with a fixed short-tail height

Status: reviewed research source, 9 December 2026.

This is an exact jointly uniform two-column frame source with integer prefixes and a primitive three-row Hurwitz completion. A common ellipsoid proposal and the completion's equal-point ticket give polynomial expected bit cost, without evaluating a conditional normalizer. It does not infer a subsequent rank-reconditioning law, useful discriminant action, or factoring probability.

Use the right Hurwitz convention $\langle x,y\rangle=\sum_i\overline{x_i}y_i$. Write $\mathcal O$ for the Hurwitz order and $\mathcal O_L=\mathbb Z[i,j,k]$. Supply

$$
r=4k\ge4,\quad h=4^e,\quad h_0=4^a,\quad 0\le a\le e,
\quad N\text{ positive and odd},\quad N\ge2^{20}r^3h/h_0. \tag{1}
$$

The output set comprises triples $(\gamma,U,C)$ with

$$
\begin{gathered}
\gamma,U\in\mathcal O_L^k,\quad |\gamma|^2=h-h_0,\quad |U|^2\equiv0\pmod2,\\
G_{\gamma,U}=\begin{pmatrix}h_0&-\langle\gamma,U\rangle\\-\langle U,\gamma\rangle&N-|U|^2\end{pmatrix}\succ0,
\quad C\in\mathcal O^{3\times2},\quad C^*C=G_{\gamma,U},\quad C\text{ primitive}. \tag{2}
\end{gathered}
$$

Primitivity means that the columns generate a saturated right $\mathcal O$-submodule of $\mathcal O^3$. Stacking the prefix rows above $C$ gives a primitive labeled frame of Gram $\operatorname{diag}(h,N)$. Every point in (2) has the same output probability. Expected work is polynomial in $r,\log(N+2),\log(h+2)$, including all output coordinates. The short-sphere and continuous-proposal costs are separately justified below. The set is nonempty.

With supplied $\gamma$ the same construction samples its uniform conditional. For the joint law, every outer rejection restarts the $\gamma$ draw as well; repeatedly normalizing a conditional while retaining the initially drawn $\gamma$ would give a different law.

## 1. Every positive residual is eligible

The dependency is [Uniform primitive binary Hurwitz frames in three quaternion coordinates](uniform-primitive-binary-hurwitz-frames.md), 14,713 bytes / SHA-256 `90dd1491f39d04c495e2fad53e7c4bb91ffda9dc90a5f66fb9ddd9f28e3b4d35`. For positive integral Hermitian binary $G$ of Moore determinant $\delta$ and cyclic discriminant, its single equal-point ticket has

$$
\Pr\{\text{output a particular }C\}=\frac1{3456c_2\delta^3},
\qquad c_2=1\ (\delta\text{ odd}),\quad c_2=3/2\ (\delta\text{ even}). \tag{3}
$$

Its total success is $\prod_{p\mid\delta,\ p\text{ odd}}(1-p^{-2})>1/2$. The terminal does not require factors or a representation count.

Every positive Gram in (2) is eligible. At odd primes $h_0$ is a unit; Hermitian elimination splits a unit line and a line of norm $\delta/h_0$. At two, the second diagonal $N-|U|^2$ is odd and is the unit pivot instead. Thus every local discriminant module is the local version of $\mathcal O/\delta\mathcal O$, proving global cyclicity without factoring $\delta$. The terminal's deterministic Smith/Hermite test may verify this.

Tail saturation implies full-frame saturation: if rational quaternion coefficients yield an integral full-column combination, the tail is integral, hence those coefficients lie in $\mathcal O^2$. No simultaneous Lipschitz finish is claimed. The prefixes are physically integral and the last three rows retain their Hurwitz coordinates.

## 2. A common ellipsoid and explicit parity cells

Let $A_\gamma$ be the real $4\times r$ matrix of $U\mapsto\langle\gamma,U\rangle$. Then

$$
A_\gamma A_\gamma^t=(h-h_0)I_4,\quad Q_\gamma=h_0I_r+A_\gamma^tA_\gamma,
\quad \delta(U)=D-U^tQ_\gamma U,\quad D=h_0N. \tag{4}
$$

The inequality $\delta(U)>0$ implies $N-|U|^2>0$, so it is precisely positive definiteness in (2). Moreover

$$
\det Q_\gamma=h_0^{r-4}h^4,\qquad\lambda_{\max}(Q_\gamma)\le h,
\qquad R=\sqrt D. \tag{5}
$$

These identities include $\gamma=0,h=h_0$ and do not depend on the direction of $\gamma$.

Let $\Lambda=\{U\in\mathbb Z^r:\sum_iU_i\equiv0\pmod2\}$. It has covolume two and is exactly the even-norm prefix lattice. Round each real coordinate to its nearest integer, obtaining $z$; if its coordinate sum is odd output $z-e_1$, otherwise output $z$. The cell assigned to $U\in\Lambda$ is the union of the unit cubes centered at $U$ and $U+e_1$. These cells partition space up to null boundaries and each has volume two. Every cell point is within Euclidean distance $\sqrt r/2+1\le\sqrt r$ of its assigned center. Its $Q_\gamma$ distance is at most

$$
\rho=\sqrt{rh},\qquad \rho/R\le1/(1024r) \tag{6}
$$

by (1). This explicit tiling requires no closest-vector operation.

Set

$$
R_+=R(1+1/(128r)),\qquad
E=\frac{\operatorname{vol}_rB(R_+)}{2\sqrt{\det Q_\gamma}}. \tag{7}
$$

Every cell centered at $\delta(U)\ge0$ lies inside the expanded ellipsoid. Thus one uniform continuous point there, followed by the tiling, assigns each such prefix exactly probability $1/E$. By (5), $E$ is common to every allowed $\gamma$. Neither $E$ nor the short-prefix sphere count is evaluated.

## 3. One global attempt and its exact probability

One attempt consists of the following steps.

1. Draw $\gamma$ exactly uniformly on $\{\gamma\in\mathbb Z^r:|\gamma|^2=h-h_0\}$.
2. Draw one continuous uniform point in $U^tQ_\gamma U\le R_+^2$, then apply the parity cells. If the resulting $U$ has $\delta(U)\le0$, reject globally.
3. Make the rational coin $(\delta(U)/D)^3$, then the rational coin $2c_2/3$ with $c_2$ from (3). On either failure reject globally.
4. Make ONE primitive-frame ticket for $G_{\gamma,U}$. On failure reject globally; on success output $(\gamma,U,C)$.

The coins are bounded by one. Positive definiteness and cyclicity were already verified. Internal expected-polynomial operations of the primitive ticket remain part of that single attempt; an outer failed ticket is never normalized by retrying only that residual.

Let $S$ be the short-prefix sphere count, used only in the proof. For every fixed output in (2), its probability in an attempt is

$$
\frac1S\frac1E\frac{\delta^3}{D^3}\frac{2c_2}{3}
\frac1{3456c_2\delta^3}=\frac1{5184SED^3}. \tag{8}
$$

Thus repeated global attempts are exactly uniform. Fixed supplied $\gamma$ simply omits $1/S$. The literal factors in (8) explain why the determinant weight, bounded dyadic correction, and raw completion ticket all have to be kept together.

## 4. Uniform acceptance, including the boundary

Put $R_0=R\sqrt{1-1/(2r)}$. The union of cells centered at $U^tQ_\gamma U\le R_0^2$ contains the metric ball of radius $R_0-\rho$. Consequently their number is at least

$$
E\left(\frac{R_0-\rho}{R_+}\right)^r
\ge E\left(1-\frac{521}{1024r}\right)^r
\ge\frac{503}{1024}E>\frac E4. \tag{9}
$$

Here $\sqrt{1-1/(2r)}\ge1-1/(2r)$, (6), and Bernoulli's inequality suffice. Each such center has $\delta\ge D/(2r)>0$. Under the one-point proposal their combined probability exceeds $1/4$; the cubic coin is at least $1/(8r^3)$, the dyadic coin at least $2/3$, and the primitive ticket succeeds with probability greater than $1/2$. Therefore every fixed-$\gamma$ attempt, and hence every joint attempt, succeeds with probability at least

$$
\frac1{96r^3}. \tag{10}
$$

No boundary fiber is silently sampled by a continuous approximation. The support is explicitly $\delta>0$. A zero determinant would have rank-deficient tail and cannot provide the specified primitive rank-two completion. Negative determinants are rejected. Equation (9) supplies actual inner lattice points and proves nonemptiness; no real-volume existence heuristic is used.

## 5. Polynomial-rank bit cost

The short-prefix draw uses [Exact uniform integer-sphere sampling in variable dimension](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md), whose theorem is polynomial in dimension and the binary norm. This is not an upgrade of the separate general-Gram flatness theorem. Its relevant invoices are explicit: norm zero gives the zero vector; dimension four uses the exact full four-square terminal. In larger dimension put $j=r-4$ and $M=h-h_0$. If $M\le256j^3$, the ordinary table of sums of squares has $O(rM\sqrt M)$ updates on counts of $O(r\log(M+2))$ bits. Otherwise its expanded-ball cube proposal, count-free Jacobi ticket, and four-square terminal have polynomial expected work. That source proves the required rejection bound and exact random-bit implementation in the thick case. Thus Step 1 has the asserted polynomial-rank invoice for every input, including small $h-h_0$.

Step 2 likewise needs no ideal real oracle. When $h>h_0$, put $P_\gamma=A_\gamma^tA_\gamma/(h-h_0)$; this is an orthogonal projection, and

$$
Q_\gamma^{-1/2}=h_0^{-1/2}I_r+
              (h^{-1/2}-h_0^{-1/2})P_\gamma. \tag{11}
$$

Both scalar inverse square roots are rational powers of two. If $h=h_0$, use $h_0^{-1/2}I_r$. Formula (11) is a rational matrix of polynomial written height. Independent fair-bit streams give standard normals $Z_1,\ldots,Z_{r+2}$ by the sphere source's paired Box–Muller construction. Set

$$
X=Q_\gamma^{-1/2}R_+
\frac{(Z_1,\ldots,Z_r)}{(Z_1^2+\cdots+Z_{r+2}^2)^{1/2}}. \tag{12}
$$

This is uniform in the expanded ellipsoid. Refine certified enclosures until every coordinate's nearest integer is determined, then apply the exact parity correction. Half-integer ties have probability zero. For completeness, the $i$th coordinate's projection radius is $a_i=R_+\sqrt{(Q_\gamma^{-1})_{ii}}\ge R_+/\sqrt h$. Its marginal density is at most $C\sqrt r/a_i$. Summing over the half-integer boundaries in its support shows that the probability of any rounding ambiguity at physical error $\epsilon$ is at most

$$
C r^{3/2}\epsilon\left(1+\frac{\sqrt h}{R_+}\right). \tag{13}
$$

The fair-bit normal construction's logarithm endpoints and denominator have the same polynomial-height guards as the cited sphere source. At refinement stage $t$, polynomial base precision plus $O(t)$ guard bits makes the unresolved probability $O((r+1)2^{-t})$, including failed stream guards. Summing the polynomial stage cost against that tail proves polynomial expected bit work. No matrix-square-root oracle or enumeration of translated cells occurs.

The accepted prefix has $|U|^2<N$, and $0<\delta\le h_0N$. Its Gram entries have polynomial bit length in $r,\log N,\log h$. Rational coins in Step 3 and the primitive terminal in Step 4 therefore have polynomial expected work at every attempted residual. Equation (10) bounds the expected attempt count by $96r^3$. Attempt cost may correlate with success; the renewal identity still divides mean one-attempt work by the success probability. This establishes the claimed whole joint expected cost.

## 6. Scope of the resulting joint law

The short tail has exactly the supplied norm $h_0$, its first $k$ prefix coordinates are integer, and the long prefix is restricted to even norm. The three-row tail is primitive. These are genuine restrictions on the sampled frame set, explicitly retained in (2); no uniformity on a larger frame set is inferred. In particular the primitive terminal is not replaced by an independently normalized nonprimitive component.

At the intended growing quarter-rank scale, with $r=(\log N)^{O(1)}$, $r\to\infty$, and $h=N^{O(1/r)}$, condition (1) holds eventually for every permitted $h_0\ge1$. Checking (1) is exact integer arithmetic. For a supplied fixed $\gamma$ outside (1), the theorem above makes no running-time claim. General matrix-ball slices, generic cyclic-eligibility densities, and thin affine fibers are not silently covered by the common thick proposal.

One may subsequently apply the published dyadic quaternion-preserving compiler to align the full short column of norm $h=4^e$ and integralize the remaining long column, but this produces the exact pushforward of (2), not a new uniform integer-core law. A useful discriminant action, retained-vector reconditioning, or factoring consequence needs its own proof.

Review receipt: the complete 12,277-byte draft (SHA-256 `08f7b8649b47992253a7cdbe54ab633dce8d8735126058735ae9d4d76cef02aa`) passed author, ROOT, and independent structured-frame whole-file reviews. ROOT and the independent reviewer also reread the polynomial-dimension sphere dependency. Publication changes only this status and receipt. ROOT proposed the fixed short-tail norm and even-prefix eligibility condition; the primitive-frame author supplied the equal-point terminal. The common parity-cell proposal, determinant cancellation, and joint normalization are written here separately. No arithmetic experiments were run.
