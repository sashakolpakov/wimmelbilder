# Exact Algebraic, Geometric, and Tensor Routes to Semiprime Factorization: Reductions, Algorithms, and Obstructions

*Alexander Kolpakov — Thanksgiving 2026*


---

## Abstract

Let $N=pq$ be a product of two unknown distinct odd primes and let $n=\lfloor\log_2 N\rfloor+1$. We compare five ways of recovering a factor from geometry, binomial coefficients, exponential sums, tensor contractions, and information about the orders of group elements. For each construction we give the cost of the available algorithm or specify the operation that an efficient factoring algorithm would still have to perform. Polynomial-time classical factoring for arbitrary semiprimes remains open. The following results provide points of comparison.

1. **Geometric hyperbola collars:** Nested endpoint-tangent and secant polygons around $PQ = N$, paired with $O(\log m)$ Euclidean floor-sum lattice counting and quadratic resolution of collinear leaves, yield an unconditional deterministic $O(N^{1/3}\mathrm{poly}(n))$-time, polynomial-space algorithm, while isolating $\{(p, q)\}$ uniquely at width $K = 2^{\lceil n/2 \rceil}$.
2. **Thin binomial bands and branch-free digit descent:** On $0 < k < \min(2p, q)$, binomial coefficients modulo $N$ collapse to a single Kronecker delta $\binom{pq}{k} \equiv q\,\delta_{k,p} \pmod{pq}$. Lagrange quotient-digit interpolation yields a truncated binomial sum $S_\ell(a) = \sum_{k<\ell} (-2)^k \binom{-a}{k} \equiv (-1)^{i_*} \pmod p$ that extracts the bits of $p$ *without parity branching*, governed by a $3\times 3$ polynomial matrix recurrence evaluable in $\widetilde{O}(N^{1/4})$ ring operations.
3. **Rational-polygon quadratic Gauss sums:** Multiscale rational Gaussian lattice masks combined with normalized genus-two Siegel theta reduction compute $\sum_{x \in \mathcal{P}\cap\mathbb{Z}^2} e^{2\pi i Q(x)}$ for any quadratic rational phase $Q$ on a bounded convex rational polygon $\mathcal{P}$ to error $2^{-b}$ in deterministic $\mathrm{poly}(\mathcal{L}+b)$ bit work.
4. **Boolean parity isolation, $\mathbb{Z}/R^2\mathbb{Z}$ jets, and positive permanents:** Two-bit unary pins reduce semiprime factoring to at most $2n - 1$ parity queries; a single $\mathbb{Z}/R^2\mathbb{Z}$-marked contraction recovers $\sigma_1(N) = 1 + p + q + N$; and boundary contractions of degree-$k$ permanental compounds $(P_k(A_{L-1})\cdots P_k(A_0))_{V,U}$ reduce to a single $r(L+1)\times r(L+1)$ permanent.
5. **Multiplicative orders and the factor sum.** A group search recovers $p+q$ in expected $\widetilde O(1+(q-p)/N^{1/4})$ group operations. A supplied multiple of a sufficiently large part of $\gcd(p-1,q-1)$ gives a separate deterministic search for the same sum.

The obstruction results quantify limits of particular representations, including coarse collar trees, low-degree covers of integer grids, carry tensors across interleaved bit cuts, and Fourier importance sampling.

---

## 1. Introduction

Let $N = pq$ be the product of two unknown distinct odd primes $2 < p < q$, and let $n = \lfloor \log_2 N \rfloor + 1$ (even integers and perfect squares are handled in $\mathrm{poly}(n)$ preprocessing). Once the sum $s=p+q$ is known, the roots of $Z^2-sZ+N$ give both factors. A second useful endpoint is a pair of unit square roots $u,v$ of the same residue: if $u$ and $v$ agree at just one prime, $\gcd(N,u-v)$ returns that prime. The algorithms below explain how much work it takes to reach such endpoints.

The labels on the results distinguish mathematical proofs, machine-checked statements, and open algorithmic requirements.

- **[Lean core]**: The named module checks its literal finite statements in Lean 4.35.0 against Mathlib with no `sorry` and only standard axioms (`propext`, `Classical.choice`, `Quot.sound`). Factoring-instance identification, analytic limits, probability and runtime are ordinary arguments unless literally stated in the source.
- **[Proved]** An ordinary mathematical result. Where indicated, a named Lean module verifies a finite part of its argument.
- **[External]**: Imported via explicit citation (e.g., Kieffer's genus-2 reduction, Jerrum–Sinclair–Vigoda permanent FPRAS).
- **[Open]**: Unproved complexity hypothesis required to reach $\mathrm{poly}(n)$ factoring.

| Route / Construction | Unconditional Bound | Lean Core & Remaining Complexity Barrier |
|---|---|---|
| **Adaptive endpoint-tangent collars** (§2) | Deterministic $O(N^{1/3}\mathrm{poly}(n))$ bit work, $\mathrm{poly}(n)$ space | `EndpointTangentCollars`, `CollarLineReadout`. Fine width $K=2^{\lceil n/2\rceil}$ isolates $(p,q)$, but summing $K$ pieces hits divisor-prefix counting. |
| **Blocked Lagrange digit-selector descent** (§3.2) | $\widetilde{O}(N^{1/4}\mathrm{poly}(n))$ bit work ($O(n^2)$ states total) | `PublicEvenRootCover`, `NormalizedProgressionSelector`. Branch-free descent; a faster acquisition of the length-$\ell$ $3\times3$ product remains open. |
| **Thin binomial boundary pool** (§3.1) | $\widetilde{O}(\sqrt{p}\,n + \mathrm{poly}(n))$ via factorial blocks | `SemiprimeThinBinomialBand`, `HalfExponentBinomialReadout`. Defect jet is $q\delta_p$; single coefficient $[T^B](1+T)^{N-1}\bmod N$ remains $\widetilde{O}(\sqrt{B})$. |
| **Quadratic character sums on rational polygons** (§4) | Deterministic $\mathrm{poly}(\mathcal{L}+b)$ for error $2^{-b}$ | `FiniteMaskProductError`, `QuadraticTriangleCharacter`. Handles degree-$\le 2$ phases; $PQ=N$ projection introduces cubic $\tau PQ$ or quartic $(PQ-N)^2$. |
| **Close-prime $p+q$ group search** (§6) | Expected $\widetilde{O}(1 + (q-p)/N^{1/4})$ group ops | `WeightedSumCertificate`, `WeightedSumSearch`. Polynomial when $q - p \le N^{1/4}\mathrm{poly}(n)$; potentially exponential for widely separated balanced primes. |
| **Parity isolation & positive permanents** (§5) | $\le 2n-1$ two-pin parity queries; $\mathrm{poly}(r,L)$ matching | `TwoPointIsolation`, `SquareZeroMarkedMoment`. Multiplication & bit-copying gates fail real stability; carry cuts have rank $\ge 2^{t-1}$. |

---

The fast selector/factorial bounds use fast polynomial multiplication and monic multipoint evaluation. The supplied selector prototype instead takes $O(\ell)$ ring operations per query, and its factorial-block prototype takes $O(B)$; a block layout alone does not realize the square-root bounds. The Gaussian code uses floating-point evaluation and finite test windows with a heuristic quadrature degree, and does not implement a certified whole-lattice evaluator. The collar implementation uses exact rational arithmetic. Parity and marked readouts still require their specified oracle/contraction; matching requires an already supplied nonnegative matrix word. Those acquisition costs remain explicit.

## 2. Route I: Hyperbola Collars and Adaptive Lattice Resolution

Every divisor pair $(P, Q)$ of $N$ with $2 \le P \le \lfloor\sqrt{N}\rfloor$ lies on the convex hyperbola $Q = N/P$ inside $[3, \lfloor\sqrt{N}\rfloor] \times [1, 2^n - 1]$ with $P$ odd. Partition $[2, \lfloor\sqrt{N}\rfloor]$ into $R = O(n)$ dyadic bands $[A, 2A)$. For rational endpoints $0 < a < b$ in $[A, 2A)$, define the tangent lower bounds and secant upper bound:

$$
L_v(P) = \frac{N(2v - P)}{v^2}, \qquad U_{a,b}(P) = \frac{N(a + b - P)}{ab}.
$$

The **endpoint-tangent collar** $\mathcal{C}(a, b)$ retains integer pairs $(P, Q)$ with $P \in [\lceil a\rceil, \lceil b\rceil - 1]$ odd, $1 \le Q < 2^n$, and $\max\{L_a(P), L_b(P)\} \le Q \le U_{a,b}(P)$.

### Proposition 2.1 ([Proved; finite rational geometry in `EndpointTangentCollars`, `CollarLineReadout`])
For $N > 0$ and $0 < a < c < b$ in $\mathbb{Q}$:

1. **Target retention:** Every $(P, Q)$ with $a \le P \le b$ and $PQ = N$ satisfies $\max\{L_a(P), L_b(P)\} \le Q \le U_{a,b}(P)$.
2. **Nesting:** Splitting at $c$ partitions integer $P$ disjointly and weakly tightens the vertical bounds ($\mathcal{C}(a, c) \cup \mathcal{C}(c, b) \subseteq \mathcal{C}(a, b)$).
3. **Product defect:** Every $(P, Q) \in \mathcal{C}(a,b)$ obeys $\lvert PQ - N\rvert \le \frac{N(b - a)^2}{4ab}$.
4. **Triangle area:** The closed real region bounded by $L_a$, $L_b$, and $U_{a,b}$ is the triangle with vertices $(a, N/a)$, $(\frac{2ab}{a+b}, \frac{2N}{a+b})$, and $(b, N/b)$, of exact area:

$$
\mathcal{A}_{a,b} = \frac{N(b - a)^3}{2ab(a + b)}.
$$

### Theorem 2.2 ([Proved; reference implementation in `code/collars.py`])
*Adaptive depth-first midpoint refinement of $\mathcal{C}(a, b)$ factors every semiprime $N = pq$ deterministically in $O(N^{1/3}\mathrm{poly}(n))$ bit operations and $\mathrm{poly}(n)$ space.*

**Mechanism:** Writing $P = 2u + 1$, splitting the $u$-interval at the $O(1)$ pairwise crossings of the rational boundary lines reduces $|\mathcal{C}(a,b)|$ to $O(1)$ signed Euclidean floor sums $F(\ell, m, \alpha, \beta) = \sum_{i=0}^{\ell-1} \lfloor (\alpha i + \beta)/m \rfloor$, each evaluated in $O(\log m)$ steps via reciprocity:

$$
F(\ell, m, \alpha_0, \beta_0) = \ell y_{\max} - F(y_{\max}, \alpha_0, m, m - \beta_0 + \alpha_0 - 1), \qquad y_{\max} = \left\lfloor \frac{\alpha_0(\ell - 1) + \beta_0}{m} \right\rfloor.
$$

Here $m>0$ and $0\le\alpha_0,\beta_0<m$. Use the recurrence only for $\ell>0$ and $\alpha_0>0$; the normalized sum is zero if either is zero. Signed coefficients first contribute their integer-quotient terms. Discard intervals with active upper bound below the active lower bound before counting.
When $M = |\mathcal{C}(a, b)| \ge 2$, unranking two points $(P_1, Q_1), (P_2, Q_2)$ defines a candidate line $A_0 P + B_0 Q = C_0$. One extra floor-sum count certifies whether all $M$ points lie on this line; if so, substituting $PQ = N$ yields the single univariate quadratic

$$
A_0 P^2 - C_0 P + B_0 N = 0, \qquad \Delta = C_0^2 - 4A_0 B_0 N,
$$

resolving the entire collinear set in $O(1)$ integer square roots. Any remaining noncollinear set contains three noncollinear integer points (area $\ge 1/2$); since $\mathcal{A}_{a,b} \le \frac{N}{4\cdot 8^j}$ at depth $j$, splitting terminates by $8^j \ge N$, bounding total visited nodes by $O(n N^{1/3})$.

Horizontal and vertical lines are handled directly, without dividing by a zero quadratic coefficient; every candidate is checked for the original bounds and product. Lean proves the rational geometry and line identities. The area estimate bounds the number of nodes that require a split, and the Euclidean recurrence prices the work at each node.

At the finer public subdivision $K = 2^{\lceil n/2 \rceil}$, $\lvert PQ - N\rvert \le \frac{N}{4K^2} < 1$ forces $PQ = N$ everywhere, isolating $\{(p, q)\}$ uniquely, though summing across all $K$ indices reduces to evaluating $\sum_{P \in I} (\lfloor N/P \rfloor - \lfloor (N-1)/P \rfloor)$.

---

## 3. Route II: Thin Binomial Bands and Branch-Free Digit Descent

### 3.1 The Thin Binomial Separating Band

**Theorem 3.1 ([Proved; finite cores in `SemiprimeThinBinomialBand`, `PublicEvenRootCover`, `HalfExponentBinomialReadout`]).** *For odd primes $p < q$ and $N = pq$:*

1. *For $0 < k < \min(2p, q)$ with $k \ne p$, $\binom{N}{k} \equiv 0 \pmod N$, whereas $\binom{N}{p} \equiv q \pmod N$.*
2. *For every $B$ in the separating band $p \le B < \min(2p, q)$, Pascal cancellation collapses the alternating prefix sum to a single boundary binomial coefficient:*

$$
A_N(B) := \sum_{k=1}^{B} (-1)^{k-1}\binom{N}{k} = 1 - (-1)^B \binom{N-1}{B} \equiv q \pmod N.
$$

3. *The public $O(n)$-element pool $\mathcal{B}(N) = \{ \min(2^{j+1}, 2\lfloor(\lfloor\sqrt{N}\rfloor + 1)/2\rfloor) : 0 \le j \le \lfloor\log_2 N\rfloor \}$ depends solely on $N$ and always contains an even $B = 2b \in [p, \min(2p, q))$, for which $\gcd\bigl(((N-1)/2)^{\underline{b}}, N\bigr) = p$.*

### 3.2 Branch-Free Lagrange Binary Digit Selector Descent

Initialize $(a_0, L_0) = (2^{-1} \bmod N, B/2)$ for $B \in \mathcal{B}(N)$. On a separating root ($p \le B < \min(2p, q)$), modulo $p$ the progression $a_0 + i$ ($0 \le i < L_0$) has a unique zero at $i_* = \frac{p-1}{2} < L_0 < p$, while modulo $q$ no term vanishes because $L_0 \le \frac{q-1}{2}$.

At $L<2$, gcd-test the at most one term and stop. At odd $L\ge2$, gcd-test $a+L-1$ before truncating to $\ell=2\lfloor L/2\rfloor$: a zero in that discarded tail yields a proper factor on the separating promise. Thus every continuing promised call has $i_*<\ell$. Off-promise roots may terminate without a factor; at least one public root has the required promise.

**Theorem 3.2 ([Proved; interpolation core in `NormalizedProgressionSelector`; code in `code/binomial_selector.py`]).** *Let $(a, L)$ be separating modulo $r \in \{p, q\}$ with unique zero $0 \le i_* < \ell := 2\lfloor L/2\rfloor < p$. Define:*

$$
S_\ell(a) := \sum_{k=0}^{\ell - 1} (-2)^k \binom{-a}{k} \pmod N.
$$

1. *Modulo $r$, $\binom{-a}{k} \equiv \binom{i_*}{k}$ vanishes for $i_* < k < \ell$, so $S_\ell(a) \equiv \sum_{k=0}^{i_*} (-2)^k \binom{i_*}{k} = (1 - 2)^{i_*} = (-1)^{i_*} \pmod r$.*
2. *Testing $\gcd(S_\ell(a) \mp 1, N)$ either splits $N$ immediately or forces $S_\ell(a) \equiv (-1)^b \pmod N$ globally for a unique bit $b = i_* \bmod 2 \in \{0, 1\}$, yielding the single continuing child $((a + b)2^{-1} \bmod N, \ell/2)$ with zero branching.*
3. *Writing $y_j = j! \sum_{k=0}^{j} (-2)^k \binom{-a}{k}$ ($y_{-1} = 0, y_0 = 1$), $S_\ell(a) = y_{\ell-1}/(\ell - 1)! \bmod N$ is computed by the division-free $3\times 3$ recurrence:*

$$
\begin{pmatrix} y_{j+1} \\ y_j \\ (j+1)! \end{pmatrix} = \begin{pmatrix} 3j + 2a + 1 & -2j(j+a) & 0 \\ 1 & 0 & 0 \\ 0 & 0 & j + 1 \end{pmatrix} \begin{pmatrix} y_j \\ y_{j-1} \\ j! \end{pmatrix}, \qquad 0 \le j \le \ell - 2.
$$

All factorial denominators are units on the promise $\ell<p$. On arbitrary roots, first acquire the initialized numerator and factorial: a proper factorial gcd gives a factor, a unit permits division, and a gcd equal to $N$ stops that off-promise chain. At $j=0$ the recurrence follows directly from $y_1=1+2a$; $y_{-1}=0$ is an initialization, not a negative factorial.

The **theoretical fast algorithm** forms the ordered degree-$O(b)$ matrix polynomial for a length-$b$ block by a balanced product tree, evaluates its entries at all block starts by monic remainder trees, multiplies the returned matrices in order, and handles the tail. Fast polynomial arithmetic gives $\widetilde O(b+\ell/b)$ ring operations, hence $\widetilde O(\sqrt\ell)$ for $b=\lceil\sqrt\ell\rceil$, without inverting evaluation-point differences. Root lengths are $O(\sqrt N)$ and each path halves, giving $\widetilde O(N^{1/4}\mathrm{poly}(n))$ bit work across the public pool. The supplied code instead constructs block polynomials sequentially and uses Horner evaluation, costing $O(\ell)$ ring operations; its factorial prototype similarly costs $O(B)$. Before division in a factorial computation, a proper gcd yields a factor, a unit permits inversion, and gcd $N$ stops the chain. The chain budget includes unsuccessful public states and initialization and verification. For general deterministic factoring, [Harvey](https://arxiv.org/abs/2010.05450) gives a fifth-root bound. [Rudich and Rousseau, Theorem 1](https://hexagonmath.org/pdf/2610.00600v1) give a uniform $N^{o(1)}$ bound for computing the least prime factor.

---

## 4. Route III: Rational-Polygon Quadratic Gauss Sums and Gaussian Masks

For an integer interval $I\subseteq[2,\lfloor\sqrt N\rfloor]$, with $T = 2^n > N$ and $D = T^2 - 1$, character orthogonality writes $[p \in I] = \frac{1}{D}\sum_{\tau \bmod D} e^{-2\pi i \tau N/D} \sum_{P \in I,\;1\le Q < T} e^{2\pi i \tau PQ / D}$.

- **Multiscale Rational Gaussian Windows (ordinary proof; finite composition core in `FiniteMaskProductError`):** Telescoping smoothed error-function windows $W_s(x) = \frac{1}{s}\int_{l-1/2}^{h+1/2} e^{-\pi(x-u)^2/s^2}\,du$ across dyadic scales $s_j = 2^j s_0$ and applying rational Lagrange quadrature produces a $\mathrm{poly}(\mathcal{L}+b)$-term sum of rational Gaussians $g(x) = \sum_\nu (u_\nu x + v_\nu) e^{-\pi\gamma_\nu(x-\mu_\nu)^2}$ satisfying $\sum_{x\in\mathbb{Z}} \lvert g(x) - [l \le x \le h]\rvert \le 2^{-b}$.
- **Deterministic $\mathrm{poly}(\mathcal{L}+b)$ Polygon Quadratic Sums:** Decomposing a bounded convex rational polygon into polynomially many signed triangles and boundary segments, each with a constant number of facets, multiplying coordinate and facet Gaussian masks, and reducing the resulting 2D complex period $\tau \in \mathcal{H}_2$ via Kieffer's symplectic genus-two algorithm evaluates $\sum_{x \in \mathcal{P}\cap\mathbb{Z}^2} e^{2\pi i Q(x)}$ ($\deg Q \le 2$) to error $2^{-b}$ in deterministic $\mathrm{poly}(\mathcal{L}+b)$ bit work.
- **Squared-Product Gaussian Target:** For $\kappa = n + 4$ and $I \subseteq [2, \lfloor\sqrt{N}\rfloor]$,

$$
H_N(I) := \sum_{P \in I}\sum_{Q=1}^{2^n-1} e^{-\pi\kappa(PQ - N)^2} \quad\Longrightarrow\quad 0 \le H_N(I) - [p \in I] < 2^{2n} e^{-\pi(n+4)} < \frac{1}{16}.
$$

  Rounding $H_N(I)$ within error $1/8$ gives $[p \in I]$, but $(PQ - N)^2$ is quartic (just as $\tau PQ$ with variable $\tau$ is cubic), stepping outside the degree-2 theta regime.

---

The period reduction uses [Kieffer, Theorem 4.3 and Lemmas 4.4–4.6](https://arxiv.org/pdf/2010.10094). After reduction, center the lattice sum at the nearest integer to $-(\Im\tau)^{-1}\Im z$. Outside a square of radius $R$ about that point the normalized absolute tail is $O(e^{-\gamma R^2})$ for an absolute $\gamma>0$, by the lower eigenvalue bound. The logarithm of the absolute transformation multiplier is bounded above by a polynomial in the input length. Taking $R^2$ of order $b$ plus that polynomial pays for amplification of the tail error. For a polynomial weight of fixed degree, add a real linear term $s^Tx$ to the phase and take finite differences at $s=0$. Absolute convergence gives the required derivatives, and Gaussian moments bound the next derivative by $2^{\mathrm{poly}(\mathcal L)}$. A dyadic step with polynomially many bits and a matching increase in working precision therefore suffice. The Python prototype uses finite windows and floating-point evaluation. The certified estimate uses the whole-lattice tail and the stated precision allowance.

For example, consider fixed symplectic charts for the family $\tau(t)=tJ+iY$, $0\le t\le1$, where $J$ interchanges the two coordinates and the broad coordinate Gaussian has $\|Y\|=O(1/N)$. If a chart with lower blocks $C,D$ gives $\Im(\gamma\tau)\ge cI$ for a fixed $c>0$, then $\|C\tau+D\|\le\sqrt{\|Y\|/c}$ by the imaginary-part transformation formula. For large $N$ this forces $C\ne0$. A nonzero integer entry $a$ of $CJ$ gives $|at+d|\le\sqrt{\|Y\|/c}$ for some integer $d$. Each chart therefore covers an interval of length $O(N^{-1/2})$; covering $[0,1]$ in this way requires $\Omega(\sqrt N)$ charts.

## 5. Route IV: Parity Isolation, $\mathbb{Z}/R^2\mathbb{Z}$ Jets, and Layered Permanents

1. **Two-Pin Parity Recovery ([Proved; finite core in `TwoPointIsolation`], `code/parity_and_tensors.py`):** Because $(p, q)$ and $(q, p)$ differ in at least one first-factor bit $i_{\mathrm{iso}}$, scanning unary pins $\{d_i = 1\}$ finds parity $1$ in $\le n$ queries, and $n - 1$ two-bit pins $\{d_{i_{\mathrm{iso}}} = 1, d_j = 1\}$ recover every remaining bit of that unique factor ($\le 2n - 1$ parity queries total).
2. **Single $\mathbb{Z}/R^2\mathbb{Z}$ Contraction ([Proved; finite core in `SquareZeroMarkedMoment`]):** Partitioning the bits of $d$ into disjoint groups $\gamma$ ($d = \sum_\gamma d_\gamma$) and weighting valid local states by $(1 + R d_\gamma) \bmod R^2$ ($R = 2^{n+3}$) yields $\sum_{d\mid N} \prod_\gamma (1 + R d_\gamma) \equiv 4 + R(1 + N + p + q) \pmod{R^2}$, recovering $p + q = \lfloor (V \bmod R^2)/R \rfloor - N - 1$ in one contraction.
3. **Layered Permanent Reduction (`code/parity_and_tensors.py`):** For $A_0, \dots, A_{L-1} \in \mathbb{Q}_{\ge 0}^{r\times r}$ and $|U| = |V| = k$, the compound-matrix entry $(P_k(A_{L-1})\cdots P_k(A_0))_{V,U}$ equals $\mathrm{per}(M)$ for an explicit $r(L+1)\times r(L+1)$ matrix $M$ with layer-to-layer blocks $A_i^{\mathsf T}$, self-loops outside $(L, V)$, and fixed closing edges $(L, v) \to (0, \phi(v))$. When promised to lie in $\{0, 1\}$, positivity is decided deterministically in $O(r^3 L^3)$ steps via bipartite matching.

---

The marked identity assumes the supplied validity encoding counts each divisor once. Its finite product and no-wrap arithmetic are checked; acquiring the contraction is not made cheap by the identity. Similarly, the permanent reduction is an ordinary exact cycle-cover bijection. Matching decides support and the promised $0/1$ entry, not an arbitrary exact permanent. The [Jerrum–Sinclair–Vigoda FPRAS](https://doi.org/10.1145/1008731.1008738) is external context and is not used to remove that promise. General counting remains separate from constructing the positive matrix word.

## 6. Route V: Order Guards, Close-Prime Search, and Drift Potentials

- **Close-Prime $p + q$ Search ([Proved; finite search core in `WeightedSumSearch`], `code/close_prime_search.py`):** Baby-step/giant-step search for $S = p + q \ge \lceil\sqrt{4N}\rceil$ using $x^{N+1-S} \equiv 1 \pmod N$ first tests $\gcd(x,N)$, then pre-filters unit bases via $\gcd(x^i - 1, N)$ ($1 \le i < m$). Exactly $1 + \sum_{d\mid\gcd(p-1,q-1),\, d<m} \varphi(d)^2 \le N/2$ residues in $\mathbb{Z}/N\mathbb{Z}$ are rejected, yielding expected $\widetilde{O}(1 + (q - p)/N^{1/4})$ group operations.
- **Harmonic Potential Bounds ([Proved; finite cores in `HarmonicMassPotential`, `CostTruncation`]):** The modules prove finite potential and truncation inequalities. For nonincreasing positive integer mass initially at most $2^{O(n)}$, an ordinary conditional-expectation and monotone-limit argument gives $O(nA(n))$ total expected work when every reached history pays at most $A(n)$ times the expected fractional mass loss. The complete stopping argument and paid-history hypothesis are not supplied by a finite identity alone; no independence of successive costs is required.

---

For clarity, with $S=p+q$ the exact distance identity is

$$
\sqrt{S-2\sqrt N}=\sqrt q-\sqrt p=\frac{q-p}{\sqrt q+\sqrt p}.
$$

A window of length $W$ costs $\widetilde O(1+\sqrt W)$ including acquisition of the guarded base; doubling to the first successful window gives the displayed instance-sensitive upper bound since $\sqrt q+\sqrt p\ge2N^{1/4}$. There is no square root on $q-p$ in that bound. The rejection count is ordinary CRT counting: if $g=\gcd(p-1,q-1)$ then $\sum_{d\mid g}\varphi(d)^2\le g^2$, and distinct positive integers $(p-1)/g,(q-1)/g$ give $N\ge2g^2+3g+1$, so $1+g^2\le N/2$. The named Lean module checks exponent and interval-coverage identities, not this probability or cost. [Harvey](https://arxiv.org/abs/2010.05450) gives the separate general fifth-root factoring benchmark.

### 6.1 Recovery from a multiple of a shared divisor

Let $N=pq$ with distinct odd primes $p<q\le Cp$, where $C$ is fixed, and put $G=\gcd(p-1,q-1)$, $L=\log N$ and $Q_N=L^{1/4}(\log(2+L))^{3/4}$. We use $L_m[1/4,O(1)]$ for bounds of the form $\exp(O(Q_m))$, with $Q_m$ defined by the same formula.

**Proposition ([Recovery with supplied overlap]).** Given integers $2\le D\le S$ with $\log S=O(L)$, a deterministic algorithm returns verified factors whenever $\gcd(S,G)\ge D$, in

$$
\left(1+\frac{\sqrt N}{Y}\right)\mathrm{poly}(L+\log S)
\quad\text{bit work},\qquad
Y=\exp\!\left(\frac{2(\log D)^2}{\log S}\right).
$$

The same time bound holds if the overlap premise fails. The algorithm does not require a factorization of $S$ or a certificate of the premise.

*Proof sketch.* The true sum $s=p+q$ lies in a known interval of length $O_C(\sqrt N)$ and satisfies

$$
\gcd\bigl(S^2,N+1-s\bigr)\ge\gcd(S,G)^2.
$$

Put $U=S^2$, $W=D^2$, $d=4(\operatorname{bitlength}(U)+3)$ and $m=\lfloor d\log W/\log U\rfloor$. In a window $s=s_0+z$, write $F(z)=z+s_0-(N+1)$, reducing its constant term modulo $U$. Compute $m$ exactly as the largest integer for which $U^m\le W^d$. Use the coefficient vectors of $U^{m-i}F^i$ for $0\le i<m$ and $z^jF^m$ for $0\le j<d-m$, multiplying column $j$ by $H^j$ for window width $H$. Their triangular determinant is $U^{m(m+1)/2}H^{d(d-1)/2}$. Every polynomial in the lattice evaluates at a target to a multiple of $\gcd(U,F(z))^m$. The first LLL vector gives a nonzero polynomial $g$ with $|g(z)|\le d\,2^{(d-1)/4}U^{m(m+1)/(2d)}H^{(d-1)/2}$ for $|z|\le H$. Choose the largest dyadic width for which this upper bound is less than $W^m$, by raising both sides to $4d$ and comparing integers. With the displayed $d,m$, every $H\le Y/8$ passes when $Y\ge16$; for smaller $Y$ one may scan individual integers. Divisibility then forces $g(z)=0$ over the integers. Rational polynomial factorization lists the integer roots in polynomial bit work even for a window containing no true sum. Testing whether $s^2-4N$ is a square verifies each candidate. For divisors $S$ of $N-1$ this gives the exact identity

$$
\gcd\bigl(S^2,N+1-p-q\bigr)=\gcd(S,G)^2.
$$

Indeed, writing $p-1=Ga$, $q-1=Gb$ with $\gcd(a,b)=1$ gives $(N-1)/G=Gab+a+b$, which is coprime to $ab$. Comparing prime valuations proves the identity.

A supplied $d\mid G$ gives the simpler congruence $s\equiv N+1\pmod{d^2}$ and a scan of $O(1+\sqrt N/d^2)$ candidate sums. For an overlapping multiple, write $x=\log\gcd(S,G)$ and $z=\log S-x$. At $\log G=L/4+O(Q_N)$, the exponent $2x^2/(x+z)$ reaches $L/2-O(Q_N)$ precisely when $\log G-x=O(Q_N)$ and $z=O(Q_N)$. Public bounds on these two losses give a public threshold $D$ and an $\exp(O(Q_N))=L_N[1/4,O(1)]$ completion. When the unwanted primes can be removed within the stated budget, one obtains such multiples by trial-factoring a smooth part of $N-1$, taking its radical when $G$ is squarefree, and enumerating a bounded menu of deletions of extraneous primes. Both the trial cutoff and the menu size are charged. No all-input guarantee on the two losses follows from $G\mid N-1$.

The useful part of $G$ can be a large prime even for well-separated balanced factors. For a sufficiently large fixed $c$, let $R=\sqrt X/(\log X)^c$. There are

$$
\gg\frac{X^2}{R(\log X)^3}
$$

distinct semiprimes with $X<p\le5X/4$, $3X/2<q\le7X/4$, and a prime $R<t\le2R$ such that

$$
t\parallel N-1,\qquad G=th,\qquad 1\le h\le(\log X)^4.
$$

Bombieri–Vinogradov supplies the prime pairs. Elementary gcd-tail and valuation exclusions give the stated $h$ and exact divisibility. Thus $G=N^{1/4}(\log N)^{O(1)}$, but its part supported on primes below $t$ is only polylogarithmic. Supplying $t$, or a factorization of $N-1$ from which it can be selected, gives polynomial-bit recovery. Ordinary unskipped Fermat search takes $\Omega(X)$ steps on this family because $q-p\gg X$. The count applies at each sufficiently large scale. For inputs at the critical scale of $G$, obtaining a suitable multiple within the target cost remains open. Inputs with smaller $G$ need a separate argument because their overlap cannot reach the required threshold.

Consider the uniform population of all prime pairs in these bands conditioned on $R\le G\le2R(\log X)^4$, with no prescribed residue classes. Writing $m_B$ for the full $B$-smooth part and $H=(N-1)/G$, the tail bound is $\Pr(G_B>B^u)+\Pr(H_B>B^u)\ll e^{-u}$ for $B\ge e^4$, $u\ge0$ and $B^{u+1}\le X^{1/10}$. At $B=\exp(cQ_N)$ for fixed $c>0$, this gives $\log G_B=o(\log N)$ and $\log(N-1)_B=o(\log N)$ with probability $1-o(1)$. On those inputs, every subproduct of the raw smooth part fails the overlap threshold needed by the target-cost overlap bound. Keeping the whole remaining cofactor gives $S=N^{1-o(1)}$ and $Y\le N^{1/8+o(1)}$, even granting all of $G$ as overlap. These statements concern that completion bound and leave other uses of the data open.

To see where the tail bound comes from, take $\lambda=1/\log B$. For each possible $G=g$, the Brun–Titchmarsh inequality bounds the number of prime pairs by $O(X^2/(\varphi(g)^2(\log X)^2))$. The dyadic sum of $g_B^\lambda/\varphi(g)^2$ over $g\ge R$ is $O(1/R)$: expanding the nonnegative local increments of $(g/\varphi(g))^2g_B^\lambda$ gives a bounded Euler product, since $\lambda\sum_{\ell\le B}(\log\ell)/\ell=O(1)$ for prime $\ell$. For the second tail, $H_B>B^u$ supplies a divisor $B^u<v\le B^{u+1}$. Write $v^\lambda=\sum_{d\mid v}J_\lambda(d)$ with $J_\lambda(\ell^j)=\ell^{j\lambda}-\ell^{(j-1)\lambda}$ multiplicatively. Each $d$ imposes the single unit class $q\equiv p^{-1}\pmod{gd}$, and the product for $\sum_{P^+(d)\le B}J_\lambda(d)/\varphi(d)$ is bounded by the same prime sum. Both exceptional counts are thus $O(e^{-u}X^2/(R(\log X)^2))$. For the denominator, sum the prime counts in both bands over all moduli $t\in[R,2R]$ by Bombieri–Vinogradov. Discard pairs with $G/t>k_0$ for a sufficiently large fixed $k_0$: Brun–Titchmarsh on $td$ for $k_0<d\le X^{1/4}$ costs $O(X^2/(k_0 R(\log X)^2))$, and the remaining integer-pair sum costs $O(X^2/(RX^{1/4}))$. Each surviving pair occurs at most $k_0$ times, giving a population of order at least $X^2/(R(\log X)^2)$.

### 6.2 Factoring with a table of nearby factorizations

Suppose an algorithm completely factors every odd composite $m$ when given complete factorizations of $m-1$ and $m+1$. If its expected bit cost is $L_m[1/4,O(1)]$, ordinary factoring has the same bound. Recursively divide each requested neighbor by two. After $k$ divisions every remaining integer is at distance less than one from $N/2^k$, so memoization leaves only $O(\log N)$ subproblems. The same recursion works for a dense table of neighbors. Take all primes through $y\asymp Q_N$ and a window of radius equal to their product, with these parameters chosen monotonically at each input size. The supplied neighbors are exactly those divisible by at least one of the selected primes. They occupy a proportion $1-O(1/\log y)$ of each full period. Along a recursive path the current integer is within the original radius of $N/D$. At nonterminal states $D\le N$, and $D$ has only the selected prime factors, so their number is $\exp(O(Q_N))$. This proves the reduction for the dense table.

The same algorithm may request complete factorizations of other integers of its choice up to $m^\alpha$ for fixed $0<\alpha<1$, with a unit charge per query and time charged for reading the replies. The logarithms of the successive work bounds sum geometrically as the bit length decreases. For example, it may factor every nonzero $x^2-m$ in a window of $\exp(O(Q_m))$ successive integers $x$ starting at $\lceil\sqrt m\rceil$. These reductions require a routine that succeeds on every odd composite on which it is called.

What do these tables yield through congruences of squares? Fix $H=\lceil\exp(CQ_X)\rceil$ for $N\in[X,2X]$ and fixed $C>0$. Suppose one is given the complete factorizations of all nonzero rows $c(N+c)$ for $0<|c|\le H$ and $x^2-N$ for $|x-\lceil\sqrt N\rceil|\le H$. At $N=287$, the rows for $c=1,2$ have product $408^2$. Dividing $408$ by $2$ gives a square root of one modulo $287$, and the gcds of $287$ with $204-1$ and $204+1$ give $7$ and $41$. In any fixed separated pair of balanced prime bands containing a population of order $X/(\log X)^2$ at this scale, a proportion tending to one of the inputs have no nonempty subset of these rows with square product. To see the constraint, fix $A=\lceil\sqrt N\rceil$. If a prime of odd valuation in a quadratic row is shared with another row, it must divide an offset, a difference of two nearby squares, or some $(A+j)^2+c$. For fixed $A$ the list contains only $O(H^2\log X)$ distinct primes. Counting integers whose squarefree part is supported on this list excludes almost all inputs. The linear rows alone satisfy a separate count because a prime above $2H$ is unique to its row.

A separate way to use the arithmetic data has a quantitative sufficient condition. Given pairwise coprime moduli $S_i>1$ coprime to $N$, residues $a_i$, and positive integers $D_i\le S_i$, a lattice search finds a proper divisor $p$ satisfying $\gcd(p-a_i,S_i)\ge D_i$ for every $i$ whenever one exists, using $(1+N^{1/4}\exp(-E))$ times a polynomial in the input length, where $E=\sum_i(\log D_i)^2/\log S_i$ uses natural logarithms. For coprime moduli, the logarithm of the common divisibility is additive. Assigning weights proportional to $\log D_i/\log S_i$ gives a squared linear score divided by the weighted determinant cost, namely $E$. In each divisor window, linear congruences on the Taylor coefficients enforce those local multiplicities. Lattice reduction then gives a polynomial vanishing at each qualifying divisor, whose integer roots can be tested against $N$. The unproved step is to obtain a profile with $E\ge(\log N)/4-O(Q_N)$ on every input.

### 6.3 Comparing propagated square roots

For odd nonsquare $N$, take a positive $x$ near $\sqrt N$ and put $R=x^2-N$. Start with the known square root $z=x\bmod N$ of $R$. When $R$ is a unit modulo $N$ and its factorization is supplied, solve modulo each prime power of $|R|$, combine by the Chinese remainder theorem, and lift a resulting root $u$ of $N$ modulo $|R|$ into $[\sqrt N,\sqrt N+|R|)$. Then

$$
R'=(u^2-N)/R,\qquad (u/z)^2\equiv R'\pmod N,\qquad |R'|<|R|+2\sqrt N.
$$

The integer $u$ supplies a root of $N$ at the new modulus $|R'|$. After any $\exp(O(Q_N))$ chosen steps from $|R|\le\sqrt N\exp(O(Q_N))$, all auxiliary integers remain below $N^{1/2+o(1)}$. Thus the preceding reduction supplies their complete factorizations. Nonunit inverses are checked for a proper gcd. At a factored parent one can also sum a polynomial of the next helper over every choice of local signs. Choose fixed integer representatives of the local Chinese-remainder contributions; the lifted root is then a fixed offset plus their sum. Expanding a polynomial of degree $d$ in the helper gives a polynomial of degree at most $2d$ in the lifted root. Update the moments of that sum one prime power at a time by the binomial theorem. This costs polynomial work in the numerical degree and the written input size.

There is an independent way to compare the propagated root at any visited $R$. For $S\le\sqrt N\exp(O(Q_N))$ and $T\le\exp(O(Q_N))$, a continued-fraction search lists every integral representation $a^2-Nb^2=R$ with $|a|,|b|\le2^T$, for any requested $0<|R|\le S$. For a primitive positive pair, $|a/b-\sqrt N|\le S/(b^2\sqrt N)$, an instance of the [generalized continued-fraction approximation theorem](https://web.math.pmf.unizg.hr/~duje/pdf/bernadinduje.pdf). Expand a primitive approximation in adjacent convergents to $\sqrt N$ and check the pairs allowed by this approximation bound. For each primitive norm $\Delta\ne0$, an imprimitive representation exists precisely when $R/\Delta$ is a positive integer square and the scaled coordinates meet the height limit. The search compares $a\bmod N$ to the propagated root and tests both gcds. The bound includes representations with a common factor in $a,b$. For example, $N=235$ gives $16^2-N=21=31^2-4N$. Comparing $31$ with $16$ modulo $235$ yields the factors $5$ and $47$.

A finite search found a comparison between different parents at $N=37211$. For $x=196$ the parent is $1205$, and the lift $u=286$ gives $R'=37$. For $x=197$ the parent is $1598$, and $u=1231$ gives $R'=925=5^2\cdot37$. In each case $u$ differs from both $x$ and $-x$ modulo the parent. The roots of $37$ obtained as $286/196$ and $1231/(5\cdot197)$ modulo $N$ are $22404$ and $9219$. Their difference has gcd $293$ with $N$, and their sum has gcd $127$. These identities verify the selected instance. Its frequency on other inputs remains unknown.

Two distinct positive lifts at one parent that give the same signed squarefree part can also yield a split. For $N\in[X,2X]$, $|x-\sqrt N|\le\exp(CQ_X)$ and $0<|R'|\le\sqrt X\exp(C'Q_X)$, almost every balanced semiprime in fixed separated prime bands has no such pair at any of its initial parents, even after allowing every lift in the size range. The proof derives a small rational congruence for a hidden prime factor from any putative pair. It counts those congruences at large primes dividing $x^2-N$. An all-input bound guaranteeing a mixed root from different parents, from later steps or from the bounded norm search remains open.

## 7. Proved Obstructions and Open Problems

The following ordinary obstructions, with the indicated finite Lean cores, constrain specific representations and readouts (`code/obstructions.py`):
- **Coarse collar trees:** Every wide cap ($\ge 16\sqrt{A}$ on $A > \sqrt{N}/8$) retains an odd-source $2\times 2$ integer rectangle, forcing $\Omega(N^{1/4})$ leaves on completed false roots.
- **Polynomial grid covers (`GridPolynomialCover.lean`):** Covering $X \times Y \subseteq \mathbb{F}^2$ by zero sets of nonzero polynomials of degree $\le d_i$ requires $\sum_i d_i \ge \min(\lvert X\rvert, \lvert Y\rvert)$, forcing $> \sqrt{N}/(2048 D)$ degree-$D$ pieces on coarse balanced roots.
- **Carry-cut tensor rank (finite diagonal core in `AnchoredCarryBitCut.lean`; ordinary rank consequence):** Interleaved $t$-bit anchored multiplication cuts contain an exact $2^t \times 2^t$ diagonal identity minor ($2^{t-1}$ with leading-bit guards).
- **Non-stability & Fourier variance (ordinary analytic arguments; finite variance core in `FourierImportance.lean`):** The multiplication gate $1 + x + y + xyz$ vanishes at $z = 2, x = y = (-1+i)/2$ (the real specialization is nonzero and would preserve stability if the original were stable) and bit-copying $x_0 y_0 + x_1 y_1$ vanishes at $x_0 = y_0 = 1+i, x_1 = y_1 = -1+i$ ($\Im > 0$), ruling out gate-by-gate real-stable compilation; broad-box single-frequency Fourier importance sampling has variance $\ge 2^{\Omega(\sqrt{n})}$.

### Three Open Problems
Each of the following operations, with the stated correctness guarantee and polynomial bit cost on every input, would give a polynomial-time factoring algorithm through the corresponding reduction above.

1. **Truncated Binomial Sign:** On the public reached states, write $a=c\,2^{-(t+1)}\bmod N$ and $S_\ell(a)=\sum_{k<\ell}(-2)^k\binom{-a}{k}$. Acquire a factor or a residue $\delta\equiv(-1)^{i_*}\pmod r$ whenever the state is separating ($i_*<\ell<p$), with a uniform expected $\mathrm{poly}(n)$ bit-work bound on all public states; off-promise failure is allowed. Alternatively, cap and repeat the entire initialized chain as in §3.2, with a conditional expected bound at each reached promised state. The procedure receives no factor or promise certificate. This would improve the $\widetilde O(\sqrt\ell)$ acquisition baseline.
2. **Quartic Defect Gaussian:** Approximate $H_N(I) = \sum_{P\in I}\sum_{Q=1}^{2^n-1} e^{-\pi(n+4)(PQ - N)^2}$ to additive error $< 1/8$ in expected $\mathrm{poly}(n)$ bit work.
3. **Global Positive Compound Word:** Compile $(N, I)$ in $\mathrm{poly}(n)$ bit work into $A_0, \dots, A_{L-1} \in \mathbb{Q}_{\ge 0}^{r\times r}$ ($r, L \le \mathrm{poly}(n)$) with $(P_k(A_{L-1})\cdots P_k(A_0))_{V,U} = [p \in I]$.


## References

- Jean Kieffer, *Evaluating modular equations for abelian surfaces*, [primary preprint](https://arxiv.org/abs/2010.10094), §4.1 for genus-two reduction.
- David Harvey, *An exponent one-fifth algorithm for deterministic integer factorisation*, [primary preprint](https://arxiv.org/abs/2010.05450), for the existing factoring baseline, fast polynomial methods and historical references.
- Mark Jerrum, Alistair Sinclair and Eric Vigoda, *A polynomial-time approximation algorithm for the permanent of a matrix with nonnegative entries*, [J. ACM 51 (2004), 671–697](https://doi.org/10.1145/1008731.1008738). The exact support readout above uses matching instead.
- V. Strassen, *Einige Resultate über Berechnungskomplexität*, Jahresber. Deutsch. Math.-Verein. 78 (1976/77), 1–8; A. Shamir, *Factoring numbers in O(log n) arithmetic steps*, Inform. Process. Lett. 8 (1979), 28–31. These are historical arithmetic-model references, not bit-polynomial factoring results or lower bounds.

[*Conditional Relation Acquisition and Factor Recovery for Semiprimes*](https://github.com/sashakolpakov/wimmelbilder/blob/main/manuscript/conditional-relation-acquisition-and-factor-recovery-for-semiprimes.pdf) studies how often a sampled relation must succeed and how to convert those successes into a factorization.

Original repository copyright © 2026 Sasha Kolpakov, MIT License.
