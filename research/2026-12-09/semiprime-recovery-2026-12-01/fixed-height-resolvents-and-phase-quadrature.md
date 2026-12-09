# Fixed-height product resolvents and the phase-quadrature invoice

This audits the [fixed-height product-resolvent receiver](../factor-recovery-from-fixed-height-product-resolvents.md). For integers N≥2 and b≥0, its fixed scalar is
\[
 H_N(s)=\sum_{1\le x,y\le N}\frac{x}{1+(xy-N-s)^2},
 \qquad |s|\le1/64,\quad L=\operatorname{bitlen}N.          \tag{1}
\]
The receiver uses O(L) rational offsets and O(L) absolute precision bits per value, then recovers the exact divisor sum; unmarked prefix values give an alternative proper-divisor search. The even Taylor coefficient, interpolation tail and signed-weight precision bounds were independently checked. That reduction is conditional on acquiring the scalar values. The present audit does not supply them at the quarter-exponential target.

## Paid point values and a paid outer tail

For real s the exact absolutely convergent identity is
\[
 H_N(s)=2\pi\,\Re\int_0^\infty
 e^{-2\pi u}e^{-2\pi i u(N+s)}
 \left(\sum_{1\le x,y\le N}x e^{2\pi i uxy}\right)du.       \tag{2}
\]
At every supplied rational u≥0, the inner marked bilinear phase has rational coefficients. The [bounded bilinear rectangle theorem](../wimmelbilder/notes/bounded-bilinear-character-acquisition.md) and its [polynomial-mark extension](inverse-paired-square-window-labels.md#cost-and-finite-precision) acquire it to absolute error 2^−b in polynomial work in b, L and the written node height. The [quadratic-phase energy source](quadratic-phases-at-the-integer-energy-scale.md) with zero energy gives another matching point-value contract. There is no numerical conductor scan in one such call. The elementary exponential factor at a rational node is also computable with polynomial precision work.

The total absolute mark is N²(N+1)/2≤N³. Consequently the integral tail after a supplied T≥0 has modulus at most N³e^−2πT. For example T=b+3L+4, an integer of polynomial bit length, makes that tail at most 2^{−(b+4)}. This proves a short LENGTH cutoff for the real integral; it does not bound the number of quadrature nodes needed inside that interval.

Any written finite node/weight list can be combined with a fully charged absolute-error budget. If its coefficient one-norm is W, point precisions include b+ceil(log₂(max(1,W))) and the elementary coefficient-rounding guards. The number of calls and the written coefficient heights are charged. Neither fine point accuracy nor a short interval of integration constructs a small list with a certified aggregate error.

For example, the elementary complex bound for the residual phase is
\[
 \left|\sum_{x,y}x e^{2\pi i z(xy-N-s)}\right|
 \le N^3\exp\big(2\pi(N^2+1)|\Im z|\big).                 \tag{3}
\]
Using this bound alone in an analytic-panel construction gives width O(N^−2) panels, hence a numerical inventory O(N²(b+L)) before the polynomial order/precision factors. This is an available crude quadrature invoice, not a lower bound for every possible integration method. A new aggregate-specific cancellation estimate could behave differently.

## A uniform real-cosine list already needs a numerical inventory

At s=0 write K(r)=1/(1+r²). Consider one list
\[
 \widetilde K(r)=\sum_{a=1}^q\omega_a\cos(t_a r),            \tag{4}
\]
with arbitrary real nodes and real weights, including signed weights. Suppose |K(r)−Ktilde(r)|≤δ at EVERY word residual in the full box. The actual row x=1 supplies r=1−N,...,0. Both functions are even, so this also supplies every difference i−j with 0≤i,j<N.

The probability measure (1/2)e^−|t|dt on R has Fourier coefficients K(r) for integer r. Its periodization onto [0,2π] has density
\[
 w(\theta)=\frac{e^{-\theta}+e^{-(2\pi-\theta)}}
                 {2(1-e^{-2\pi})}
 \ge\frac1{2\sinh\pi}.                                    \tag{5}
\]
Therefore the N by N Toeplitz matrix A_ij=K(i−j) satisfies
\[
 A\succeq \frac{\pi}{\sinh\pi}I.                           \tag{6}
\]
Indeed integrate the squared modulus of Σ_j v_j e^{ijθ} against (5), then use unweighted Fourier orthogonality. The matrix formed from (4) has rank at most 2q, by expanding each cosine into two rank-one exponential matrices. Entrywise error δ gives operator-norm error at most Nδ. If
\[
 \delta<\frac{\pi}{2N\sinh\pi},                             \tag{7}
\]
that approximating matrix is nonsingular. Hence q≥N/2. Positivity of the weights is not used. The fine wordwise accuracy that would certify the fixed-height receiver by summing absolute per-word errors is much stronger than (7).

This is the same finite Toeplitz rank method used in [frequency counts for product-residual filters](../positive-frequency-filters-on-product-residuals.md), here applied to the fixed Cauchy kernel instead of an approximate zero filter. It concerns a common uniformly accurate WORDWISE kernel list. It does not bound a signed estimate of the one scalar total, whose errors can cancel between different physical words.

## Arbitrary complex exponential nodes on an actual true row

There is also a two-sided-row bound which needs no symmetry of the approximating list. Write N=pq with integers 3≤p≤q; they need not be supplied to the algorithm. The full physical box contains the whole row
\[
 x=p,\qquad y=q+n,\qquad -(q-1)\le n\le q-1,
\]
since 1≤y≤2q−1≤N. Its residuals are pn. The target q by q matrix is
\[
 A_{ij}=\frac1{1+p^2(i-j)^2},\qquad 0\le i,j<q.           \tag{8}
\]
Its off-diagonal absolute row sum is less than 2Σ_{n≥1}(p²n²)^−1≤π²/27<0.4. Thus its smallest eigenvalue exceeds 0.6.

For any finite complex exponential list Ktilde(r)=Σ_{a=1}^J c_a exp(λ_a r), with arbitrary complex c_a and λ_a, the matrix Ktilde(p(i−j)) has rank at most J. This is an algebraic representation bound; it does not assert that the point supplier accepts arbitrary complex phase coefficients. Uniform kernel error δ on the stated actual row bounds the matrix perturbation norm by qδ. If δ<0.6/q, the approximating matrix is nonsingular, so
\[
                         J\ge q\ge\sqrt N.                \tag{9}
\]
This proves the requested arbitrary-complex-node check without invoking positivity or a symmetric quadrature. The unknown true row is used only in the proof of a uniform guarantee. This is not a procedure for finding that row, nor a bound on a scalar-specific integration algorithm.

## The rational shift-telescoping route

Fix real a=N+s and put f(x,y)=x/[1+(xy−a)²]. Its partial fractions in y are
\[
 f(x,y)=\frac1{2i}\left(\frac1{y-(a+i)/x}
                         -\frac1{y-(a-i)/x}\right).       \tag{10}
\]
For distinct pairs (j,σ), with j an integer and σ∈{1,−1}, the poles β_{j,σ}=(a+σi)/(x+j) lie in distinct integer-translation orbits over C(x). If β_{j,σ}−β_{k,τ} were a constant integer, taking x→∞ would make it zero. Equality of the rational functions then forces σ=τ by comparing coefficients of x, and j=k since a+σi≠0.

Consider a nonzero finite operator L=Σ_j a_j(x)S_x^j with coefficients in C(x). Every nonzero a_j leaves a simple pole of Lf in an isolated y-translation orbit, with nonzero residue ±a_j(x)/(2i). For a rational difference Δ_y G=G(x,y+1)−G(x,y), the simple-pole residues summed over each such orbit vanish by finite telescoping. Thus Lf cannot equal Δ_y G for rational G. This is the discrete-residue criterion of [Chen–Singer, Proposition 2.5, printed p.115](https://singer.math.ncsu.edu/papers/YAAMA1465.pdf#page=6); their [Theorem 4.11, printed p.124](https://singer.math.ncsu.edu/papers/YAAMA1465.pdf#page=15) gives the corresponding bivariate shift-telescoper classification.

This excludes only the stated rational-certificate row-shift route. It does not exclude a double-sum identity, differential telescopers, nonrational certificates, approximate methods, or identities required only on a finite integer grid. The argument is over the rational function field, not an impossibility claim for the finite scalar in (1).

## What a contour change does and does not acquire

A contour rotation cannot be rejected merely because the quadratic form xy has an indefinite Hessian. On the positive quadrant, −txy is quasiconvex for t>0, and an applicable mixed-log polygon source can cover an unguarded exponentially damped reading. Such a pointwise acquisition would still not justify the rotated outer integral.

The convergence test is explicit. For one residual r=xy−N−s, rotating u=v exp(iθ), v≥0 and |θ|<π/2, changes its exponential decay rate to 2π(cosθ+r sinθ). The actual box contains r=1−N−s<0 and r=N²−N−s>0. A fixed positive rotation therefore fails for large N; full-box decay requires tanθ<1/(N+s−1). A negative rotation requires |tanθ|<1/(N²−N−s). Rotating all the way to the positive imaginary axis makes negative-residual summands grow exponentially. Dropping those summands changes the requested scalar.

Splitting by the sign of r instead requires the physical guard xy≥N+s or its complement. Its boundary is curved. The cited hard-polygon quadratic/bilinear terminal and the scalar point contracts do not thereby acquire the sharply weighted sum on that guard. Whether a distinct curved-domain source applies must be proved with its own normalization and precision invoice. Thus the issue is the valid contour/convergence or curved-guard contraction, not an inference from a Hessian sign alone.

At present the displayed identities acquire rational-node values, an explicit tail, and any supplied finite phase-list combination at its written cost. They do not acquire a short joint outer contraction at height 1. The rank checks above apply only to uniformly accurate wordwise phase lists; they leave open aggregate-specific cancellation, structured simultaneous frequency evaluation, and other genuinely different scalar algorithms. No all-input factoring lower bound, black-box integration lower bound, or numerical target run is asserted.
