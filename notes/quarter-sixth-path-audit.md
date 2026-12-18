# Paths to L[1/4] and L[1/6]: current reductions and missing estimates

This note records the repository's present routes toward complete
factoring at $L_N[1/4,O(1)]$ or $L_N[1/6,O(1)]$. Neither exponent is
currently proved for a complete all-input factorer. Two conditional
reductions are already explicit, and the gaps are isolated below.

## 1. Current complete bound and the two target reductions

The strongest complete bound remains
$L_N[1/3,7.29/\sqrt[3]{6.06}]$
([complexity briefing](complexity-for-blake.md),
[Gentry-harmonic descent](gentry-harmonic-complete-descent.md)).
The acquisition-budget balance shows why the retained $1/3$ proof
does not improve by merely retuning $d$ and $B$
([balance](acquisition-budget-balance.md)). Its three charged terms are

$$
 b,\qquad d\log n,\qquad
 \frac{cn}{db}\log\!\left(2+\frac{cn}{db}\right),
$$

with minimum $\Theta_c(n^{1/3}(\log n)^{2/3})$. Escaping this balance
requires reducing one of base processing, private-shape acquisition,
or the smoothness/search loss. The one-point transfer below reduces a
recursive-call operand, not one of those three terms, so it does not by
itself lower the complete exponent.

### Quarter route: a single joint probability estimate

The [quarter-support reset worker](quarter-support-reset-advances.md)
and [birth-budget worker](birth-budget-factor-or-support-worker.md)
give a complete finite worker in an explicit quadratic field
$B=\mathbb Z[(1+\sqrt D)/2]$, $D=cN\equiv1\pmod8$. With
$q(n)=n^{1/4}(\log(2+n))^{3/4}$ and $H=\lceil\exp(Cq(n))\rceil$, one
capped attempt costs $L_N[1/4,O(1)]$ and returns one of:

1. a verified proper factor;
2. a compact totally positive nontrivial unit, with polynomial-bit
   certificate and phase bound; or
3. fresh coprime support $r_i>1$ with
   $\sum_i\lceil\log_2r_i\rceil>H$ and
   $\log_2\prod_i r_i>H/2$.

The [mixed-sign helper source](real-fundamental-unit-mixed-sign-helper-source.md)
gives constant mass of fields whose positive fundamental unit has
mixed scalar signs, under the project's pinned zero-free strip; the
[compact unit reader](compact-quadratic-unit-phase-readout.md) converts
any acquired nontrivial totally positive unit on such a field into an
odd fundamental-unit power at polynomial cost. The missing statement
is the joint bound

$$
 \Pr\!\left[\text{factor, or good helper and useful unit before the cap}\right]
 \ge \exp(-O(q(n))).
$$

The [quarter-support note](quarter-support-reset-advances.md) states
that this estimate is not proved. It is a joint event: constant
good-helper mass cannot simply be multiplied by a separate support or
unit-probability bound.

### Sixth route: an $L[1/6]$ component, not a complete factorer

The [one-point smaller-input transfer](planted-point-exponent-transfer.md)
proves that a complete factorer $A$ with bound
$\overline T_A(m)\le\exp(m^{\alpha+o(1)})$ yields a source-or-factor
operation at

$$
 P(n)\bigl(1+\overline T_A(s(n))\bigr),\qquad
 s(n)=8192\lceil\sqrt{n\,\mathrm{bitlength}(n)}\rceil,
$$

hence exponent $\alpha/2$. Substituting the current complete bound
$\overline T_A(b)\le\exp(O(b^{1/3}(\log b)^{2/3}))$ gives
$\exp(O(n^{1/6}(\log n)^{5/6}))$. The operation returns a factor or a
**new field with one planted smooth value**.

The [incremental-field-records compiler](incremental-field-records.md)
plants $m$ records in one final field, with child operand cap
$C_1(m+1)\lceil\sqrt{n\,\mathrm{bitlength}(n)}\rceil$.
For $m=(\log n)^{O(1)}$, substituting this cap gives expected work
$\exp(O((m+1)^{1/3}n^{1/6}(\log n)^{5/6}))$.
This certifies $L_N[1/6,O(1)]$ for bounded $m$ and
$\exp(n^{1/6+o(1)})$ throughout the polylogarithmic range.
The [two-point sampler](planted-two-smooth-values.md) supplies a pair
under its own coefficient law. A useful squareclass rate remains open. The
[subpower record probes](subpower-record-probe-source.md) use
$O(n^{1/3})$-bit preparation operands, giving preparation exponent
$\alpha_j/3$ ($1/9$ from the current factorer). The subsequent probe
operands have $O(n^{2/3}\log n)$ bits and are charged to the new-stage
factorer. Useful original incidence and a stopping law remain open.

The [square-cofactor ideal note](planted-square-cofactor-ideals.md)
does supply an ideal-square certificate and a finite squareclass group
$H_S$ for ratios of two square-target atoms in one field, with

$$
 \dim_{\mathbb F_2}H_S
 \le r_1+r_2+|S|+\dim_{\mathbb F_2}\mathrm{Cl}(\mathcal O_K)[2].
$$

The [odd-field norm-pooling theorem](odd-field-norm-pooling.md) shows
that for square-norm ratios in separate odd-degree fields the full
tensor kernel is only the direct sum of local kernels. Thus independent
one-point fields do not create cross-field relations.

## 2. Proposed routes to the quarter bound

**Q1. Couple the worker's no-unit event to a rare field property.**
Instead of multiplying marginal probabilities, prove a contrapositive:
if the worker reaches the support cap without a factor or nontrivial
unit, then the accumulated positive-phase columns remain strictly
separable and their dual witnesses a large class-group or regulator
parameter in the helper field. Count the good helper fields for which
this can happen. The helper source already gives a constant lower
bound on good fields under the pinned strip; the needed new lemma is a
uniform-in-helper count of fields supporting a length-$H$ separating
history. This is the most direct attempt at the exact missing joint
estimate.

**Q2. Charge useful outcomes to support births locally.** The
[fixed-palette separation theorem](fixed-palette-full-word-separation.md)
bounds the number of full-word queries per epoch by
$O(r^3\log(2r(B+1)))$ and terminates in a factor, a unit, or a genuine
basis change. Since every basis change either consumes old potential or
adds fresh support, and total fresh support is capped by $H$, a
per-birth lower bound on the probability that the new column makes the
fixed-palette cone nonseparable would give the joint estimate with a
factor $H$ loss. The missing arithmetic statement is that local rate;
it may be easier than the global $H$-step probability because it only
concerns one birth at a time.

**Q3. Run the worker inside a pre-acquired good helper field.** The
helper source can acquire a good field first. Prove a conditional
worker estimate for each good field (or for a positive fraction of
them), using the field's regulator and class-group bounds. The current
worker theorem is fixed-field and deterministic in its basis changes;
what is missing is the averaged unit-before-cap rate over the helper
law. This separates the sign/helper probability from the support
process without assuming independence.

## 3. Proposed routes to the sixth bound

**S1. Two square-cofactor atoms at a common simple root.** For two
primitive points $P_i=(a_i,b_i)$ in one odd-degree field with
$F(P_i)=\ell h_i^2$ and $\ell\nmid A b_i h_i$, where $A$ is the leading
coefficient, a common simple root $a_i/b_i$ modulo $\ell$ identifies
the same incoming prime ideal, which cancels. The
ratio $\eta=(a_1-b_1\alpha)/(a_2-b_2\alpha)$ has norm
$(h_1/h_2)^2$ and square ideal outside the bad support $S$.
If the square-root ideal is principal in the ring of $S$-integers
with generator $\gamma$, then $\eta/\gamma^2$ is an $S$-unit.
The global-unit step requires zero valuations at the primes in $S$
as well. Equal cofactors give norm one and can still leave nonzero
valuations at individual primes. The compact unit reader requires
a nontrivial global unit in its specified quadratic field.
The [square-cofactor note](planted-square-cofactor-ideals.md)
proves the ideal-square certificate. Acquiring two such targets in
one field at $L[1/6]$ cost without paying the full coefficient-window
rejection for a prescribed pair is a separate requirement.

**Conic square-target obstruction (pure square, $\ell=1$).** A direct
parametrization of $Q(A,B)=H^2$ does not supply such atoms. For integers
$u,v,w$, set
$$
L=2u+v-2w,\quad M=Q(u,v)-w^2,\quad
A=M-Lu,\quad B=-Lv,\quad H=M-Lw.
$$
Then $Q(A,B)=H^2$ identically. Modulo $N$, $c_0\equiv1/4$ and
$H\equiv L^2/4\pmod N$, while $A+B/2\equiv-H\pmod N$; equivalently
$A+B/2+H\equiv0\pmod N$. Thus every raw atom lies on one component of
the split conic and has the same global scalar sign $-H$ at both
primes. If $g=\gcd(A,B)>0$, then $g\mid H$, since the integral
quadratic form gives $g^2\mid Q(A,B)=H^2$. If
$\gcd(L,N)=1$, then $\gcd(H,N)=1$, hence $\gcd(g,N)=1$; the primitive
atom $x/g$ has norm $(H/g)^2$ and retains the global sign, so it yields
no factor. For squarefree odd $N$, the displayed congruence gives
$\gcd(H,N)=\gcd(L,N)$. A proper value of this gcd exposes a proper
divisor; a value equal to $N$ does not. The parametrization therefore
reports a proper divisor through this guard only when the parameter
$L$ already does so; it does not provide an
independent square-target source. The same component-confinement issue
must be checked for any proposed parametrization of $Q(A,B)=\ell H^2$.
If $\ell$ is not a square modulo $N$, then no solution has $H$
invertible modulo $N$, since $Q(A,B)\equiv(A+B/2)^2$ would make $\ell$
a square modulo $N$.

**S2. The squareclass dimension is not the polynomial degree.** The
[square-cofactor note, Section 4](planted-square-cofactor-ideals.md#4-what-two-targets-supply-and-the-resulting-rank-bound)
separates the at most $d+1$ coefficient parameters from the dimension
of $H_S$. The latter can be much larger than $d$. For $m$ supplied
points, ratios to one reference point give at most $m-1$ classes.
A dependence is forced when their number exceeds the dimension of
the group in which they lie; the inequality $m>d$ alone is
insufficient. Nor does existence of a squareclass dependence alone
establish an algorithm to find it, a nontrivial unit, or a successful
factor readout. The current two-point construction supplies one ratio
per field. Its coefficient count is not a relation-surplus theorem.

**Fixed-level geometry and primitive normalization: corrected scope.**
Let $F\in\mathbb Q[X,Y]$ be an irreducible binary form of degree
$d\ge3$ and let $\ell\ne0$. In characteristic zero the binary form
is squarefree. The projective level curve
$F(X,Y)=\ell T^d$ is smooth: away from $T=0$ its $T$-derivative is
nonzero, and at $T=0$ squarefreeness excludes a common zero of both
binary derivatives. Its genus is $(d-1)(d-2)/2$
([Stacks Project, Lemma 53.9.3](https://stacks.math.columbia.edu/tag/0BYA)).
Thus the usual fixed-level finiteness statements apply to integral
solutions of $F(X,Y)=\ell$; for example, see
[Siegel's theorem as recalled by Baker](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/abs/integer-points-on-curves-of-genus-1/2E2195CEC3D50EA56836A7C0945603B3).
This does not bound the union of levels $\ell h^2$ as $h$ varies.

The standard homogeneous closure of $F(x,y)=\ell z^2$ is
$$
 S_d:\quad F(X,Y)=\ell Z^2W^{d-2}\quad\text{in }\mathbb P^3.
$$
The previously written equation with a single $W$ applies only to
$d=3$. For a nonzero integral pair $(x,y)=g(u,v)$ with
$g=\gcd(|x|,|y|)>0$ and primitive $(u,v)$, homogeneity gives
$$
 g^dF(u,v)=\ell z^2,\qquad
 [F(u,v)]=[\ell][g]^{-d}
 \quad\text{in }\mathbb Q^\times/\mathbb Q^{\times2},
$$
provided $z\ne0$. In odd degree this is $[\ell g]$, which need not
equal $[\ell]$. In particular the cubic identity is
$F(u,v)=\ell g(z/g^2)^2$.

For an explicit counterexample to the old normalization claim, take
$F(X,Y)=X^3-2Y^3$ and $\ell=3$. The form is irreducible over
$\mathbb Q$, but
$$
 F(4,2)=48=3\cdot4^2,\qquad
 g=2,\qquad F(2,1)=6.
$$
The last value is not $3$ times a rational square. Removing the
common coordinate factor therefore does not preserve the required
square class in this example.

One geometric statement does survive: for $d=3$ the surface has no
$\mathbb Q$-lines. Restrict its coordinates to linear forms
$L_X,L_Y,L_Z,L_W$ on a putative line. If $L_X,L_Y$ are independent,
$F(L_X,L_Y)$ is irreducible, whereas $\ell L_Z^2L_W$ is zero or a
product of linear forms.
If they are dependent and not both zero, write them as $uL,vL$.
Irreducibility implies $F(u,v)\ne0$, and unique factorization forces
$L_Z,L_W$ to be proportional to $L$, describing a point. If both
are zero, the equation $Z^2W=0$ again leaves only points. This also
covers the chart at infinity. Absence of lines on the surface does
not prohibit rational parametrization; the cubic projection through
its double point is a separate construction.

The appearance of a root when inverting one chosen projection in
higher degree does not prove that every parametrization is
nonrational. The claimed general obstruction to primitive
square-target acquisition is withdrawn: neither fixed-level
finiteness nor the incorrect normalization established it. These
corrections also establish no acquisition rate or factoring bound.

**S3. Pool over a supplied common base.** The odd-field norm-pooling
theorem already handles separate odd-degree extensions $K_i/F$ over a
supplied odd-degree base $F$ and reduces the final kernel to a reader
in $F$. The independent one-point source does not supply a common
base. Acquiring a small common base (for example via the
[universal cubic unit source](principal-anchor-unit-compiler.md) or a
low-degree anchor) and then applying the one-point source over it is a
way to convert the direct-sum obstruction into a smaller-field
problem. The common base, compatible embeddings, and nonzero local
kernels all have to be priced within $L[1/6]$.

**S4. A formal exponent model is not a stopping theorem.**
The [subpower probe source, Section 4](subpower-record-probe-source.md#4-actual-smaller-probe-operands-and-complete-cost)
gives, for a polynomially bounded number of guarded calls, the invoice
$$
 \operatorname{poly}(n)\left[
 1+\overline T_{A_j}(O(n^{1/3}))+
 \overline T_{\rm new}(O(n^{2/3}\log n))\right].
$$
It explicitly leaves a useful-relation and paid stopping law
unproved, and requires any larger call budget to be charged
separately. The preparation exponent $\alpha_j/3$ follows for each
fixed supplied old-stage bound. A complete next-stage runtime
recurrence does not follow from this invoice alone.

The following scalar lemma clarifies the calculation previously
presented as that missing recurrence. It is an algebraic statement
about numbers, with no assertion that a factorer realizes them.
Let $a_0\ge0$, $0<\theta<1$, $0\le\lambda<1$, and let
$\rho_0,\rho_1,\ldots\ge0$ be supplied numbers. The equation
$$
 a_{j+1}=\max(\theta a_j,\rho_j,\lambda a_{j+1})
$$
has the unique nonnegative solution
$a_{j+1}=\max(\theta a_j,\rho_j)$. To see this, put
$b=\max(\theta a_j,\rho_j)$. A solution satisfies $a_{j+1}\ge b$.
If it were strictly greater than $b$, it would satisfy
$a_{j+1}=\lambda a_{j+1}$ and hence be zero, a contradiction.
Conversely $b$ satisfies the equation.

Induction now gives the exact identity, for $j\ge1$,
$$
 a_j=\max\left(
 \theta^j a_0,
 \max_{0\le i<j}\theta^{j-1-i}\rho_i
 \right).
$$
Indeed, multiplying the preceding maximum by $\theta$ advances
every old power by one, and the new floor $\rho_j$ supplies the
remaining term. For a constant floor $\rho_i=\rho$, its largest
contribution is the most recent one, so
$a_j=\max(\theta^j a_0,\rho)$ for $j\ge1$. At $j=0$ the value
remains the specified $a_0$ even if $\rho>a_0$.
If the supplied recurrence is only
$a_{j+1}\le\max(\theta a_j,\rho_j)$, induction gives the
corresponding upper bound, not equality.

With the formal choices $\theta=1/3$, $\lambda=2/3$ and
$a_0=1/3$, this gives
$a_j=\max(3^{-(j+1)},\rho)$ for $j\ge1$. Thus, within this
model, a value at most $1/6$ occurs exactly when $\rho\le1/6$.
This is not a necessary-and-sufficient runtime theorem: no bound
on the missing stopping work has been supplied, and an upper cost
envelope does not constitute a lower bound on actual work. Even a
constant-time computation satisfies arbitrarily loose positive
exponent upper bounds.

If $\rho=0$, the model gives a positive exponent at every finite
stage and convergence to zero as $j\to\infty$. Bounds proved for
each fixed $j$ do not, by themselves, allow choosing $j=j(n)$.
Such a step would need uniform control of the stage descriptions,
constants, asymptotic thresholds, error and stopping guarantees,
and the $o(1)$ terms. None is supplied by this scalar identity.
Even a separately proved bound $\exp(n^{o(1)})$ would not alone
mean polynomial time: $\exp((\log n)^2)=n^{\log n}$ is a
counterexample.

The [exact-rational checks](../research/2026-12-17-formal-recurrence-check/results.json)
exercise this numerical lemma, including varying floors and the
initial-stage exception. They verify no algorithmic acquisition,
stopping law, or new factoring exponent.

## 4. Recommendation

For $L[1/4]$, the quarter-support route is already a complete reduction
with one missing joint estimate; Q1 or Q3 is the shortest path to a
theorem, because the worker and helper reader are already assembled.

For $L[1/6]$, the supplied-field statements leave acquisition,
the actual squareclass dimension, relation detection and the final
readout as separate unresolved requirements. The inequality $m>d$
does not close them, and the withdrawn surface obstruction does not
rule out all fixed-degree constructions. No ranking of these
unresolved possibilities follows from the arguments in this note.

## 5. ARSE-100 square-target benchmark

An exact local implementation of the degree-3 two-point square-target
sampler and the ideal-square certificate was run on ARSE-100, which is
RSA-100 (330 bits). The scripts and the 20-field record are in
`research/2026-12-17-square-target-benchmark/`. The run uses the padded
coefficient algorithm with the explicit finite guards
$W\ge2M_w$, $H\ge22528(\beta+1)$ and
$|f_i|+4W|A_i|\le H|G_i|b_i^n/2048$, redraws targets and padded
indices after rejection while keeping the points fixed, and verifies
the exact certificate $I_i^\circ=\mathfrak p(J_i^\circ)^2$ after
saturation by $T_0$.

The saved record reports 20 accepted fields (22 attempts in total,
average 1.1, maximum 2), with two point records and two successful
certificate flags per field. The mean recorded loop time is
0.03574 seconds, including attempts and certificate computation but
excluding field setup, imports and final serialization. These are
local SymPy HNF/SNF timings; no remote host was used.
Across the run $\ell$ ranged from 11 to 7013, $\delta$ from 1 to 219,
$H$ had 237--246 bits, the form coefficients had 347--356 bits,
$\mathrm{disc}(F)$ had 1364--1414 bits and $T_0$ had 1709--1768 bits.
Every field records successful index, prime-ideal, saturation and
coprimality flags. The compact JSON omits the polynomial and ideal
matrices, so these flags cannot be independently rechecked from that
file alone. The target cofactors are recoverable as $h_i=\delta z_i$
from the retained fields, although they are not stored by name.
The flags are reported outcomes of the existing run, not a new
independent certificate verification.

The run does not collect a squareclass dependence or factor $N$, and
it does not test the global relation stage. The exact asymptotic
degree-flexible source guards fail at 330 bits
($e_0=\lfloor(n-5)/(9008d)\rfloor-1=-1$ for $d=3$), so the benchmark
uses custom parameters intended to satisfy the finite two-point
guards. These observations establish no full setup-cost measurement,
ordinary-draw acceptance law, or complete factoring bound. The
[record audit](../research/2026-12-17-square-target-benchmark/audit-records.json)
binds the saved results and current source bytes and states which
checks can be made without rerunning the sampler.
