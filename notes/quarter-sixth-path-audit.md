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

hence exponent $\alpha/2$. With the current $\alpha=1/3$ this is
$\exp(n^{1/6+o(1)})$. The operation returns a factor or a **new field
with one planted smooth value**; it does not acquire many relations in
one shared field.

The [incremental-field-records compiler](incremental-field-records.md)
and [two-point sampler](planted-two-smooth-values.md) plant several
records in one final field, with child operands
$C_1(m+1)\sqrt{n\,\mathrm{bitlength}(n)}$ for $m$ records. For fixed
polylogarithmic $m$ this is again $L[1/6]$. Neither note supplies a
useful squareclass rate. The [subpower record probes](subpower-record-probe-source.md)
reach preparation exponent $\alpha_j/3$ (so $1/9$ from the current
factorer) with $O(n^{2/3}\log n)$-bit probe operands, but useful
original incidence and a stopping law remain open.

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

**S1. Two square-cofactor atoms with a common principal prime.** If
one can acquire two atoms in one odd-degree field with
$F(P_i)=\ell h_i^2$ for the same prime $\ell$, and the prime ideal
above $\ell$ is principal (for example because $\ell$ is chosen as the
norm of a known element), then the ratio
$\eta=(a_1-b_1\alpha)/(a_2-b_2\alpha)$ has norm
$(h_1/h_2)^2$ and square ideal outside the bad support. When the ideal
square root is principal, $\eta$ is a unit times a square; if
$h_1=h_2$ then $\eta$ has norm one. A nontrivial unit then feeds the
compact unit reader. The [square-cofactor note](planted-square-cofactor-ideals.md)
already proves the ideal-square certificate; the missing piece is a
source acquiring two such square targets in one field at $L[1/6]$
cost without paying the full coefficient-window rejection for a
prescribed target pair. Adapting the exact two-point conditioning law
to square targets with small cofactors is the concrete calculation to
try.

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
primes. If $g=\gcd(A,B)$, then $g\mid H$ (use
$4Av^2+2Bv^2+B^2=-Dv^4$ and $H=A-t(2t+v)$ with $t=u-w$). If
$\gcd(L,N)=1$, then $\gcd(H,N)=1$, hence $\gcd(g,N)=1$; the primitive
atom $x/g$ has norm $(H/g)^2$ and retains the global sign, so it yields
no factor. If $\gcd(L,N)>1$, then $\gcd(H,N)>1$ already exposes a
factor of $N$. The parametrization therefore factors only when the
parameter $L$ itself reveals a divisor; it does not provide an
independent square-target source. The same component-confinement issue
must be checked for any proposed parametrization of $Q(A,B)=\ell H^2$.
If $\ell$ is not a square modulo $N$, then no solution has $H$
invertible modulo $N$, since $Q(A,B)\equiv(A+B/2)^2$ would make $\ell$
a square modulo $N$.

**S2. Exceed the squareclass rank in one fixed-degree field.** The
square-cofactor note observes that varying the multiplier controls at
most $d+1$ evaluations in degree $d$; more than $d$ compatible atoms
would force additional dependencies. The target is a source that
acquires $m>d$ atoms in one odd-degree field at $L[1/6]$ cost, with a
common square-target prime and controlled class-group $2$-rank. Then
either a norm-square relation or a unit relation is forced in $H_S$.
This is the most structural route: it replaces a probability estimate
by a dimension count. The immediate obstacle is that the
incremental-field-records compiler forces final degree at least $m+2$,
so the unit rank and $|S|$ grow with $m$; a fixed-small-degree
multi-point acquisition or a class-group-control argument is needed.

**Fixed-degree curve and surface obstruction.** A fixed irreducible
degree-$d$ form $F$ with $d\ge3$ cannot supply many primitive
square-target atoms by a fixed-degree parametrization. The level curve
$F(X,Y)=\ell$ has a smooth projective model of genus
$(d-1)(d-2)/2$, so it has finitely many integral points (Siegel for
$d=3$, Faltings for $d\ge4$). The square-target locus is the surface
$S:\ F(X,Y)=\ell Z^2W$ in $\mathbb P^3$. For $d=3$, $S$ is a cubic
surface with a double point at $[0:0:0:1]$ and is rational via lines
through that point. A line with direction $(u,v)$ gives
$$
x=\frac{\ell t^2u}{F(u,v)},\qquad
y=\frac{\ell t^2v}{F(u,v)},\qquad
z=\frac{\ell t^3}{F(u,v)}.
$$
For primitive $(u,v)$, the primitive $(x,y)$-part is exactly
$(u,v)$; writing $(x,y)=g(u,v)$ gives
$g^3F(u,v)=\ell z^2$, so the squareclass of $F(u,v)$ is that of
$\ell$, hence $F(u,v)=\ell h^2$. Thus the parametrization produces
no new primitive atoms: primitive square-target points on $S$ are
exactly the primitive solutions of the original square-target
condition. For $d\ge4$ the analogous projection involves a
$(d-2)$-th root and is not rational; the same primitive-reduction
condition persists. No rational line not through the singular point
exists for irreducible $F$: substituting a line forces the leading
$t^3$ term to vanish, i.e. $F(u,v)=0$. Consequently S2 must vary the
form or degree, or use a genuinely different multi-atom mechanism;
a fixed-degree surface parametrization cannot force the rank
excess.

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

**S4. Stage the subpower probe recurrence.** The subpower probe source
uses $A_j$ only on $O(n^{1/3})$-bit records and has
$O(n^{2/3}\log n)$-bit norm probes. Writing out the exact two-stage
recurrence for $\alpha_{j+1}$ in terms of $\alpha_j$ and the probe
cost would identify whether a stage can reach $1/6$ or only $1/4$.
The note currently stops at preparation exponent $\alpha_j/3$; the
useful-incidence and stopping theorems are the missing arithmetic
inputs.

Writing the missing useful-relation and stopping cost as
$\exp(n^{\rho+o(1)})$, the stage recurrence is
$$
\alpha_{j+1}
 =\max\!\left(\frac{\alpha_j}{3},\ \rho,\
                   \frac{2}{3}\alpha_{j+1}\right).
$$
The self-probe term $(2/3)\alpha_{j+1}$ is dominated by
$\alpha_{j+1}$ and does not constrain the fixed point. Starting from
$\alpha_0=1/3$, the resulting sequence is
$\alpha_j=\max(\rho,3^{-(j+1)})$ for $\rho>0$ (in the improvement
regime $\rho<1/3$), and $\alpha_j=3^{-(j+1)}\to0$ if $\rho=0$.
Thus the subpower schedule can reach $1/6$ precisely when the
useful-relation and stopping law has $\rho\le1/6$; otherwise its
limit is $\rho$.

## 4. Recommendation

For $L[1/4]$, the quarter-support route is already a complete reduction
with one missing joint estimate; Q1 or Q3 is the shortest path to a
theorem, because the worker and helper reader are already assembled.

For $L[1/6]$, S2 is the most promising structural target: force a
squareclass relation in one field by exceeding the relevant rank,
rather than proving a new probability lower bound. The concrete next
lemma is a fixed-small-degree acquisition of more than $d$ compatible
square-target atoms, or a common-base version of the one-point source.
The fixed-degree surface obstruction above rules out the cheapest
parametric version of that lemma, so any successful version must vary
the form or degree.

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

All 20 fields were accepted (average 1.1 attempts, maximum 2), with
average accepted-field time about 0.036 seconds including the
certificate check (local SymPy HNF/SNF; no remote host was used).
Across the run $\ell$ ranged from 11 to 7013, $\delta$ from 1 to 219,
$H$ had 237--246 bits, the form coefficients had 347--356 bits,
$\mathrm{disc}(F)$ had 1364--1414 bits and $T_0$ had 1709--1768 bits.
Every field passed the index identities, the prime-ideal index check,
the saturation certificate and the coprimality checks. This confirms
that the algebraic field/ideal-square atom pipeline is practical at
330 bits.

The run does not collect a squareclass dependence or factor $N$, and
it does not test the global relation stage. The exact asymptotic
degree-flexible source guards fail at 330 bits
($e_0=\lfloor(n-5)/(9008d)\rfloor-1=-1$ for $d=3$), so the benchmark
uses custom parameters satisfying the finite two-point guards. The
remaining bottleneck for the sixth route is therefore the multi-atom
or global squareclass step, not the single-field certificate.
