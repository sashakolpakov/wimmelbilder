# A paid positive square reset violating a supplied rational dual

This gives one actual deterministic separation step. It does not bound the
number of steps needed to obtain a positive dependence or a useful unit.
It uses no samples or integer factorizations of child norms.

## 1. Coordinates, including newly exposed support

Let $`D=cN\equiv1\pmod8`$ be squarefree as in the existing source contracts,
and put

```math
B=\mathbb Z[(1+\sqrt D)/2],\qquad
 n=1+\lceil\log_2D\rceil,\qquad L=n+4.
```


Use this explicitly known maximal order for the new operation. Assume
$`N>64c`$; otherwise trial division through $`8\sqrt c`$ is charged.
The scalar map sends $`(1+\sqrt D)/2`$ to $`1/2\bmod N`$.

The acquired oriented opaque atoms $`Q_i`$ have pairwise coprime norms
$`a_i>1`$, with

```math
Q_i\bar Q_i=(a_i),\qquad Q_i+\bar Q_i=B,\qquad
 \gcd(a_i,N)=1.
```

They may be composite or perfect-power blocks. Their exact HNFs and
uniform valuation decompositions, not prime factorizations, are supplied.
Previously acquired odd unramified atoms extend from the conductor-two
order without changing their norms or exponent columns. The split prime
above 2 can also be a coordinate in $`B`$.

An oriented column $`f`$ denotes the principal ideal
$`\prod_i(Q_i/\bar Q_i)^{f_i}`$ of a norm-one element. Let
$`y\in\mathbb Q^r\setminus\{0\}`$ be the supplied dual, for example with
$`y\cdot f>0`$ for all current positive-real columns. Set

```math
M=\max_i|y_i|>0,\qquad |y_a|=M,\qquad
 \sigma=\operatorname{sgn}(y_a),\qquad
 Q=\begin{cases}Q_a&\sigma=1,\\\bar Q_a&\sigma=-1.\end{cases}
```

Thus the selected source direction has dual weight $`M`$. Set

```math
e=L+1.                                                   \tag{1}
```

In particular the numerical exponent is $`O(n)`$, independently of the
dual's denominators or condition number.

Fresh child support may refine an old opaque atom. This requires a dual
extension, not deletion of the old coordinate. If exact refinement gives

```math
Q_i=\prod_{\substack{j\in J_i\\\tau_j=1}}(Q'_j)^{k_j}
       \prod_{\substack{j\in J_i\\\tau_j=-1}}(\bar Q'_j)^{k_j},
 \quad k_j\ge1,\quad \tau_j\in\{1,-1\},                    \tag{2}
```

The old oriented difference $`Q_i/\bar Q_i`$ then has new column
$`(\tau_jk_j)_{j\in J_i}`$.
Choose the rational extension

```math
y'_j=\frac{\tau_j y_i}{\sum_{h\in J_i}k_h}.               \tag{3}
```

Then $`\sum_j\tau_jk_jy'_j=y_i`$ and $`|y'_j|\le M`$.
Every old column keeps exactly the same dual value. Genuinely new
support disjoint from all old norms receives weight zero. This includes
newly exposed split 2 if it was absent previously. Formula (3) is
necessary bookkeeping: newly named daughters of an old atom are not
new disjoint support.

The gcd-free and orientation refinement is the existing factor-free
HNF algorithm. At the split prime 2 in $`B`$, orientation comparison is
also exact from the maximal-order HNFs. No unknown prime factor is
declared known.

## 2. Binary ideal powering with its actual cochain

Maintain, for a binary prefix $`t`$ of $`e`$,

```math
J=\gamma Q^{2t},\qquad A=\mathrm NJ\le8\sqrt D,\qquad
 q=a^t\phi(\gamma),\qquad
 q^2=\operatorname{sgn}(\mathrm{Nm}\gamma)\,A\pmod N.
                                                               \tag{4}
```

Here $`a=\mathrm NQ=a_a`$, $`J`$ is primitive integral, and
$`\gamma`$ is a compact product-and-squaring program. Start at $`t=0`$
with $`J=B,\gamma=q=1`$.

For the next bit $`b`$, form only the bounded-size raw ideal

```math
K=J^2Q^{2b},\qquad \mathrm NK=A^2a^{2b}.
```

Its HNF has $`O(n+\log a)`$-bit entries. Apply the phase-zero
two-dimensional inverse-ideal reset to $`K^{-1}`$, and divide the
resulting integral ideal by its rational content $`d`$. With reset
multiplier $`\lambda`$, update

```math
J'=(\lambda/d)K,\quad
 \gamma'=(\lambda/d)\gamma^2,\quad
 q'=\phi(\lambda)q^2a^b/d,\quad t'=2t+b.                \tag{5}
```

The raw reduced norm is at most $`8\sqrt D<N`$, so each nonunit norm
gcd is a proper factor. On a living branch all inverse and content
denominators are $`N`$-units. No HNF for the numerical power $`Q^{2e}`$
is ever expanded.

The embedding covolume of $`K^{-1}`$ is
$`\sqrt D/\mathrm NK`$. The conservative reset metric bound

```math
\mathcal Q_0(\lambda)\le16\sqrt D/\mathrm NK
```

and the nonzero integer norm of $`\lambda K`$ imply

```math
|s(\lambda/d)|\le E:=2+\tfrac14\log_2D,\qquad
 s(x)=\tfrac12\log_2|\sigma_1(x)/\sigma_2(x)|.
```

Consequently the actual accumulated cochain satisfies

```math
|s(\gamma)|\le(2^{\operatorname{bitlength}(e)}-1)E
                 <2eE.                               \tag{6}
```

The cochain is not assumed to have phase zero.

## 3. Compensating the accumulated phase

Compute a certified approximation $`\widehat s`$ to $`s(\gamma)`$
with error at most $`1/4`$, using its compact weighted log program.
The total doubling weight is less than $`2e`$; additional log precision
$`O(\log e)`$ suffices beyond the precision for the individual quadratic
numbers. All fresh coefficients in (5) have polynomial bit length.

Set $`T_*=n+6`$, and choose an integer $`T`$ nearest to
$`T_*-\widehat s`$. Then

```math
|s(\gamma)+T-T_*|\le3/4,\qquad
 |T|\le T_*+2eE+1=O(n^2).                             \tag{7}
```

Perform one inverse-ideal reset of $`J^{-1}`$ at this signed phase $`T`$,
using the metric

```math
\mathcal Q_T(\mu)
 =2^{-2T}\sigma_1(\mu)^2+2^{2T}\sigma_2(\mu)^2.
```

Its dyadic coefficients have $`O(n^2)`$ bits by (7), even if $`T<0`$.
After its norm gcd test and rational content division by $`d_*`$, put

```math
J_*=(\mu/d_*)J,\qquad
 \beta=a^e\gamma\mu/d_*,\qquad f=\mathrm{Nm}\beta.
                                                               \tag{8}
```

The phase bound for this last multiplier is
$`|s(\mu/d_*)-T|\le E`$. Therefore

```math
s(\beta)\ge T_*-E-3/4>0,\qquad
 0<|f|=\mathrm NJ_*\le8\sqrt D.                        \tag{9}
```

All equations are exact except the certified log approximation used to
choose $`T`$. The resulting positive-phase claim follows from its stated
error bound, without requiring an exact log comparison.

The element

```math
\theta=\beta^2/|f|                                   \tag{10}
```

is totally positive, has norm one, and has first embedding strictly
greater than one. Its compact scalar is
$`\phi(\theta)=\operatorname{sgn}f`$.
As in the earlier deterministic reset, it is invariant under changes
of the old generators by unit multiples: its source uses only the old
HNF and the public root $`a^e`$ of $`a^{2e}`$. No sampled-call coefficient
is erased or replaced.

## 4. The full new column really violates the extended dual

Since

```math
(\beta)=(a)^eQ^{-2e}J_*,
```

we have

```math
(\theta)=(Q/\bar Q)^{-2e}\,J_*/\bar J_*.              \tag{11}
```


Extend and refine the opaque coordinates using $`J_*`$. In a primitive
integral ideal of the maximal order, inert rational primes do not occur;
a ramified prime occurs with exponent at most one and cancels in
$`J_*/\bar J_*`$. Unknown primes dividing $`N`$ are absent on the living
branch because $`\gcd(\mathrm NJ_*,N)=1`$. Split 2 is retained as an
ordinary oriented coordinate. Thus known $`2c`$ support creates no
rejection gate: ramified $`c`$ cancels, and split support is represented.
Explicitly, with $`d_c=\gcd(\mathrm NJ_*,c)`$, its ramified component is
the known ideal $`(d_c,\sqrt D)`$, so its removal does not require
factoring $`c`$.

Write $`b`$ for the resulting integer oriented column of
$`J_*/\bar J_*`$. All its atom norms are at least two, so

```math
\sum_j|b_j|\le\log_2(\mathrm NJ_*)
       \le\log_2(8\sqrt D)<L.                         \tag{12}
```

Let $`v_a`$ be the refined column of $`Q_a/\bar Q_a`$.
Equations (3) and (11) give the full new column

```math
F=b-2e\sigma v_a,\qquad y'\cdot(\sigma v_a)=M.
```

Hence

```math
\boxed{\quad
 y'\cdot F\le LM-2eM=(L-2e)M<0 .
 \quad}                                               \tag{13}
```

All existing strict positive inequalities remain unchanged under (3).
Equation (13) therefore acquires an actual positive-real column on the
opposite side of the supplied dual. If $`F=0`$, (13) is impossible;
in particular this proof does not mistake an already acquired unit for
a negative-dual column. Factor exits before (13) are successes.

## 5. Invoice and exact limitation

Selecting a maximal rational coordinate, choosing (1), binary powering,
all bounded-norm tests, compensated phase reset, exact scalar updates,
factor-free refinement and (3) cost polynomial time and storage in

```math
n+\text{bit size of the current atom/dual table}.
```

The displayed compact programs, not expanded numerical ideal powers,
are retained. The final scaled metric is polynomial written size
because maximal-coordinate selection made the numerical exponent
$`e=O(n)`$. No integer factorization, regulator, ideal-class oracle or
unpriced unit principalizer is used.

This defeats one given rational dual. It does not prove that repeatedly
recomputing a strict dual and adjoining the acquired violation terminates
in a bounded number of steps. New support, old-atom refinement, and
changes of the feasible dual all belong to that separate amortization
problem. It gives no general factoring exponent by itself.

The inverse-lattice metric and complete finite enumeration are given in
[the direct metric contract](full-word-positive-reset-margin.md#5-direct-metric-and-bounded-phase-window-contract)
and [the complete primitive menu](full-word-reset-primitive-choice-menu.md).
Exact opaque refinement and its charged normalization are given in
[birth-sensitive gcd-free amortization](birth-sensitive-gcd-free-amortization.md).
The full-word construction extends this single-coordinate operation.
