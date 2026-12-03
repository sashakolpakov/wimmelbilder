# Persistent anchors and an acquired positive Schur reduction

This concerns the actual full-word source `1ef5003c` and sign-only
birth epochs `246d6ab7`, not the restarted ellipsoid policy. Write
$`L=n+4`$, $`e=L+1`$, and $`B_*=L(1+2e)`$. All fields, maximal
orders, primitive-child norm gates, scalar maps and compact cochains are
those of these source notes. A proper factor found in any call is an
immediate successful exit. No sample or frequency hypothesis is used.

## 1. Every initial anchor separates the new epoch rows

Choose an initially present unramified opaque atom with its orientation
selected by the nonzero starting dual. All old selected orientations
persist during a birth epoch; a new atom is oriented as its actual
primitive child. Reference HNF signs may change, so the following
statements always align a daughter with this persistent chosen
orientation.

Fix any finite prefix and refine every retained column to its final
acquired basis. Let $`j`$ be any daughter of the chosen initial atom.
For every new full-word column $`F_t`$ in the prefix,

```math
(F_t)_j=b_{tj}-2e k_{tj},
       \qquad |b_{tj}|<L,\quad k_{tj}\ge1.
       \tag{1}
```

Indeed the source at that call included the unique old atom containing
this daughter, in the persistent orientation. Its later exact
substitution has a positive integral multiplicity $`k_{tj}`$. The
primitive child has norm at most $`Y`$, so even after all later
refinements its exponent in any acquired daughter has absolute value
at most $`\log_2Y<L`$. Disjoint old blocks prevent another source
atom from cancelling that contribution. Thus

```math
(F_t)_j< L-2e<0.            \tag{2}
```

The signed coordinate functional at $`j`$, or its negative if a
strictly positive separator is desired, is therefore an explicit
separator for **all new epoch columns**. Selecting an acquired daughter
does not require factoring its opaque norm. The statement also covers
the first birth-free row, provided it is issued before changing the
persistent source signs.

Consequences and limits:

* New epoch rows alone have no nonzero nonnegative kernel word, even
  if support reuse has occurred. If the pre-epoch table is empty, a
  positive-cone success requires a change of source orientations or
  additional differently constructed rows.
* Pre-epoch columns need not have the sign (2). They must remain in
  the actual cone test. In any nonnegative relation involving new
  rows, their weighted anchor contribution must be strictly positive.
  If all pre-epoch anchor entries are nonpositive, such a relation is
  impossible as well.
* This does **not** forbid signed integer kernel vectors. Their
  cochain may be a nontrivial unit, or an identity; positivity of its
  phase is not supplied by (2). Nor does (2) constrain other norm-parity
  readers or independent factor exits.

## 2. A literal one-anchor reversal is acquired

At an acquired current table, reverse the chosen orientation of one
initial anchor and all its current daughters, retaining the chosen
orientations of all other atoms. Query the full-word source with these
signs and rational coordinate magnitudes one. The source theorem takes
any nonzero rational query; it need not be a strict dual for the retained
table. This is one paid arithmetic call, not an existence oracle.

On the living branch its column $`G`$, in the common refined basis,
is strictly positive on each reversed-anchor daughter and strictly
negative on every previously present unflipped daughter:

```math
G_j=b_j+2e k_j>2e-L>0 \quad\text{on the reversed anchor},
 \qquad
 G_j=b_j-2e k_j<L-2e<0 \quad\text{on an unflipped atom}.
 \tag{3}
```

Fresh coordinates contain only the actual child contribution. Norm,
content, scalar and phase gates are exactly those of the source. All
retained and new cochains are norm one, totally positive, and have
strictly positive phase.

For one fixed reversed coordinate $`j`$, put
$`u_i=-(F_i)_j>0`$ and $`v=G_j>0`$. The actually acquired positive
product

```math
\Theta_i^{,v}\Theta_G^{,u_i},\qquad
        Z_i=vF_i+u_iG,
        \tag{4}
```

has zero $`j`$-coordinate. Its exponent bits are polynomial since
$`u_i,v\le B_*`$. For the set of negative-anchor rows $`F_i`$ and
this one positive-anchor row, a nonzero nonnegative kernel exists
**if and only if** one exists among the $`Z_i`$. The anchor equation
forces the coefficient of $`G`$ to be
$`\sum_i u_i w_i/v`$; substitution gives the claimed equivalence.
This is an exact positive Schur reduction, with real cochains, not just
a projection of numerical vectors.

It is not automatically a progress guarantee. An unflipped initial
anchor still separates every new row, including $`G`$ and (4).
Therefore reversing only one initial anchor cannot create a positive
relation among these new rows if another initial anchor remains
unflipped. Old pre-epoch rows may change that conclusion and must be
included explicitly. Also, any fresh coordinate unique to $`G`$
has the same nonzero sign in every $`Z_i`$; then these products cannot
cancel it by themselves.

## 3. Eliminate all retained birth pivots at once

There is a stronger acquired reduction using the chronological birth
rows. Let $`F_1,\ldots,F_t`$, $`t\ge1`$, be the rows at the actual support births
of one epoch. Later refinements are allowed. From the surviving
descendants of each row's fresh support choose one current daughter
pivot $`p_i`$, aligned with its chosen child orientation. Supports
born at different times are disjoint, so the pivots are distinct.
Set $`F=[F_1\ \cdots\ F_t]`$, and let $`\pi`$ restrict to these
$`t`$ coordinates. Then

```math
A=\pi F,\qquad
 A_{ij}=0\ (j<i),\quad A_{ii}>0,\quad A_{ij}<0\ (j>i).
 \tag{5}
```

The zero entries express actual absence of that support before its
birth. The diagonal is the positive child exponent, possibly multiplied
by later daughter exponents. The later entries are negative by (1),
applied from that atom's birth onward. All entries have absolute value
at most $`B_*`$, and the positive diagonal is at most $`L`$.

Write $`A=D_0-U`$, with $`D_0`$ positive diagonal and $`U`$
strictly upper triangular and nonnegative. Hence

```math
A^{-1}=\sum_{h=0}^{t-1}(D_0^{-1}U)^hD_0^{-1}\ge0.
 \tag{6}
```

No prime information or class calculation is required: these are exact
rational operations on the acquired column table.

Now issue an actual full-word query that may reverse any chosen subset
of the initial anchors, but keeps **all born-atom orientations** chosen
at their births. Its column $`G`$ has $`g=\pi G<0`$ entrywise,
even if this query refines an old atom or introduces further support.
Thus

```math
w=-A^{-1}g>0,\qquad Z=G+Fw,\qquad \pi Z=0.
       \tag{7}
```

With $`d=\det A>0`$ and $`c=-\operatorname{adj}(A)g\ge0`$, the
integer column and actual compact cochain are

```math
\widetilde Z=dG+Fc=dZ,
       \qquad
       \Theta_G^{,d}\prod_{i=1}^t\Theta_i^{,c_i}.
       \tag{8}
```

They have norm one, strictly positive phase, legal scalar evaluation,
and the entire displayed ideal column. No expansion of exponentially
large field elements is needed. Bounds
$`d\le L^t`$ and $`|c_i|\le t!B_*^t`$ give polynomial exponent
bit length $`O(t\log(tB_*))`$. Exact matrices, repeated-squaring
compact products and modular evaluation are polynomial in the written
table. Subsequent unit extraction uses the [paid compact reader](compact-quadratic-unit-phase-readout.md).

This eliminates **one coordinate per retained birth** in a positive
word, not just one anchor. If a birth has several final daughters,
its other daughter coordinates remain; none is silently discarded.
Fresh support of $`G`$ remains too.

## 4. Exact cone criterion with the whole pre-epoch table

Let $`E`$ be the complete pre-epoch column table, retaining its actual
positive-phase norm-one cochains. Since the selected
birth supports were genuinely new, $`\pi E=0`$, even after common
refinement. Let $`G_1,\ldots,G_s`$ be acquired requery columns with
negative entries at all selected birth pivots, and form their $`Z_j`$
by (7). Additional refinements and coordinates from these queries must
be included in the common table. Then

```math
\exists\,(u,x,z)\ge0,\ (u,x,z)\ne0:
       Eu+Fx+Gz=0
 \iff
 \exists\,(u,z)\ge0,\ (u,z)\ne0:
       Eu+Zz=0.                                      \tag{9}
```

Indeed the pivot equations force
$`x=-A^{-1}(\pi G)z\ge0`$, and the remaining equations are exactly
the right side. Conversely these coefficients reconstruct the original
word. Nonzeroness is preserved since $`A`$ is invertible. Scaling each
$`Z_j`$ to its integer version (8) does not change cone feasibility.
An LP with the nonzero normalization is therefore an exact test, and a
successful test gives an actually acquired positive unit word.

One can also retain any additional existing rows and apply the same
elimination with their actual pivot values. If a retained row has
nonnegative or mixed pivot values, the elimination coefficients are
not automatically nonnegative. In that case the exact constraint
$`-A^{-1}(\pi G)z\ge0`$ must remain in the LP. It cannot be dropped
by treating an arbitrary projection as a positive cochain.

## Scope of the progress

Persistent initial anchors give an exact separator for the new
sign-only epoch rows. Reversing an anchor is an acquired arithmetic
operation. Equations (7)–(9) then remove all retained birth pivots by
explicit positive cochains and preserve the full old-table cone test.
This can reduce the finite cone problem, but does not bound remaining
daughter dimensions, force a birth-free reversal, or guarantee
cancellation of its residual columns. No useful-source probability,
small-birth-budget theorem, or new general factoring exponent follows.
The constructive target is now the actual residual cone in (9), with
all remaining coordinates and every failed requery paid.
