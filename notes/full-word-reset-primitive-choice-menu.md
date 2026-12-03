# Complete primitive choices in the actual weighted reset

This constructive source variant uses the fully read full-word reset
1ef5003c, fixed-palette dyadic theorem be8a7280, and birth-budget
composition 7e05a2aa. The paired-content classification c0051262
remains in force: forced ideal divisibility pays its determinant cost.
There is no experiment, factorization call, solver call, repository
edit, or stopped-task retry. No source-incidence lower bound is claimed.

## Source and explicitly enlarged budget

Use the acquired maximal order $`B=\mathbb Z[(1+\sqrt D)/2]`$,
squarefree $`D=cN\equiv1\bmod8`$, and the existing polynomial helper
bound. Let $`K\ge1`$ be a PUBLIC NUMERICAL menu budget; polynomial
dependence on $`K`$ is paid. Put

```math
Y_K=8K\sqrt D,\quad n=1+\lceil\log_2D\rceil,\quad
 L=n+\lceil\log_2K\rceil+4,\quad e=L+1,\quad T=L+2.
 \tag{1}
```

Require $`Y_K<N`$; otherwise trial division through $`8K\sqrt c`$
is charged. Current atom norms are at most $`Y_K`$.
For the actual supplied rational query $`y\ne0`$, form the written
full-word ideal

```math
P=\prod_{i:y_i\ne0}(Q_i^{(\operatorname{sgn}y_i)})^e,\quad
 A=\operatorname NP,\quad \Lambda=(A)P^{-2}=\bar P/P.
 \tag{2}
```

The HNF and its bit size are paid. This fractional lattice has norm
one, embedding covolume $`\sqrt D`$, and known $`N`$-unit scalar
denominators.

Retain ALL primitive lattice rays

```math
\beta\in\Lambda,\qquad
 \mathcal Q_T(\beta)
 =2^{-2T}\sigma_1(\beta)^2+2^{2T}\sigma_2(\beta)^2
                         \le16K\sqrt D,              \tag{3}
```

orienting the first embedding positively and identifying $`\beta,-\beta`$.
Primitivity is a coordinate gcd in a basis of $`\Lambda`$, equivalently
primitivity of the integral ideal $`J=(\beta)\Lambda^{-1}`$. Each has

```math
1\le m=|\operatorname{Nm}\beta|=\operatorname NJ\le Y_K,\quad
 |s(\beta)-T|\le E_K:=2+\tfrac12\log_2K+\tfrac14\log_2D<T.
 \tag{4}
```

Perform every norm gcd gate; a nonunit result is a proper factor.
The multiplier $`\lambda=\beta/A`$ belongs to $`P^{-2}`$.
For $`K=1`$, (3) is exactly the native primitive metric menu.
For $`K>1`$ the metric and norm budgets have genuinely been enlarged.

Every living choice has its acquired scalar cochain and positive
norm-one element $`\theta=\beta^2/m`$. After exact refinement its
column and negative margin are

```math
F=b_J-2e\sum_{i:y_i\ne0}\operatorname{sgn}(y_i)v_i,\quad
 \|b_J\|_1<L,\quad
 y'\cdot F\le-(2e-L)\|y\|_1,\quad
 \|F\|_\infty\le L(1+2e).                             \tag{5}
```

These follow by the same refinement extension as the full-word
source. EVERY candidate retains the margin; selection does not
change that proof. The scalar of $`\theta`$ is the global norm
sign, not a new private root.

## Complete acquisition and the native constant-choice bound

After the determinant-one embedding rescaling in (3), write the
lattice covolume as $`\Delta=\sqrt D`$ and $`R^2=16K\Delta`$.
Acquire a Gauss-reduced basis $`b_1,b_2`$, with lengths
$`\ell_1\le\ell_2`$, coefficient $`|\mu|\le1/2`$, and perpendicular
height $`h`$. The symbols also denote their algebraic preimages.
Then

```math
\ell_1h=\Delta,\qquad h\ge(\sqrt3/2)\ell_2.           \tag{6}
```

Exact quadratic-algebraic Gram comparisons suffice. In the usual
size-reduction/swap loop, a swap whose new first squared length is
at least half the old one cannot be followed by another nonterminal
swap: the next nearest-integer coefficient is 0 or $`\pm1`$, and
the previous size-reduction inequality prevents shortening below
that first vector. Thus nonfinal swaps decrease by a fixed factor.
Every nonzero vector of $`\Lambda`$ has integer absolute norm at
least one, hence squared metric length at least 2. Initial Gram
heights and subsequent coordinate heights are polynomial in the
written input and $`T`$. This gives polynomial bit acquisition of
the basis, using exact nearest-integer and sign arithmetic in
$`\mathbb Q(\sqrt D)`$, not a real precision oracle.

If $`h>R`$, only the first basis line meets the ellipse, and there
is just its primitive ray. Otherwise every vector $`ub_1+vb_2`$
in (3) satisfies

```math
|v|\le16K,\quad |u|\le24K.    \tag{7}
```

Indeed $`|v|h\le R`$, $`|u+\mu v|\ell_1\le R`$,
$`\ell_1\le R`$, $`h\le R`$, and $`R^2/\Delta=16K`$.
Enumerate the full integer box, apply the coordinate gcd, exact
metric and sign tests, and deduplicate global rays. There are
$`O(K^2)`$ tests, including all rejected candidates.

The retained count is at most linear. Two distinct primitive
rays have transformed determinant a nonzero integer multiple of
$`\Delta`$. Their angular separation in the selected open
half-plane is at least $`\arcsin(1/(16K))`$. Hence

```math
\#\mathrm{menu}\le1+16\pi K<52K.   \tag{8}
```

In particular, the native $`K=1`$ menu has at most 51 rays.
This says nothing against the possible value of constant branching
in a long adaptive algorithm.

## Acquired smaller-child or many-choice alternative

If $`\ell_2>R/4`$, (6) gives

```math
\ell_1^2<{4\sqrt D\over3K},\qquad
                 |\operatorname{Nm}b_1|<{2\sqrt D\over3K}.
 \tag{9}
```

The first basis vector is an acquired primitive candidate, still
satisfying (4)--(5). This is an actual smaller residual bound.

If $`\ell_2\le R/4`$, put

```math
U=\lfloor R/(4\ell_1)\rfloor,\quad
 V=\lfloor R/(4\ell_2)\rfloor.
```

Both are positive. Every pair $`1\le u\le U,\ 1\le v\le V`$
has vector length at most $`R/2`$. At least $`UV/4`$ are coprime:
noncoprime pairs are at most
$`UV\sum_{d\ge2}d^{-2}\le3UV/4`$, by the elementary integral
bound on this sum. They give distinct primitive rays after the
global-sign convention. Floors lose at most a factor two per side,
and $`\ell_1\ell_2\le2\Delta/\sqrt3`$. Consequently

```math
\#\mathrm{menu}\ge{\sqrt3\over32}K. \tag{10}
```

These vectors are correlated, not independent samples.

Compute their residual HNFs. Equal residual ideals for two DISTINCT
rays give a nonrational unit by their quotient: the source lattice
cancels. Global duplicates $`\beta,\pm\beta`$ have already been
removed. A nonrational real quadratic unit has nonzero phase;
squaring handles either norm sign, and inversion if necessary
gives a nontrivial totally positive unit. All norm gates and
denominators were already checked. This unit's phase is
$`O(n+\log K)`$; the [paid unit reader](compact-quadratic-unit-phase-readout.md) applies on a good
helper field. No immediate mixed scalar is inferred.

Absent such a unit or an earlier factor, (10) supplies that many
DISTINCT residual ideals. For quarter-scale $`K`$, the smaller
bound (9) still has leading logarithmic size one-half of the
input, minus a sublinear term. It does not by itself lower the
general factoring exponent.

## Actual norm pencils and prime-pair incidence

In a basis of $`\Lambda`$, the norm is an acquired integral form

```math
F(u,v)=a u^2+buv+cv^2,\qquad b^2-4ac=D.     \tag{11}
```

Integrality follows from $`\operatorname N\Lambda=1`$; the
discriminant follows from determinant one relative to the maximal
order. Each affine line in the enumeration box is a quadratic
norm pencil. There is no independent-random-integer law.

Across the whole menu, distinct rays have integer coordinate
determinant $`k`$ satisfying

```math
0<|k|\le16K.            \tag{12}
```

If an unramified prime $`\ell>16K`$ occurs in the same orientation
in both relative ideals, both vectors lie in the same index-$`\ell`$
sublattice of $`\Lambda`$. Then $`\ell\mid k`$, impossible.
Thus each such prime occurs on at most two menu rows, with
OPPOSITE orientations. This also applies at primes in the old
source: the relevant ideals are relative to $`\Lambda`$.

After a paid sieve/trial division through $`16K`$, known ramified
removal, and old-support saturation, gcd-free refinement of the
remaining candidate norms has the one-vertex/two-vertex support
property of the previously acquired phase-zero Farey fan.
Singleton support pins that row's coefficient to zero in any
positive relation having no other occurrence of the prime.
A two-vertex base imposes its actual exponent-ratio equation.
These are acquired finite incidence tests, not a frequency law.

The small-prime coordinates, if not active already, are explicitly
additional data and must be charged before being treated as old;
their total available norm-bit mass is $`O(K\log(2K))`$.
Unlike the principal fan, every current column also contains the
common OLD source term in (5). Cancelling new rough support does
not make a unit unless the remaining old-and-small-prime column
also cancels. Aggregated word heights and cochains must be charged.
An arbitrarily amplified aggregate is not silently inserted into
the native bounded-integer-column dyadic contract.

## A paid selector and its exact missing estimate

For each living norm $`m`$, remove its known ramified part.
Relative to the ACTIVE old norm product $`S`$, acquire the new
support integer

```math
r=m_0/\gcd(m_0,S^{\lceil\log_2m_0\rceil}\bmod m_0),   \tag{13}
```

with the usual $`m_0=1`$ convention. This is the sealed
saturation-before-insertion operation. One explicit selector
minimizes $`\lceil\log_2r\rceil`$, with a fixed public tie rule.
All menu construction, norm gcds, HNFs, saturation and rejected
candidates are paid. Only the chosen row's support need be
inserted into the active palette; unselected data can be discarded.
Unselected prime factors are not added to the source word for free.

This finds an old-supported child whenever the entire menu
contains one. Uniform selection instead has conditional chance
at least $`1/(52K)`$ of selecting a specified successful member.
Neither statement proves that one exists at any reached query.

The complete menu/selector costs polynomial work in $`K,n`$
and the written current table. Child and historical coefficient
bounds use (1), so the fixed-palette and birth invoices are
repriced with this $`L`$. At quarter-sized $`K`$ and a paid birth
cap this remains quarter-scale work. The query/choice law is a
NEW specified policy; no source probability is imported from a
different dyadic or sign-only implementation.

The actual missing estimate is an all-input joint helper/trajectory
bound on accumulated selected births from (11)--(13), or on a useful
complete kernel. Many acquired ideals alone do not give that
estimate. No smoothness, mixing, independent determinant residues,
uniform class distribution, or principalization oracle is assumed.
