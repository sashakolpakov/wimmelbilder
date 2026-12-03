# Actual support births and an acquired streaming dual

This is a continuation of the acquired full-word reset
[full-word-positive-reset-margin.md](full-word-positive-reset-margin.md),
SHA `1ef5003c4da73e95800a6f8053216352c9019489f339092ee3932ab204294107`.
It gives a factor-free arithmetic test and an exact update rule. It does
not bound the first time the test fails, or prove a general factoring
exponent. The scope is the integer oriented kernel and its positive cone;
rational-norm parity relations and other gcd exits remain separate.

## 1. State and exact refinement

Use the same maximal quadratic order, known squarefree helper, living
norm guard and scalar map as the source. Put $`Y=8\sqrt D<N`$,
$`n=1+\lceil\log_2D\rceil`$, $`L=n+4`$, $`e=L+1`$. The current
opaque oriented atoms have pairwise coprime norms $`2\le a_i\le Y`$.
Include the known split prime above 2 in the initial palette. Its HNF is
acquired from the two simple roots of the maximal-order polynomial
modulo 2; this is not a factorization of an unknown norm.

The columns of $`E`$ are acquired positive-phase norm-one elements in
these split-difference coordinates. Let $`y`$ be a rational strict
dual, so $`y^\mathsf T E>0`$ coordinatewise. The existence of such a
dual is checked when needed; if no strict dual exists, the already
acquired positive dependence and unit readout are used instead.

One full-word reset acquires a primitive integral child $`J`$, norm
$`m\le Y`$, and a column

```math
F=b-2e\sum_{i:y_i\ne0}\operatorname{sgn}(y_i)v_i,
 \qquad \|b\|_1<L,
 \tag{1}
```

after the exact refinement of old atoms against $`J`$. The substitution
$`T`$ on old coordinates is injective; distinct old blocks have disjoint
daughter blocks. Its explicit dual extension $`y'`$ preserves all old
pairings and assigns zero to genuinely new support. The source proves

```math
y'\cdot F<0,\qquad \|F\|_\infty\le B_*:=L(1+2e).
 \tag{2}
```

Daughters whose primes already divided an old opaque norm are not
genuinely new. Changing their names or orientations does not remove the
old columns: all comparisons below use $`TE`$.

## 2. A computable arithmetic birth test

A primitive maximal-order ideal has no inert rational support and has
exponent at most one at a ramified prime ideal. Unknown support at the
original factors of $`N`$ has already caused a proper norm gcd under
$`m<N`$. Thus the ramified part of $`m`$ is exactly its factor in the
known squarefree helper $`c`$, and cancels in $`J/\bar J`$.

Set

```math
m_0=m/\gcd(m,c),\qquad S=\prod_i a_i.
```

If $`m_0=1`$, put $`r=1`$. Otherwise choose the integer
$`B=\lceil\log_2 m_0\rceil`$ and compute

```math
g=\gcd\bigl(m_0,S^B\bmod m_0\bigr),\qquad r=m_0/g.
 \tag{3}
```

This uses modular powers and gcds only. The product $`S`$ can be
accumulated modulo $`m_0`$; its expanded value is unnecessary.
For every prime $`\ell\mid S`$,
$`Bv_\ell(S)\ge v_\ell(m_0)`$, because
$`v_\ell(m_0)\le\log_2m_0`$. For every $`\ell\nmid S`$, the gcd has
zero $`\ell`$-valuation. Consequently

```math
r>1\quad\Longleftrightarrow\quad
 \text{the child has a split prime outside the old rational support}.
 \tag{4}
```

All powers of each old-supported prime are removed, even when an old
opaque atom is composite or a perfect-power block. No extraction of
those primes is used by the test.

After the ordinary oriented refinement, $`r>1`$ gives at least one
new coordinate $`j`$ with $`F_j=b_j\ne0`$. Primitivity is essential:
the child cannot contain both split orientations whose difference would
vanish. The acquired opaque block and its integer exponent suffice to
select $`j`$; its unknown prime factors are not needed.

## 3. What a birth implies for the exact kernel

At the selected new coordinate $`j`$, every old column of $`TE`$ is
zero. Hence $`F\notin\operatorname{span}_{\mathbb Q}(TE)`$, and

```math
\ker_{\mathbb Z}[TE\mid F]
   =\{(w,0): w\in\ker_{\mathbb Z}E\}.
 \tag{5}
```

The last equality also uses injectivity of $`T`$. It preserves the
actual old elements and cochains, not just a numerical nullity. In
particular no new integral unit word or positive circulation is acquired
from this one appended column. Any old nontrivial word remains available.

Thus, starting after a checked table with no useful integer-kernel word,
the first newly acquired integer-kernel unit requires an appended row
whose child has $`r=1`$, unless another factor/readout exit happened
earlier. This condition is necessary, not sufficient. If $`r=1`$, old
atom splitting or unresolved directions may still make $`F`$ independent
of the old column span.

This assertion does not exclude an $`\mathbb F_2`$ norm relation with a
fresh prime of even exponent. It does not bound scalar gcd exits, other
readers, or extra rows not included in the one-column iteration. If a
call emits several retained columns, apply (5) to their actual sequential
prefixes; there is no rule that all rows of one call share a single birth
decision.

## 4. Exact extension without another linear program

For $`r>1`$, retain the extended old dual values and put zero at all
other genuinely new coordinates, except for $`j`$, where set

```math
\widetilde y_j=\frac{1-y'\cdot F}{F_j}.
 \tag{6}
```

Then

```math
\widetilde y^\mathsf T TE=y^\mathsf T E>0,
 \qquad \widetilde y\cdot F=1.
 \tag{7}
```

The new dual is nonzero and rational. Since (2) is strict,
$`\widetilde y_j`$ has the sign of $`F_j`$. This is an acquired update
of a separating dual, not the assertion that its zero extension already
worked. The next full-word source can use this exact rational vector.

Equations (3), (6) and (7) therefore give a deterministic implementation
up to the first birth-free row, with no repeated LP calls on birth steps.
At a birth-free row one must perform the actual span/cone/phase tests;
there is no successful unit conclusion from support reuse alone.

## 5. Written-height and operation invoice

Here is a conservative explicit rational-height bound. Maintain all old
dual coordinates with a common positive integer denominator $`D_0`$
and integer numerators whose absolute values are at most $`H`$. Let
$`W=\max(1,D_0,H)`$. If an old block is split with multiplicities
$`k_j`$, its dual extension divides by $`K_i=\sum_jk_j\le L`$.
Multiplying all such denominators gives
$`K\le L^{s}`$, where $`s`$ is the number of current old coordinates;
unaffected blocks can be assigned $`K_i=1`$.

After refinement a common denominator is $`D'=KD_0`$ and all old
numerators have absolute value at most $`KH`$. Let $`s'`$ be the
refined coordinate count. Since $`|F_j|=|b_j|\le L`$, using (6)
gives a common positive denominator $`D'|F_j|`$; the new numerator
is

```math
\operatorname{sgn}(F_j)
       \left(D'-\sum_iY'_i F_i\right).
```

All unchanged numerators are multiplied by $`|F_j|`$. Therefore

```math
W_{\rm next}\le
 K(1+s'B_*+L)W,
\quad
 \log_2W_{\rm next}\le\log_2W+s\log_2L
                         +\log_2(1+s'B_*+L).
 \tag{8}
```

This includes numerator signs and every denominator, even when the dual
becomes numerically very uneven. The existing exact refinement invoice
bounds the total number of records after $`t`$ norm-capped outputs by
$`O(B_{\rm init}+tL)`$. Summing (8) consequently gives polynomial bit
height in $`n,B_{\rm init},t`$, and the initial dual height. Reading and
using the whole dual in the next expanded ideal word is paid by those
bits. No inverse numerical margin enters the source exponent.

All HNFs, modular powers, gcds, refinements, rational updates and retained
cochains therefore have polynomial total work in a *given paid number*
of iterations and its written tables. At a quarter-sized iteration
budget this bookkeeping remains quarter scale. The bound does not limit
that number of iterations.

## Exact next arithmetic question

For the actual adaptive word and fixed biased phase used by the reset,
how often does the residual child satisfy $`r=1`$, and how often do
those rows then create a nontrivial unit word? A fixed-support theorem
for independently uniform fresh phases does not answer this question:
the full-word operation uses a fixed compensated/direct phase and a
history-dependent ideal. Conversely, (5) is not an arithmetic upper bound
on that event; it states exactly which acquired rows can enlarge this
integer kernel. No unseen-coordinate entropy prior or random ideal law
has been inserted.
