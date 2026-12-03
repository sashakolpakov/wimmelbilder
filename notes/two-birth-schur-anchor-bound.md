# Two retained births leave an initial-anchor separator

This checks the proposed quantitative strengthening of
sign-epoch-anchor-and-reversal.md, SHA256
cc02f32f77c7d30d2e34685cc52e3e923e2f4bcb3efc32227055b21a3d09e159.
It applies to a sign-only birth epoch with fixed $`L>0`$, $`e=L+1`$.
It does not apply to arbitrary later queries that omit or reverse born
orientations, and it does not discard the pre-epoch table.

Let $`F_1,\ldots,F_t`$, $`t\ge2`$, be chronological birth rows. Choose
one surviving daughter pivot $`p_i`$ from each birth's disjoint support.
All later epoch sources include the born atoms in their persistent
chosen orientations. Let the actual requery $`G`$ retain every such
born orientation, while allowing either orientation on initial anchors.
Include all refinements caused by $`G`$ in a common final basis.
Align each pivot and each initial-anchor daughter with its persistent
epoch orientation.

Set

```math
a=2e-L=L+2,\qquad A_{ij}=(F_j)_{p_i},\qquad
 g_i=G_{p_i},\qquad w=-A^{-1}g.
```


## 1. Multiplicities in one common basis

For each selected pivot $`p_i`$, let $`k_i\ge1`$ be its positive
multiplicity in the atom present immediately before the query $`G`$.
Every earlier atom containing that daughter refines into this pre-$`G`$
atom with a positive integral multiplicity. Its final multiplicity is
therefore at least $`k_i`$, indeed an integer multiple of $`k_i`$.
This assertion concerns the actual signed refinement substitutions,
with persistent orientations aligned; a change of reference HNF sign
does not change it.

The source did not contain this support before its birth, so
$`A_{ij}=0`$ for $`j<i`$. At the birth itself the pivot entry is the
positive child exponent, and after normalization

```math
0<A_{ii}/k_i\le L.
```

For $`j>i`$, the source contributes at most $`-2e k_i`$, while the
primitive child's exponent, divided by $`k_i`$, has magnitude at most
$`L`$. Thus

```math
A_{ij}/k_i\le-a\quad(j>i),\qquad g_i/k_i\le-a.       \tag{1}
```

The child of $`G`$ need not have an exponent divisible by $`k_i`$.
No such divisibility is used: $`k_i\ge1`$ and the ordinary child exponent
bound suffice. The row normalization is a positive rational scaling.

For any initial-anchor daughter $`p_0`$, define $`k_0`$ using its atom
immediately before $`G`$ in the same way. All historic $`F_i`$ included
that anchor in its persistent orientation, whereas $`G`$ may reverse it.
Consequently

```math
(F_i)_{p_0}/k_0\le-a,\qquad
 G_{p_0}/k_0\le2e+L.                                \tag{2}
```


## 2. Backward substitution amplifies the positive weights

The upper-triangular matrix $`A`$ has positive diagonal and nonpositive
upper entries. Its inverse is nonnegative, so $`w>0`$.
Divide equation $`Aw=-g`$ in row $`i`$ by $`k_i`$.
Using (1), and its positive diagonal at most $`L`$, gives

```math
w_i\ge\frac aL\left(1+\sum_{j>i}w_j\right).          \tag{3}
```

Let $`q=a/L>1`$. Backward induction on the tail sums yields

```math
\sum_{i=1}^t w_i\ge(1+q)^t-1.                      \tag{4}
```

These are inequalities for the actual acquired Schur coefficients,
not an arbitrary replacement of them.

## 3. Every initial anchor remains negative after elimination

The positive residual column is $`Z=G+Fw`$; its chosen birth pivots
vanish. At any initial-anchor daughter, equations (2)--(4) give

```math
\boxed{\quad
 \frac{Z_{p_0}}{k_0}
 \le 2e+L-a\left[\left(1+\frac aL\right)^t-1\right]<0.
 \quad}                                             \tag{5}
```

For the strict sign, $`t\ge2`$ and $`q>1`$ imply
$`(1+q)^t-1>3`$. The right side of (5) is therefore less than

```math
2e+L-3a=4L-4e=-4.
```

The exact constant is immaterial; the strict negative sign is uniform.
Clearing the positive denominator of $`w`$ preserves it, as well as
the actual positive compact cochain from the Schur construction.

This argument can be applied to each acquired requery separately.
Further common refinements multiply coordinates by positive
multiplicities after alignment. Hence all such Schur residuals remain
strictly negative on the same chosen initial-anchor coordinate.

## 4. Exact scope

The selected birth rows together with these requeries cannot by
themselves give a nonzero nonnegative kernel word: eliminating the
birth pivots leaves residuals sharing the strict anchor separator.
Unselected daughter coordinates and fresh support of $`G`$ remain
present throughout; none was projected away in reaching (5).

Pre-epoch columns are different. Their selected birth-pivot entries
are zero, but their initial-anchor entries need not have the sign in
(5). In a relation involving any residual $`Z`$, their aggregate anchor
contribution must be strictly positive. Thus they may change the full
cone outcome and must remain in its actual test. Old-only relations
are unaffected.

The proof excludes neither signed integer kernel words, nor norm-parity
relations, proper gcd exits, different source constructions, or queries
that change the born source orientations. In particular it is not a
general obstruction for the dyadic policy, whose query signs need not
obey this sign-only condition. It supplies no source-rate or iteration
bound.

No sample, solver, build, factorization or repository edit was used.
