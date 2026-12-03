# Birth-sensitive amortization of acquired support

This audits the actual saturation/refinement implementation for the
full-word source, not a potential charged to every output norm. It uses
the explicit maximal-order and norm guard of the source. No factor
oracle, support-distribution hypothesis, source experiment, or Git
operation is used.

The source state is the one in
[support-birth-gate-and-streaming-dual.md](support-birth-gate-and-streaming-dual.md): $`D=cN`$ is squarefree,
$`D\equiv1\pmod8`$, $`c`$ is a known squarefree helper coprime to
the odd squarefree $`N`$, and $`B=\mathcal O_{\mathbb Q(\sqrt D)}`$
is written in its explicit quadratic integral basis. The norm cap is
$`Y=8\sqrt D<N`$, with integer norm comparisons made by squaring.
These are hypotheses of the acquired full-word source; this note does
not extend that source to arbitrary nonmaximal orders or nonsquarefree
discriminants.

## 1. Saturate before inserting anything

The old oriented atoms $`Q_i`$ have pairwise coprime integer norms
$`2\le a_i\le Y`$, with $`Q_i\bar Q_i=(a_i)`$ and
$`Q_i+\bar Q_i=B`$. Their HNFs, orientations, and exponent records
are acquired. Put $`S=\prod_i a_i`$, taking $`S=1`$ if the list is
empty.

The primitive integral child $`J`$ has norm $`m\le Y<N`$. First do
its norm gcd test; any nonunit result is a proper factor. On the living
branch remove the known ramified part. For the primitive maximal-order
child it has norm $`d_c=\gcd(m,c)`$, with ideal
$`(d_c,\sqrt D)`$, since ramified valuations are at most one. The
remaining unramified norm is $`m_0=m/d_c`$. Split 2 is retained, not
discarded. Repeated gcd stripping is also available if one uses a norm
record before primitive normalization, but is unnecessary here.

For $`m_0>1`$, compute

```math
h=\lceil\log_2m_0\rceil,\qquad
 g=\gcd(m_0,S^h\bmod m_0),\qquad r=m_0/g.
 \tag{1}
```

For $`m_0=1`$, set $`g=r=1`$. At each old prime,
$`h v_p(S)\ge v_p(m_0)`$; outside the old support $`v_p(S)=0`$.
Consequently $`g`$ contains **all** old-supported prime powers of
$`m_0`$, and

```math
\gcd(g,r)=\gcd(r,S)=1.
 \tag{2}
```

Only $`r>1`$ is a birth and may be inserted as a new norm base. The
integer $`g`$ is never inserted as a fresh basis entry. In particular,
a power of an existing base only changes the child exponent record,
unless its valuations or orientations genuinely split that old base.

Equation (1) uses modular powering and gcds. It does not compute a radical
or factor an old or new norm.

## 2. Concrete old-support refinement without factors

For every old base meeting $`g`$, extract its entire contribution

```math
g_i=\gcd(g,a_i^{\lceil\log_2g\rceil}\bmod g).
```

These contributions are pairwise coprime and their product is $`g`$.
Process the pair of labelled integers $`(a_i,g_i)`$ in a temporary
gcd-free factor list: split unequal noncoprime entries at their gcd,
retain their original-label multiplicities, and group equal final bases.
Each split preserves the labelled products and increases the number of
nontrivial occurrences; there are at most
$`\log_2a_i+\log_2g_i`$ such occurrences. Thus this is a polynomial
integer algorithm, not prime factorization.

Because every prime in $`g_i`$ already divides $`a_i`$, every final
daughter has positive old exponent. Commit the exact decomposition

```math
a_i=\prod_{j=1}^{d}b_j^{k_j},\qquad k_j\ge1,
 \tag{3}
```

with pairwise coprime $`b_j\ge2`$, together with the child exponents.
If the final list is just $`b_1=a_i,k_1=1`$, there is no numerical-basis
change. Temporary duplicate factor occurrences are exponent records,
not new support births.

Next refine orientation where a daughter occurs in the child. Primitive
unramified maximal-order ideals are cyclic: their HNFs provide a root of
the maximal-order quadratic polynomial modulo the norm. Reduce the old
and child roots modulo $`b_j`$. Their difference gcd with $`b_j`$
selects the whole prime-power blocks on which the orientations agree;
the complementary block has opposite orientation. The complements are
coprime because the roots are simple. This also holds at split 2 in the
maximal-order basis, where the two roots differ by an odd integer.

A genuinely mixed orientation splits a daughter into two coprime
daughters. A uniform conjugate orientation merely changes the **child's
sign record**: keep the old oriented ideal as the basis, rather than
renaming it. Old columns retain their exact exponent substitutions.
All decompositions can be verified by expanded HNF equality at norms
bounded by the old norms or by $`m_0`$.

The fresh part can be inserted as one acquired oriented opaque ideal of
norm $`r`$. Read the child root modulo $`r`$, or split its HNF at the
known coprime norm factors $`g,r`$. This needs no factorization of
$`r`$. Its internal prime orientations and powers are certified by
that actual ideal; its child exponent record is one. Later refinements
will split it only when a later input requires them.

Thus the committed basis remains pairwise coprime, consists of acquired
oriented ideals, and has exactly the union of all previously acquired
unramified support. Pure power updates and uniform orientation signs
cause no basis change.

## 3. The decreasing potential and the birth charge

Use base-two logarithms and the analytical potential

```math
\Phi=\sum_{a\text{ in basis}}(\log_2a-1)\ge0.
```

No logarithm comparison is needed by the algorithm. For a committed
old replacement (3), the exact drop is

```math
(\log_2a_i-1)-\sum_j(\log_2b_j-1)
       =(d-1)+\sum_j(k_j-1)\log_2b_j.
 \tag{4}
```

It is zero only for the unchanged one-daughter, exponent-one case.
Every proper replacement drops $`\Phi`$ by at least one: either
$`d\ge2`$, or $`d=1,k_1\ge2`$. Orientation splitting is the case
$`d=2,k_1=k_2=1`$, with drop exactly one.

A birth $`r>1`$ adds only $`\log_2r-1`$. Let $`q`$ count births and
$`v`$ count proper committed old replacements, including orientation
splits. At every finite prefix,

```math
v\le\Phi_{\rm init}+\sum_{\rm births}(\log_2r-1),
 \qquad
 v+q\le\Phi_{\rm init}+\sum_{\rm births}\log_2r.
 \tag{5}
```

Replacing several old atoms during one output is charged to their
individual drops; the number of outputs causing a basis change is no
larger than $`v+q`$.

Define computable integer budgets

```math
B_0=\sum_{\rm initial}\lceil\log_2a_i\rceil,\qquad
 B_{\rm born}=\sum_{r>1\text{ inserted}}\lceil\log_2r\rceil.
```

Then

```math
\#\text{basis-change episodes}\le B_0+B_{\rm born},\qquad
   \log_2S\le B_0+B_{\rm born},\qquad
   \#\text{current bases}\le B_0+B_{\rm born}.
 \tag{6}
```

The second inequality holds because old refinement never increases
the product of distinct bases: (3) implies $`\prod_jb_j\le a_i`$.
Births alone multiply that product by $`r`$. All new daughters still
have norms at most $`Y`$.

These bounds depend on births, not on the total number of output norms.
For example, arbitrarily many outputs whose old-supported part is
$`a_i^k`$, with no new orientation split, do not replenish $`\Phi`$
and do not create new bases.

## 4. No circular output-size invoice

At a current budget $`M=B_0+B_{\rm born}`$, writing $`S`$ takes at
most $`M+1`$ bits; alternatively it can be accumulated modulo $`m_0`$.
Each output norm has $`O(n)`$ bits. The saturation, old contributions,
temporary gcd lists, orientation checks, exact HNFs, and substitutions
therefore cost polynomial work in $`n+M`$ plus the written records
being updated. Their cost does not require a bound on the *number* of
future outputs.

The rest of the runtime consequence uses the root's separate fixed-basis
oracle/ellipsoid bound. State that bound as follows: while no basis
change occurs and the coordinate count is at most $`M`$, at most
$`Q(n,M)`$ calls occur before a factor, an acquired positive-unit
certificate, or the next basis change, where $`Q`$ is polynomial and
its rational arithmetic has polynomial written size. No claim about
that theorem is added by this potential proof.

Combining this supplied epoch bound with (6) gives at most

```math
(M+1)Q(n,M)
 \tag{7}
```

calls on a run with birth budget at most $`M-B_0`$. Thus the number
of output records is now bounded **after** the support argument, rather
than being assumed to bound it. The full-word source norm has
$`\log A=O(nM)`$, so its expanded source HNF and child construction
also have polynomial written size. Each old full-word column retains
the source's $`O(n^2)`$ coordinate bound after later refinements:
the exponent of a final daughter in any old atom is at most
$`\log_2Y=O(n)`$. The existing refinement, cochain, dual, positive-cone,
and unit-readout invoices are polynomial in this now bounded data.

Consequently the complete work is polynomial in
$`n`$, the initial written table/dual/cochains, and $`B_{\rm born}`$,
subject to that fixed-basis epoch bound. If the initial written input is
polynomial in $`n`$, this is $`\operatorname{poly}(n,B_{\rm born})`$.
An arbitrary large initial table is not omitted from the invoice.

## 5. A computable cap and the exact alternative

The successive birth integers are pairwise coprime and coprime to all
initial unramified support: refinement preserves support, and (2) removes
its full prime powers at every later step. Retain the unfactored integers
and their actual child-norm records as certificates.

Fix a public cap $`H`$ for $`B_{\rm born}`$. On obtaining a new child,
perform the norm gate and saturation first. If its birth would cross
the cap, stop before inserting it. The last attempted increment is at
most $`\lceil\log_2Y\rceil=O(n)`$; its source construction and gcd
test are already polynomial in the previous bounded table. Include this
last integer in the alternative certificate. The result is a factor,
a useful positive-unit certificate under the root's reader conditions,
or an acquired list of pairwise coprime fresh integers with

```math
\sum\lceil\log_2r\rceil>H,
 \qquad
 \log_2\prod r\ge\tfrac12\sum\lceil\log_2r\rceil>H/2.
```

All three outcomes have a paid polynomial invoice in
$`n`$, the initial written input, and $`H`$. The third outcome is an
arithmetic alternative, **not** a factorization of $`N`$.

No estimate that $`B_{\rm born}`$ stays small, or that the third outcome
is unlikely, has been proved here. The completed result is the actual
factor-free refinement algorithm and its birth-sensitive amortization.
