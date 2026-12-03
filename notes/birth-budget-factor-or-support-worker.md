# A paid factor-or-unit-or-new-support worker

Combine [fixed-palette-full-word-separation.md](fixed-palette-full-word-separation.md) with
[birth-sensitive-gcd-free-amortization.md](birth-sensitive-gcd-free-amortization.md). The first supplies a bounded
number of actual arithmetic calls on a fixed basis; the second bounds
the number of basis changes by *fresh support*, not by output count.
The full-word source and all its cochains remain those of 1ef5003c.

This is a new restarted cutting-plane policy. It is not the sign-only
birth-epoch sampling law: ellipsoid query signs can change inside a
fixed-basis epoch. No probability statement for one policy is transferred
to the other.

## The finite worker

Fix the supplied field and helper data, a written initial atom/column
table with the source's coordinate bounds, and a public integer cap
$`H\ge1`$. The standalone initialization may use the known split
prime above 2 with an empty column table. Put

```math
B_0=\sum_{\rm initial}\lceil\log_2 a_i\rceil,
 \quad A_{\rm ins}=\sum_{\rm inserted\ births}\lceil\log_2 r\rceil,
 \quad Y=8\sqrt D<N,
```

where each $`r`$ is the acquired new-disjoint norm part after the
child's proper-gcd gate, known ramified removal, and old-support
saturation. A failed initial norm guard uses the existing trial-division
exit. All numerical dependence on $`H`$ below is paid.

Run the following operations.

1. On the current basis run the rational central-cut procedure of the
   fixed-palette theorem. Every arithmetic query is an actual full-word
   positive reset. Retain its complete column and cochain. Earlier
   proper factors are successful exits.
2. Saturate each child before inserting a basis entry. If its fresh
   norm part would make $`A_{\rm ins}+\lceil\log_2r\rceil>H`$, stop with that extra norm record and
   the previously recorded birth list. No hidden factorization or
   prime-count test is used.
3. Otherwise refine only the old-supported part, insert the fresh part
   once, and rebase all historical columns exactly. Restart the
   cutting-plane procedure if and only if this changes the actual
   basis. Uniform conjugate orientation and repeated powers only
   change the child's signed exponent record, not the basis.
4. If the fixed-basis procedure produces a nonzero nonnegative kernel
   word, construct its compact totally positive unit. Its phase is
   strictly positive. Apply the [phase-halving unit reader](compact-quadratic-unit-phase-readout.md) when
   the helper is good, or return the unit as the field-level outcome.

The number of bases while the cap is respected is at most $`B_0+H`$.
The number of basis-change episodes is at most $`B_0+H`$. With
$`M=B_0+H+1`$, the fixed-basis theorem uses at most

```math
Q(n,M)=1+O\!\left(M^3\log(2M(n+1))\right)
```

arithmetic calls per epoch; its parameter $`B=O(n^2)`$ is the
coordinate bound, not an unknown class-group quantity. Thus

```math
\#\text{full-word calls}\le (M+1)Q(n,M)+1
                         =\operatorname{poly}(n,B_0,H).       \tag{1}
```

The last term allows the cap-crossing call. Every failed cut, query,
child norm test and proper refinement is included. The existing
cochains, source HNFs, query precision, final rational LP and integer
coefficient word have polynomial written size in the same parameters
and in the complete written initial input. Their *bit* work, not merely
their call count, is therefore polynomial.

## The exact output alternative

For each fixed supplied field, the worker returns within that invoice:

* a verified proper factor of $`N`$; or
* an acquired compact totally positive nontrivial unit; or
* a list of actual fresh integers $`r_i>1`$, each at most $`Y`$,
  pairwise coprime and coprime to initial unramified support, with
  their child ideal/norm records, such that

```math
\sum_i\lceil\log_2 r_i\rceil>H,
  \qquad \log_2\prod_i r_i>H/2.                        \tag{2}
```


The cap-crossing increment is at most $`\lceil\log_2Y\rceil=O(n)`$.
Its record is also acquired and paid. At this exit, let
$`A_{\rm cert}=A_{\rm ins}+\lceil\log_2r_{\rm last}\rceil>H`$;
the committed prefix still has $`A_{\rm ins}\le H`$. Equation (2) is an arithmetic
output certificate, not a factorization or an unsuccessful computation
left running. The bound $`\lceil\log_2 r\rceil\le2\log_2 r`$, valid
for $`r\ge2`$, proves its product inequality.

If $`R_{\rm born}`$ is the number of distinct prime bases in the birth
list (used for analysis only), then

```math
R_{\rm born}\le A_{\rm cert}\le
       \lceil\log_2Y\rceil R_{\rm born}.                \tag{3}
```

Both $`R_{\rm born}`$ and $`A_{\rm cert}`$ refer to the returned list,
including its last record; the same inequality holds for any inserted
prefix with both quantities restricted to that prefix.
Each birth introduces at least one new prime and has log norm at most
$`\log_2Y`$; its primes never occur in another birth. No factor oracle
for $`R_{\rm born}`$ is used. In particular work polynomial in
accumulated new-support bit mass is now an actual runtime theorem,
rather than an assumption about how often the LP discovers a new atom.

The unit outcome is unconditional at the field level. Conversion to a
proper factor uses the [good-helper unit reader](compact-quadratic-unit-phase-readout.md) and its stated
premises. It is not asserted that an arbitrary helper unit has mixed
scalar sign.

## What remains for the quarter exponent

Let $`q(n)=n^{1/4}(\log(2+n))^{3/4}`$ and choose the public cap
$`H=\lceil\exp(Cq(n))\rceil`$. Initialization and the acquired helper
source are charged as in their existing contracts, including the pinned
arithmetic premise wherever it is used. Then each entire capped worker
costs $`\exp(O(q(n)))`$ for polynomial written initial data.

The remaining fixed-input statement concerns the **actual** new worker:

```math
\Pr\bigl[\text{proper factor, or good helper and unit before the
                    support cap}\bigr]
       \ge\exp(-O(q(n))) .                            \tag{4}
```

A lower bound of this form, with any reader randomness included, would
pay all restarts and give the desired full quarter bound. A marginal
good-helper probability cannot be multiplied by a separate unconditional
support estimate: the event in (4) is joint. No such arithmetic bound is
proved here.

The algorithmic consequence is nevertheless stronger than a single
finite-margin violation. Between support changes, the number of oracle
calls is now bounded; total refinement is bounded by observable fresh
support; and every capped run has a certified terminal output. The sole
remaining quantitative condition for this worker is not an unpriced
iteration schedule but the incidence of its support-cap alternative.
