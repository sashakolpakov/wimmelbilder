# The full-word source is sign-only during a birth epoch

This refines the implementation of
[support-birth-gate-and-streaming-dual.md](support-birth-gate-and-streaming-dual.md), SHA
`abf3cf269feaa6a03a705de10478806adab393ee2979fc55c47bc265d1119859`.
It incorporates the companion's all-fresh-coordinate update. The source
and the absence of a stopping bound are unchanged. No additional source
sample, factorization, or unit oracle is used.

Start an epoch with an acquired atom table and a rational strict dual
whose atom coordinates are all nonzero. This condition is itself
acquired at every restart. Given any certified strict dual $`y`$ for a
nonempty column table $`E`$, compute

```math
\delta=\min_\ell y\cdot E_\ell>0,\quad
 H_0=\max_\ell\sum_{i:y_i=0}|E_{i\ell}|,\quad
 \varepsilon=\delta/[2(1+H_0)].
```

Replace every zero coordinate of $`y`$ by $`\varepsilon`$, leaving
the nonzero coordinates unchanged. Each pairing is still at least
$`\delta-\varepsilon H_0>\delta/2`$, and all coordinates are now
nonzero. For an empty column table set $`\delta=1,H_0=0`$; include
the acquired split prime above 2 if an initial atom is needed. All
operations have polynomial rational bit cost in the actual table and
the supplied strict dual. Thus a successful strict-separator LP permits
the restart without an additional source premise. Failure to have a
strict separator is handled by the existing positive-cone unit test,
not by this perturbation.

Refine old coordinates as in the full-word theorem and extend the dual
to $`y'`$, with zeros on genuinely new support. Let $`F`$ be the new
full column. If the arithmetic birth test gives $`r>1`$, write
$`J_{\rm new}`$ for its new nonzero child coordinates and put

```math
s=y'\cdot F<0,\qquad
 H=\sum_{j\in J_{\rm new}}b_j^2\in\mathbb Z_{>0}.
```

Retain the old values and activate **all** new coordinates by

```math
\widetilde y_j=(1-s)b_j/H\quad(j\in J_{\rm new}).       \tag{1}
```

Every old pairing is preserved, and

```math
\widetilde y\cdot F=s+(1-s)\sum_{j\in J_{\rm new}}b_j^2/H=1.
 \tag{2}
```

Every newly active sign is exactly $`\operatorname{sgn}b_j`$, because
$`1-s>0`$. A nonempty primitive child block has $`b_j\ne0`$, and no
new coordinate is left at zero. The bound $`\sum|b_j|<L`$ gives
$`1\le H\le L^2`$.

For an old block refinement, a daughter dual value is
$`\tau_j y_i/K_i`$, with $`K_i>0`$. Therefore choosing the daughter
orientation by the new dual sign chooses the same actual prime-ideal
orientation as choosing the old block by $`\operatorname{sgn}y_i`$.
Reference HNF orientations may change, but the prime-level chosen
orientation does not. New chosen orientations in (1) are those of the
actual new child. This statement uses prime ideals for the proof; the
finite algorithm uses the acquired opaque HNFs and their exact signed
refinement substitutions, not prime factorizations.

The next full-word source

```math
P=\prod_i\bigl(Q_i^{(\operatorname{sgn}\widetilde y_i)}\bigr)^e
```

thus depends only on the current refined atoms and their persistent
orientation signs. It does **not** depend on the numerical magnitude or
denominator of any dual coordinate. Until the next birth-free row, these
signs are determined by the previously acquired child HNFs. The fixed
positive phase of the direct reset remains unchanged.

Consequently an entire birth epoch can be executed using just the atom
HNFs, signs and the arithmetic birth tests. The rational weights (1) may
be retained as a verifiable strict-dual certificate, or reconstructed
afterwards from the recorded columns and refinements. The source outputs
are the same in either implementation. This does not substitute a
different ideal distribution or a resampled phase for the actual one.

For completeness, its certificate bit cost is still polynomial. With
the common-denominator notation in the previous note, after refinement
let the denominator be $`D'`$, numerators $`Y'_i`$, and put
$`S_F=\sum_iY'_iF_i`$. A common next denominator is $`D'H`$; old
numerators are multiplied by $`H`$, and each new numerator is
$`(D'-S_F)b_j`$. If $`W`$ bounds old numerator and denominator sizes
numerically, refinement multiplies them by at most $`K\le L^q`$,
where $`q`$ is the old coordinate count. With $`q'`$ refined
coordinates and $`B_*=L(1+2e)`$, the safe bound

```math
W_{\rm next}\le K L^2(1+q'B_*)W                    \tag{3}
```

follows. Its logarithm is polynomially summable over any paid number of
outputs and their exact refinements.

At a birth-free row, an actual kernel/cone/phase test is necessary.
Support reuse does not by itself imply a unit. If a new strict dual is
chosen, a subsequent epoch may have different orientations; no global
orientation monotonicity is asserted across that boundary. Formula (1)
only identifies an actual deterministic source within a birth epoch.
The missing arithmetic assertion is still a sufficiently early and
useful support-reuse event, not a bound on the magnitudes of these dual
certificates.
