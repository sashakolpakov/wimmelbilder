# Polynomially many full-word resets on a fixed acquired basis

Use the [full-word reset](full-word-positive-reset-margin.md), SHA-256 1ef5003c4da73e95800a6f8053216352c9019489f339092ee3932ab204294107. An epoch starts on the $`r`$ actual oriented atoms with their written HNFs. Keep the complete integral columns $`F_i`$ and compact cochains of acquired positive-phase full-word outputs. Write $`B=L(1+2e)\ge1`$ for the integral coordinate bound in (7) of that proof. Each historical full-word column still satisfies $`\|F_i\|_\infty\le B`$ upon refinement: the original source blocks are disjoint, daughter multiplicity in each block is at most $`\log_2Y<L`$, and the primitive child contributes absolute coefficient at most $`\log_2Y`$. One can omit arbitrary auxiliary columns that lack this bound, or include them with a separately paid bound.

Given a nonzero rational $`y`$ on these $`r`$ atoms, run the actual arithmetic reset. It exposes a factor, changes the basis, or supplies another positive-phase column on the **same** basis with $`y\cdot F<0`$. Any genuine refinement or newly revealed atom ends the epoch immediately. Store the row and extend the exact old cochains and columns before restarting. The argument below requires only this strict sign, together with the written column bound.

## A uniform inner ball for any finite successful transcript

For any nonempty finite list $`\mathcal F\subseteq[-B,B]^r\cap\mathbb Z^r`$, strict separability is equivalent by scaling to $`F\cdot y\ge1`$ for all $`F\in\mathcal F`$. When feasible minimize $`t`$ subject to those inequalities and $`-t\le y_j\le t`$. The optimal value is attained: any feasible value bounds a nonempty compact sublevel set. The optimal face is compact, so it has an extreme point, also an extreme point of the original polyhedron. At it $`r+1`$ linearly independent inequalities are tight. For this square integer system the right-hand sides have absolute value at most 1. The nonzero denominator determinant has absolute value at least 1, and permutation expansion bounds each Cramer numerator by $`(r+1)!\max(1,B)^{r+1}`$. Thus a solution $`y_*`$ exists with

```math
\|y_*\|_\infty\le M_0:=((r+1)(B+1))^{r+1}.
```

Set $`\rho=1/(2rB)`$, $`C=[-4M_0,4M_0]^r`$. The Euclidean radius-$`\rho`$ ball centered at $`2y_*`$ lies in

```math
K(\mathcal F)=C\cap\{x:F\cdot x\ge1\text{ for all }F\in\mathcal F\}.
```

Indeed $`F\cdot(2y_*)\ge2`$, and displacements of that size change each pairing by at most $`rB\rho=1/2`$. The center $`2y_*`$ of the inner ball lies at distance at least $`2M_0`$ from the nearest face of the box. The algorithm uses the known radius only; it never needs to find the center. An axis-aligned cube of side $`2\rho/r`$ fits in this ball.

## Cuts from the actual arithmetic

Suppose $`r\ge2`$. Start with the Euclidean ball of rational radius $`R_0=4rM_0`$ around zero, covering $`C`$. If the retained list is empty and an atom exists, first query the full-word reset at the first coordinate vector; handle a factor, basis change or zero column at once. For nonempty retained data, at every rational ellipsoid center $`a`$ perform the first applicable operation.

1. If $`a\notin C`$, use the violated box face for an exact central cut retaining $`C`$.
2. If $`F\cdot a<1`$ for a stored row, cut through $`a`$ with retained halfspace $`F\cdot x\ge F\cdot a`$. A stored zero column itself gives a unit.
3. Otherwise $`a\ne0`$. Query the full-word reset at $`y=a`$. Charge the full arithmetic attempt. Exit on a factor or basis change; on the unchanged basis the new known cochain has $`F\cdot a<0`$. Add its column and use the cut in step 2 with this $`F`$.

Scale each nonzero cut normal to sup norm 1 (with the sign appropriate to the retained halfspace). The normalized cuts are rational, have polynomial encoding size, and are exact. Use the finite-precision central-cut updates of Grötschel, Lovász and Schrijver, Theorem 3.2.1 and formulas (3.2.2)–(3.2.11), with volume tolerance $`\varepsilon=(\rho/(2r))^r<1`$. Those updates round the center and shape to $`8N_{\rm cut}`$ binary fractional places with the prescribed inflation. Lemmas 3.2.8–3.2.10 bound the intermediate bit size, preserve containment, and shrink volume by a factor at most $`\exp(-1/(5r))`$ per cut. Exact cuts satisfy their allowed additive error. One can use the prescribed iteration cap of order

```math
N_{\rm cut}=O\!\left(r\log(1/\varepsilon)+r^2\log(2R_0)\right)
 =O\!\left(r^3\log(2r(B+1))\right).
```

Initial radius and volume tolerance are positive rationals of polynomial encoding length. All arithmetic in the update has polynomial bit cost. [Grötschel, Lovász and Schrijver, *Geometric Algorithms and Combinatorial Optimization*, §3.2, pp. 87–94](https://www.zib.de/userpage/groetschel/pubnew/paper/groetschellovaszschrijver1988.pdf#page=99)

To justify adaptivity, consider any completed run with the basis unchanged and all $`N_{\rm cut}`$ cuts made. Fix $`\mathcal F_*`$ to be its entire finite list of actually generated and retained columns. Every cut in that run contains $`K(\mathcal F_*)`$ on its retained side. Applying the rounded containment induction to this fixed final set therefore gives $`K(\mathcal F_*)\subseteq E_{\rm final}`$. Equivalently, each update encloses any point of the previous ellipsoid consistent with its realized cut. The volume estimate gives $`\operatorname{vol}E_{\rm final}\le\varepsilon<(2\rho/r)^r`$. Strict separability of the **observed list** would put a cube of that latter volume inside $`K(\mathcal F_*)`$, a contradiction. This argument requires neither a separation oracle for future rows nor a known interior point. It also covers an empty final feasible set.

For $`r=1`$, a zero row is already a certificate. Two rows with opposite signs give a positive dependence. If all stored nonzero rows have one sign, use that sign as the query $`y`$; a fixed-basis output must have the opposite sign. For $`r=0`$ any existing positive-phase column is zero. An empty list with no available atom needs an actual initial arithmetic seed; the separation argument does not create one.

## Unit certificate and cost

The absence of a strict separator places zero in the convex hull of the observed columns by finite-dimensional strict separation. Solve the explicit rational LP

```math
\sum_i w_iF_i=0,\quad w_i\ge0,\quad \sum_i w_i=1.
```

It yields exact rational coefficients in polynomial bit time, and denominator clearing yields a nonzero nonnegative integer word. A basic feasible solution uses at most $`r+1`$ rows, with integer coefficients bounded by $`(r+1)!\max(1,B)^{r+1}`$ after clearing a common minor; a general polynomial-bit solution also suffices. The product of the corresponding compact positive-phase cochains has trivial full ideal and strictly positive total phase. It is a nontrivial unit, and the existing good-helper unit reader charges its modular and compact arithmetic. [Grötschel, Lovász and Schrijver, Theorem 6.4.12, p. 180](https://www.zib.de/userpage/groetschel/pubnew/paper/groetschellovaszschrijver1988.pdf#page=192)

Counting the optional initial query, the epoch uses at most $`1+N_{\rm cut}`$ full-word calls. Other cuts spend computation but invoke no arithmetic reset. Each query uses only the current palette, with $`\log A\le e r\log Y`$ and polynomial-bit query data. Existing row scans, HNFs, repeated queries, final LP and unit readout all have polynomial cost in $`r,n`$, and the written starting table. A basis change is a paid exit and carries no iteration credit into the next dimension. This proves polynomial work to a factor, a nontrivial unit, or a change of revealed basis. Bounding the total work over successive basis changes is a separate arithmetic question.
