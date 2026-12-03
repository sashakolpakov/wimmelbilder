# Paired divisors in an acquired phase-zero Farey fan

Use the explicit [bounded phase-window contract](full-word-positive-reset-margin.md#5-direct-metric-and-bounded-phase-window-contract). Thus $`D=cN\equiv1\bmod 8`$ is squarefree, $`O=\mathbb Z[\sqrt D]`$, $`O'`$ is its maximal order, $`Y=K\sqrt D`$, and the table acquires primitive written-order elements of absolute norm at most $`4Y`$ and phase $`0<s\le L`$, together with 1. Phase is half the base-two logarithm of the absolute embedding ratio. The label of $`z`$ in this note is the **oriented** split-prime column of $`zO'`$. Rational content has zero column.

## A deterministic family

Put $`m=\lfloor\sqrt D\rfloor`$. For an integer $`2\le B\le K`$ take

```math
z_i=m+i+\sqrt D,\qquad f_i=\operatorname{Nm}z_i=(m+i)^2-D,\qquad 1\le i\le B.
```

If $`B>\sqrt D`$, trial division through $`B`$ factors $`N`$. Otherwise $`0<f_i\le 3B\sqrt D`$: the smaller factor $`m+i-\sqrt D`$ lies in $`(0,B]`$ and the larger one is at most $`3\sqrt D`$. Both embeddings are positive and

```math
0<s(z_i)=\log_2((m+i+\sqrt D)/\sqrt{f_i})\le\tfrac12\log_2(9D).
```

Thus $`L\ge\lceil\tfrac12\log_2(9D)\rceil`$ acquires **all $`B`$** rows deterministically. For smaller $`L`$ keep just the rows passing the phase gate. These are a unimodular Farey fan, using $`1`$ and $`m+\sqrt D`$ as basis; they need not all be CF convergents or ordinary semiconvergents. The proof below also applies to a genuine semiconvergent fan $`z_i=\beta+i\alpha`$ built from any adjacent unimodular CF basis, after imposing all norm, phase and unit gates. The table suffices; the elementary fan can also be written directly.

If $`4Y\ge N`$, trial division through $`\lfloor\sqrt N\rfloor\le4K\sqrt c`$ is charged. Otherwise $`0<|f_i|<N`$ on all retained rows, so a nonunit norm gives a proper gcd. On living rows remove every prime $`\le B`$ from $`|f_i|`$ by trial division, and all ramified prime powers by repeated gcd with $`D`$. Denote the remaining positive odd integer by $`F_i`$. All its prime divisors are split. For the small split primes retain their **actual signed differences** in $`E_i^{\rm sm}`$, including split 2. They can be read by exact ideal divisions in $`O'`$ after making $`z_i`$ primitive there. The rational divisor removed in that normalization is 1 or 2: in the maximal-order basis the coefficients of $`x+y\sqrt D`$ are $`x-y,2y`$, with $`\gcd(x,y)=1`$. Both prime ideals at 2 are explicit from the two roots of the minimal polynomial of $`(1+\sqrt D)/2\bmod 2`$. Every ramified contribution cancels in $`(z_i^2/|\operatorname{Nm}z_i|)`$.

## Exact graph, including valuation gains

For any odd prime $`p>B`$ occurring on living unramified rows there are at most two indices where $`p\mid f_i`$, and if there are two their orientations are opposite. In a general unimodular fan,

```math
f_i=a i^2+b i+c_1,\quad
 a=\operatorname{Nm}\alpha,\quad b=\operatorname{Tr}(\beta\bar\alpha),
 \quad b^2-4ac_1=4D.
```

There are at most two roots of this polynomial modulo $`p`$; it cannot vanish identically since $`p\nmid 2D`$. Distinct indices lie in an interval of diameter less than $`p`$. Two elements in the same index-$`p`$ oriented ideal would have coefficient determinant divisible by $`p`$, whereas the determinant here is $`\pm(j-i)`$. For the elementary fan $`a=1,b=2m`$.

In particular a rough prime of $`F_i`$ occurs on another retained row **if and only if** it divides some $`a(i+j)+b`$ with retained $`j\ne i`$, since

```math
f_j-f_i=(j-i)(a(i+j)+b).
```

Hence the explicit list of linear factors, or its product, tests for singleton support by gcd saturation without computing $`\operatorname{rad}F_i`$. A zero linear factor permits all divisors of $`F_i`$ to match that partner.

Compute a gcd-free basis of all $`F_i`$, preserving all exponent vectors. An elementary polynomial procedure starts with their labelled factor occurrences and splits pairs of unequal noncoprime entries by their gcd until unequal entries are coprime. Each such operation increases the number of nontrivial occurrences at fixed product $`\prod_i F_i`$. At most $`\sum_i\log_2 F_i`$ occurrences arise; equal final bases are grouped with their multiplicities. Neither base primality nor perfect-power extraction is needed. Write $`e_{hi}`$ for the exponent of a nontrivial final base $`h`$ on vertex $`i`$. Its support contains one or two vertices. Each prime $`p\mid h`$ contributes exponents $`v_p(h)e_{hi}`$. Its absolute orientation at $`i`$ may depend on $`p`$; its orientation at the other vertex is always opposite.

Pin vertex $`i`$ at weight zero for every singleton base on $`i`$. Give each two-vertex base $`h`$ an edge with its two positive labels $`e_{hi},e_{hj}`$. Complete rough cancellation for a nonnegative weight vector is **equivalent** to the pins and edge equations

```math
e_{hi}w_i=e_{hj}w_j.
```

In a connected component one pin forces all weights zero. In the other components propagate rational weights from 1 at a root, testing every off-tree ratio, including parallel edges. An inconsistent ratio forces all weights zero. Every remaining component $`C`$ has its explicit primitive positive integer vector $`w^C`$, unique up to positive scale. This includes an isolated vertex without a pin.

For each such component form the acquired small vector $`d_C=\sum_{i\in C}w^C_i E_i^{\rm sm}`$. In particular **one component with $`d_C=0`$** gives the compact unit

```math
U_C=\prod_{i\in C}(z_i^2/|f_i|)^{w^C_i}.
```

Its ideal is the unit ideal, it is totally positive of norm one, and $`s(U_C)=2\sum_i w_i^C s(z_i)>0`$. It belongs to $`O^\times`$: every maximal-order unit reduces to $`(1,1)`$ in $`O'/2O'\simeq\mathbb F_2^2`$. This gives a nontrivial unit with zero call sum by using the ratio of each row to 1 in the same call. More generally, if integers $`t_C\ge0`$, at least one positive, satisfy $`\sum_C t_Cd_C=0`$, their product of component words gives the same nontrivial unit. The rational feasibility test imposes $`\sum_C t_C=1`$; clearing denominators gives a nonzero integer relation. The graph and the singleton tests are arithmetic restrictions particular to the fan; no independent-row law is used.

## Amplification and the residual source count

In a consistent component, let $`T`$ be any spanning tree. Divide the two edge labels by their gcd, and let $`t_e`$ be the larger resulting integer. Integer weights can be obtained by taking, for each vertex root, a product of one reduced end-label per tree edge: choose the label at the endpoint farther from that root. Neighboring re-rootings give exactly the required ratio. Thus

```math
\max_{i\in C}w^C_i\le\prod_{e\in T}t_e,\qquad
 R\le 2L\,|C|\prod_{e\in T}t_e\quad\hbox{if }d_C=0,
```

where $`R`$ is the phase of the positive norm-one fundamental unit (the same upper bound holds for a smaller unit period). All $`t_e\le u=\max(1,\lfloor\log(4Y)/\log(B+1)\rfloor)`$, since a prime $`>B`$ divides its base. For $`u>1`$ and $`R>2L|C|`$, each spanning tree therefore needs at least $`\log(R/(2L|C|))/\log u`$ edges with unequal valuations. In particular pairing equally valued rough factors only gives $`R\le2L|C|`$ in a component with zero small residual. Residual cancellations *between* components can have additional amplification and are outside this last necessary bound.

There is also a precise trap in forcing repeated factors by reflection. If a fan has $`i+j=-b/a`$, then $`z_j=-(\alpha/\bar\alpha)\bar z_i`$. Its pair has $`E_i+E_j=2E_\alpha`$ and $`s(z_i)+s(z_j)=2s(\alpha)`$. The oriented and archimedean identities are both exact: that forced equal-norm pairing does not yield a nontrivial unit by subtracting two copies of the same $`\alpha`$.

Constructing the fan directly from its written basis, including all $`B`$ proposals, rejected rows, linear product/gcd tests, label splitting and small-prime orientation computations, takes polynomial work in $`B,\log D,\log K,L`$ for the elementary basis above. Here the direct worker uses its sharper guard $`3B\sqrt D<N`$; on guard failure $`\sqrt N\le 3B\sqrt c`$ pays trial division. For another supplied basis, charge its written height and restrict direct rows to $`0<|f_i|<N`$. Separately acquiring the entire phase-zero menu by that bounded phase-window contract costs $`\operatorname{poly}(K,L,\log D)`$. Tree products have $`O(B\log(2+\log(4Y)))`$ bits. The [compact nontrivial-unit readout](compact-quadratic-unit-phase-readout.md) applies on good helper inputs. Taking $`B,K,L\le L_N[1/4,O(1)]`$ with polynomial $`c`$ therefore pays the complete fan search at the quarter scale. What is missing is a lower law over the actual good helpers for unpinned ratio-consistent components with cancelling small residuals. Even for $`a=1`$, all rough factors of each participating $`f_i`$ must pair through the short explicit list $`2m+i+j`$, with compatible exponents. The norm identities certify the location and orientation of each possible pairing; they do not supply that joint coverage. This gives a checkable source subfamily, with no all-input factoring exponent claimed.
