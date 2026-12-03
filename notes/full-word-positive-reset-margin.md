# A full-word positive reset with an acquired finite margin

This is an extension of the acquired maximal-coordinate reset
[positive-square-reset-dual-violation.md](positive-square-reset-dual-violation.md), SHA
`7849b50a3dcce911f009cfd46bda11b998bdde0ac2ae26b7c24818111e52e7fb`.
It replaces a single selected source atom by a product of all currently
nonzero dual coordinates. The source product is expanded with its paid
written size. No bound on the number of new-support iterations is claimed.

## 1. Written inputs

Use the explicit maximal order
$`B=\mathbb Z[(1+\sqrt D)/2]`$, with squarefree
$`D=cN\equiv1\pmod8`$, and the scalar map modulo the odd semiprime
$`N`$ given explicitly by sending the maximal-order generator to the inverse of 2 modulo the input. The [helper source](real-fundamental-unit-mixed-sign-helper-source.md) states its arithmetic premise. The known helper is in the
paid polynomial range. Assume $`N>64c`$; otherwise the established trial
division exit is polynomially charged. Put

```math
Y=8\sqrt D<N,\quad
 n=1+\lceil\log_2D\rceil,\quad L=n+4,\quad e=L+1.
```

The current acquired opaque atoms $`Q_i`$ have pairwise coprime integer
norms $`2\le a_i\le Y`$, are prime to $`N`$, and satisfy

```math
Q_i\bar Q_i=(a_i),\qquad Q_i+\bar Q_i=B.
```

They need not be prime or have known prime factorizations. Their exact
HNFs and the existing gcd-free oriented refinement data are supplied.
Split 2 is allowed; ramified directions cancel in conjugate quotients.
Let $`y\in\mathbb Q^r\setminus\{0\}`$ be a supplied current dual.

For $`y_i\ne0`$ set $`\sigma_i=\operatorname{sgn}y_i`$, and choose
$`Q_i^{(\sigma_i)}=Q_i`$ or $`\bar Q_i`$, respectively. Form the actual
integral ideal

```math
P=\prod_{i:y_i\ne0}(Q_i^{(\sigma_i)})^e,
 \qquad A=\mathrm NP=\prod_{i:y_i\ne0}a_i^e.
 \tag{1}
```

This is a finite written source, not an unexpanded numerical exponent
oracle. Its HNF and all intermediate product HNFs have bit length
$`O(e\sum_i\log a_i)`$, polynomial in the current table size and $`n`$.
Using only a source atom of maximal dual weight is unnecessary here.

## 2. One actual positive reset

Apply exact two-dimensional weighted reduction to $`P^{-2}`$ at the
directly written phase $`T=n+6`$. Its embedding covolume is
$`\sqrt D/A^2`$. The exact Gauss reduction proved in [the complete menu](full-word-reset-primitive-choice-menu.md#complete-acquisition-and-the-native-constant-choice-bound), applied after scaling by the source norm, gives a
nonzero $`\lambda\in P^{-2}`$ with

```math
\mathcal Q_T(\lambda)\le16\sqrt D/A^2.
```

The ideal $`J_0=(\lambda)P^2`$ is integral and has nonzero integer norm
at most $`Y`$. A nonunit gcd of this norm with $`N`$ is a proper factor.
On the living branch divide its acquired positive rational content
$`d`$, setting

```math
J=J_0/d,
 \beta=A\lambda/d,
 f=\mathrm{Nm}\beta,
 |f|=\mathrm NJ\le Y.
 \tag{2}
```

All denominators divide known powers of the $`N`$-unit $`A`$, together
with the $`N`$-unit content $`d`$; scalar evaluation is legal.
In particular $`\phi(\beta)^2\equiv f\pmod N`$.

The metric bound, after multiplying by $`A/d`$, and
$`|\mathrm{Nm}\beta|=\mathrm NJ\ge1`$, imply

```math
|s(\beta)-T|\le2+\tfrac14\log_2D.
```

Thus $`s(\beta)>0`$. The explicitly acquired element

```math
\theta=\beta^2/|f|
 \tag{3}
```

is totally positive, has norm one and positive phase, and has scalar
$`\operatorname{sgn}f`$. This scalar is global; a nontrivial unit still
uses the separately acquired unit readout. We do not infer a factor
directly from (3).

The exact principal-ideal identity is

```math
(\theta)=(P/\bar P)^{-2}\,J/\bar J.
 \tag{4}
```

No class-number, regulator, integer factorization, or principalizer
oracle enters (1)--(4).

## 3. Exact refinement and the uniform margin

Refine the old atoms against the primitive child $`J`$, using the actual
orientation and exponent substitutions. An old coordinate becomes a
private daughter block

```math
v_i=(\tau_jk_j)_{j\in I_i},\qquad
 a_i=\prod_{j\in I_i}(a'_j)^{k_j},\quad k_j\ge1.
```

The old blocks are disjoint. Extend the supplied dual by

```math
y'_j=\frac{\tau_j y_i}{\sum_{h\in I_i}k_h}
 \quad(j\in I_i),
 \qquad y'_j=0\text{ on genuinely new support}.
 \tag{5}
```

Then

```math
y'\cdot v_i=y_i,\qquad
 0<\|y'\|_1\le\|y\|_1,\qquad
 \|y'\|_\infty\le\|y\|_\infty.
```

Every previously acquired column retains its exact dual pairing.

Let $`b`$ be the oriented split column of $`J/\bar J`$. Ramified
factors cancel; inert factors are absent from a primitive maximal-order
ideal. The surviving child has no unknown $`N`$-support. Hence

```math
\|b\|_1\le\log_2\mathrm NJ<L.
```

The full acquired column of (3) is

```math
F=b-2e\sum_{i:y_i\ne0}\sigma_i v_i.
```

Therefore

```math
\boxed{\quad
 y'\cdot F
 \le L\|y\|_\infty-2e\|y\|_1
 \le-(2e-L)\|y\|_1
 \le-(2e-L)\|y'\|_1.
 \quad}                                                   \tag{6}
```

This improves the single-coordinate margin proportional to
$`\max_i|y_i|`$: no reciprocal maximum coordinate or reciprocal dual
margin is used in the numerical source exponent.

The source coordinates also remain bounded after refinement. Since
$`a'_j\ge2`$,

```math
k_j\le\log_2a_i\le\log_2Y<L.
```

Each daughter belongs to only one old block. Thus, independently of the
number of atoms and the bit height of $`y`$,

```math
\|F\|_\infty\le B_*:=L+2eL=L(1+2e).
```

With $`z=y'/\|y'\|_1`$ and $`\widehat F=F/B_*`$,

```math
\|z\|_1=1,\qquad \|\widehat F\|_\infty\le1,
 \qquad z\cdot\widehat F\le
 -\delta_n,
 \quad
 \delta_n=\frac{2e-L}{L(1+2e)}=\Omega(1/n).
 \tag{7}
```

If no old atom is refined, the sharper coefficient bound
$`\|F\|_\infty\le L+2e`$ gives a constant normalized margin. Equations
(6)--(7) are valid on the fully refined table, not just on an old
projection that discards the new coordinates.

## 4. Cost and the remaining online issue

The source HNF, inverse lattice, short element, content, scalar
evaluation, norm gcds and refinement all cost polynomial work in
$`n`$ and the written current table. The directly written metric has
$`O(n)`$ exponent bits. The potentially large number $`A`$ has
$`O(e\sum_i\log a_i)`$ bits, already charged by (1). At a quarter-sized
table this is still quarter-scale work. No child factorization is used.

This is a finite-margin separation step on the **revealed** support.
By itself it does not justify a dimension-free iteration bound over all possible prime ideals. The later [capped worker](birth-budget-factor-or-support-worker.md) bounds iterations by acquired new-support mass. In particular:

* the extension (5) assigns zero to new support for this one comparison;
  a later feasible dual may put its mass there;
* a distribution over the entire prime-ideal universe would generally
  have unrevealed coordinates, whose HNFs cannot be placed in (1) for
  free;
* an entropy prior on that universe does not supply an acquired source
  word for its unrevealed mass;
* imposing a fixed bound or a fixed prior mass on the old coordinates
  could delete a genuine feasible separator and is not a positive-unit
  certificate.

Thus the small-margin loss is removed for the current table. The [birth-sensitive amortization](birth-sensitive-gcd-free-amortization.md) and [fixed-palette schedules](fixed-palette-dyadic-descent.md) now pay the iteration rule. Its remaining arithmetic task is the joint useful-before-cap estimate in the [worker theorem](birth-budget-factor-or-support-worker.md#what-remains-for-the-quarter-exponent). No new general factoring exponent is asserted.


## 5. Direct metric and bounded phase-window contract

For a fractional ideal lattice $`I`$, the two real embeddings have covolume
$`\Delta=\sqrt D\,\mathrm NI`$. Define


```math
\mathcal Q_T(x)=2^{-2T}\sigma_1(x)^2+2^{2T}\sigma_2(x)^2,
 \qquad s(x)=\tfrac12\log_2|\sigma_1(x)/\sigma_2(x)|.
```


The metric change has determinant one. A Gauss-reduced basis has
$`\ell_1\ell_2\le2\Delta/\sqrt3`$, so its first vector satisfies
$`\mathcal Q_T(x)\le2\Delta/\sqrt3<16\Delta`$.
The exact reduction and polynomial bit invoice are proved in the
[complete-menu construction](full-word-reset-primitive-choice-menu.md#complete-acquisition-and-the-native-constant-choice-bound).
For $`I=P^{-2}`$, multiplication by $`A`$ gives the norm-one lattice
$`(A)P^{-2}`$; every nonzero scaled vector has nonzero integer norm.
This proves the reset bound used above without a class or unit oracle.

The same enumeration supplies bounded phase-zero windows used by the
[Farey fan](phase-zero-farey-fan-paired-divisors.md). In a norm-one ideal
lattice, suppose $`|\mathrm{Nm}\beta|\le K\sqrt D`$ and
$`|s(\beta)|\le H`$. Take an integer $`j`$ nearest its phase. Then


```math
\mathcal Q_j(\beta)
 =2|\mathrm{Nm}\beta|\cosh\bigl(2\log2\,(s(\beta)-j)\bigr)
 \le\tfrac52K\sqrt D<16K\sqrt D.
```


Enumerating the complete ellipses for all integers
$`|j|\le\lceil H\rceil+1`$ therefore contains every such primitive ray.
The cost is polynomial in the numerical $`K,H`$, the discriminant bit
length, and the written lattice height. The written-order lattice
$`\mathbb Z[\sqrt D]`$ has twice the covolume; the same argument uses
that explicit covolume and only changes absolute constants. Coordinate
gcds impose primitivity in whichever order is specified. This contract
charges numerical phase-window length; it makes no claim that an
exponentially long window can be enumerated from its bit length.
