# Same-orientation doubling with bounded residual columns

This is a constructive continuation of the full-word reset
[full-word-positive-reset-margin.md](full-word-positive-reset-margin.md), SHA-256
`1ef5003c4da73e95800a6f8053216352c9019489f339092ee3932ab204294107`.
It uses the same explicit maximal order, inverse-ideal reduction,
factor-or-unit gates, and gcd-free orientation refinement. It does not
use the opposite-orientation $`P,\bar P`$ pair. No samples, experiments,
source edits, builds, or Git operations were used.

## 1. Two exponents, with exact signs

Let $`P`$ be one acquired integral oriented ideal word, with
$`A=\mathrm NP`$, $`P\bar P=(A)`$, and $`\gcd(A,N)=1`$. Retain
$`B=\mathbb Z[(1+\sqrt D)/2]`$, $`D=cN\equiv1\pmod8`$ squarefree,

```math
N>64c,\quad Y=8\sqrt D<N,\quad
 n=1+\lceil\log_2D\rceil,\quad
 E=2+\tfrac14\log_2D,\quad T=n+6.
```

For $`u\ge1`$, suppose the acquired primitive ideal and compact
cochain satisfy

```math
J_u=(\beta_u/A^u)P^{2u},\qquad
 f_u=\mathrm{Nm}\beta_u,\qquad a_u=|f_u|=\mathrm NJ_u\le Y,
 \qquad\gcd(a_u,N)=1.
 \tag{1}
```

The exponent in the formal invariant need not be expanded. Put
$`\theta_u=\beta_u^2/a_u`$, and let $`b_u`$ be the exact oriented
column of $`J_u/\bar J_u`$ in a common refined table. Then

```math
(\theta_u)=(P/\bar P)^{-2u}J_u/\bar J_u,
 \quad\phi(\theta_u)=\operatorname{sgn}f_u.
```

In particular the same-orientation quotient

```math
\Gamma_u:=\theta_u^2/\theta_{2u}
       =\frac{\beta_u^4 a_{2u}}{a_u^2\beta_{2u}^2}
 \tag{2}
```

has the exact ideal, norm, and scalar identities

```math
(\Gamma_u)=(J_u/\bar J_u)^2(J_{2u}/\bar J_{2u})^{-1},
 \quad\mathrm{Nm}\Gamma_u=1,\quad
 \phi(\Gamma_u)=\operatorname{sgn}f_{2u}.
 \tag{3}
```

It is totally positive. If both cochain phases lie in $`[T-E,T+E]`$,
then

```math
s(\Gamma_u)=4s(\beta_u)-2s(\beta_{2u})
                  \ge2(T-3E)>0.
 \tag{4}
```

The large source word cancels from the full ideal, not merely from an
old projection. The new column is

```math
F_u=2b_u-b_{2u}.
 \tag{5}
```

All denominators in (2) are $`N`$-units: the previous norm gates
already check $`a_u,a_{2u}`$, and cochain denominators are known units.
A positive-phase norm-one element is not declared a unit until its
complete ideal column cancels.

## 2. Acquire the residual directly from the bounded child

Only $`J_u`$, not $`P^{2u}`$, is needed for the next residual. Reset
$`J_u^{-2}`$ at an integer phase $`t`$, obtain $`\lambda`$, and divide
the integral child $`(\lambda)J_u^2`$ by its positive integer content
$`d`$. Set

```math
\eta=a_u\lambda/d,\qquad
 J_{2u}=(\eta/a_u)J_u^2,\qquad
 \beta_{2u}=\eta\beta_u^2/a_u.
 \tag{6}
```

Then (1) is preserved exactly,

```math
f_{2u}=\mathrm{Nm}\eta,\quad
 |f_{2u}|=\mathrm NJ_{2u}\le Y,\quad
 |s(\eta)-t|\le E.
 \tag{7}
```

The norm of the raw integral child is a nonzero integer at most $`Y<N`$.
A nonunit gcd therefore factors $`N`$. Otherwise its content and all
inverse-lattice denominators are $`N`$-units. There is no child
factorization. The primitive maximal-order child has no inert factors;
ramified factors cancel in its conjugate quotient, split 2 is retained,
and unknown $`N`$-support is absent on a living branch.

Substitution into (2) gives the especially short formula

```math
\boxed{\quad\Gamma_u=a_{2u}/\eta^2.\quad}
 \tag{8}
```

For this positive residual alone one can simply take $`t=-T`$. Then

```math
2(T-E)\le s(\Gamma_u)\le2(T+E),
```

and all of (3), (5), and (8) hold. The individual $`\beta_u`$ phases
need not remain near $`T`$ under this fixed-negative-phase variant;
its acquired output $`\Gamma_u`$ does remain strictly positive in phase.
The actual short quadratic element $`\eta`$, and therefore (8), have
polynomial written size in $`n`$. The formal source powers never enter
this reset.

After every exact refinement,

```math
\|b_u\|_1\le\log_2 a_u,\qquad
 \boxed{\ \|F_u\|_1\le2\log_2a_u+\log_2a_{2u}
                                      \le3\log_2Y.\ }
 \tag{9}
```

This remains true after later daughter refinements, because it is a
bound from the norms of the actual two primitive ideals. Thus these
positive residual rows have uniformly bounded sparse integer columns,
independently of the size of the old source word. Their pairing with a
supplied dual is $`2y\cdot b_u-y\cdot b_{2u}`$; the full-word reset's
negative-dual margin does not follow from this cancellation.

## 3. Optional bounded-phase powering for arbitrary binary exponents

One can also maintain individual cochain phases near $`+T`$ at every
binary step, with cost polynomial in the exponent's bit length. This
avoids expanding either $`P^u`$ or a metric at a numerically large phase.

Write $`E_1=E+3/4`$. Start with $`J_0=B,\beta_0=1`$. At a binary step
$`u'=2u+\delta`$, $`\delta\in\{0,1\}`$, form only

```math
K=J_u^2P^{2\delta},\qquad
 \mathrm NK=a_u^2A^{2\delta}.
```

Approximate $`s(\beta_u)`$ with certified error at most $`1/8`$, and
take an integer $`t`$ nearest to $`T-2\widehat{s(\beta_u)}`$.
Reset $`K^{-1}`$ at that phase, perform the raw norm gcd test, and
divide the acquired content $`d`$. With its multiplier $`\lambda`$, put

```math
\eta=a_uA^\delta\lambda/d,\qquad
 J_{u'}=(\lambda/d)K,\qquad
 \beta_{u'}=\eta\beta_u^2/a_u.
 \tag{10}
```

The invariant (1) and $`f_{u'}=\mathrm{Nm}\eta`$ are exact. Since
$`|t+2s(\beta_u)-T|\le3/4`$, every noninitial prefix satisfies

```math
|s(\beta_{u'})-T|\le E_1.
 \tag{11}
```

After the initial leading bit, $`|t|\le T+2E_1+3/4=O(n)`$.
The first leading-bit reset has $`t=T`$. The guard implies $`D>64`$,
and directly gives $`T>3E_1`$. Consequently a final zero-bit step has
$`s(\eta)\le-T+3E_1<0`$, so its $`\Gamma_u`$ in (8) is positive
and

```math
s(\Gamma_u)\ge2(T-3E_1)>0.
```

A one-bit step still contains the additional $`P^2`$ in its raw ideal;
source cancellation (5) is claimed only for the zero-bit $`u\to2u`$
comparison.

The raw ideal's HNF has $`O(n+\log A)`$-bit entries. Every newly
written quadratic multiplier has polynomial bit height in these
parameters. After $`j`$ steps, the compact cochain is a product/squaring
program of length $`O(j)`$, with total logarithmic multiplicity
$`O(2^j)`$. Evaluating its phase to error $`1/8`$ therefore needs
$`O(j+\log(2+j))`$ extra precision for the individual logarithms,
not numerically $`2^j`$ bits. Fixed-degree algebraic log evaluation
also charges each atom's ordinary written height. All work is polynomial
in $`n+\log A+j`$. No expanded trace or compact square-root oracle is
used.

Scalar updates are particularly simple:

```math
\phi(\beta_{u'})
   =\phi(\eta)\phi(\beta_u)^2/a_u
   =\operatorname{sgn}(f_u)\phi(\eta)\pmod N.
```

All signs and norms here are acquired exact values. The construction is
independent of an unknown class period or regulator.

## 4. What an exact repeated state certifies

Consider any doubling chain of (6), using either of the stated phase
policies. Abbreviate its states by $`J_j,a_j,b_j`$, and its positive
outputs by $`\Gamma_j`$. For $`s<t`$, let $`\ell=t-s`$. The acquired
positive compact word

```math
W_{s,t}=\prod_{j=s}^{t-1}\Gamma_j^{\,2^{t-1-j}}
```

has exact full column

```math
\operatorname{col}(W_{s,t})=2^\ell b_s-b_t.
 \tag{12}
```

Its coefficient exponents have only $`O(\ell)`$ bits. If the right side
vanishes, this is a nontrivial totally positive unit, with strictly
positive phase, and the existing paid unit reader applies on a good
helper field. Equality in (12) is checked by the complete refined
oriented data; it is an actual terminal test.

Exact HNF repetition $`J_t=J_s`$, however, gives $`b_t=b_s`$, so the
right side becomes $`(2^\ell-1)b_s`$. It vanishes only when $`b_s=0`$.
The repeated-state cochain gives a different useful *certificate*:

```math
Z_{s,t}=\prod_{j=s}^{t-1}(\eta_j/a_j)^{\,2^{t-1-j}},
 \qquad
 J_t=(Z_{s,t})J_s^{2^\ell}.
```

Thus repetition explicitly principalizes the odd power
$`J_s^{2^\ell-1}`$, with generator $`Z_{s,t}^{-1}`$. Unless $`J_s=B`$,
that generator is not a unit. The zero-column terminal criterion for
$`W_{s,t}`$ is still exactly $`b_s=0`$ in the repeated-state case.

No cheap repeat is assumed. Even the elementary finite range bound is
only

```math
\#\{J\text{ integral}:\mathrm NJ\le Y\}
       \le\sum_{m\le Y}\tau(m)\le Y(1+\log Y).
```

A literal HNF collision after that many paid steps supplies the preceding
certificate, not a quarter-scale unit guarantee. Equality of real ideal
classes is not substituted for equality of acquired HNFs. In the
compensated variant, the next integer phase also depends on the retained
cochain phase, so an HNF repeat is not silently treated as a deterministic
cycle of the whole algorithm.

The new rows have support in the union of their two child norms. Across
$`m`$ steps, all fresh norm bit lengths total $`O(mn)`$; gcd-free
refinement and all row expansions are paid polynomially in that data.
This bounds support growth *given the number of steps*. It does not
bound the number of steps before a useful positive dependence.

The acquired contribution is therefore source cancellation with positive
phase, sparse bounded residual columns, and reuse through bounded child
ideals at polynomial bit cost. A quantitative rate for (12), or for a
more general positive dependence among these residuals, remains open.
