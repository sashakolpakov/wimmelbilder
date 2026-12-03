# Exact common-content constraints for paired square resets

This is an acquired algebraic classification, not a source-rate estimate.
It uses the full-word positive reset and forced-old-ideal-retainer.md.
No experiment, factorization, solver, repository edit, or stopped-task
retry was used.

## One lattice and an exact gcd

Work in $`B=\mathbb Z[\omega]`$, $`\omega=(1+\sqrt D)/2`$, with
squarefree $`D=cN\equiv1\bmod8`$, the existing polynomial helper
range and guard $`Y=8\sqrt D<N`$. The supplied old ideal word $`P`$
has known norm $`A`$, prime to $`N`$. Put

```math
\Lambda=(A)P^{-2}=\bar P/P,\qquad
 \operatorname N\Lambda=1,\qquad\Lambda\bar\Lambda=B.       \tag{1}
```

All HNFs and rational coordinates have paid written size.
Let the first reset give $`x=\beta_+\in\Lambda`$ with
$`(x)=\Lambda J_x`$, $`J_x`$ primitive integral,

```math
f=\operatorname{Nm}x,\quad m=|f|=\operatorname NJ_x\le Y,
 \qquad \gcd(m,N)=1.
```

For the opposite reset set $`y=\bar\beta_-\in\Lambda`$, with
$`(y)=\Lambda J_y`$, $`J_y=\bar J_-`$ primitive. The pair product is

```math
z=x\bar y=\beta_+\beta_-\in B,\quad
 \operatorname{Nm}z=f\operatorname{Nm}y,\quad
 s(z)=s(x)-s(y).                                        \tag{2}
```

The intended positive schedule has $`s(x)>0>s(y)`$.

Primitivity of $`J_x`$ means that $`x`$ is a primitive integer vector
in $`\Lambda`$. Extend it to a basis $`(x,v)`$ by the extended
Euclidean algorithm on its two coordinates. Since the relative
lattice determinant has absolute value one,

```math
x\bar v=a_0+\epsilon\omega,\qquad
 a_0\in\mathbb Z,\quad\epsilon\in\{1,-1\}.                \tag{3}
```

Indeed $`x\bar v\in B`$, and subtracting its conjugate gives the
basis determinant times $`\sqrt D`$, up to sign.

Write $`y=ux+bv`$. Its primitivity is exactly $`\gcd(u,b)=1`$.
The entire positive rational $`B`$-content of the product is

```math
\boxed{g_{\rm actual}
 =\gcd(uf+ba_0,b)=\gcd(m,b).}                           \tag{4}
```

This includes split 2 and ramified primes and needs no factoring.
The coordinate determinant of $`x,y`$ is $`b`$, up to orientation.
For $`\rho=x\bar y/g_{\rm actual}`$,

```math
|\operatorname{Nm}\rho|
 ={m|\operatorname{Nm}y|\over g_{\rm actual}^2},\quad
 s(\rho)=s(x)-s(y),\quad
 \phi(\rho)={\phi(x)\phi(y)\over g_{\rm actual}}.         \tag{5}
```

Conjugation has the same scalar evaluation; the denominator is an
$`N`$-unit. With both native caps $`Y`$, the norm is at most
$`mY/g_{\rm actual}^2`$.

The norm constraint is the acquired integral binary quadratic form

```math
F_x(u,b)=fu^2+\operatorname{Tr}(x\bar v)ub+
                \operatorname{Nm}(v)b^2,\qquad
 \operatorname{disc}F_x=D.                             \tag{6}
```

This follows from (3) and
$`\operatorname{Nm}(x\bar v)=f\operatorname{Nm}v`$.
Native large-content incidence is therefore exactly a count of
primitive $`(u,b)`$ in the actual phase region satisfying

```math
|F_x(u,b)|\le Y,\quad\gcd(m,b)\ge G.  \tag{7}
```

No uniform-residue law is inferred; enumerating all divisors of
$`m`$ is not declared free.

## A supplied divisor is a paid index constraint

Let $`g`$ be an actually supplied positive divisor of $`m`$, for
example $`m`$ or a previously acquired gcd. For primitive $`y`$,
forcing $`g\mid g_{\rm actual}`$ is exactly

```math
y\in L_g=\mathbb Zx+\mathbb Z(gv).    \tag{8}
```

Its index in $`\Lambda`$ is $`g`$, its embedding covolume is
$`g\sqrt D`$, and it is a fractional $`B`$-ideal. The coefficient
of $`v`$ in $`\omega x`$ is $`\pm f`$, by taking the determinant
of $`x,\omega x`$, and is divisible by $`g`$. Stability of $`gv`$
follows from $`g\Lambda\subseteq L_g`$.

For the primitive HNF $`J_x=(m,\omega-u_x)`$, acquire

```math
C_g=J_x+(g)=(g,\omega-u_x),\quad U_g=J_x/C_g,\quad
 \operatorname NC_g=g,\quad \operatorname NU_g=m/g,
 \qquad L_g=\Lambda C_g.                               \tag{9}
```

The quotient $`B/J_x\simeq\mathbb Z/m`$ proves the norm formula.
These are exact HNF operations, with no factorization or modular
square root of $`g`$.

There is an exact anti-linear lattice bijection

```math
\boxed{\Psi_g:L_g\longrightarrow U_g,\qquad
                         y\longmapsto x\bar y/g.}     \tag{10}
```

Use $`(x)=\Lambda J_x`$, $`\Lambda\bar\Lambda=B`$, and
$`\bar C_g/g=C_g^{-1}`$ to check the image. Its metric identity is

```math
\mathcal Q_{s(x)-T_y}(\Psi_g(y))
                  ={m\over g^2}\mathcal Q_{T_y}(y).   \tag{11}
```

Thus the constraint is exactly a reflected and scaled short-vector
problem in the complementary old ideal of norm $`m/g`$.
More generally, for any acquired ideal divisor $`C\mid J_x`$,
the same map with $`g=\operatorname NC`$ sends $`\Lambda C`$
bijectively to $`J_x/C`$.

## Determinant, residual gate, and content invoice

Weighted reduction in $`L_g`$ gives

```math
\mathcal Q_{T_y}(y)\le16g\sqrt D,\qquad
 |\operatorname{Nm}y|\le gY.                           \tag{12}
```

The integral residual $`R_y=(y)L_g^{-1}`$ satisfies

```math
\operatorname NR_y
                     =|\operatorname{Nm}y|/g\le Y<N.
```

THIS is the norm tested against $`N`$; nonunit gcds are proper.
The known $`g\mid m`$ is already an $`N`$-unit. Dividing the
rational content of $`R_y`$, if desired, preserves $`L_g`$.
All surviving inverse denominators and contents are legal.

The acquired output has

```math
\Psi_g(y)\in U_g,\qquad
 |\operatorname{Nm}\Psi_g(y)|
              =(m/g)\operatorname NR_y\le(m/g)Y.      \tag{13}
```

Its possibly larger total norm is not the proper-factor gate.
The old factor $`m/g`$ is an $`N`$-unit, so the bounded residual
test also gives scalar legality. Any full rational-content
normalization is retained separately as an exact cochain.

This is the forced-old-ideal retainer with retained ideal $`U_g`$.
It does not improve the guaranteed NEW residual cap below $`Y`$.
The two factors of common content in (5) lose one factor to the
index-$`g`$ determinant price in (12). Keeping the native second
cap additionally requires $`|\operatorname{Nm}y|\le Y`$, rather
than the guaranteed $`gY`$.

A short vector of $`L_g`$ need not be primitive in the ambient
$`\Lambda`$. Ambient content division can reduce the forced
divisor; actual content can also exceed the specified divisor.
Equation (4) is for the final primitive pair. Equations (10)--(13)
preserve the pre-normalized ideal and its rational correction
without claiming a primitive native pair of content exactly $`g`$.

## Full forcing is the principal phase problem

For $`g=m`$,

```math
C_m=J_x,\quad U_m=B,\quad L_m=(x)B,\quad y=xt,\qquad
 x\bar y/m=\operatorname{sgn}(f)\bar t.                \tag{14}
```

Full common-content forcing is therefore an ordinary principal
lattice problem in the reflected phase window, with
$`|\operatorname{Nm}t|\le Y`$. The scalar is the principal cochain
up to a global sign, not a new independent private root.
If the original second ideal must stay primitive, retain the full
forced factor and satisfy its native cap, one additionally needs

```math
|\operatorname{Nm}t|\le Y/m. \tag{15}
```

For primitive $`t`$, the ambient content $`h`$ of $`xt`$ divides
$`m`$. It reduces the second norm by $`h^2`$ and changes the retained
content. After all primitive normalizations the pair is still the
primitive representative of the SAME element in (14). No useful
frequency of large $`h`$ is assumed.

Rational $`t`$ gives zero phase and a trivial normalized product.
For $`s(x)>0>s(y)`$, one needs $`s(t)=s(y)-s(x)<0`$.
With the supplied $`O(n)`$ phase bounds, the normalized conjugate
has positive phase $`O(n)`$. The already acquired deterministic
principal phase-zero CF menu with that paid radius contains these
outputs. Conversion to primitive written order costs at most a
factor 4 in norm. Its guard $`4Y<N`$, or trial division through
$`32\sqrt c`$ if the guard fails, is charged.

## Outcome

Equations (4), (8)--(11) give an acquired classification: common
content is a coordinate gcd, and forcing an available divisor is
exactly resetting the complementary old ideal. Basis changes,
HNFs, congruences, reduction, content and cochains cost polynomial
work in the supplied full-word table and the written phase size.
No child factorization or hidden divisor enumeration is used.

There is no lower probability for (7). Partial forcing retains an
old factor with an ordinary residual; full forcing is the existing
principal phase problem. A smaller native residual or useful
positive dependence still needs an arithmetic incidence estimate.
