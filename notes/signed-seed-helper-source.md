# Signed seed lifts do not reopen the constant helper boundary

Allowing negative integer lifts of the public seed images changes the
location of the quadratic roots, but does not supply a reducible member
of the constant-interpolant boundary family. The positive-helper
geometry still excludes every integer parameter after a polynomial
small-modulus check. This is a restriction on that family, not a
factoring lower bound or a restriction on general interpolants.

## 1. Family and paid reduction

Let $s=2k$, $h=3k$, $k\ge1$, and let $N$ be a semiprime with
distinct odd prime factors. Choose distinct positive integer labels
$\ell_1,\ldots,\ell_h$ and put

$$
 a_j=N\ell_j,\qquad
 B(Y)=Y\prod_{j=1}^h(Y+a_j).
$$

The seed coefficients may now be arbitrary nonzero integers
$C_i\in\mathbb Z$ with $\gcd(C_i,N)=1$. Define

$$
 q_i(Y)=Y^2+C_iY-1,\qquad
 H(Y)=\prod_{i=1}^{2k}q_i(Y),\qquad
 F_t(Y)=1+B(Y)H(Y)(Y+t).
$$

Repeated seed coefficients are allowed. Every $q_i$ has one positive
and one negative real root, since its constant coefficient is $-1$.
In particular $H$ has $2k$ positive roots counted with multiplicity,
regardless of the signs of the $C_i$.

If $N<8h$, trial division through $\lfloor\sqrt N\rfloor$ finds a
factor in polynomial bit work in $h$ and $\mathrm{bitlength}(N)$.
The case $N=8h$ is harmless under either branch. Hence the following
theorem suffices for this source:

**If $N\ge8h$, every $F_t$, for integer $t$, is irreducible over
$\mathbb Q$.**

This preprocessing does not assume that helper count is bounded by a
fixed constant. Its work is polynomial in the explicit helper count.
No private square roots are inspected.

## 2. The same last factor

The factor-shape and variation arguments in the
[constant boundary proof](boundary-helper-factor-geometry.md#1-family-and-the-actual-two-factor-identity)
use only the separated positive helper centers and the number of
positive roots of $H$. They therefore apply unchanged to these signed
seed coefficients.

Specifically, a hypothetical factorization has exactly two monic
irreducible factors, counted with multiplicity, of the form

$$
 F_t=(\epsilon+BU)(\epsilon+BV),\qquad
 \epsilon\in\{1,-1\},\qquad
 \deg U+\deg V=k,
$$

and

$$
                    H(Y)(Y+t)=\epsilon(U+V)+BUV.
$$

Evaluation at $-t$, followed by the coefficient-variation bounds,
excludes every $t\ne0$. At $t=0$, both nonconstant quotients are
also excluded. The remaining case has $U=1$, $V(0)=-1$ and
maximal coefficient variation in $V$. Thus $k$ is odd and its
linear coefficient is positive. The constant coefficient identity

$$
              1=-\prod_j a_j+\epsilon[Y]V
$$

forces $\epsilon=1$. Consequently the actual factorization would
contain the factor

$$
                              f(Y)=1+B(Y).
$$

For every seed quadratic $q_i$, however, $F_0\equiv1\pmod{q_i}$.
Resultant multiplicativity over the monic integer factors requires

$$
                       \mathrm{Res}(f,q_i)\in\{1,-1\}.
$$

The rest of the proof excludes this requirement for both signs of
every allowed $C_i$.

## 3. Positive coefficients, including one

For $C\ge2$, write $y>0>z$ for the roots of
$q(Y)=Y^2+CY-1$. Then $f(y)>1$ and
$-C-\tfrac12<z<-C$. The integer $C$ differs from every $a_j$,
because it is a unit modulo $N$. Thus $|z+a_j|>\tfrac12$.
The helper-center separation is at least $N\ge5$, so at most one
such distance is below $5/2$. Since $|z|>2$,

$$
              |B(z)|>
                    2\cdot\frac12(5/2)^{h-1}>2.
$$

Hence $|f(z)|>1$ and
$|\mathrm{Res}(f,q)|=|f(y)f(z)|>1$.

For $C=1$, the negative root lies in $(-2,-1)$.
Here $a_j\ge N\ge8h\ge24$, so
$|B(z)|>22^h>2$. The same conclusion follows.

## 4. Negative coefficients

Let $C=-D$ with integer $D\ge1$. Write the roots as

$$
 y=\frac{D+\sqrt{D^2+4}}2>1,\qquad
 z=-\frac1y,\qquad
 y-\frac1y=D.
$$

Set

$$
 A=\prod_{j=1}^h a_j,\qquad
 \sigma=\sum_{j=1}^h\frac1{a_j}\le\frac hN\le\frac18,\qquad
 \Pi(y)=\prod_{j=1}^h\left(1-\frac1{a_jy}\right).
$$

All factors in $\Pi(y)$ lie in $(0,1)$. The elementary product
bound gives

$$
       1-\frac{\sigma}{y}\le\Pi(y)<1,\qquad
       f(z)=\frac{y-A\Pi(y)}y,\qquad
       f(y)>y^{h+1}.
$$

First suppose $D\ge A$. Then

$$
               y-A\Pi(y)>y-A\ge y-D=\frac1y.
$$

It follows that

$$
                  |\mathrm{Res}(f,q)|
                      >y^h\frac1y=y^{h-1}>1.
$$

Now suppose $D\le A-1$, so $y\le A-1+1/y$.
If $y\le A/2$, then

$$
              A\Pi(y)\ge A(1-\sigma/y)\ge\frac78A,
              \qquad A\Pi(y)-y\ge\frac38A.
$$

Since $A\ge N^h\ge24^3$, this again gives
$|\mathrm{Res}(f,q)|>y^h(3A/8)>1$.

If instead $y>A/2$, then

$$
 A\Pi(y)\ge A-\frac{A\sigma}{y}>A-2\sigma\ge A-\frac14,
$$

and therefore

$$
             A\Pi(y)-y>\frac34-\frac1y>\frac12.
$$

The final inequality follows from $y>A/2\ge24^3/2>4$.
Thus $|\mathrm{Res}(f,q)|>y^h/2>1$ in this last case too.
All negative integer $C$ are excluded.

## 5. Source consequence

Every possible seed coefficient has a nonunit resultant with the
last forced factor $1+B$. This contradicts the actual factorization
and proves the theorem.

Signed lifts of independently sampled square images can still be
chosen publicly in polynomial bit work and preserve their full
conditional private-root fibers. That source operation is valid,
but it does not reopen this constant-interpolant reducible event.
For small $N$ the preliminary trial division already returns a
factor; otherwise the event is empty.

The conclusion keeps the helper centers positive. It does not
exclude signed helper geometry, smaller helper counts, useful
relations in an irreducible completion, or an actually acquired
nonconstant interpolant as in the
[one-extra-helper selector](boundary-helper-source-design.md).
Changing only the signs of the seed lifts is therefore insufficient
for that next construction.
