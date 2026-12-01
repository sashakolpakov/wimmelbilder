# A pure-cubic original-unit source with explicit normal-closure units

This working construction acquires a nontorsion unit retaining an original
modular root fiber, a full-rank unit family in its normal closure, and an
integral relative norm point in the same tower. All preparation has polynomial
expected bit cost and uses no integer-factorer callbacks. The construction
does not establish a useful square relation, a unit-index bound, a norm
reduction, or a complete factoring stopping law.

The [earlier cubic unit compiler](principal-anchor-unit-compiler.md) already
acquires one unit with an arbitrary original image and a full retained root
fiber. The additional structure here is the explicit pure-cubic tower, its
supplied full-rank units, and the integral norm point. The finite claims
checked in Lean are separated from the ordinary proof in
[the formalization scope](pure-cubic-original-unit-formalization.md).

## 1. Input and a private conic proposal

Supply an odd integer $`N\gt1`$, put $`n=\mathrm{bitlength}(N)`$, and
supply a public unit $`R\pmod N`$ and a private root $`h^2=R\pmod N`$.
Conditional on the entire prior public history, $`h`$ is uniform on the
full unit-root fiber. Fresh source coins are independent of $`h`$.

Trial-divide through $`32n`$. Return any proper divisor, and handle
completed small cases directly. On a continuing branch every prime
$`p\mid N`$ exceeds $`32n`$. Draw uniform $`t\pmod N`$ and compute,
using unit gates,

$$
d_0=1-3t^2,\qquad
u=\frac{1+3t^2}{d_0},\qquad
v=\frac{2t}{d_0}\pmod N.
$$

Require $`t,d_0,u,v-1,v+1`$ to be units. A proper gcd returns a factor;
a whole-$`N`$ gcd rejects the proposal and draws fresh $`t`$. Keep
$`t,u`$ private and publish $`v`$. The exact identities are

$$
u^2-3v^2=1,\qquad t=\frac{v}{u+1}.
$$

The accepted $`v`$ is a unit. Since $`(u-1)(u+1)=3v^2`$, both
$`u-1`$ and $`u+1`$ are units, so the inverse parameter exists for every
$`u`$-root above that $`v`$. Uniform $`t`$ therefore leaves $`u`$ uniform
on its entire conditional root fiber. The other acceptance conditions
are constant on that fiber: one unit $`u`$ makes $`1+3v^2`$ a unit,
so all its roots are units. The inverse parameter reproduces every gate.

At each $`p\mid N`$ at most nine residues are forbidden: $`t=0`$ and
at most two each from $`d_0`$, $`1+3t^2`$, $`(v-1)d_0`$ and
$`(v+1)d_0`$. Thus a raw proposal is valid with probability at least

$$
1-\sum_{p\mid N}\frac9p\ge\frac{23}{32}.
$$

This includes every rejected proposal in the cost; proper factor exits
add useful outputs. The mean number of proposals is constant and their
expected bit work is polynomial. No factorization of $`N`$ or square
root of $`-3\pmod N`$ is used.

## 2. Publication preserving the original root fiber

Publish

$$
A_0=\frac{hRu}{2}\pmod N.
$$

For fixed admissible $`(R,v,A_0)`$, the equation

$$
u=\frac{2A_0}{hR}
$$

assigns a unique valid $`u`$ to every old $`h`$-root of $`R`$: its
square is $`4A_0^2/R^3=1+3v^2`$. Conversely it recovers precisely the
published product. Before publication the two uniform root fibers are
independent, so every surviving pair has equal mass. Conditioning on
$`A_0`$ leaves $`h`$ uniform on its entire original fiber. This also
holds for odd prime powers and more than two prime factors.

Earlier failed proposals use independent source coins and do not change
the old $`h`$ distribution. Arithmetic involving private $`t,u,h`$ is
padded to a fixed public polynomial bound per proposal and output, so
private arithmetic timing is not additional public conditioning. The
retry count is independent of the old $`h`$.

Choose the least positive representative of $`A_0\pmod N`$, adding
$`N`$ exactly when it is divisible by three. Then

$$
1\le A\lt2N,\qquad \gcd(A,N)=\gcd(A,3)=1.
$$

Let $`k_0`$ be the least nonnegative residue satisfying

$$
k_0\equiv\frac{R(v+1)}{2A}\pmod N.
$$

It is a unit residue. Take $`k=k_0`$ unless $`Ak_0\le A+1`$; in
that case take $`k=k_0+N`$. Hence

$$
1\le k\lt2N,\qquad g_0=Ak\gt A+1,\qquad g_0\lt4N^2.
$$

Every choice uses already public data and preserves the old private
fiber. No call to factor $`A`$ is made. The divisibility $`A\mid g_0`$
is essential to the unit construction below.

## 3. The cubic field and its legal base-field map

Put

$$
B=Ak^3-1,\qquad m=g_0^3-A^2=A^2B,\qquad
f(X)=X^3-m,\qquad K=\mathbb Q(\alpha),\quad \alpha^3=m.
$$

Here $`B\gt0`$. Since $`A^2\lt3g_0^2-3g_0+1`$,

$$
(g_0-1)^3\lt m\lt g_0^3.
$$

Thus $`m`$ is positive and not a cube, $`f`$ is irreducible, and
$`K`$ has signature $`(1,1)`$. Its positive real generator satisfies
$`g_0-1\lt\alpha\lt g_0`$, so $`\theta=g_0-\alpha`$ lies in
$`(0,1)`$. The normal closure has degree six.

The public equations give

$$
A^2\equiv\frac{R^3(1+3v^2)}4\pmod N,\qquad
g_0^3-(g_0-R)^3\equiv\frac{R^3(1+3v^2)}4\pmod N.
$$

Consequently $`\alpha\mapsto g=g_0-R`$ defines a public map
$`\mathbb Z[\alpha]\to\mathbb Z/N\mathbb Z`$. Moreover,

$$
g\equiv\frac{R(v-1)}2\pmod N
$$

is a unit. Therefore $`f'(g)=3g^2`$ and $`m\equiv g^3\pmod N`$
are units. The map uses no unknown local root or private $`h`$.

## 4. A three-element order and an explicit integral unit

Define $`\gamma=\alpha^2/A`$. It is integral because
$`\gamma^3=AB^2`$. The independent three-element module

$$
\mathcal O'=\mathbb Z+\mathbb Z\alpha+\mathbb Z\gamma
$$

is an order with multiplication table

$$
\alpha^2=A\gamma,\qquad \alpha\gamma=AB,\qquad \gamma^2=B\alpha.
$$

Its discriminant is $`-27A^2B^2`$, and its index over
$`\mathbb Z[\alpha]`$ is $`A`$. Both this discriminant and $`A`$
are $`N`$-units. Extend the map directly by
$`\gamma\mapsto g^2/A`$. No maximal order or discriminant factorization
is needed.

Set

$$
\beta=Ak^2+k\alpha+\gamma,\qquad
e=1-3k^2\alpha+3k\gamma.
$$

The multiplication table gives

$$
\theta\beta=A,\qquad \theta^3=A^2e,\qquad \theta=e\beta^2.
$$

The determinant norm of $`u_0+u_1\alpha+u_2\gamma`$ is

$$
u_0^3+A^2Bu_1^3+AB^2u_2^3-3ABu_0u_1u_2.
$$

Substitution with $`B=Ak^3-1`$ gives
$`\mathrm N_{K/\mathbb Q}(\beta)=A`$ and
$`\mathrm N_{K/\mathbb Q}(e)=1`$. Integrality and invertibility are
also certified entirely inside $`\mathcal O'`$ by

$$
e^{-1}=1+9ABk^3+3k^2(3B+1)\alpha+3k(3B+2)\gamma.
$$

Multiplying this expression by $`e`$ gives one using only the displayed
table. Thus $`e`$ is an actual order unit, rather than merely an element
with rational norm one. Its real value is $`\theta^3/A^2\in(0,1)`$,
so it is nontorsion.

## 5. Original-root transport and the replacement ideal

Every base-field expression has a legal value using the acquired inverse
of $`A\pmod N`$. In particular,

$$
\theta_g=R,\qquad \beta_g=A/R,\qquad e_g=R^3/A^2\pmod N.
$$

The norm $`\mathrm N_{K/\mathbb Q}(\beta)=A`$ also certifies that
$`\beta_g`$ is a unit. The acquired private root of the unit image is

$$
h_e=h/\beta_g=hR/A,\qquad h_e^2=e_g\pmod N.
$$

Its multiplier is a public unit. The entire old root fiber maps
bijectively to the entire fiber of $`e_g`$, conditional on every public
choice. The retained original bit has not been replaced by roots of
separate rational factors.

The old ideal $`I=(A,\theta)`$ in $`\mathbb Z[\alpha]`$ must not be
reused: its invertibility and the identity $`I^2=(\theta)`$ used
$`\gcd(A,g_0)=1`$, which now fails unless $`A=1`$. Instead use the
principal invertible $`\mathcal O'`$-ideal $`J=(\beta)`$. It has
$`\mathrm N(J)=A`$ and

$$
J^2=(\theta/e)=(\theta),
$$

where the final equality uses the acquired order unit $`e`$. The target
is the original-tag unit $`e`$. This supplies neither a nonprincipal
class state nor a factor record for $`A`$.

## 6. An explicit six-element normal-closure order

Let $`\zeta^2+\zeta+1=0`$ and $`L=K(\zeta)`$. The pure-cubic
discriminant has rational squareclass $`-3`$, so $`L`$ is the degree-six
$`S_3`$ normal closure. Its signature is $`(0,3)`$, but it is not a CM
field: complex conjugation is a noncentral transposition in $`S_3`$.
Thus total complexity alone does not license the positive-CM
Lenstra--Silverberg theorem.

The order $`\mathcal O_6=\mathcal O'[\zeta]`$ has the independent basis

$$
1,\ \alpha,\ \gamma,\ \zeta,\ \zeta\alpha,\ \zeta\gamma.
$$

Its multiplication table follows from Section 4 and
$`\zeta^2=-1-\zeta`$. It is already Galois-stable: the automorphism
$`\alpha\mapsto\zeta\alpha`$ sends
$`\gamma\mapsto\zeta^2\gamma`$, while the involution over $`K`$
exchanges $`\zeta`$ and $`\zeta^2`$. Its discriminant is
$`-3^9A^4B^4`$, an $`N`$-unit.

No scalar value for $`\zeta\pmod N`$ is acquired or asserted. The
base-field maps and $`K`$-traces suffice for the stated readout; a scalar
specialization of $`L`$ would require further data.

For $`i\pmod3`$, write $`\theta_i=g_0-\zeta^i\alpha`$. For every
$`i,j`$,

$$
\frac{\theta_i}{\theta_j}
=Ak^3-\zeta^{i+2j}B
+k^2(\zeta^j-\zeta^i)\alpha
+k(\zeta^{2j}-\zeta^{i+j})\gamma.
$$

Multiply by the conjugate quadratic factor of $`\theta_j`$ to obtain
this expression. It lies visibly in $`\mathcal O_6`$, and swapping
$`i,j`$ gives its integral inverse. These are units in the actual written
order. Equality of maximal-order valuations alone would not prove that
statement for this nonmaximal order.

## 7. Full-rank supplied units and an integral norm point

Put $`e_i=\theta_i^3/A^2`$. Conjugating the explicit unit formulas gives
$`e_i,e_i^{-1}\in\mathcal O_6`$, and $`e_0e_1e_2=1`$. Each is
nontorsion. The units $`e_0,e_1`$ are independent modulo torsion:
norming a relation $`e_0^ae_1^b\in\mu(L)`$ to the two cubic fixed
fields forces

$$
2a-b=0,\qquad 2b-a=0,
$$

so $`a=b=0`$. The unit rank of $`L`$ is two, making this a full-rank
supplied family. Fundamentalness, saturation and an index bound are
not asserted. The ratio $`e_1/e_2`$ is a nontorsion relative-norm-one
unit over $`K`$.

The acquired unit $`r=\theta_0/\theta_1`$ satisfies

$$
\mathrm N_{L/K}(r)=\frac{\theta_0^3}{A^2}=e.
$$

Indeed the $`K`$-involution exchanges $`\theta_1,\theta_2`$, whose
product is $`A^2/\theta_0`$. The corresponding norm point is itself
integral:

$$
q=\frac{A}{\theta_1}=Ak^2+k\zeta\alpha+\zeta^2\gamma,
\qquad \mathrm N_{L/K}(q)=\theta,\qquad q/\beta=r.
$$

Thus division by the explicit $`\beta`$ turns this point in the same
tower into an integral unit of norm $`e`$. This is an acquired point,
not an inference from Hasse existence or a denominator search.

Write $`s=1+2\zeta`$, so $`s^2=-3`$. The integral $`K`$-coordinates

$$
z=-3k\alpha+3\gamma,\qquad
\rho=2Ak^2-k\alpha-\gamma
$$

satisfy

$$
z^2+3\rho^2=12\theta,\qquad 2sq=z+s\rho.
$$

Their base-field evaluations are legal. No modular square root of
$`-3`$ is needed to acquire or evaluate these $`K`$-elements.

## 8. Written costs and the limits of the construction

The bounds $`A\lt2N`$, $`k\lt2N`$, $`g_0\lt4N^2`$ and
$`m\lt64N^6`$ give $`O(n)`$-bit coordinates for the defining polynomial,
both fixed-rank multiplication tables, every displayed unit and inverse,
the conjugates, and the norm points. Their arithmetic, determinants and
order maps take polynomial bit work. The sole randomized acquisition is
Section 1, including every rejected draw. There are no integer-factorer,
unit-group or principal-ideal calls.

The extra tower structure does not force an original-tag square relation,
integral cube-root admission, a useful norm drop, a shrinking call to
factor $`A`$, or a complete factoring exponent improvement. It does not
establish a stopping law or a productive-hit rate.

As an algebra-only check, $`A=3,k=1`$ gives $`\alpha^3=18`$ and
$`e=1-3\alpha+\alpha^2`$, with polynomial

$$
T^3-3T^2+165T-1.
$$

Its norm is one. This fixture is not a full source proposal: it fails
the $`\gcd(A,3)=1`$ source gate and is not used for a frequency claim.

## 9. Exact formalization scope

The [Lean module](../formalization/Wimmelbilder/PureCubicUnitSource.lean)
has three public claims: `theta_beta`, `source_unit_inverse`, and
`source_unit_squareclass`, in namespace `PureCubicUnitSource`. They prove
the actual ring identity for $`\theta\beta=A`$, the displayed inverse
and `IsUnit` certificate, and $`\theta=e\beta^2`$. The last claim assumes
a domain and $`A\ne0`$. Its pinned target check used Lean 4.35.0 and
the nine recorded package pins, exited zero, and reported only the
standard axioms. The checked finite proofs were not modified to supply
the ordinary field or source arguments.

The [scope and verification record](pure-cubic-original-unit-formalization.md)
collects the frozen ordinary-proof receipt, source and target-log hashes.
The source probability and fiber law, field, ideal and norm interpretations,
full-rank argument, height bounds and complete cost invoice in this note
remain ordinary proofs; they are not additional claims of the Lean module.
