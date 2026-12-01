# Factor-free ideal square roots and short probes

This note gives a complete square-root test for an integral invertible
ideal in an explicit number-field order. A positive result includes an
accepted overorder and an actual ideal square root there. A negative
result excludes a square root in every overorder. No factorization of the
ideal norm or discriminant is required, including at ramified support.

It then removes the factor-list requirement from the short first-layer
probe in a supplied monogenic order. These are ordinary algorithms with
polynomial written cost. They do not compute ideal-class halves or
principal generators, and do not bound the total number of factoring
probes.

## 1. Inputs, accepted orders, and source scope

Let $`A`$ be an explicit order in a number field $`K`$ of degree
$`d`$, given by a $`\mathbb Z`$-basis and multiplication table.
Supply an integral nonzero invertible ideal $`I`$ by HNF, and put
$`S=[A:I]`$. Invertibility can be checked by computing
$`(A:I)`$ and verifying $`I(A:I)=A`$.

We use the acquired
[blowup and coprime refinement](factor-free-ideal-and-norm-point-reduction.md).
For any nonzero full ideal $`H`$ and $`d\geq2`$,

$$
\mathrm{Bl}(H)=(H^{d-1}:H^{d-1})
$$

is a computable overorder in which $`H`$ becomes invertible.
In degree one the order is $`\mathbb Z`$.
All orders in this construction lie in the same field. Every retained
invertible ideal and its product or principal-ideal certificate is
extended whenever the order changes; its absolute norm is preserved.

If a modular map $`\phi:A\to\mathbb Z/N\mathbb Z`$ is required, retain
the existing certificate $`\delta\in(A:A^{\ast})`$ with unit image.
Every accepted overorder $`B`$ then has the explicit map

$$
\phi_B(x)=\phi(\delta x)\phi(\delta)^{-1},
\qquad \delta x\in A.
$$

No inverse of $`[B:A]`$ is needed. Old element images and private-root
fibers under the full public history remain unchanged.
A positive output will assert $`J^2=IB`$ in this actual $`B`$,
not necessarily in the original $`A`$.

The provenance is van Gent's
[On canonical roots of fractional ideals, Theorems 7.2 and 7.5](https://arxiv.org/pdf/2607.19135v1).
The proof below specializes to squares in number fields and gives the
finite-ring operations and termination bound explicitly.
It does not use the paper's Lemma 2.7 assertion that tensor multiplication
is always injective for arbitrary fractional ideals: tensor torsion can
invalidate that assertion. Its strict-child recursion shortcut is also
replaced by the joint order-and-norm potential in section 4.

## 2. An explicit finite-quotient splitter

Take a nonunit integral invertible ideal $`C`$ in the current order.
Compute

$$
R=A/C,\qquad C\cap\mathbb Z=a\mathbb Z,\qquad a>1.
$$

The characteristic $`a`$ is also the exponent of the additive group:
an integer annihilates $`1`$ exactly when it annihilates all of $`R`$.
Smith form with multiplier matrices gives the finite group presentation,
the quotient coordinates, and its multiplication table.

Discard Smith invariants equal to one. If an invariant $`d_i`$ satisfies
$`1<d_i<a`$, the ideal $`d_iR`$ is nonzero and proper.
It is nonzero because $`d_i1\ne0`$; it is proper because the nonzero
scalar $`a/d_i`$ annihilates $`d_i`$, so $`d_i`$ cannot be a unit.
Its preimage

$$
H=C+d_iA
$$

is an acquired strict intermediate ideal $`C\subsetneq H\subsetneq A`$.

Otherwise every nontrivial Smith invariant is $`a`$, so $`R`$ is
explicitly free of some rank $`1\leq r\leq d`$ over
$`\mathbb Z/a\mathbb Z`$. Compute its trace-pairing matrix
$`T_{ij}=\mathrm{Tr}(m_{r_ir_j})`$ from the multiplication table.
If $`\gcd(\det T,a)=1`$, the quotient is finite étale over
$`\mathbb Z/a\mathbb Z`$, by the
[finite-free trace criterion](https://stacks.math.columbia.edu/tag/0BJF).

Suppose that determinant is not a unit. If $`\gcd(r,a)=1`$, compute the
kernel of the trace map by integer kernel/preimage and Smith operations.
It is nonzero: a noninvertible endomorphism of a finite free module cannot
be injective. It is an ideal because

$$
\mathrm{Tr}((ux)y)=\mathrm{Tr}(x(uy)).
$$

It is proper because $`\mathrm{Tr}(1)=r`$ is a unit.
Its preimage in $`A`$ is the required strict intermediate ideal.

If instead $`\gcd(r,a)>1`$, trial-divide this integer, which is at most
$`r`$, to acquire a prime $`p`$ dividing both $`r`$ and $`a`$.
This is polynomial work in the written degree.
When $`p<a`$, the nonzero proper ideal $`pR`$ gives
$`H=C+pA`$. When $`a=p`$, use the explicit
$`r`$-dimensional $`\mathbb F_p`$-algebra $`R`$.
Choose the least $`e`$ with $`p^e\geq r`$ and compute the linear map

$$
F:R\longrightarrow R,\qquad x\longmapsto x^{p^e}.
$$

Its kernel is the nilradical. Nilpotents in this algebra have nilpotence
index at most $`r`$, while Frobenius is injective on the reduced
quotient, a product of finite fields.
The kernel is proper since it excludes $`1`$, and nonzero because the
failed trace test over the perfect field $`\mathbb F_p`$ means the
algebra is not reduced. Its preimage gives $`C\subsetneq H\subsetneq A`$.
Here $`p\leq r`$ and $`p^e<pr\leq r^2`$, so repeated powering and
linear algebra have polynomial cost.

The routine always produces either a finite-étale certificate or a
strict intermediate ideal. It needs no unknown large prime, prime-ideal
decomposition, finite-field factorization, or ramification data.

## 3. The terminal certificate and complete square-root algorithm

Suppose $`C`$ is invertible and $`A/C`$ is finite étale over
$`\mathbb Z/a\mathbb Z`$. If $`C`$ becomes an ideal square in any
overorder, then $`a`$ is an integer square.

To prove this, fix, for the argument only, a rational prime $`p\mid a`$
and a maximal ideal $`\mathfrak m`$ of $`A/C`$ above it.
Write $`k=v_p(a)`$. The localized étale quotient has $`k`$ successive
$`p`$-adic layers, each equal to its residue field as an
$`A_{\mathfrak m}`$-module. Therefore

$$
\mathrm{length}_{A_{\mathfrak m}}(A_{\mathfrak m}/C_{\mathfrak m})=k.
$$

Pass, only in this proof, to the maximal order localized above
$`\mathfrak m`$, denoted $`O`$. Invertibility gives
$`C_{\mathfrak m}=\alpha A_{\mathfrak m}`$.
The quotient $`O/A_{\mathfrak m}`$ has finite length.
The kernel and cokernel of multiplication by $`\alpha`$ on that
quotient have equal lengths. The induced exact sequence thus gives

$$
\mathrm{length}_{A_{\mathfrak m}}(O/\alpha O)
=\mathrm{length}_{A_{\mathfrak m}}(A_{\mathfrak m}/\alpha A_{\mathfrak m})
=k.
$$

If $`CO`$ is a square, its root is principal in the semilocal Dedekind
ring $`O`$, say $`CO=\beta^2O`$.
The two layers of $`O/\beta^2O`$ are both isomorphic to $`O/\beta O`$,
so $`k`$ is even. This holds for every $`p\mid a`$.
A root in any intermediate order extends to one in $`O`$, proving the
claim without computing the maximal order or any of those primes.

An exact integer square test can therefore return a global negative
certificate when the étale characteristic $`a`$ is nonsquare.
If $`a=b^2`$, the ideal $`H=C+bA`$ is strictly between $`C`$ and
$`A`$, since $`b1`$ is nonzero and nonunit in the quotient.
It is a splitter, not an assumed ideal root.

The full algorithm keeps one common nested current order and
pairwise-comaximal nonunit integral invertible leaves $`C_j`$, with
positive exponents satisfying

$$
I_{\mathrm{current}}=\prod_j C_j^{e_j}.
$$

Initially the only leaf is $`I`$ with exponent one; $`I=A`$ returns
$`J=A`$ immediately. If every exponent is even, return the actual ideal

$$
J=\prod_j C_j^{e_j/2}.
$$

Otherwise select a leaf $`C`$ whose exponent $`e`$ is odd and apply
the splitter. A finite-étale quotient with nonsquare characteristic returns
“No square root in any overorder.” Every other case supplies
$`C\subsetneq H\subsetneq A`$.

First replace the order by $`\mathrm{Bl}(H)`$, so this possibly
noninvertible $`H`$ becomes invertible. Extend all retained state.
Apply the acquired coprime refinement to the extended $`C`$ and
$`H`$, obtaining

$$
C_{\mathrm{current}}=\prod_{\ell=1}^k D_\ell^{m_\ell},
\qquad m_\ell>0.
$$

The positivity follows from $`C\subseteq H`$: every nonunit factor
appearing in either ideal appears in $`C`$.
Replace the leaf by these factors, with exponents $`em_\ell`$.
Each new factor contains $`C_{\mathrm{current}}`$, so it remains
comaximal to every old distinct leaf.
Delete units and continue. Only odd-exponent leaves require further tests.

A negative answer is valid for the target, not merely for the selected
leaf. Its odd valuation in the maximal order cannot cancel against any
other leaf, whose support is disjoint. Conversely, a globally square target
cannot reach that negative branch. Termination therefore gives either
the certified negative result or a constructed root in an accepted order.
Exact lattice multiplication verifies every positive output.

## 4. Finite progress, written cost, and an exact fixture

Strict containment can disappear on extending orders. Thus the recursive
child need not always have smaller norm.
Use the joint potential

$$
\Phi=
\tfrac12\log_2|\mathrm{disc}(A)|
+\sum_j\bigl(\log_2\mathrm{Nm}(C_j)-1\bigr).
$$

It is nonnegative. An order enlargement of index $`v\geq2`$ lowers
the first term by $`\log_2v\geq1`$ and preserves all invertible leaf
norms. When a leaf splits as above, the decrease of the second term is

$$
\sum_{\ell=1}^k(m_\ell-1)\log_2\mathrm{Nm}(D_\ell)+k-1.
$$

This is at least one if $`k\geq2`$ or any $`m_\ell\geq2`$.
The only zero case is $`k=1,m_1=1`$. In that case the order must have
strictly enlarged: in an unchanged order a one-element faithful coprime
base could not express an ideal strictly between $`C`$ and $`A`$.
Hence every outer refinement drops $`\Phi`$ by at least one.

For an initial nonunit ideal of norm $`S`$, the number of refinements
is at most

$$
\left\lfloor
\tfrac12\log_2|\mathrm{disc}(A_{\mathrm{initial}})|
+\log_2S-1
\right\rfloor.
$$

Each tested odd leaf either causes one such refinement or terminates
with a negative answer. There is at most one additional final test, and
the all-even output requires only its product verification.
The bound therefore charges all quotient tests, including terminal ones.

The weighted product of leaf norms always equals $`S`$.
Thus the number of leaves, every exponent, and every leaf norm have
polynomial bit bounds. Since $`C\subseteq H`$, after making $`H`$
invertible its norm is at most the preserved norm of $`C`$;
the inner refinement therefore has a polynomial input budget.
Every overorder has the uniform trace-dual encoding bound from the
[previous reduction](factor-free-ideal-and-norm-point-reduction.md).
All HNF, Smith, trace, Frobenius, square-test, product, and colon steps
have polynomial written cost, uniformly in the degree.
No large integer norm or discriminant is factored.

An exact fixture shows why the order term is needed.
Let $`A=\mathbb Z[z]`$, $`z^2=-4`$, and $`I=2A`$.
The quotient is $`\mathbb F_2[z]/(z^2)`$, so its nilradical supplies
$`H=(2,z)`$. Its blowup is $`B=\mathbb Z[i]`$, $`z=2i`$.
Both extended ideals equal $`2B`$: the parent norm is still four.
The discriminant changes from $`-16`$ to $`-4`$, charging this step.
The next quotient has nilradical generated by $`1+i`$, giving

$$
P=(2,1+i),\qquad P^2=2B.
$$

The potential values are $`3,2,1`$ along these two refinements.
There was no root in the original order, even allowing fractional ideals.
If $`J^2=2A`$, every $`x\in J`$ is integral since $`x^2\in2A`$,
so write $`x=a+bi\in B`$. Membership $`x^2\in2A`$ makes
$`a^2-b^2`$ even and $`ab`$ even, forcing both $`a,b`$ even.
Thus $`J\subseteq2B`$, and $`J^2\subseteq4B`$ cannot contain $`2`$.
For $`N=65`$, the map $`z\mapsto16`$ has selected different
$`\delta=2z\mapsto32`$, with inverse $`63`$.
Since $`\delta i=-4`$, its extension gives $`i\mapsto8`$ and
$`1+i\mapsto9`$. These order, ideal-product, norm, map, and potential
identities were checked by exact integer arithmetic.

The same example also illustrates the unused tensor issue:
for $`\mathfrak m=(2,2i)`$, reduction of
$`\mathfrak m\otimes_A\mathfrak m`$ modulo $`\mathfrak m`$ has
dimension four over $`\mathbb F_2`$, whereas
$`\mathfrak m^2/\mathfrak m^3`$ has dimension two.
None of the preceding localization or norm proofs uses that tensor claim.

## 5. Complete parity for an acquired coprime basis

Suppose $`B_1,\ldots,B_s`$ are acquired pairwise-comaximal integral
invertible ideals. Apply the square-root algorithm to each, accepting
all order enlargements in one common order and extending the others.
A negative result remains valid after every later enlargement.
For each positive result retain an actual $`H_j`$ with $`H_j^2=B_j`$.

Let $`U`$ index the globally nonsquare atoms.
For arbitrary integer exponents, including negative ones,

$$
\prod_jB_j^{e_j}\text{ is a fractional ideal square in an overorder}
\quad\Longleftrightarrow\quad
e_j\equiv0\pmod2\ \text{for every }j\in U.
$$

A nonsquare atom has an odd prime-ideal valuation in the maximal order,
and comaximality prevents cancellation by other atoms.
Conversely an exact half for an admitted product is

$$
\prod_{j\in U}B_j^{e_j/2}
\prod_{j\notin U}H_j^{e_j}.
$$

Thus, for a presentation $`K_i=\prod_jB_j^{E_{ji}}`$, only the rows
of $`E`$ indexed by $`U`$ contribute parity conditions.
This is complete finite-valuation parity, unlike treating every acquired
atom as if it were a prime.
The tests have polynomial total cost in the written basis ideals.
Large exponents are retained in compact product certificates; constructing
an expanded lattice is separately charged to its actual output size.
No class-group or principal-generator conclusion is inferred.

## 6. A factor-free short probe in a supplied monogenic order

This second operation requires an actual presentation
$`A=\mathbb Z[\alpha]`$, with monic irreducible polynomial $`f`$
of degree $`d`$. It is not silently applied to a nonmonogenic overorder.
Supply an integral invertible ideal $`I`$ of norm $`S`$.
For $`S=1`$, use $`\beta=1`$; otherwise put $`C=S^2`$.
Invertibility gives $`[A:I^2]=C`$, $`[I:I^2]=S`$, and
$`CA\subseteq I^2`$.

Build additive lattices

$$
L_0=I^2,\qquad
L_t=I^2+\sum_{j=0}^{t-1}\mathbb Z\alpha^j.
$$

Use HNF to find the first $`t`$ for which $`\alpha^t\in L_t`$.
The initial test fails since $`I^2`$ is proper; the monic equation
for $`\alpha`$ guarantees success by $`t=d`$.
Every preceding inclusion is strict and drops the index by at least two.
Hence

$$
1\leq t\leq\min\bigl(d,\lfloor\log_2(S^2)\rfloor\bigr).
$$

At the first dependence $`L_t`$ is stable under multiplication by
$`\alpha`$ and contains $`1`$, so $`L_t=A`$.
The HNF membership witness gives a monic polynomial $`P`$ of degree
$`t`$ with $`P(\alpha)\in I^2`$.
Reduce its nonleading coefficients modulo $`C`$ to $`[0,C)`$.
This preserves the relation and needs no prime factors.

The finite $`A/I`$-module $`I/I^2`$ is invertible, hence free of rank
one over this finite semilocal ring.
[Lenstra–Silverberg, Theorem 1.1 and Algorithm 4.1](https://arxiv.org/pdf/1501.00183v2)
deterministically acquires a generator from finite-group presentations and
multiplication/action tables. HNF or Smith operations supply those exact
inputs. The algorithm uses annihilators and quotients, without factoring
the ring cardinality or requesting a principal ideal generator.
Lift the resulting class to $`\gamma\in I`$ and verify

$$
(\gamma)+I^2=I.
$$

Compute the monic remainder of its power-basis polynomial modulo $`P`$
over $`(\mathbb Z/C\mathbb Z)[X]`$, reducing coefficients throughout.
Lift them to $`[0,C)`$, obtaining $`\beta_0=b_0(\alpha)`$ with

$$
\deg b_0<t,\qquad
\beta_0\in I,\qquad
(\beta_0)+I^2=I.
$$

Both $`\beta_0`$ and $`\beta_0+C`$ are nonzero: a zero would put
the generating class in $`I^2`$, contradicting $`|I/I^2|=S>1`$.
Given $`\alpha\mapsto g\bmod N`$ and $`\gcd(S,N)=1`$, test their
public values. A proper gcd gives a factor. If the first gcd is $`N`$,
the second value is the unit $`C\bmod N`$.
At most two gcd tests therefore acquire a factor or a first-layer probe
$`\beta`$ with unit public value and coefficients below $`2S^2`$.

Every chain lattice has index at most $`S^2`$, so its HNF and membership
data have polynomial bit length. The cyclic-module computation and monic
division also have polynomial written cost. This removes both the norm
factor list and the random local cyclic-vector attempts from the
[earlier first-layer source](finite-quotient-ideal-probes.md).

Put $`L=\lceil\log_2S\rceil`$ and
$`H_f=\max(2,\lVert f\rVert_1)`$. The same norm invoice remains:

$$
0<|\mathrm{Nm}(\beta)|
\leq(2tS^2)^dH_f^{t-1},
\qquad
\log_2|\mathrm{Nm}(\beta)|
\leq(4d+2\log_2H_f)L.
$$

Indeed, $`t\leq2L`$ and $`\log_2(4L)\leq2L`$.
The residual $`I'=(\beta)I^{-1}`$ is integral and invertible, satisfies
$`I'+I=A`$, and has norm $`|\mathrm{Nm}(\beta)|/S`$.
Its actual index is gcd-tested and checked against the recursive operand
cap before any subsequent factoring callback. The construction does not
assert that this index is smaller than $`S`$.

For a finite check, take $`\alpha^3=2`$ and $`I=(5,\alpha-3)`$.
One has $`I^2=(25,\alpha-3)`$, and the chain indices are $`25,1`$.
Thus $`t=1`$, $`P=X+22`$, and $`\beta=5`$ is a degree-zero
first-layer generator. Its norm is $`125`$ and the residual norm is
$`25`$. In the nonprincipal example $`\alpha^2=-5`$,
$`I=(2,1+\alpha)`$ has $`I^2=2A`$; the chain indices are
$`4,2,1`$, $`P=X^2+1`$, and $`\beta=1+\alpha`$ has norm $`6`$.
Both examples were checked by exact HNF and ideal multiplication.

These constructions are ordinary proofs, with no new Lean declaration
or theorem-count change. An ideal square root is an ideal, not a square
root of an algebraic element; whether it is principal is a separate
question. The two operations supply neither a first norm point nor a
success rate or a total factoring bound.
