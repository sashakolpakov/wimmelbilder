# Retaining the first admitted image

Let \(N=pq\) for distinct odd primes, \(n=\lceil\log_2 N\rceil\), and
\(Q(n)=\exp((\log n)^{O(1)})\). All probabilities condition on \(N\).

The image formulas also permit a relation among \(m+1\) admitted rows.
The resulting trial bound is \((2m+3)/\Delta_N\), and the source can use
\(m=\lfloor n^{1/4}\rfloor\) with polynomial initial work.
[Retained parity argument](retained-anchor-parity.md)

The cyclotomic exponent argument asks for one site where each hidden prime divides a sampled integer
with probability at least \(\kappa\). Independent trials then cost
\(O(\kappa^{-1}\log(2+\log C))\) to cover the support with probability
at least \(1/2\), where \(C\) is the local order. Can a comparable
linear dependence on the reciprocal rate hold when the sampled object
is a square root whose public image must recur?

**Which event could give expected work \(Q(n)\)?** In the
[original-anchor construction](original-seed-square-anchor-source.md),
draw the shared geometry \(g\), consisting of the prime \(Q_0\), the integer
\(r\) and the points \(P_0,\ldots,P_{m-1}\), with \(m=O(\log n)\). In
each trial draw a new private root and construct the field from its public
square and fresh coins. Test the \(2^m\) elements \(W_0\prod_i\xi_i^{e_i}\)
for squarehood in that field. Choose the first successful test in a fixed
order. These initial operations have polynomial expected bit cost. An
admitted trial supplies a private square root of one of at most \(K=2^m\)
public residues determined by the geometry and the parity vector.
Successive trials at the same geometry can have different fields.

Let \(w_g\) be the geometry law and \(a_j(g)\) the unconditioned probability
of admission with public image \(j\) given \(g\). Set

$$
\Delta_N=\sum_g w_g\sum_j a_j(g),\qquad k(g)=\#\{j:a_j(g)>0\}.
$$

A proper gcd finishes the factorization. To bound work using only the
square events, count earlier factor exits as misses, and represent a
failed setup by a geometry with \(k(g)=0\).

**Must two images agree on consecutive trials?** Resample the geometry
after each initial miss. Upon the first admission retain its geometry,
public image and private root. Sample further trials at that geometry.
Compare a newly admitted root of that same image with the first root.
Conditional on the public data and the first root, two of the four new
roots split \(N\) by a gcd. The probability of splitting on each further
trial is therefore \(a_j(g)/2\).

**What if the retained image is very rare?** Assume \(\Delta_N>0\).
The first admission has law \(w_g a_j(g)/\Delta_N\). The expected number
of trials with earlier factor exits counted as misses is exactly

$$
\frac{1}{\Delta_N}
+\sum_{g,j:\,a_j(g)>0}\frac{w_g a_j(g)}{\Delta_N}\frac{2}{a_j(g)}
=\frac{1+2\sum_g w_g k(g)}{\Delta_N}
\le\frac{1+2K}{\Delta_N}.
$$

Let \(b_0\) be the mean work of a fresh setup and first trial, and let
\(b(g)\) bound the mean work of a further trial at \(g\), including the
root comparison for any retained image. Independent retries of mean cost
\(b\) until a hit of probability \(a>0\) cost \(b/a\) in expectation,
even when cost and success within a trial are dependent. Hence

$$
\mathbb E T(N)\le\frac{b_0+2\sum_g w_g k(g)b(g)}{\Delta_N}.
$$

An inverse-quasipolynomial bound for \(\Delta_N\) at every fixed \(N\)
would suffice. If \(1/\Delta_N\) were polynomial or \(n^{O(\log^* n)}\),
the corresponding stronger bound would follow. The conditioning identity
also covers zero-mass images. [Lean proof](../formalization/Wimmelbilder/RetainedAnchorGeometry.lean)

**Which arithmetic estimate remains?** Denote the actual field in a trial
by \(F\) and take squareclasses in \(F^\times/F^{\times2}\). For some
fixed \(A,B>0\) the desired estimate along this route is

$$
\forall N=pq\text{ sufficiently large},\quad
\Pr\!\left(\text{all gates pass and }
[W_0]\in\langle[\xi_0],\ldots,[\xi_{m-1}]\rangle\right)
\ge\exp(-A(\log n)^B).
$$

The construction proves that these classes give everywhere-unramified
quadratic extensions. Membership of the particular anchor class in the
helper span is a further global condition. Its probability under the
constructed law remains undetermined.

**Can one plant the relation by choosing a point on a curve?** Write
\(x_0=r/Q_0\), \(P(T)=\prod_{i\in I}(a_i-bT)\), and \(A(T)=(r-Q_0T)P(T)\).
In the constructed field \(F=\mathbb Q(\alpha)\),
\((r-Q_0\alpha)W_0(\alpha)=(Nz)^2\). Thus \(A(\alpha)\) and
\(W_0(\alpha)P(\alpha)\) represent the same squareclass.

Let \(f\) be the monic minimal polynomial of even degree \(d\). A root
\(y^2=A(\alpha)\) is integral. The trace-dual formula gives \(B\in\mathbb Z[T]\)
with \(B(\alpha)=f'(\alpha)y\). Conversely, the polynomial identity

$$
B^2-M^2 A=fH,\qquad M=f',\qquad B,H\in\mathbb Z[T]
$$

gives the root \(B(\alpha)/f'(\alpha)\). The integer coefficients of \(H\)
follow by monic division. This accounts for possible denominators of \(y\)
in the power basis. [Trace-dual formula](compact-square-kernel-readout.md)

What would constructing such an identity reveal at the original anchor?
The calculation permits any integral \(M\) with \(M(x_0)\) a unit modulo
\(N\). The source gives \(f(x_0)=(Nz)^2/Q_0^d\), whence

$$
H(x_0)=Q_0^d\left(\frac{B(x_0)}{Nz}\right)^2 .
$$

At each prime of \(N\) the left side is integral and \(Q_0\) is a unit.
Thus \(B(x_0)/(Nz)\) is integral at those primes and \(B(x_0)\equiv0\bmod N\).
Differentiating and evaluating modulo \(N\) gives

$$
f'(x_0)H(x_0)\equiv Q_0 M(x_0)^2P(x_0)\pmod N.
$$

Using \(Q_0^{d-1}f'(x_0)\equiv R^{-1}\pmod N\) yields the public residue

$$
c=\frac{B(x_0)}{Nz\,M(x_0)},\qquad c^2\equiv R P(x_0)\pmod N.
$$

Cancel the rational fraction before modular division. Since \(P(x_0)\)
and \(R\) are units, \(c\) is a unit. The saved root \(h\) gives a root
\(c/h\) of \(P(x_0)\). Its conditional four-root law holds when the
certificate is chosen from public data and fresh coins. The retention
argument applies to these \(2^m\) possible images. [Lean derivative identity](../formalization/Wimmelbilder/DividedDifferenceSeed.lean)

For example, if \(M=1\) and \(H(x_0)\) is sought in a list of \(J\)
residues fixed before a uniform unit square \(R\), the congruence requires
\(H(x_0)=Q_0^d R P(x_0)\bmod N\). Each list entry and subset fixes at most
one value of \(R\); admission has probability at most \(4J2^m/\varphi(N)\).
For quasipolynomial \(J\) this is exponentially small in \(n\). Can a
choice of certificate depending on \(R\) meet the inverse-quasipolynomial
bound while preserving the four conditional roots?

For one helper, a rational conic parametrization prescribes \(f(r/Q_0)\)
exactly. Its remaining derivative condition is equivalent to obtaining a
root of \((R(a-br/Q_0))^{-1}\bmod N\).
[Value prescription and derivative equation](conic-anchor-prescription.md)
