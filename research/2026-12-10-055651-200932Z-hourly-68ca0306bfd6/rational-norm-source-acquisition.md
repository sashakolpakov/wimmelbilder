# Rational norm points suffice for a selector; first-point cost remains

Let \(N=pq\), with distinct odd primes, and let \(B\) be the explicit
Galois-stable order in the cyclic-cubic compositum \(K\) of degree
\(e=3^t>1\). Assume \(\gcd(\Delta(B),N)=1\). The construction and its
polynomial written arithmetic are in odd-cubic-base-and-norm-selection.md.

This strengthens norm-ideal-selector-acquisition.md: an integral
norm-\(N^2\) ideal is unnecessary. Any supplied rational point
\[
x\in K^\times,\qquad
|\operatorname{Nm}_{K/\mathbb Q}(x)|=N^k,\quad k=1\text{ or }2
\]
gives a proper factor or a public scalar map \(B\to\mathbb Z/N\),
in polynomial time in its written coordinates and \(e+\log N\).
The denominator may share arbitrary factors with \(N\).
It does not yet supply an integral principal generator, a tagged half,
or a first-point acquisition rate.

## 1. Primitive clearing and valuation layers

Clear the coordinate denominators of \(x\), then divide all integral
coordinates by their integer gcd. This computes a rational scalar
\(c\ne0\) such that \(y=cx\in B\) has primitive coordinates.
No integer factorization is needed.

At each \(s=p,q\), the common residue degree in the Galois extension
is one or three. That degree divides
\(\sum_{P\mid s}f_Pv_P(x)=k\), even when some valuations are negative.
It must therefore be one: \(s\) splits completely. Write
\(d_P=v_P(y)\). Primitivity of the coordinates gives
\[
\min_{P\mid s}d_P=0,\qquad
\sum_{P\mid s}d_P=k+e\,v_s(c)>0,\qquad
\sum_{P\mid s}d_P\equiv k\pmod3.                    \tag{1}
\]
The strict positivity follows because the left side is nonnegative
and its residue modulo three is nonzero.

Set \(A=|\operatorname{Nm}(y)|\), and compute it by a determinant.
The norm has polynomial bit length. Every \(d_P\) is at most
\(H=\lceil\log_2 A\rceil\). For \(0\le j\le H\), form
\[
J_j=(y)+N^jB,\qquad J_0=B,\qquad Q_j=J_jJ_{j-1}^{-1}\quad(j\ge1).
\]
These ideals are invertible: they are the unit ideal away from \(N\),
and the order is maximal at \(N\). The local valuations of \(Q_j\) are
\[
v_P(Q_j)=\min(d_P,j)-\min(d_P,j-1)
        =\mathbf1_{\{d_P\ge j\}}.
\]
Hence \(NB\subset Q_j\subset B\). It is an integral support ideal
for the layer \(S_{s,j}=\{P\mid s:d_P\ge j\}\).

Smith normal form computes the two layer sizes or gives a factor:
unequal sizes force an invariant factor \(p\) or \(q\); equal sizes
give that many invariant factors equal to \(N\). If no factor has
occurred, (1) and
\[
\sum_{j\ge1}|S_{s,j}|=\sum_{P\mid s}d_P
\]
show that some layer has the same positive size \(r\) at both sites
with \(3\nmid r\). It is proper since each primitive vector has a
zero valuation. The scan has at most \(H\) steps, all of polynomial
written size. Other prime divisors of \(\operatorname{Nm}(y)\) are
never factored.

## 2. One layer with trivial stabilizer is enough

At a split rational prime the group \(G\cong(C_3)^t\) acts regularly
on the components. A subset \(S\) of size not divisible by three
has trivial translation stabilizer: its stabilizer order is a power
of three dividing \(|S|\).

At either site suppose a current nonempty support \(T\) contains at
least two points. Then some translate \(gS\) has
\[
0<|T\cap gS|<|T|.                                    \tag{2}
\]
Otherwise all points of \(T\) have identical membership in every
translate of \(S\). For \(a,b\in T\), testing the translates
\(a-s+S\), \(s\in S\), would imply \(b-a+S=S\), contradicting the
trivial stabilizer unless \(a=b\).

Start with the chosen layer and its idempotent. Enumerate all \(e\)
translates of this original layer, multiply their support idempotents
with the current one, and test ranks by gcd-checked linear algebra
or Smith forms. A rank mismatch between \(p\) and \(q\) factors \(N\).
Otherwise choose any nonzero strict decrease (2), which then occurs
at both sites. At most \(e-1\) decreases give a rank-one idempotent
\(E\) at both primes. The scalar map is
\[
\phi(b)=\operatorname{Tr}_{B/NB}(Eb).
\]
All inversions are unit inversions or invertible-ideal inversions;
a nonunit modular pivot is a factor exit. The computation is
polynomial in the input, including all layer and translate scans.

## 3. A square target supplies no first rational point

For any odd degree \(e\), rational points of norm \(N\) and \(N^2\)
are explicitly interconvertible. After adjusting sign by \(-1\)
if needed,
\[
\operatorname{Nm}(x)=N^2
\Longrightarrow
\operatorname{Nm}\!\left(x^{(e+1)/2}/N\right)=N,
\]
and squaring gives the converse. In degree three the shorter
conversion is \(N/x\). These operations have polynomial written cost.
Thus replacing the norm target by its square does not provide a seed.

The projective equation
\[
\operatorname{Nm}_{K/\mathbb Q}(X)=N^kZ^e
\]
has no rational point at infinity: at \(Z=0\), the field norm
vanishes only at \(X=0\), which is not a projective point.
The obvious point-at-infinity parametrization is unavailable.

For cyclic extensions, Hilbert 90 describes norm-one quotients
\(\beta/\sigma(\beta)\) after one point of the desired norm is
supplied. It does not construct that first point. The local-global
norm theorem must not be extended silently from cyclic extensions
to a noncyclic \((C_3)^t\) compositum.

In degree three, a supplied splitting of the cyclic algebra
\((K,\sigma,N^k)\) does produce the norm point: on the resulting
one-dimensional \(K\)-space, its extra generator acts as \(b\sigma\),
and its cube forces \(\operatorname{Nm}(b)=N^k\).
Conversely such a point supplies the splitting. Computing the
splitting is therefore an acquisition step, not free linear algebra
on an already given representation.

Ivanyos--Rónyai--Schicho prove polynomial-size rational witnesses
on solvable cyclic norm equations. Their fixed-degree polynomial-time
construction is an ff-algorithm, explicitly allowing integer
factorization. The witness-size theorem is not a bound on a
factorization-free search.
[Primary paper, p.12 and definition on p.2](https://arxiv.org/pdf/1106.6191).

## 4. Exact prefix parity would itself factor the promised inputs

For the fixed-radicand involution of Jeřábek, evaluating a partner is
polynomial, but locating a fixed point invokes the PPA search problem.
The proposed prefix-parity shortcut already contains a factoring task.
For the \(-1\) involution on \([0,(N-1)/2]\), on its promised inputs
\(N\equiv1\pmod4\), put \(K_0=\lfloor\sqrt{N-2}\rfloor\).
For \(1\le h\le K_0\) its fixed points in \([0,h]\) are exactly the
positive multiples of the smaller prime \(p\). Unit fixed points
would satisfy \(x^2\equiv\pm1\pmod N\); the bound excludes them
except \(1\), which is paired with \(0\).

Consequently the fixed-point parity is \(\lfloor h/p\rfloor\bmod2\).
Doubling \(h\), capped at \(K_0\ge p\), reaches its first odd value
in \([p,2p)\); binary search then recovers \(p\). Only \(O(\log N)\)
exact parity queries are needed. Equivalently, the crossing parity
of the two modular hyperbolas
\[
xy\equiv\pm1\pmod N,\qquad
1\le x\le h<y\le(N-1)/2
\]
would suffice: the fixed-point parity equals \(h+1\) minus that
crossing count modulo two.
This identifies a sufficient arithmetic operation, not a lower
bound against a new algorithm for it. No fast evaluation is supplied.
[Jeřábek, Lemmas 4.3--4.5](https://arxiv.org/pdf/1207.5220).

In fact the crossing count simplifies exactly. For this cutoff
\(xy\le N-2\) when both coordinates are at most \(h\), so the
only such inverse pair is \((1,1)\). Every other unit in
\([1,h]\) has its centered-sign inverse above \(h\). Therefore
\[
C(h)=\#\{1\le x\le h:\gcd(x,N)=1\}-1
    =h-1-\lfloor h/p\rfloor .
\]
A Euclidean quotient block replaces \((x,N)\) by
\((x,N-jx)\), where \(j=\lfloor N/x\rfloor\); the direction
and offset still have determinant \(N\). This elementary
floor-sum rearrangement does not produce a smaller fixed-modulus
coprimality problem. Equivalently, modulo two the residual is
the prefix sum of Jacobi symbols, not the full-period
permutation sign.

There is a fully charged evaluator: compute \(h!\bmod N\)
by polynomial product and remainder trees and take its gcd
with \(N\). Because \(h<q\), the result is \(1\) or \(p\).
Its cost is \(\widetilde O(\sqrt h\,\operatorname{polylog}N)\),
giving \(\widetilde O(N^{1/4})\) at the largest cutoff.
This is not a subexponential acquisition bound.
[Costa--Harvey, §1](https://arxiv.org/pdf/1201.2116).

## 5. Two smaller factorizations do not replace the N-certificate

After the usual square stripping, consider pairwise coprime squarefree
signed coefficients in
\[
A X^2-BY^2=\sigma N Z^2,\qquad A/B\equiv R\pmod N.
\]
Factoring \(A,B\) supplies the local certificates at their primes on
soluble branches; the real solubility condition makes the ternary
form indefinite. The remaining certificate modulo \(N\) is
\(Y\equiv hX\), where \(h^2=R\).
Using the saved \(h\) gives that orientation to the conic lattice.

Put \(D=|AB|N\). The Cremona--Rusin certificate sublattice has
index \(2D\) in \(\mathbb Z^3\), and its quadratic-form values
are divisible by \(2D\). In weighted real coordinates, after
permuting coordinates and possibly changing the overall sign,
the form is \(f=x^2+y^2-z^2\), the positive norm is
\(H=x^2+y^2+z^2\), and the lattice covolume is \(2D^{3/2}\).
The symmetric convex cylinder
\[
x^2+y^2<2D,\qquad z^2<2D
\]
has volume \(4\pi\sqrt2\,D^{3/2}>8\operatorname{covol}(L')\).
Minkowski gives a nonzero lattice vector inside it. Since
\(|f|<2D\) and \(2D\mid f\), this vector is isotropic and
has \(H<4D\).

This existence argument has a polynomial search. Compute a
\(\delta=3/4\) LLL basis using the rational weighted Gram form.
If \(H(b_1)<2D\), then \(b_1\) is already isotropic. Otherwise
the LLL inequalities give every Gram--Schmidt length at least
\(\|b_1\|/2\ge\sqrt{D/2}\). Reverse-coordinate enumeration in
\(H\le4D\) has interval length at most \(4\sqrt2<6\) at each
of the three levels, hence at most \(6^3=216\) candidates.
Test their quadratic-form values exactly and return a nonzero
isotropic vector. All interval comparisons use rational squared
lengths; no numerical square-root oracle is needed.
The resulting coordinate bounds are
\[
|X|\le2\sqrt{|B|N},\qquad |Y|\le2\sqrt{|A|N}.
\]
For \(|A|,|B|\le C\sqrt N\) and sufficiently large \(N\), both are
less than \(N\); at least one is nonzero. Thus their common coordinate
content cannot be divisible by all of \(N\).
A proper gcd of that content with \(N\) is a factor exit. Otherwise
primitive division uses an \(N\)-unit, preserves \(Y\equiv hX\),
and the resulting \(X,Y\) are \(N\)-units. The returned ratio is
exactly \(h\), not an independent root.
[Cremona--Rusin, §§2.2 and 2.6](https://johncremona.github.io/papers/conics.pdf).

This is a factor-or-same-oriented-root contract. The probability of
the proper-factor exit remains open; it must not be discarded or
counted as a uniform independent-root event. Two half-size integer
factorizations alone therefore do not yet close a recurrence.

## 6. The cyclic-order radical does not acquire the first point

For a cyclic cubic factor with generator \(\sigma\), consider
the written order
\[
\Lambda=B\oplus Bj\oplus Bj^2,\qquad
j^3=N,\qquad jb=\sigma(b)j .
\]
At each \(s\mid N\), the ideal generated by \(j\) in
\(\Lambda/s\Lambda\) is nilpotent and its quotient is the
étale algebra \(B/sB\). Hence the radical above \(N\) is exactly
\[
J=NB\oplus Bj\oplus Bj^2=j\Lambda=\Lambda j,\qquad J^3=N\Lambda .
\]
The reduced-trace radical gives the same ideal, since its
degree-zero pairing is the perfect trace pairing of \(B/NB\).
Regular trace has an additional factor three; trial division
by three or use of reduced trace avoids that issue.

Since \(j\) normalizes \(\Lambda\), both idealizers of
every \(J^i=j^i\Lambda\) equal \(\Lambda\). For example
\[
xj\Lambda\subseteq j\Lambda
\iff j^{-1}xj\in\Lambda
\iff x\in\Lambda .
\]
Thus this specific radical/idealizer loop stops at its first
step, even on inputs where the cyclic algebra is split.
No strict overorder, scalar component, or rational norm point
has been acquired by that operation. This conclusion concerns
the displayed loop; it is not a bound against another splitting
algorithm.

The new positive result is the denominator-free rational-point-to-
selector reduction in §§1--2. First-point acquisition, independent
original-tag calibration, and the full fixed-input success rate
remain unproved. No total exponent or publication trigger changes.
