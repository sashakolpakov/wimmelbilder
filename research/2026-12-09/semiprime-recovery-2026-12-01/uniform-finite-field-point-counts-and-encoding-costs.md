# Uniform finite-field point counts and encoding costs

An exact finite-field point count has a useful uniform algorithm even when its polynomial and field vary with the integer input. The strongest relevant general bound below computes one count, rather than an entire zeta function. It gives a concrete sufficient parameter budget for the all-input classical expected \(L_N[1/4,O(1)]\) goal. A reduction of the desired integer count into that budget remains missing. None of the representation observations here is a lower bound for arbitrary counting algorithms. No numerical fixture is used.

Write \(b=\log N\) and \(Q_N=b^{1/4}(\log b)^{3/4}\) for sufficiently large \(N\); the required cost is \(\exp(O(Q_N))\).

## A uniform algorithm for one count

Let \(f\in\mathbb F_{p^a}[X_1,\ldots,X_n]\) have total degree at most \(d\), with \(n,a,d\ge1\). The field is supplied by an irreducible degree-\(a\) polynomial over \(\mathbb F_p\), and the coefficients of \(f\) are explicit. Lauder--Wan's Proposition 36, with extension parameter \(k=1\), counts its zeros in the torus. Section 6.4 partitions affine space into the \(2^n\) coordinate tori. A uniform envelope for the single affine count is
\[
 \widetilde O\!\left(
 2^{O(n)} a^{3n+7}n^{3n+5}d^{3n}p^{2n+4}
 \right).                                                     \tag{1}
\]
The displayed polynomial factors are those of Proposition 36. The \(2^{O(n)}\) factor charges both the tori and absolute constants raised to dimension-dependent powers in the proof, such as its truncation bound \(t\le4ak(n+1)\). Constant and identically zero restrictions are handled directly; no smoothness is needed. The full-zeta Theorem 37 has degree exponent \(3n^2+9n\), unnecessary for one count. Proposition 35 gives a Newton-volume refinement but leaves enumeration of polytope lattice points separate; it is not automatically a circuit-size bound. [Lauder--Wan, Propositions 35--36 and §6.4](https://arxiv.org/pdf/math/0612147)

For fixed \(p\), a sufficient parameter condition for (1) to fit the target is
\[
 n\bigl(\log(d+1)+\log(a+1)+\log(n+1)\bigr)=O(Q_N).             \tag{2}
\]
This follows by taking logarithms of (1); fixed additional exponents and its logarithmic factors are absorbed. For varying \(p\), also charge \(n\log p\) and the field construction. Here \(n\) is the number of ambient variables in the supplied polynomial, not merely the dimension of its zero set.

A full reduction must additionally bound: constructing the field and polynomial; expanding any implicit expressions; the number of calls; and exact recovery of the intended integer statistic from their answers. For \(r\) calls, \(\log(r+1)\) is added to the largest exponent budget. An answer has at most \(na\log_2p+1\) bits, which must be retained or processed. At fixed \(p\), field construction is not a hidden factoring oracle: random monic degree-\(a\) polynomials have irreducibility probability \(\Omega(1/a)\), and the usual gcd tests against \(X^{p^j}-X\), computed by modular powering, certify irreducibility in time polynomial in \(a\). This yields expected polynomial field-construction cost; a supplied field can instead be validated.

## Other uniform results and their input restrictions

Harvey's Theorem 1.2 takes a homogeneous degree-\(d\) polynomial defining a hypersurface in a projective torus, with \(p\nmid d\), and the explicit field presentation. Its full-zeta bit bound is
\[
 2^{6n^2+13n}n^{3n+4+\epsilon}
 (d+1)^{3n^2+6n+\epsilon}a^{3n+4+\epsilon}p\log^{1+\epsilon}p.
\]
The paper defines the \(\epsilon\)-notation as subpolynomial factors. This is an explicit uniform result, distinct from its fixed-arithmetic-scheme Theorem 1.1. On the torus, multiplying the polynomial by a coordinate can remove \(p\mid d\). [Harvey, Theorems 1.1--1.2](https://arxiv.org/pdf/1402.3439)

For \(m\) explicitly expanded equations of degree at most \(d\) in \(n\) variables, Cheng--Rojas--Wan's Theorem 1.1 gives a deterministic full-zeta bound
\[
                  mp\bigl(n^n d^n\log q\bigr)^{O(n)}.
\]
It removes an exponential dependence on the number of equations, not the dependence on the number of variables or the degree. Its input model is monomial expansion; the arithmetic formulas discussed in §2 have degree bounded by their formula size. This does not make a short shared repeated-powering circuit an equally small expanded input. [Cheng--Rojas--Wan, Theorem 1.1 and §2](https://arxiv.org/pdf/2007.13214)

Lauder's deformation Theorem 10 gives
\[
 \widetilde O\!\left(
 \max\{d^{5+\omega}e^3,d^6e^5\}^{\,n-1}n^3p^2(\log q)^3
 \right)
\]
for the zeta function of a projective hypersurface given by a homogeneous degree-\(d\) input with \(d\ge2\), satisfying the explicit generic condition \(\Delta_{n,d}(f)\ne0\), with odd \(p\nmid d\); here \(e\) is the natural exponential base and \(\omega\) is a matrix-multiplication exponent. Degree-one hypersurfaces are directly countable. Note 21 discusses relaxing genericity to smoothness and the extra issues in characteristic two. Neither hypothesis is automatic for a Boolean gate system or its projective closure. [Lauder, Theorem 10 and Note 21](https://people.maths.ox.ac.uk/~lauder/papers/LauderManyVarSept16.pdf)

## A circuit can be converted, but its variables must be charged

A division-free arithmetic circuit with \(u\) input variables and \(s\) addition or multiplication gates has an exact graph description. Introduce one variable for every gate and impose its linear or quadratic defining equation. Each input has exactly one compatible assignment of gate values. Adding an output-zero condition gives \(m=s+1\) equations \(f_j=0\) of degree at most two in \(v=u+s\) variables, with exactly the desired number \(C\) of accepted inputs.

There is also an elementary reduction of any such system to one count. Put
\[
 H(\mathbf x,\mathbf y)=\sum_{j=1}^m y_j f_j(\mathbf x),
 \qquad Z=\#\{H=0\text{ over }\mathbb F_q\}.
\]
For each common zero, all \(q^m\) choices of \(\mathbf y\) work. Otherwise one nonzero linear equation leaves \(q^{m-1}\) choices. Hence
\[
 Z=q^{m-1}\bigl(q^v+(q-1)C\bigr),\qquad
 C=\frac{Z-q^{v+m-1}}{q^{m-1}(q-1)}.                         \tag{3}
\]
The new polynomial has degree at most three and \(t=v+m=u+2s+1\) variables. Applying (1) gives a fully paid generic circuit route with exponent
\[
 O\!\left(t\log(a+1)+t\log(t+1)+t\log p\right)
\]
up to the stated logarithmic factors. Constructing the explicit degree-three polynomial is polynomial in its coefficient-list size. Thus a short circuit really does give a counting algorithm, but its size enters through \(t\); it does not automatically satisfy (2). Structured circuits may admit better algorithms than this generic conversion.

## Packed coordinates: high polynomial degree and a positive quadratic cover

Let \(K=\mathbb F_{2^a}\). Every nonzero \(\mathbb F_2\)-linear functional \(\lambda:K\to\mathbb F_2\), including extraction of one coordinate in a chosen basis, has the form
\[
 \lambda(x)=\operatorname{Tr}_{K/\mathbb F_2}(cx),\quad c\ne0.
\]
Indeed the map from \(c\) to this functional is injective: for \(c\ne0\), its polynomial
\[
 L_c(X)=\sum_{i=0}^{a-1}c^{2^i}X^{2^i}
\]
is nonzero and has degree \(2^{a-1}<2^a\), so it cannot vanish on all of \(K\). Both spaces have dimension \(a\), proving surjectivity. The displayed polynomial is the unique representative of degree less than \(2^a\) for that function, since a nonzero polynomial of smaller degree cannot have \(2^a\) roots. Its leading coefficient is nonzero. Therefore **every polynomial representing this coordinate function on all of \(K\) has degree at least \(2^{a-1}\)**.

Repeated squaring evaluates \(L_c\) using \(O(a)\) field operations. Thus it has a short Frobenius circuit despite its large polynomial degree. Expanding it before invoking (1) incurs the degree parameter; the theorem does not substitute circuit length for that parameter. This fact concerns explicit functional representations, not all equations or all counting reductions.

In fact, one coordinate constraint has a low-degree counting representation. Choose \(d_b\in K\) with trace \(b\in\mathbb F_2\). Then
\[
                    Y^2+Y=cX+d_b                              \tag{4}
\]
has exactly two solutions \(Y\in K\) when \(\lambda(X)=b\), and none otherwise. The map \(Y\mapsto Y^2+Y\) has kernel \(\{0,1\}\), image of size \(2^{a-1}\), and image contained in the trace-zero subspace, so that image is exactly the subspace. This proves (4). A trace-one \(d_1\) can be found by evaluating trace on a basis, with polynomial cost in \(a\).

For several separately imposed trace constraints, introducing separate witnesses multiplies every accepted input's count by the known factor \(2^r\), whether or not the constraints are independent. Those witnesses also enlarge the supplied system. Equation (4) therefore prevents interpreting the coordinate-degree fact as an obstruction to low-degree covers. What remains unproved is an encoding of the complete integer arithmetic predicate, with controlled multiplicities and exact recovery, whose total degree, variables, field construction and number of counts satisfy the target budget. No such encoder is supplied by the source theorems above.
