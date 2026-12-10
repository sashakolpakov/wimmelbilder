# Cancellation-aware native marks for multiplicative circuits

An element represented by a multiplicative circuit can be a unit at the input primes even when its individual leaves are not. For the native equation below, one can evaluate its mark modulo the full odd input without expanding the circuit: either a coefficient gcd already factors the input, or an exact integer exponent records every nonunit contribution and the remaining unit marks multiply. A final local-unit promise forces the total exponent to vanish. The proof works for squareful inputs and requires no factorization, maximal-order basis, or conductor computation.

The normalization arose in paired discussion and was independently checked by the algebraic and quantitative reviewers. Its core is independent of any class-key construction. It applies, in particular, to compact principal corrections from ordinary ideal reductions, provided their explicit leaves and multiplicative operations are retained. It supplies an evaluation interface, not a useful-factor probability or an initial relation lattice.

## 1. Input and exact output

Let \(N>1\) be odd. Let \(\mu\in\mathbb Z[X]\) be a supplied monic irreducible polynomial of degree \(d\), let \(K=\mathbb Q(U)\) with \(\mu(U)=0\), and put \(O_0=\mathbb Z[U]\), \(T=U-1\). Assume the written equation has the form
\[
             \mu(1+T)=T^d+N B(T),\qquad B(0)=2^d,
             \quad B\in\mathbb Z[T],\quad\deg B<d.             \tag{1}
\]
The native [absolute-unit construction](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md) has this form. No absence-of-quadratic-subfields hypothesis is needed here.

A circuit leaf is an explicitly written nonzero element of \(K\), in rational power-basis coordinates. The allowed gates are multiplication, inversion, and powers by signed binary integers. Sharing intermediate values is allowed. Native involution gates can also be handled as in Section 4. Addition is allowed inside an explicit leaf; unexpanded addition gates are outside the theorem.

For every circuit output \(\alpha\), the algorithm either returns a proper divisor of \(N\), or returns an exact pair
\[
                  (v,a)\in\mathbb Z\times(\mathbb Z/N)^\times. \tag{2}
\]
The pair certifies the following statement. For
\[
 S=\{s\in\mathbb Z:\gcd(s,N)=1\},\qquad R=S^{-1}O_0,
\]
there is an exact factorization
\[
                         \alpha=T^v u,\qquad u\in R^\times,
                         \quad a=\psi_R(u),                  \tag{3}
\]
where \(\psi_R:R\to\mathbb Z/N\) sends \(T\) to zero. The map is well-defined by (1), and all denominators from \(S\) have invertible images. The algorithm need not expand or output \(u\).

The total bit work is polynomial in the dense field and leaf data, \(\log N\), the circuit size, and the total binary length of its power exponents. This charges the leaves actually supplied. It does not assert that an arbitrary arithmetic circuit with additions can first be expanded at polynomial cost.

## 2. Local units and normalization of one leaf

Every maximal ideal of the finite algebra \(R\) lies above a rational prime \(p\mid N\). Equation (1) makes \(T\) nilpotent modulo \(p\), so \(T\) belongs to the Jacobson radical of \(R\). Consequently \(B(T)\) is a unit: modulo every maximal ideal it equals the nonzero rational residue \(2^d\). These statements use neither a DVR nor squarefreeness of \(N\). In the field,
\[
                            N=-T^d/B(T).                     \tag{4}
\]
Here \(T\ne0\), since \(\mu(1)=2^dN\ne0\).

Convert a leaf to
\[
                \alpha=f(T)/D,\qquad
                f(T)=\sum_{j=0}^{d-1}a_jT^j\in\mathbb Z[T],
                \quad D\in\mathbb Z\setminus\{0\}.           \tag{5}
\]
Ignore zero coefficients. For each nonzero coefficient and for \(D\), repeatedly take its gcd with \(N\). A gcd strictly between 1 and \(N\) is a verified factor. A gcd equal to \(N\) permits exact division by \(N\), after which the process continues. A gcd equal to 1 ends that chain. Thus, unless a factor was returned, one obtains
\[
 a_j=N^{k_j}c_j,\qquad D=N^kD_0,\qquad
 \gcd(c_j,N)=\gcd(D_0,N)=1,
 \quad k_j,k\ge0.                                           \tag{6}
\]
Signs are retained in \(c_j,D_0\). Let
\[
                    m=\min_{a_j\ne0}(d k_j+j),
                    \qquad v=m-dk.                         \tag{7}
\]
The minimum has a unique index \(j_*\): two equal weighted indices would have equal residues modulo \(d\), and their indices lie between 0 and \(d-1\).

Substitution of (4) gives an exact identity \(\alpha=T^v u\), where
\[
 u=\frac1{D_0}\sum_{a_j\ne0}
       c_j(-1)^{k_j-k}B(T)^{k-k_j}T^{d k_j+j-m}.              \tag{8}
\]
All exponents of \(T\) in (8) are nonnegative, and the possibly negative powers of \(B(T)\) are units of \(R\). The unique exponent-zero summand is a unit, and every other summand lies in \((T)\), hence in the Jacobson radical. Therefore \(u\in R^\times\). Its mark is
\[
             a=c_{j_*}D_0^{-1}
                         (-2^{-d})^{k_{j_*}-k}\pmod N.       \tag{9}
\]
Every inverse in this formula is of an explicitly verified unit modulo \(N\).

This is a factor-or-normalization procedure. It does not assume that arbitrary rational coefficients have a common valuation pattern at the unknown primes. A failure of that pattern encountered during (6) supplies the factor instead.

## 3. Circuit composition and the final-unit test

Exact pairs compose by
\[
 (v,a)(w,b)=(v+w,ab),\qquad
 (v,a)^{-1}=(-v,a^{-1}),\qquad
 (v,a)^e=(ev,a^e).                                         \tag{10}
\]
These are identities coming from (3), not estimates of local valuations. Thus cancellations of very large positive and negative exponents are handled by binary integer arithmetic.

From (1),
\[
                  |\mathrm N_{K/\mathbb Q}(T)|=2^dN.         \tag{11}
\]
For \(u\in R^\times\), its field norm is a rational \(p\)-adic unit for every \(p\mid N\): multiplication by \(u\) is invertible on \(O_0\otimes\mathbb Z_p\). Hence every no-factor pair satisfies
\[
 v_p(\mathrm N\alpha)=v\,v_p(N)\qquad(p\mid N).              \tag{12}
\]
In particular, if \(\alpha\) is promised to have norm \(\pm1\), then \(v=0\). More generally, if \(\alpha A_p=A_p\) for every \(p\mid N\), for a supplied integral overorder \(A\) and \(A_p=A\otimes\mathbb Z_p\), the determinant of multiplication on \(A_p\) is a \(p\)-adic unit, so (12) again forces \(v=0\). On this branch the output \(a\) is the mark of \(\alpha=u\in R^\times\).

If the [growing-order receiver](growing-orders-and-polynomial-rank-principal-relations.md) has a cyclic current-order quotient \(A/(N,U-1)A\cong\mathbb Z/N\), its marking restricts to \(\psi_R\). Thus the same computed residue is its current-order mark. A noncyclic quotient is already a factor exit in that receiver. No claim that every overorder has a cyclic quotient is needed here.

Without a final local-unit promise, a nonzero \(v\) is legitimate output; it is not a residue of \(\alpha\) as a unit. The algorithm may also check \(v=0\) directly, in which case (3) itself certifies local-unit membership and supplies the mark.

## 4. Optional native involution

For the native involution \(\iota(U)=U^{-1}\),
\[
               \iota(T)=-T/(1+T),\qquad \psi_R\circ\iota=\psi_R.
\]
Since \(1+T\) is a unit in \(R\), the involution preserves \(R\). Applying it to (3) gives the additional gate rule
\[
                         (v,a)\longmapsto(v,(-1)^v a).        \tag{13}
\]
This includes negative \(v\). Alternatively one can apply the written field involution to each explicit leaf and use Sections 2--3.

## 5. Written-bit cost and interface scope

Changing from the \(U\)-basis to the \(T\)-basis uses \(U=1+T\) and integer binomial coefficients. Clearing the explicitly written rational denominators and reducing a supplied dense polynomial to degree below \(d\) have polynomial bit cost. A nonzero degree-below-\(d\) polynomial cannot vanish in \(K\), by irreducibility.

Every full-\(N\) peeling chain has length at most the corresponding integer bit length divided by \(\log_2 N\). Each chain uses exact divisions and gcds on integers no larger than the original written ones. Formula (9) uses modular exponentiation and inversion. Along the circuit, the bit length of \(v\) grows at most polynomially in the leaf data, the number of gates, and the total written exponent lengths: a power gate adds its exponent length, and a multiplication gate adds two binary integers. Modular marks always have \(O(\log N)\) bits. Sharing nodes does not require expansion of the directed acyclic graph.

Consequently this interface applies to an ordinary ideal-scaling circuit even if its separate leaves have zeros or poles at input primes. The final principal ideal may be locally the unit ideal, as happens for periods of ideals supported away from \(N\); then its final exponent is zero and (9)--(10) evaluate the mark safely. The [binary marked ideal contractor](binary-ideal-powers-and-absolute-unit-marks-at-one-prime.md) remains another valid way to acquire that mark, but a new marked PIP call is unnecessary when the scaling circuit is already supplied in the form specified here.

The procedure neither forces a proper coefficient gcd nor forces a mixed final residue. It removes a cancellation-related evaluation gap. It does not supply a short class period, an initial full-rank principal relation lattice, or an all-input bound on the rejection or collision quotient in a relation search.
