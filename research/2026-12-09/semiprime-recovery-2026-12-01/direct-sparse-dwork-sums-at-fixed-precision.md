# Direct sparse Dwork sums at fixed precision

There is a fully specified scalar algorithm for binary additive character sums that does not construct a Frobenius matrix or a zeta polynomial. Its cost depends combinatorially on the number of sparse terms, the field extension degree, and the requested precision. This supplies a positive counting operation with an explicit target condition. It does not establish that the current integer-multiplication encoding satisfies that condition. No numerical fixture is used.

## Input, output and cost

Let \(K=\mathbb F_{2^h}\), \(q=2^h\), and let
\[
 P(X)=\sum_{j=1}^{s}a_jX^{v_j}\in K[X_1,\ldots,X_b],
 \qquad v_j\in\mathbb Z_{\ge0}^{b}.
\]
The distinct exponent vectors are written in binary and the nonzero coefficients in an explicit polynomial basis of \(K\). Constant terms are allowed. Put \(D=\max(1,\max_j\sum_kv_{j,k})\). The zero polynomial is handled directly. For every integer \(\nu\ge1\), the algorithm computes the ordinary integer
\[
 S(P)=\sum_{x\in K^b}(-1)^{\operatorname{Tr}_{K/\mathbb F_2}P(x)}
 \pmod {2^\nu}
\]
using
\[
 \binom{hs+4\nu-1}{hs}\,
 \operatorname{poly}\!\left(h,s,b,\nu,\log(D+1)\right)             \tag{1}
\]
bit operations. The polynomial has an absolute exponent, independent of all input parameters. Given a valid field presentation the algorithm is deterministic. Constructing such a presentation when needed has expected polynomial cost in \(h\).

## Field setup and the splitting series

Take a monic irreducible degree-\(h\) polynomial over \(\mathbb F_2\) and its coefficientwise lift \(\widetilde g\) to \(\mathbb Z_2[T]\). Work in the unramified ring
\[
 R_\nu=(\mathbb Z/2^\nu\mathbb Z)[T]/(\widetilde g).
\]
Every residue \(a\in K\) has a unique Teichmüller lift \(\widehat a\) satisfying \(\widehat a^q=\widehat a\). Hensel lifting applies to \(Z^q-Z\), whose derivative is a unit modulo two. Computing \(q\)-th powers takes \(h\) squarings, so all coefficient lifts and arithmetic in \(R_\nu\) have polynomial bit cost. If the field is not supplied, sample monic binary degree-\(h\) polynomials and certify irreducibility by polynomial gcd and Frobenius tests. The success probability is \(\Omega(1/h)\); this uses no integer-factorization oracle.

In characteristic two, Dwork's splitting series is the formal series
\[
 \theta(z)=\exp(-2z+2z^2)=\sum_{r\ge0}\lambda_rz^r.
\]
Its coefficients satisfy \(v_2(\lambda_r)>r/4\) for \(r>0\), and \(\lambda_0=1\). For the Teichmüller lift \(\widehat a\) of any \(a\in K\),
\[
 \prod_{i=0}^{h-1}\theta(\widehat a^{\,2^i})
      =(-1)^{\operatorname{Tr}_{K/\mathbb F_2}(a)}.              \tag{2}
\]
These are the binary specialization of the coefficient estimate and additive-character construction in [Lauder–Wan, §4.1, equation (4), Definition 6 and Lemma 7](https://arxiv.org/pdf/math/0612147).

The notation \(\exp(-2z+2z^2)\) defines the coefficients formally. Evaluation in (2) means evaluation of the resulting convergent series \(\sum_r\lambda_rz^r\). One must not substitute a unit into the boundary exponential expression and telescope its arguments to zero. That exponential need not converge there; the coefficient series does. This distinction is explicit in [Lauder–Wan, Note 8](https://arxiv.org/pdf/math/0612147).

## Coefficients without lost precision

Let \(s_2(m)\) be the binary digit sum of \(m\), with \(s_2(0)=0\), and let \(u(m)=m!/2^{v_2(m!)}\), an odd integer. Formal multiplication of \(\exp(-2z)\) and \(\exp(2z^2)\) gives
\[
 \lambda_r=\sum_{j=0}^{\lfloor r/2\rfloor}
       \frac{(-2)^{\,r-2j}2^j}{(r-2j)!\,j!}
   =\sum_{j=0}^{\lfloor r/2\rfloor}
       \frac{(-1)^{r-2j}2^{s_2(r-2j)+s_2(j)}}
            {u(r-2j)u(j)}.                                  \tag{3}
\]
The second equality follows from \(v_2(m!)=m-s_2(m)\). Every denominator in the last expression is odd. Thus every summand is evaluated modulo \(2^\nu\) using only inverses of units, with no division by two and no precision loss. Precompute the odd factorial parts recursively and use (3) for \(0\le r<4\nu\). There are \(O(\nu^2)\) summands, each with polynomial bit cost. No exact exponential evaluation is part of the algorithm.

## Finite scalar expansion

Multiplicativity of the Teichmüller map and (2), followed by additivity of the field trace, give at every \(x\in K^b\), with Teichmüller lift \(X\),
\[
 (-1)^{\operatorname{Tr}P(x)}
   =\prod_{j=1}^{s}\prod_{i=0}^{h-1}
       \theta\!\left(\widehat a_j^{\,2^i}X^{\,2^iv_j}\right).
\]
Expand the \(L=hs\) factors by their coefficient series. A term indexed by nonnegative multiplicities \(\mathbf r=(r_{j,i})\) has coefficient and exponent vector
\[
 c_{\mathbf r}=\prod_{j,i}\lambda_{r_{j,i}}
                    \widehat a_j^{\,2^ir_{j,i}},\qquad
 E_{\mathbf r}=\sum_{j,i}r_{j,i}2^iv_j .
\]
If \(\sum_{j,i}r_{j,i}\ge4\nu\), its coefficient is zero modulo \(2^\nu\). Therefore only the weak compositions with total at most \(4\nu-1\) must be enumerated. Their number is exactly \(\binom{L+4\nu-1}{L}\). The valuation estimate also justifies the convergent product expansion before this finite reduction.

For one coordinate, summing a monomial over the \(q\) Teichmüller representatives of \(K\) gives
\[
 W_q(e)=
 \begin{cases}
 q,&e=0,\\
 q-1,&e>0\ \text{and}\ q-1\mid e,\\
 0,&\text{otherwise}.
 \end{cases}
\]
Indeed the nonzero representatives are the \((q-1)\)-st roots of unity; their power sum is \(q-1\) or zero. The representative zero adds one only when \(e=0\). This also covers \(q=2\). Consequently
\[
 S(P)\equiv
 \sum_{\substack{\mathbf r\ge0\\|\mathbf r|<4\nu}}
    c_{\mathbf r}\prod_{k=1}^{b}W_q(E_{\mathbf r,k})
       \pmod {2^\nu}.                                      \tag{4}
\]
This is the algorithm. It needs neither a generator nor a factorization of \(q-1\): the exponent tests are ordinary integer divisibility tests. Exponents have \(O(h+\log(D+1)+\log(\nu+1))\) bits. Computing a term, the \(b\) weights, and its contribution in \(R_\nu\) costs a polynomial in the parameters in (1). The resulting element belongs to the embedded \(\mathbb Z/2^\nu\mathbb Z\), because it equals the integer character sum. Equation (4), coefficient preparation, field lifting, and enumeration prove (1). Sparse exponents are never expanded into a dense polynomial.

## Exact divisor-sum recovery and the target condition

For the reviewed [packed multiplication phase](artin-schreier-packing-of-integer-multiplication.md), the exact identity is
\[
 S(P)=2^{g+r}\sigma(N),
\]
where \(g\) is the number of circuit constraints and \(r\) the number of unused padding bits. Set \(n=\lceil\log_2(N+1)\rceil\), \(k=2n\), and
\[
                         \nu=g+r+k.                         \tag{5}
\]
The least nonnegative residue furnished by (4) is divisible by \(2^{g+r}\). Its quotient is \(\sigma(N)\bmod2^k\), and this determines \(\sigma(N)\) exactly because \(0<\sigma(N)\le N(N+1)/2<2^{2n}\). Thus all divisions have their required guard digits. Merely knowing the character sum modulo \(2^k\) does not supply these normalized digits when \(g+r>0\). Computing the character sum directly also avoids the extra field-degree guard arising from division by \(q\) in the hypersurface version of the Dwork trace formula.

Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). A sufficient condition for this particular scalar algorithm to meet the all-input classical expected \(L_N[1/4,O(1)]\) cost is
\[
 \log\binom{hs+4\nu-1}{hs}
 +\log\!\bigl(h+s+b+\nu+\log(D+1)+2\bigr)=O(Q_N),              \tag{6}
\]
together with construction of the sparse phase within that budget. The second term explicitly charges the polynomial work in (1). For the current schoolbook phase, the [sparse-support bound under affine packing](affine-quadratic-conditioning-of-multiplication-phases.md) proves \(hs\ge n^2/3\); with the precision in (5), the literal enumeration has \(2^{\Omega(n^2)}\) tuples and misses the target for every packing. This does not exclude pruning zero coordinate weights or aggregating terms symbolically. Equation (1) is an upper bound for the displayed algorithm, not a lower bound for scalar traces or for other counting methods.

For comparison, the sparse cohomological algorithm of Sperber–Voight has precision-dependent support and Newton-volume costs, requires nondegeneracy and fixed dimension, and states its main algorithm for odd characteristic. Its characteristic-two discussion does not supply the corresponding complexity analysis. It therefore cannot be invoked as an unpriced binary scalar-trace routine here. [Sperber–Voight, Theorem A and §5](https://jvoight.github.io/articles/sparse-dwork-073025.pdf)
