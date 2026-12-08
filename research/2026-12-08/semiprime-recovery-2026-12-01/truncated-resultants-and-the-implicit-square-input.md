# Truncated resultants and the implicit square input

The [unit-resultant receiver](dyadic-resultant-receivers-for-the-cyclic-quotient.md) requires only a short dyadic residue. Two checked fast norm/resultant theorems still charge the expanded algebraic degree. They do not supply the required evaluator from the implicit quadratic-square description. This is a statement about those theorems and the following reductions, not a lower bound for other modular algorithms.

## The normalized family already contains the missing trace

Let \(S=\operatorname{Tr}R_u\), and let \(n_-\) be the even multiplicity of its negative eigenvalue. Multiplicativity of the resultant gives the entire identity
\[
 H(t)=\frac{\operatorname{Res}(X^N-1,P_1-tP_u)}{\operatorname{Res}(X^N-1,P_1)}
      =(1-t)^{N-n_-}(1+t)^{n_-}.
\]
Consequently \([t]H=-S\). Computing its expansion at zero already requires the informative trace at its first coefficient. At \(t=2\), \(-H(2)=9^{n_-/2}\), and the receiver reads the exponent at \(O(\log N)\) precision. The identity does not make either the coefficient or that modular evaluation available.

The logarithmic expansion gives the same dependency:
\[
 \log\det(1-tR_u)=-\sum_{j\ge1}\frac{t^j}{j}\operatorname{Tr}(R_u^j).
\]
Here even powers have trace \(N\) and odd powers have trace \(S\). Substitution \(t=2\) converges 2-adically; the extended odd-unit logarithm kills the sign of \(H(2)\). It yields \((n_-/2)\log 9\), with \(v_2(\log9)=3\). Thus logarithm-and-division and the bitwise power-of-nine decoder read the same information once the unit resultant has been supplied. No trace evaluation is priced by this expansion.

## What the checked fast algorithms charge

Moroz and Schost, Theorem 1, compute a resultant truncated at order \(k\) in a formal variable, for two bivariate polynomials of degree at most \(d\), in \(\widetilde O(kd)\) operations in their coefficient field. The field must have characteristic zero or at least \(k\). In the displayed cyclic family the degree parameter is at least \(N\). Moreover, a formal-variable truncation over a field is not directly a computation over the mixed-characteristic ring \(\mathbb Z/2^K\). Neither identifying the formal variable with two nor retaining only a few output digits removes the theorem's degree parameter. [Primary theorem, printed page 7](https://cs.uwaterloo.ca/~eschost/publications/resultant_series_final.pdf#page=7)

Bernstein's fast norm method concerns integral elements of smooth-degree Abelian number fields. In its stated typical scenario, field degree \(n\) leads to \(n(\log n)^{3+o(1)}\) bit work, using suitable field towers and compatible bases. The full cyclic algebra here is not one of those fields: its rational cyclotomic decomposition is indexed by the divisors of \(N\), and its total dimension is \(N\). Applying a field norm algorithm after supplying that decomposition would still need its degree and basis costs charged. The cited result does not give a norm algorithm polynomial or quarter-exponential in the bit length of this implicit cyclic input. [Primary abstract and setup](https://antsmath.org/ANTSXV/papers/ANTS-XV_bernstein.pdf#page=1)

Reduction modulo two is also insufficient: both \(P_1\) and \(P_1-2P_u\) are one there, so both determinants are one. Higher exact dyadic precision is the information sought. The unresolved source is a uniform evaluator of those residues from \((N,u,K)\), without expanding all \(N\) cyclic coordinates or receiving the divisor decomposition.
