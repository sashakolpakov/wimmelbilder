# A computable coefficient height from simultaneous norm bounds

Supply pairwise distinct monic irreducible polynomials \(f_1,\ldots,f_k\in\mathbb Z[X]\) with degrees \(d_i\ge r\ge2\). Supply positive rational bounds \(A_i\). Consider all real coefficient polynomials \(P\) of degree less than \(r\) with
\[
                  |\operatorname{Res}(f_i,P)|\le A_i
                  \qquad(1\le i\le k).                          \tag{1}
\]
Use the product over the roots of the monic \(f_i\) as the definition of the resultant in (1), including the zero polynomial. Define \(b_i=1\) if \(f_i\) has a real root, and \(b_i=2\) if it has none. Then the full real coefficient set in (1) is bounded exactly when
\[
                              \sum_i b_i\ge r.                  \tag{2}
\]
When (2) holds, a finite height bound can be computed with polynomial bit length from dense binary inputs. Combined with the prior small-norm listing, it permits complete deterministic enumeration over all integer coefficient vectors under the quarter-scale hypotheses below, without a supplied coefficient box.

## Exact condition for a real height bound

Let \(D=\sum_i d_i\), \(J=D(D-1)/2\), and choose the common integer root-radius bound \(R=2+\max_i\|f_i\|_\infty\). The product \(F=\prod_i f_i\) is monic and squarefree. For every pair of distinct roots of \(F\), their distance is at least
\[
                            \delta=(2R)^{-(J-1)}.
\]
Indeed the absolute product over all unordered root pairs is the square root of the absolute nonzero integer discriminant. It is at least one. All but any selected pair are at most \(2R\) apart, proving the inequality. In characteristic zero the presence or absence of real roots is decided in polynomial bit time from dense integer coefficients. [Sagraloff–Mehlhorn, certified real root isolation](https://arxiv.org/abs/1308.4088)

For every \(i\), (1) gives a root \(\theta_i\) with \(|P(\theta_i)|\le A_i^{1/d_i}\), by taking the product of all \(d_i\) magnitudes. If \(f_i\) has no real roots, \(\theta_i,\bar\theta_i\) are distinct. Real coefficients of \(P\) make the magnitudes of its evaluations at these conjugates equal. Thus there are at least \(b_i\) available small evaluations from that polynomial. The root sets of the \(f_i\) are disjoint. When (2) holds, take any \(r\) of the selected roots. Lagrange interpolation at them expresses \(P\) as the sum of \(r\) terms. The coefficient \(\ell^1\) norm of each numerator polynomial is at most \((1+R)^{r-1}\), and the absolute value of each denominator product is at least \(\delta^{r-1}\). With \(M=\max(1,\max_i\lceil A_i\rceil)\), every corresponding value is at most \(M\). It follows that every coefficient has absolute value at most the explicitly computable integer
\[
          H=r M(1+R)^{r-1}(2R)^{(J-1)(r-1)}.                     \tag{3}
\]
No numerical root choices or algebraic embedding computations are needed to compute (3). Its bit length is \(O(1+\log r+\log M+rD^2\log(2R))\), polynomial in the dense input length.

Conversely, if \(s=\sum_i b_i<r\), choose one real root for each polynomial having one, and one nonreal conjugate pair for each remaining polynomial. Let \(W\) be the monic real polynomial with these \(s\) distinct roots, and put \(L=\max_i d_i\). For \(T\) tending to infinity take \(P_T=T W+T^{-L}\). Its leading coefficient is \(T\), since \(k\ge1\) and \(s\ge1\). At each selected root the evaluation equals \(T^{-L}\). At each other root it is nonzero for all sufficiently large \(T\) and has size \(O(T)\), since \(W\) has no other roots. Therefore each resultant is eventually nonzero and has magnitude \(O(T^{d_i-b_i(L+1)})=O(T^{-1})\). It satisfies any fixed positive budgets eventually. This is a real unbounded family even if zero norms are excluded. It also gives arbitrarily large rational coefficient vectors by continuity and the strict eventual inequalities. The construction asserts no unboundedness for integer vectors.

## Complete integer listing without an input height cap

Suppose (2) holds and the full supplied input length is polynomial in \(n=\log N\). Set \(Q_N=n^{1/4}(\log n)^{3/4}\). Suppose there is one form \(f_*\) among the supplied forms with degree \(d_*\ge2r\) and \(\log\max(1,A_*)=O(\sqrt{n\log n})\). For fixed \(r\), assume \(d_*\gg n^{1/4}\). For \(r=O(n^\gamma)\), fixed \(0<\gamma<1/12\), assume \(d_*\gg n^{\gamma+1/4}\).

First compute (3). Apply the [exact bounded-box norm listing](exact-norm-listing-in-coefficient-boxes-2026-12-05.md) in that box with both inputs equal to \(f_*\) and both budgets equal to \(A_*\). The listing argument only uses the roots and separate norm bounds of the supplied forms, so duplicated input is allowed. It lists all nonzero integral coefficient vectors with \(|\operatorname{Res}(f_*,P)|\le A_*\), and the intermediate candidate population is bounded by the number with \(|\operatorname{Res}(f_*,P)|\le16^{d_*}A_*\). Test every original resultant exactly on the listed vectors. Every nonzero integer solution of (1) is in the computed box and satisfies the chosen inequality. A supplied integral affine lattice constraint can be passed to the original listing unchanged. Add the zero vector directly if it belongs to the specified lattice, or always when no lattice is imposed.

The power span for \(f_*\) is a nondegenerate norm form by the [degree and subfield argument](higher-degree-norm-pencils-and-small-value-count-2026-12-05.md#an-explicit-count-without-a-coefficient-cutoff). Evertse’s single-form upper count with threshold \(\max(1,16^{d_*}A_*)\) has logarithm at most a constant times
\[
 r^3\log(2d_*)+
 r^2\log\!\bigl(2+d_*+\log\max(1,A_*)\bigr)
 +(r+\log r)\frac{d_*+\log\max(1,A_*)}{d_*}.
\]
This counts the enlarged candidate set regardless of height. All three terms are \(o(Q_N)\) under the stated hypotheses. The written augmented input still has polynomial size in \(n\), by (3). Its listing overhead has logarithm \(O(r\log n)=o(Q_N)\), and testing all other resultants adds only a polynomial factor. The full deterministic cost, including all rejected candidates, is therefore \(\exp(o(Q_N))\). [Evertse, Theorem 1](https://publi.math.unideb.hu/paper/592/download/10_5486_PMD_2000_2325.pdf)

## Examples of supplying forms and actual small values on odd inputs

For every odd integer \(N\ge3\), take a positive integer \(h\) and a positive even degree \(d_0\). Let \(m\) be the least positive even integer with \(m^{d_0}\ge2hN\). Let \(w\) be the unique odd integer in \([0,2N)\) with
\[
                           2w\equiv-m^{d_0}\pmod N.
\]
For \(0\le j<h\) write \(w+2jN=Q_j(m^2)\) by its ordinary base-\(m^2\) expansion, with digit coefficients in \([0,m^2-1]\). The strict upper bound \(w+2jN<2hN\le m^{d_0}\) gives \(\deg Q_j<d_0/2\). Its constant digit is odd because \(m\) is even and \(w+2jN\) is odd. Define
\[
                           f_j(X)=X^{d_0}+2Q_j(X^2).
\]
The forms are monic, pairwise distinct by uniqueness of radix expansions, and strictly positive on the real line. Eisenstein at two proves irreducibility, since the constant term is twice an odd integer and the remaining nonleading coefficients are even. They have the same root \(m\) modulo \(N\), since \(f_j(m)=m^{d_0}+2w+4jN\). This is a statement about the supplied polynomials and their residue evaluation.

The family is produced by exact integer operations in time polynomial in \(h,d_0,\log N\). In particular find \(m\) by binary search over positive even integers using powered comparisons, then compute \(w\) by inverting two modulo odd \(N\) and choosing parity. The minimality of \(m\) gives \(m\le(2hN)^{1/d_0}+2\), so the written coefficients and every intermediate power have polynomial bit length in these inputs.

For an integer \(a\) one has the explicit bound
\[
       0<f_j(a)\le (1+d_0 m^2)\max(1,|a|)^{d_0},\qquad
       |\operatorname{Res}(f_j,X-a)|=f_j(a).
\]
Let \(r\) have the fixed or growing range above, take \(h=\lceil r/2\rceil\), and choose an even \(d_0\asymp\sqrt{n/\log n}\), possible by integer bit-length computations. These choices give \(d_0\ge2r\) for all sufficiently large \(N\). The family satisfies (2) and the degree conditions. Use the common budget \((1+d_0m^2)L_0^{d_0}\) for any integer \(1\le L_0\le n^C\) with a fixed \(C>0\). Its logarithm is \(O(n/d_0+d_0\log n)=O(\sqrt{n\log n})\). Thus the height-free enumeration applies, and \(P=X-a\) for \(|a|\le L_0\) gives actual nonconstant members of its list on every such odd input.

The families, the height bound, and the enumeration concern absolute norm sizes. The proof supplies no lower bound for smooth values or useful square relations within the complete list, and no joint matching and saved-root probability. The all-input \(L_N[1/4]\) objective remains open.
