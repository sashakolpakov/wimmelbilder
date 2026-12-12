# A factor threshold in the constant mode of a shifted tensor power

Alexander Kolpakov — Thanksgiving 2026

For an odd semiprime \(n=pq\), \(p<q\), one coefficient of a cyclic resolvent distinguishes the two residue characteristics. Its order is specified from \(n\). The same coefficient, tested only for being a unit at several orders, gives a deterministic factorization reduction for arbitrary odd composites. The construction answers which mode one could test. Its known evaluation cost at the separating order still exceeds \(L_n[1/4,O(1)]\).

## The cyclic character lattice and its shells

Write \(S^n=1\). Choose unit strides \(a_i\bmod n\) and positive multiplicities \(e_i\) with odd total \(E=\sum_i e_i\). A stride with a proper gcd can be handled immediately. In the rational group algebra set
\[
 A(S)=\prod_i(1-S^{a_i})^{e_i},\qquad K=\frac{n}{n-A(S)},\qquad T_j=n[S^j]K .
\]
In the group algebra, multiplication adds the exponents of the selected shifts. Equivalently, take the tensor product of the two-term signed measures supported at \(0,a_i\), repeat as specified by the \(e_i\), and push forward by addition in \(\mathbb Z/n\). This gives exactly \(A\). A single stride \(a_1=1\) suffices for all the factorization reductions. The orders and strides have binary encodings.

The characters are indexed by the cyclic frequency lattice \(\mathbb Z/n\), with \(k\) of order \(n/\gcd(k,n)\). At a prime \(r\mid n\), the relevant nested subgroups are the characters of order dividing \(r^j\). In frequency coordinates these are the images of the lattices \((n/r^j)\mathbb Z\). The shell of exact order \(r^j\) has \(\varphi(r^j)\) characters. This example uses cyclic shifts throughout and needs no algebraic curve.

**Threshold theorem.** The inverse defining \(K\) exists over \(\mathbb Q\). Every \(T_j\) has reduced denominator coprime to \(n\). At \(r^v\Vert n\) it satisfies
\[
 T_j\bmod r =
 \begin{cases}
 1,& E<v(r-1),\\
 0,& E>v(r-1).
 \end{cases}                                                    \tag{1}
\]
It follows that \(nK\) lies on the line spanned by \(1+S+\cdots+S^{n-1}\) modulo every prime dividing \(n\). Thus every coefficient carries the same threshold bit at that prime.

To see this, write the finite Fourier inverse \(T_j=\sum_{\zeta^n=1}\zeta^{-j}n/(n-A(\zeta))\). Embed the roots of unity in an algebraic closure of \(\mathbb Q_r\) and normalize \(v_r(r)=1\). At a primitive \(r^t\)-th root, \(v_r(1-\zeta^{a_i})=1/\varphi(r^t)\) for every unit stride. Indeed the primitive conjugates of \(1-\zeta\) have the same valuation and their product is \(\Phi_{r^t}(1)=r\). A root whose order has a nontrivial prime-to-\(r\) part reduces to a nonidentity root of that prime-to-\(r\) order, also after a unit stride. Its factors \(1-\zeta^{a_i}\) are units. At the identity \(A(1)=0\). [Cyclotomic uniformizers and tame roots of unity](https://web.math.ucsb.edu/~agboola/teaching/2021/fall/225A/ft.pdf#page=150)

Consequently \(v_r(A(\zeta))\) is infinite at the identity, \(E/\varphi(r^t)\) on a pure shell, and zero elsewhere. No finite value equals \(v\), since \(E\) is odd and \(v\varphi(r^t)\) is even. This proves invertibility and integrality of each Fourier summand at \(r\). Exactly the identity and the shells with \(E>v\varphi(r^t)\) contribute one in the residue field. On these shells \(\zeta^{-j}\) also reduces to one. They form a subgroup of size \(r^J\) for some \(0\le J\le v\). If the first shell is excluded this size is one. As soon as the first shell enters, the size is zero modulo \(r\). This proves (1). Fourier inversion gives a rational number, so the local integrality proves the denominator assertion. It also explains why testing a single output coordinate suffices despite the possible number of contributing input characters.

## Separation at a public tensor order

For \(n=pq\), \(p<q\) odd primes, choose the largest odd \(E\le\sqrt n\). Then \(p-1<E<q-1\). Equation (1) gives
\[
                 \gcd(n,T_0\bmod n)=p .                            \tag{2}
\]
In this squarefree case \(T_0\) is precisely the CRT idempotent which is zero modulo \(p\) and one modulo \(q\). For \(n=35\) the order is 5 and the residue is 15. For \(n=899\) the order is 29 and the residue is 435. Their gcds are 5 and 29. No local character or prime-dependent address enters the construction.

For arbitrary odd composite \(n\), let \(t_*=\min_{r^v\Vert n}v(r-1)\). Just the unit bit of \(T_0\) suffices. It changes from unit to nonunit at the first odd \(E>t_*\). Since \(t_*\le n-1\), doubling and bisection determine \(t_*\) with \(O(\log n)\) queries of \(O(\log n)\) input bits. For each \(1\le v\le\log_2 n\) dividing \(t_*\), test \(1+t_*/v\) for being a proper divisor of \(n\). A minimizing prime is among these candidates. Ties cause no difficulty. For \(189=3^3\cdot7\) and \(1625=5^3\cdot13\) the two primes have identical thresholds, 6 and 12 respectively. In each case the first nonunit order still recovers the common threshold. The proof gives a split even when a query returns only one bit and its gcd is unavailable.

After perfect powers are handled separately, the minimum threshold is at most \(\sqrt n\). With \(p\) the least prime and \(p^v\Vert n\), another prime divisor gives \(n\ge p^{v+1}\). The inequality \(v(p-1)\le p^{(v+1)/2}\) holds at \(v=1,2\) for \(p\ge3\), and increasing \(v\ge2\) multiplies the left side by at most \(3/2\) and the right side by at least \(\sqrt3\). Thus the adaptive search only needs orders \(O(\sqrt n)\). Recurse after verifying a split. A uniform \(L_n[1/4,O(1)]\) evaluator for the unit bit at binary orders in this range would give the same factoring bound. Polynomial factors in \(\log n\) cover the queries and the recursion.

## What can be evaluated

For squarefree \(n\) and odd \(E\), set \(g=\gcd(E!,n)\). It contains exactly the prime factors where (1) gives zero. Solving \(T_0=0\bmod g\), \(T_0=1\bmod (n/g)\) gives its exact residue even when the prime factors inside \(g\) are unknown. One can form a block polynomial \(\prod_{i=1}^w(X+i)\) for \(w=\lceil\sqrt E\rceil\), evaluate it at the successive multiples of \(w\) for complete blocks, then multiply the remaining factors. Polynomial product trees and monic remainder trees over \(\mathbb Z/n\) give \(\widetilde O(\sqrt E)\) ring operations. At the semiprime separating order this costs \(n^{1/4}\operatorname{polylog} n\), a numerical power of \(n\). This computation relates the scalar to the familiar interval divisor search and gives an explicit benchmark for a proposed faster contraction. [Bostan, Gaudry and Schost, fast factorial computation](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf#page=4)

There is a second exact formula for the single stride. In \(\mathbb Q[Z]/(Z^E-n)\), reduce the following rational expression to its polynomial representative:
\[
      T_0=n[Z^0]\frac{Z(1-Z)^{n-1}}{1-(1-Z)^n}.                    \tag{3}
\]
Indeed \(n/(n-y^E)=E^{-1}\sum_{\alpha^E=n}\alpha/(\alpha-y)\). Substitute \(y=1-S\) and use \([S^0](u-S)^{-1}=u^{n-1}/(u^n-1)\). The average of a reduced polynomial over all \(\alpha\) selects its constant coefficient. Binary powers and one polynomial extended gcd give a direct finite implementation. Its dimension is numerical \(E\) and exact rational coefficients can grow. A short circuit writing down \(A\) alone gives no comparable cost bound for (3).

One can also compute numerical-small-order traces with several independently large unit strides at fine native precision. Fix the number of distinct strides. Suppose every \(r\mid n\) exceeds \(E+1\), a promise that can be checked by trial divisions to \(E+1\). For \(b\ge1\), expand at each nonidentity root
\[
 T_j=1-\sum_{k\ge1}n^k\sum_{\zeta\ne1,\,\zeta^n=1}\zeta^{-j}A(\zeta)^{-k}
 \quad\text{in each native completion.}
\]
Each summand at level \(k\) has valuation at least \(k(v-E/(r-1))\ge kv/(E+1)\). Keeping \(k\le b(E+1)\) suffices modulo \(n^b\). This truncation only concerns native precision.

For the inner rational sums, the inverse Fourier coefficient of \((1-\zeta)^{-s}\), defined to be zero at \(\zeta=1\), is an explicit polynomial \(P_s(t)\) on the representatives \(0\le t<n\). For \(s=1\) it is \((n-1-2t)/(2n)\). For \(s\ge2\), solve \(P_s(t)-P_s(t-1)=P_{s-1}(t)\) periodically with \(\sum_tP_s(t)=0\). Ordinary power sums give a degree-\(s\) polynomial and the mean fixes its constant. A unit stride permutes the argument. Consequently the inner sum equals
\[
 n\sum_{\substack{0\le t_i<n\\\sum_i a_it_i=j\bmod n}}
                    \prod_i P_{k e_i}(t_i).
\]
This is an ordinary polynomial moment of a fixed-dimensional lattice box with one linear congruence. Introduce one quotient coordinate and sum using a fixed-dimensional lattice generating function. Polynomial marks can be applied by Euler differentiation, or by substituting \(z_i=\exp(u_i)\) and taking truncated moments with a generic regularizing direction for cone denominators. The dimension is fixed, so the number of monomials and the required expansion degrees are polynomial in \(kE\). The recurrence for \(P_s\) uses division by \(n\) and power sums to degree \(s+1\) at each stage. A common denominator can be taken to divide \((n(s+2)!)^{O(s)}\), with polynomial bit length, and the polynomial sizes of the weighted sums follow from the same bounds and the size of the box. Compute these sums over the rationals, multiply by \(n^k\) and reduce after cancellation. Thus the bit cost for fixed stride count is polynomial in \(E,b,\log n\) and the binary description of the strides. The small-order promise excludes the separating regime in (2). [Barvinok and Woods, short rational generating functions](https://arxiv.org/abs/math/0211146)

## Exact controls

The companion program compares constant coefficients computed over \(\mathbb Q[S]/(S^n-1)\) against (3) at 270 single-stride settings. It checks another 135 mixed-stride settings directly in the cyclic algebra, including prime-power and mixed-composite inputs. At seven semiprimes it reduces the rational answer modulo \(n\) and verifies (2). At seven composite inputs it uses exact evaluations for a unit-bit search, including both tied-threshold cases above. The controls use factorization only to verify the resulting local residues and expected thresholds. These tests cover finite instances of the coefficient formulas. The unresolved algorithmic step is to evaluate the unit bit at the separating order with the quarter-exponent bit budget.
