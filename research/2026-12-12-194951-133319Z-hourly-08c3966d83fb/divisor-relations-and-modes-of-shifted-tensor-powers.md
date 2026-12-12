# Divisor relations and modes of shifted tensor powers

Alexander Kolpakov — Thanksgiving 2026

A tensor power can put a great many terms into a few modes. Which of those modes could reveal a factor of an odd semiprime \(n=pq\)? We give two explicit lattices for that question. One predicts exactly which quadratic characters survive multiplication on a curve. The other records group relations whose asymmetric occurrence is verifiable from \(n\). A collision formula specifies how much mass a set of modes would have to certify for the desired running time. Throughout this discussion \(p\) and \(q\) are distinct. The proposed test has no demonstrated all-input success bound.

## Divisors of functions and shifted copies

Let \(C/\mathbb F_p\) be a smooth projective geometrically integral curve, \(K=\mathbb F_p(C)\), and \(f_1,\ldots,f_r\) nonzero rational functions. For an exponent vector \(m\in\mathbb Z^r\) write \(f^m=\prod_i f_i^{m_i}\). Consider copies evaluated at the **same** point of the curve, away from zeros and poles. Their tensor sign is the quadratic character of \(f^m\). Its geometric square relations form the lattice
\[
 \Lambda_p^{\rm geom}=\{m:f^m=cg^2,\ c\in\mathbb F_p^\times,\ g\in K^\times\}.
\]
On this lattice the tensor sign is constant and equals the character of \(c\). Requiring \(c\) to be square gives the arithmetic square relations. One computes the geometric criterion in the function field as follows. Every valuation of \(f^m\) must be even. Write \(D_m=\operatorname{div}(f^m)/2\). Its degree is zero and \(2[D_m]=0\) in the divisor class group. The remaining condition is that \(D_m\) be principal over the base field. Indeed a function \(g\) with that divisor makes \(f^m/g^2\) constant. This describes the lattice mathematically at a specified prime.

On the line, the functions \(X-a_i\) with distinct roots give \(\Lambda_p^{\rm geom}=2\mathbb Z^r\). Each finite root records its own exponent. Distinct integer shifts that coalesce at just one prime already give a factor by taking their difference and a gcd. For a word with a nonempty odd support of size \(s\), its mean over uniform \(X\) has absolute value at most \((s-1)/\sqrt p\) with a fair sign at each zero, reused at each occurrence. This follows by stripping even multiplicities and applying the squarefree quadratic-character estimate. Independent input points give a product of individual expectations. The common-point arrangement is what allows the divisor cancellations. [Weil character-sum bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)

A genus-one example gives exact collapse of the translated modes. Take a smooth full two-torsion curve
\[
 E:\quad y^2=\prod_{i=1}^3(x-e_i),\qquad T_i=(e_i,0).
\]
Each \(x-e_i\) has divisor \(2[T_i]-2[O]\). All its valuations are even, and \([T_i]-[O]\) represents a nonzero point in \(\operatorname{Pic}^0(E)[2]\). Multiplying the three functions gives \(y^2\). Thus their geometric relation lattice consists of triples of exponents all congruent modulo two. The three half-divisor classes span a group of order four.

Write \(\epsilon_i(P)\) for the quadratic sign of \(x(P)-e_i\), with the usual two-descent values at exceptional points. At \(O\) the value is \(+1\), and at \(T_i\) it is the character of \(\prod_{j\ne i}(e_i-e_j)\). Each \(\epsilon_i\) is a group character. For a chord or tangent, evaluating its intersection cubic at \(e_i\) makes the product of the three abscissa differences a square. The descent extensions give the same law at all points. For any fixed \(i\) and translations \(A_j\) this gives
\[
  \prod_{j=1}^{k}\epsilon_i(P+A_j)
   =\epsilon_i(P)^k\prod_j\epsilon_i(A_j).
\]
Every translated column is proportional to the same column. For even \(k\) the whole product occupies the constant mode, and for odd \(k\) it occupies the original character. More generally the three choices of \(i\) give at most four characters, including the constant one. The identity holds for every point. It is a direct application of the two-descent calculation already used in the archive. The arithmetic constants on its right depend on the residue prime. [Bekker and Zarhin, rational halving criterion](https://arxiv.org/abs/1702.02255), [earlier elliptic-orbit calculation](https://github.com/sashakolpakov/wimmelbilder/blob/2ae922c117ef72f81aecaafe8d608f82ce4744ca/research/2026-12-09-193004-566300Z-hourly-df4a8118fb0d/exact-elliptic-orbits-of-a-three-square-class-witness.md)

## A lattice whose relations can be tested from the composite

Take a curve \(E\) given over \(\mathbb Z/n\) with unit discriminant, and public points \(A_1,\ldots,A_r\). For each residue prime define the integral relation lattice
\[
 \mathcal R_p=\left\{m\in\mathbb Z^r:
       \sum_i m_i([A_i]-[O])\text{ is principal on }E_{\mathbb F_p}\right\}.
\]
Here the divisor is assigned to the vector of **points**. The identification \(E\simeq\operatorname{Pic}^0(E)\) makes membership equivalent to \(\sum_i [m_i] A_i=O\) modulo \(p\). One binary-encoded integer vector in the symmetric difference of \(\mathcal R_p,\mathcal R_q\) is sufficient. Compute its elliptic sum over the composite using scalar multiplication and gcd-checked chart operations. A differing zero or denominator test supplies a proper factor. If common charts reach the final point, its infinity test must differ. The bit cost is polynomial in the curve and vector descriptions. [Silverman, The Arithmetic of Elliptic Curves, Chapter III](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf)

Full two-descent gives four possible complete sign patterns, with common kernel \(2E(\mathbb F_p)\). Under a uniform draw from that kernel, the chance of the identity is exactly \(1/|2E(\mathbb F_p)|=4/|E(\mathbb F_p)|\). Knowing these quadratic signs alone therefore leaves a substantial group on a large prime.

There is an exact success statistic for a proposed distribution over succinct vectors. Draw two independent vectors \(M,M'\) with that law. Write \(\mu_p,\mu_q,\mu_{pq}\) for the distributions of the corresponding single group sum modulo \(p\), modulo \(q\), and jointly. Put \(c_j=\sum_z\mu_j(z)^2\). Then
\[
 \Pr(M-M'\in\mathcal R_p\mathbin{\triangle}\mathcal R_q)
 =c_p+c_q-2c_{pq}.
\]
The three terms count a collision at one prime, at the other, and at both. This formula allows any correlation between the prime components of a single draw. For \(G=E(\mathbb F_p)\) and \(\widehat\mu(\chi)=\sum_x\mu(x)\overline{\chi(x)}\), Parseval gives \(c_p=|G|^{-1}\sum_\chi|\widehat\mu_p(\chi)|^2\). Each term is at most \(1/|G|\) after normalization. A few **families** of characters could still account for a large collision rate if each has large multiplicity and its whole contribution can be evaluated or bounded. For example the uniform law on a subgroup \(H\) has coefficient one on its annihilator and zero elsewhere, giving \(c_p=1/|H|\) from a single character family. A simultaneous collision at both primes cancels out of the success statistic.

There is a useful bound for this specific choice of shell. Start with Haar-uniform points on the full product of the two local curve groups. Allow any common nonnegative weight of positive mean that depends on arbitrarily many translated signs of the three two-descent characters at either prime, even if the weight couples the two sites. The weighted law is constant on each product of doubling cosets. Its marginal at a prime \(r\) is a mixture of uniform laws on cosets of \(2E(\mathbb F_r)\), so \(c_r\le 1/|2E(\mathbb F_r)|=4/|E(\mathbb F_r)|\). Consequently the collision test succeeds with probability at most \(4/|E(\mathbb F_p)|+4/|E(\mathbb F_q)|\), regardless of the tensor degree or the cost of normalizing the weight. This bound uses the uniform starting law and this specific set of observables. A sampler concentrated inside a doubling coset, or additional observables varying inside it, needs its own analysis.

Set \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\). An actual sampler of these public vectors of expected cost \(\exp(O(Q_n))\), with vector bit length within that budget and the displayed success statistic at least \(\exp(-O(Q_n))\) on every relevant input, gives a verified split in the target running time. The algorithm only evaluates the two sampled sums and takes gcds. Bounds on shell multiplicity, phase and the joint collision term are needed when proposing such a sampler from a tensor concentration argument.

## A factor-sensitive mode with known multiplicities

For a separate diagnostic, take a public unit \(a\) with Jacobi symbol \((a/n)=-1\). A random unit suffices with probability \(1/2\). In the quadratic algebra \(B_r=\mathbb F_r[z]/(z^2-a)\), the **local** Frobenius fixes 1 and sends \(z\) to \(\chi_r(a)z\). Thus it has two fixed dimensions at one prime and one at the other. On the curve \(y^2=x(x^2-a)\) the same distinction appears as the two extra rational two-torsion points when \(a\) is square.

In \(B_r^{\otimes k}\), basis words with \(j\) copies of \(z\) have multiplicity \(\binom{k}{j}\) and simultaneous Frobenius eigenvalue \(\chi_r(a)^j\). The distribution of \(j\) for a uniformly chosen word is binomial with mean \(k/2\) and variance \(k/4\). Every even shell is fixed at both primes. Every odd shell is fixed at exactly one. This is a model in which one odd representative suffices for the local distinction at any degree. To turn it into a factor test one needs the action of the two native Frobenii in one publicly computable object. A public matrix over \(\mathbb Z/n\) with these different fixed-space dimensions would suffice: eliminate on its difference from the identity, checking pivots for a gcd. Differing field ranks force a proper pivot divisor. Constructing the tensor algebra itself only uses \(a\) and \(n\), and specifies its multiplication table.

For \(n=77,a=2\) the native sign is \(+1\) at 7 and \(-1\) at 11. Its CRT representative is 43, giving \(\gcd(43-1,77)=7\). Raising \(z\) to the public power 77 gives \(25z\), since \(2^{38}=25\bmod77\), and \(\gcd(25-1,77)=1\). Thus replacing a native Frobenius by public composite powering already changes this smallest odd-shell test. The collision formula above leaves room for a different contraction realized directly over \(\mathbb Z/n\); its all-input construction remains open.
