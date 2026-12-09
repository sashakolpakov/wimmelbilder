# Counting saturated orthogonal pairs in five coordinates

Let \(F_5(n)\) count the ordered pairs of columns \(X=(x,y)\in\mathbb Z^{5\times2}\) with \(X^tX=nI_2\) that span a saturated sublattice. For every positive odd \(n\),
\[
     F_5(n)=80\,c_2(n)\,J_2(n),\qquad
     J_2(n)=n^2\prod_{p\mid n}(1-p^{-2}),\qquad
     c_2(n)=\begin{cases}1&n\equiv1\pmod4,\\3&n\equiv3\pmod4.\end{cases}
\]
The count gives an exact probability for obtaining a four-coordinate frame from the [uniform five-coordinate sampler](uniform-primitive-orthogonal-pairs-in-five-coordinates.md).

## The primitive representation formula

The positive unimodular lattice \(I_5\) has one integral class in its genus. Siegel's theorem for primitive representations therefore computes the actual ordered count. In comparing two binary target Grams \(T\) with fixed ambient \(I_5\), the factors are a common constant, the determinant factor \((\det T)^{(5-2-1)/2}\), and the ordinary normalized primitive congruence densities at finite primes. With Schulze-Pillot’s Tamagawa normalization, the target determinant enters the finite densities, giving this same factor once. At 2 the comparison below uses an integral equivalence of the targets. This avoids changing the dyadic density convention. An integral primitive starting representation exists for every odd \(n\) by the five-coordinate construction. [Schulze-Pillot, *Lecture Notes on Quadratic Forms*, Proposition 8.40 and Theorem 8.42(b)](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf#page=125)

For odd \(p\), primitivity at \(p\) means that \(X\bmod p\) has rank two. Its Gram derivative \(Y\mapsto X^tY+Y^tX\) is onto the three-dimensional space of symmetric matrices, since \(X^t\) maps onto two coordinates and 2 is a unit. Every accepted solution modulo \(p\) has exactly \(p^7\) lifts to a specified next digit of the target Gram. Thus its normalized density is its count modulo \(p\) divided by \(p^7\).

If \(p\nmid n\), the norm-\(n\) first column has \(p^4+\chi(n)p^2\) choices for the quadratic character \(\chi\). Its orthogonal complement is regular of rank four and determinant squareclass \(1/n\); the second norm-\(n\) count is \(p^3-\chi(n)p\). The Gram forces independence, and the product is \(p^7-p^3\). If \(p\mid n\), the nonzero isotropic first column has \(p^4-1\) choices. Its orthogonal hyperplane modulo its own line is regular of rank three, with \(p^2-1\) nonzero isotropic vectors. Each has \(p\) lifts in the hyperplane. The count is \((p^4-1)p(p^2-1)\). These are the usual finite-field quadric counts, and the ratio of the latter density to the former is \(1-p^{-2}\), independent of the valuation of \(n\). [Finite-field counts and lifting](regular-modular-norm-shells-without-factoring.md)

At 2 any unit \(t\equiv1\pmod4\) is a sum of two squares in \(\mathbb Z_2\). If \(t\equiv1\pmod8\), take one summand zero; otherwise take one summand \(2^2\). The difference is \(1\bmod8\), hence a square. Gaussian multiplication by the resulting unit identifies a binary plane with its scaling by \(t\). It follows that the dyadic factor for \(nI_2\) equals the factor for \(I_2\) when \(n\equiv1\pmod4\), and equals the factor for \(3I_2\) when \(n\equiv3\pmod4\), using \(t=n/3\) in the latter case.

The determinant factor is \(n^2\). Hence \(F_5(n)/J_2(n)\) is constant in each of the two odd residue classes modulo four. For \(n=1\) there are ten signed first axes and eight orthogonal signed second axes. For \(n=3\) the first column has three coordinates equal to \(\pm1\), giving \(\binom53 2^3=80\) choices. The second must have exactly two of its nonzero positions in common with the first. Choose the overlap, the remaining position, two opposite relative signs on the overlap, and a sign on the remaining position, giving \(3\cdot2\cdot2\cdot2=24\). Each column has a position absent from the other, yielding a minor of absolute value one. Thus \(F_5(3)=1920\). As \(J_2(1)=1\) and \(J_2(3)=8\), the two constants are 80 and 240.

## Exact probability of a common zero coordinate

For \(n>1\), each given common-zero row of \(X\) leaves exactly \(F_4(n)\) frames on the other four coordinates, with saturation unchanged. Two common-zero rows would place two independent isotropic vectors from a saturated pair in a regular ternary space over \(\mathbb F_p\) for \(p\mid n\), where any totally isotropic subspace has dimension at most one. Hence the five events are disjoint. With \(\chi_{-1}(p)=\left(\frac{-1}{p}\right)\) the exact union probability is
\[
 \frac{5F_4(n)}{F_5(n)}
   =\frac{3\,2^{\omega(n)}}{c_2(n)n}
      \prod_{p\mid n}\left(1+\frac{\chi_{-1}(p)}p\right)^{-1}.
\]
Deleting the common-zero row gives a uniform saturated four-coordinate frame under this conditioning. Its probability of exposing a proper divisor is \(1-2^{1-\omega(n)}\). Thus the direct deletion test on balanced semiprimes has success probability of order \(1/n\), with a constant depending on the dyadic case. This calculation concerns the stated coordinate-deletion test. [Four-coordinate count and factor test](determinant-sectors-of-primitive-four-coordinate-frames.md)

## An exact coin and exact counting

Two independent uniform residues \(u,v\bmod n\) satisfy \(\gcd(u,v,n)=1\) with probability \(J_2(n)/n^2\). This gives an exact coin with mean \(F_5(n)/(80c_2(n)n^2)\) without evaluating the integer count. Its mean is bounded below by \(\prod_p(1-p^{-2})=1/\zeta(2)\). Relative error \(\varepsilon\) at confidence \(1-\delta\) therefore costs \(O(\varepsilon^{-2}\log(2/\delta))\) trials.

An exact count determines \(J_2(n)\) by a known integer division. This is a multiple of \(\varphi(n)\), since \(J_2(n)=\varphi(n)\prod_{p^a\parallel n} p^{a-1}(p+1)\). For completeness, write \(J_2(n)=2^k m\) with \(m\) odd. Draw a uniform unit \(t\bmod n\) by gcd rejection. The element \(t^m\) is uniform on the product of the local Sylow two-subgroups of the units. Each is a nontrivial cyclic group at every odd prime power. For two distinct primes their independent two-order exponents agree with probability at most \(1/2\), because every single order exponent in such a cyclic group has probability at most \(1/2\). If the local exponents differ, the last nonidentity value before repeated squaring reaches one has both CRT signs. Subtract one and take a gcd to split \(n\). This takes at most \(k\) squarings per trial. After removing powers of two, primality testing and perfect-power preprocessing, recursive calls to the exact count give complete factorization. The input factorization in turn computes the count directly. The exact sampling theorem, the normalized coin, and this scalar-count equivalence specify three different precision and output contracts.
