# Detecting positive sparse Fourier marks on modular squares

Let \(N\ge1\) be odd and \(e_N(z)=\exp(2\pi i z/N)\). Suppose \(P(a)=\sum_k c_k e_N(ka)\) is nonnegative on \(\mathbb Z/N\), with \(s\ge1\) nonzero coefficients after collecting equal addresses, counting the constant term when present. The coefficients \(c_k\) are written Gaussian rationals. Take a positive integer \(C\) clearing all their real and imaginary denominators, and set
\[
 U=\max\left\{2,\ \sum_k \big(|\operatorname{Re}(C c_k)|+
                                      |\operatorname{Im}(C c_k)|\big)\right\}.
\]
The product of the written denominators suffices for \(C\). Both \(\log C\) and \(\log U\) are polynomial in the input length.

**Theorem.** If \(P\) is positive at any square modulo \(N\), it is positive at a square \(a\) with at most \(\log_{3/2}s\) nonzero whole prime-power coordinates, and one such square satisfies
\[
                         P(a)\ge C^{-1}U^{-(s^2-1)}.                 \tag{1}
\]
Consequently one can decide positivity on squares and compute \(\mathbb E_{x\bmod N}P(x^2)\) to \(b\) relative bits, when positive, in deterministic polynomial bit work on unfactored \(N\). An identically zero input is handled directly. For the common-low replica law the same bound supplies the precision needed to normalize sparse marks without a supplied positive anchor.

## How many nonzero components are necessary?

Vanishing of \(P(a)\) is invariant under \(a\mapsto va\) for every unit \(v\bmod N\). Indeed choose a cyclotomic automorphism of \(\mathbb Q(\zeta_{4N})\) with exponent \(v\bmod N\) and \(1\bmod4\). It fixes the Gaussian coefficients and carries \(P(a)\) to \(P(va)\). Thus vanishing holds throughout any gcd stratum on which it holds once.

Choose a positive square \(a_*\) for which the number \(t\) of nonzero whole components is minimal. If \(t=0\) the support bound is immediate. Otherwise, on each active \(p^e\parallel N\), write the valuation as \(2j<e\) and put \(q=p^{e-2j}\). For a digit \(y\in\mathbb F_p\), use the local value zero at \(y=0\). At \(y\ne0\), use \(p^{2j}v\bmod p^e\) with \(v\) uniform among residues modulo \(q\) congruent to \(y\bmod p\). Use independent lifts and fix the other components at zero. Let \(G\) on the product of the \(t\) digit fields be the average of \(P\) on the resulting words.

If one digit is zero, each such word has the same gcd with \(N\) as a square with fewer than \(t\) nonzero components, obtained by taking \(p^{2j}\) itself on the remaining nonzero coordinates. Minimality and the automorphism argument give \(G=0\) throughout this hyperplane. On the other hand, at the low digits of the units in \(a_*\) the average includes \(P(a_*)>0\) and all summands are nonnegative. Thus \(G\) is nonzero.

Each original term remains a tensor product after averaging. At a given active component its local character at a nonzero digit has average \(e_p(hy)\) for some \(h\) if its frequency on the modulus \(q\) is divisible by \(q/p\), and zero otherwise. This follows by summing over \(v=y+pw\bmod q\), with the CRT unit absorbed into the frequency. At digit zero its value is always one. The local function on \(\mathbb F_p\) is therefore either one character or the indicator of zero.

Take the normalized Fourier transform on the product fields. Each local factor of an original term becomes either a standard basis vector or the constant vector with all entries \(1/p\). Each has coordinate sum one. The transformed array \(\widehat G\) has a nonzero entry at some tuple \(\xi\). The sum along every coordinate line is zero because the inverse transform in that coordinate at digit zero is a partial transform of the zero hyperplane.

Contract the array in its first coordinate by the linear functional “evaluate at \(\xi_1\) minus \(c\) times coordinate sum.” For every \(c\) this produces exactly the slice at \(\xi_1\), keeping the distinguished entry nonzero and preserving the zero line sums in all remaining coordinates. On each original surviving tensor the multiplier is one of \(0,1,1/p\) minus \(c\). Choose \(c\) to be the most frequent of these three values before subtraction. This eliminates at least one third of the surviving terms. Repeat in the remaining coordinates, choosing \(c\) afresh each time. The final scalar is still the nonzero entry \(\widehat G(\xi)\), so \(1\le s(2/3)^t\). In particular \(2^t\le s^2\). The argument also covers prime powers where a digit zero is assigned the single value zero while a nonzero digit stands for many lifts.

## Size of an attained mark

The order \(d=N/(N,a_*)\) has as its prime bases exactly the \(t\) active ones. The algebraic integer \(C P(a_*)\in\mathbb Z[i,\zeta_d]\) has nonzero norm down to \(\mathbb Q(i)\), of absolute value at least one. As \(d\) is odd, the relative Galois group consists of all \(v\in(\mathbb Z/d)^\times\), acting by \(\zeta_d\mapsto\zeta_d^v\). The conjugates \(C P(va_*)\) have absolute value at most \(U\). The subgroup of squares in this unit group has index \(2^t\), since squaring has kernel of size two on each odd whole prime power. Consequently the geometric mean of the absolute values over this subgroup is at least \(U^{-(2^t-1)}\), by bounding the complementary factors by \(U\) in the norm product.

Multiplying \(a_*\) by an element of this subgroup yields an attainable square modulo \(N\). Locally, a unit square modulo \(q=p^{e-2j}\) multiplies the unit part of \(a_*/p^{2j}\) by a square. Multiplying a root of the resulting unit part modulo \(q\) by \(p^j\) gives a root modulo \(p^e\). The zero coordinates are preserved. With \(P\) nonnegative, some square in the orbit therefore satisfies (1). For \(a_*=0\) the argument uses \(d=1\), or simply the nonzero Gaussian integer \(C P(0)\).

## Deterministic square average and the replica guard

For uniform \(x\bmod N\), an attainable \(a\) has probability at least \(1/N\). Thus the mean is zero or at least \(\delta=N^{-1}C^{-1}U^{-(s^2-1)}\). To evaluate it, for each \(k\) let \(g=(k,N)\), \(q=N/g\). If \(q=1\) its normalized Gauss factor is one. Otherwise the factor is
\[
    \frac1N\sum_{x\bmod N}e_N(kx^2)
         =q^{-1/2}\epsilon_q\left(\frac{k/g}{q}\right),\qquad
    \epsilon_q=\begin{cases}1&q\equiv1\bmod4,\\ i&q\equiv3\bmod4.\end{cases}
\]
The Jacobi symbol uses the Euclidean algorithm, also at a composite \(q\). The formula holds for all positive odd \(q\) and coprime quadratic coefficients. Sum the \(s\) terms with the written coefficients. Absolute error below \(\delta/4\) distinguishes zero from positivity, and error \(2^{-b-2}\delta\) gives relative error at most \(2^{-b}\) in the positive case. Only gcds, Jacobi symbols and square roots at polynomially many bits are needed. [Odd-modulus quadratic Gauss formula, §5](https://www.math.ucsd.edu/sites/math.ucsd.edu/files/undergrad/honors-program/honors-theses/2009-2010/Konstantin_Dragomiretskiy_Honors_Thesis.pdf#page=16)

For the marked replica samplers, write \(n=KR\) with \(K\) the known small component and \(R\) the coprime rough component. Normalize the original functions by the positive rational uniform mean \(h_0\). The function \(H_0\) on \(K\) obtained by averaging the total mark over the uniform rough residue retains precisely \(k=Rj\), with character \(e_K(ja)\) and the original normalized Gaussian-rational coefficient. Form \(C,U,s\) for this collected list, using the total written term count as an upper bound on \(s\) if desired. Every attainable square on \(K\) has probability at least \(K^{-(8m+1)}\) under the actual small law, since at each whole \(p^e=D\) every local row gives every specified difference mass at least \(D^{-(8m+1)}\), and the components are independent. The original cofactor multiples are units, so the support consists of all squares. Consequently the normalized \(Z_0=\mathbb E H_0(A\bmod K)\) is zero or at least \(K^{-(8m+1)}C^{-1}U^{-(s^2-1)}\). Decide which case holds by the uniform-square test on \(K\). In the positive case this gives a polynomial-bit input guard for both samplers. Their rough-fiber comparison implies that the original marked mass is positive exactly in this case. [Integrated label sampler](relative-sampling-of-finite-fourier-marks-on-a-squared-lag.md), [joint small coordinates and physical lag](small-coordinates-and-full-physical-lag-under-a-fourier-mark.md)

The support contraction and the precision guard were developed in joint discussion.
