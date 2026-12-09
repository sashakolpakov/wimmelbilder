# Weil words and the cyclic quotient

On the full odd cyclic space, the quadratic quotient is a word of Fourier transforms, quadratic phases, and unit scalings only when it is the identity. The obstruction uses the action on a cyclic shift and applies to composite moduli, including prime powers. Traces of genuine centered words still admit quadratic Gauss evaluation. [The quotient and constant-coefficient target](one-constant-coefficient-for-all-odd-inputs.md)

## The shift obstruction

Let \(N\) be odd, \(\omega=\exp(2\pi i/N)\), and use the basis \(|x\rangle\) indexed by \(\mathbb Z/N\). Write \(S|x\rangle=|x+1\rangle\), \(Z|x\rangle=\omega^x|x\rangle\), and
\[
 W(a,b)=\omega^{ab/2}S^a Z^b ,
\]
where division by two is modulo \(N\). With the positive Fourier convention, the normalized Fourier transform sends \((a,b)\) to \((-b,a)\) by conjugation. A phase \(\omega^{cx^2/2}\) sends \((a,b)\) to \((a,b+ca)\), and the unit dilation \(|x\rangle\mapsto|dx\rangle\) sends it to \((da,d^{-1}b)\). These identities follow from \(ZS=\omega SZ\). Thus any centered word conjugates the Weyl operators by a symplectic matrix over \(\mathbb Z/N\). Including translations or linear phases permits scalar factors in this conjugation, which are harmless for the following obstruction.

In Fourier coordinates, the quotient \(R_u=P_uP_1^{-1}\) is diagonal with entries \(\rho(k)=(u/(N/\gcd(k,N)))\) in \(\{1,-1\}\) and \(\rho(0)=1\). If a word gave \(R_u\), Fourier conjugation would give a word for this diagonal operator. Conjugating \(S\) by that operator sends \(|k\rangle\) to \(\rho(k+1)/\rho(k)\) times \(|k+1\rangle\). Any Weyl-normalizing word must give a scalar times \(S^aZ^b\). The support forces \(a=1\), so the coefficient ratio has the form \(\gamma\omega^{bk}\). Dividing adjacent values shows \(\omega^b\in\{1,-1\}\). Odd \(N\) forces \(b=0\). The remaining constant ratio is \(1\), since its product around the odd cycle is \(1\). Therefore every \(\rho(k)\) is one. Each prime \(p\mid N\) occurs as a reduced frequency denominator, so this is equivalent to \((u/p)=1\) at every prime of \(N\). The same proof applies up to an overall scalar and to words of arbitrary length.

## Comparison with actual Weil traces

For a centered word \(U\), let \(g\) be the induced symplectic matrix. The \(N^2\) operators \(W(a,b)\) form an orthogonal basis of the space of matrices. Conjugation by \(U\) permutes that basis without phases, and therefore
\[
              |\operatorname{Tr}U|^2=|\ker(g-I)|.
\]
The right side is the trace of the conjugation action on matrices. It can also be computed from the integer Smith form of a lift of \(g-I\). This fixed-point count is for centered words. Shifts can give a character on the fixed subgroup in the conjugation trace. The resulting character sum is zero if the character is nontrivial there.

Even equality of traces with a centered word can fail. For \(N=35,u=2\), the quotient signs at reduced orders \(1,5,7,35\) are \(+,-,+,-\), respectively. Thus its trace is \(1-4+6-24=-21\). The square \(441\) is not a divisor of \(35^2\), as the kernel size of a symplectic matrix would have to be. This also excludes equality up to a unit complex scalar for that example.

Gurevich, Hadani and Howe identify the Fourier operator with the Weyl element up to a known scalar for odd cyclic moduli. Their displayed character formula in §1.4 is stated for the prime field and invertible \(g-I\). Ladisch's general Theorem 11.2 applies to the odd principal ideal ring \(\mathbb Z/N\) with the faithful standard additive character and its rank-two symplectic module. It uses a symmetric Gauss form on \(\operatorname{im}(1-g)\), with the fixed-space factor and a sign correction. The determinant formula of Theorem B is the invertible \(1-g\) case. These hypotheses concern a supplied symplectic operator. The pointwise ratios of quadratic sums at reduced denominators do not put the diagonal quotient in that operator class. [Gurevich, Hadani and Howe, §§1.4 and 2.2](https://arxiv.org/pdf/0808.2447) · [Ladisch, Proposition 5.3 and Theorems B and 11.2](https://arxiv.org/pdf/2303.09676)

## Elementary evaluation for a supplied centered word

With \(t\ge1\) Fourier factors, multiply their kernels around the trace. Between them, scalings and phases determine the label changes and add quadratic phases, leaving one label per Fourier factor. Thus the trace is \(N^{-t/2}\) times a complete quadratic sum on \((\mathbb Z/N)^t\), with any known overall scalar retained. With no Fourier factor, the trace is a sum over the fixed progression of the resulting unit scaling. If the scaling is \(a\), the progression is \(x=(N/d)j\) for \(0\le j<d=\gcd(a-1,N)\). Substitution gives a quadratic sum at odd modulus \(d\).

For completeness, a supplied symmetric quadratic sum over any odd modulus \(n\) can be evaluated in polynomial expected bit work in its dimension and the written data. Write its phase as \(x^{\mathsf T}A x+b^{\mathsf T}x+c\bmod n\), and put \(d=\gcd(n,\text{entries of }A)\). Group lifts of \(x\bmod n/d\). The linear sum over the lift differences vanishes unless \(d\) divides every entry of \(b\). When it does, divide \(A,b,n\) by \(d\), retain the original constant phase, and multiply the smaller sum by \(d^{\dim A}\). A modulus of one ends the step.

After this reduction, the quadratic matrix has some nonzero entry modulo every prime dividing the residual modulus \(n'\). Since two is invertible, the quadratic polynomial is nonzero there. A uniform vector \(v\) has unit quadratic value with probability at least
\[
          \prod_{p\mid n'}(1-2/p)\ \ge\ 1/(2\omega(n')+1)
\]
by the degree-two zero count, CRT, and the increasing list of odd primes. Test this by a gcd, with no factorization needed. Such a vector has coordinate gcd coprime to \(n'\). Integer Euclidean row operations send the vector to its coordinate gcd times the first basis vector. Scaling that coordinate by its inverse modulo \(n'\) and inverting the change of basis extends \(v\) to a modular basis. Complete a square on this first, unit coefficient. The separated one-variable Gauss sum has the public odd-modulus Jacobi formula, and the remaining dimension drops by one. The residue sizes, Euclidean changes of basis, and expected pivot searches are polynomially bounded. The exact answer is a product of integer, square-root, and root-of-unity factors.

The trace computation applies to the specified word representation. It leaves open calculations using sums of words, other compact circuits, or direct evaluation of the quotient coefficient.

## Scalar polynomial traces and the public digits

The operator obstruction is not an obstruction to a different identity for the scalar trace. One restricted family can nevertheless be evaluated directly. Put \(S=\operatorname{Tr}R_u\). Since \(R_u^2=1\), every integer polynomial \(f\) satisfies
\[
 \operatorname{Tr}f(R_u)
 =N\frac{f(1)+f(-1)}2+S\frac{f(1)-f(-1)}2.
\]
Both displayed coefficients are integers. Even powers therefore give \(N\), and odd powers return \(S\). This substitution provides no independent scalar equation for \(S\).

Also \(\rho(0)=1\) and \(\rho(k)=\rho(-k)\). Because \(N\) is odd, the nonzero frequencies pair without fixed points. The number \(r_-\) of negative eigenvalues is even, so \(S=N-2r_-\equiv N\pmod4\). Determining \(S\bmod8\) additionally requires the parity of \(r_-/2\), which the pairing itself does not specify. This recovers the public digits in the [reciprocity formula](reciprocity-and-dirichlet-quotients-for-the-gauss-trace.md), and leaves its next digit as the stated weighted sum.
