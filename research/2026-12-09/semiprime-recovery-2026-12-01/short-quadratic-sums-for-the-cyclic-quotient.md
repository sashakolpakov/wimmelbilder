# Short sums of quadratic operators for the cyclic quotient

An exact short sum of quadratic words for \(R_u\) on a balanced squarefree semiprime either exposes a factor in the public term data or uses \(\Omega(N^{1/4})\) terms. The argument also applies to explicitly specified quadratic contractions with affine modular constraints. It does not require bounds on the scalar coefficients of the words. [Single-word obstruction and genuine-word trace evaluation](weil-words-and-the-cyclic-quotient.md)

Let \(N=pq\) have distinct odd primes, and let \(u\) be a unit with \((u/p)=-1\). In Fourier coordinates \(R_u\) has the diagonal sequence \(\rho(k)=(u/(N/\gcd(k,N)))\). Under CRT, a slice with the \(q\)-coordinate fixed and nonzero is
\[
                   x\longmapsto (u/q)(-1+2\mathbf1_{x=0})
                   \quad (x\bmod p).                         \tag{1}
\]
The \(p\)-coordinate gives the negative character precisely when it is nonzero, and the fixed \(q\)-coordinate contributes the common sign \((u/q)\).

## Eliminating a quadratic term

Let \(e_N(v)=\exp(2\pi i v/N)\). Consider a supplied diagonal term of the form
\[
                  K(k)=c\sum_{\substack{x\bmod N\\Ax=Bk+b}} e_N(Q(x,k)),      \tag{2}
\]
where \(x\) has a written finite number of coordinates, the equations are affine over \(\mathbb Z/N\), and \(Q\) is jointly quadratic. The scalar \(c\) is permitted to be arbitrary in the representation bound. In particular the bound does not use a bound on its magnitude or a precision model for it. A word of the specified Fourier transforms, quadratic phases, unit scalings, translations, and linear phases gives (2) for its diagonal after Fourier conjugation. Insert the intermediate labels, use the Fourier kernel as a bilinear phase, and impose each deterministic label change by a linear equation. The input and output labels both equal \(k\). This charges the written labels and matrices, with only polynomial growth in the gate list. Summing explicitly specified Gaussian ancilla labels or imposing affine constraints on their endpoints also has form (2).

There is a public polynomial-bit procedure which either splits \(N\) by a gcd or classifies (2) as a scalar multiple of a full quadratic chirp, a scalar multiple of an indicator of a single \(k\), or zero. First eliminate \(x\) in the affine equations. A nonzero nonunit coefficient gives a proper gcd immediately. Otherwise each nonzero pivot is a unit, so ordinary elimination expresses the pivot coordinates affinely in \(k\) and the remaining free coordinates, bijectively for every permitted \(k\). The leftover conditions have the form \(\beta k=\gamma\). Each nonzero \(\beta\) again either gives a proper gcd or determines a unique \(k\). The zero coefficients either impose no restriction or make the system inconsistent.

For unrestricted \(k\), substitute the affine solution in the quadratic phase. Since two is invertible, use its symmetric matrix in the free variables. A nonzero nonunit entry gives a proper gcd. Otherwise a nonzero diagonal is a unit pivot. If every diagonal is zero and some off-diagonal coefficient is nonzero, the sum of the corresponding two coordinate vectors has unit quadratic value. Extend it to a basis by the corresponding elementary column addition. Completing the square on a unit coefficient separates a one-variable Gauss factor independent of \(k\), with only a quadratic correction in the remaining variables and \(k\). Repeat until the free-variable quadratic matrix is zero. The remaining free variables are linear in the phase with affine coefficients \(\beta k+\gamma\). Summing each one gives \(N\) when its coefficient vanishes and zero otherwise. The resulting conditions on \(k\) are covered by the same three cases. A permitted single value of \(k\) gives a point indicator. In the unrestricted case the remaining phase is quadratic in \(k\). All basis changes and coefficient reductions are on the written matrices, and the unit Gauss factor has the standard odd-modulus Jacobi evaluation. [Complete odd-modulus Gauss evaluation](unrestricted-square-fourier-power-all-inputs-2026-12-05.md#the-square-source-and-its-power)

This includes dephasing a word by averaging over the full clock group: the diagonal entries are exactly those inspected in (2). The classification has no requirement on a nonlinear averaging support such as the set of units. Such an average is outside the affine-constraint model. For comparison, the supplied subgroup projector with diagonal \(\mathbf1_{ck=0}\) has Gaussian contraction \(N^{-1}\sum_{z\bmod N}e_N(ckz)\). It exposes a split as soon as \(c\) is a nonzero nonunit.

## Number of terms

Suppose a sum of \(L\) such terms equals the quotient diagonal and elimination gives no split. If \(L<q-1\), choose a nonzero \(q\)-coordinate avoiding the at most \(L\) point supports. All point terms then vanish on this slice. Each remaining term restricts to a scalar times a \(p\)-chirp \(x\mapsto e_p(Ax^2+Bx)\), by the CRT decomposition of the standard additive character. Absorbing the constant part of (1) adds one more chirp. Thus the unit vector \(\delta_0\) must lie in the span of at most \(L+1\) distinct normalized chirps.

The normalized dictionary is \(p^{-1/2}e_p(Ax^2+Bx)\). Different linear coefficients at a fixed \(A\) give orthogonal vectors. Different \(A\)'s have inner product of magnitude \(p^{-1/2}\) by completing the square. Every normalized chirp has inner product of magnitude \(p^{-1/2}\) with \(\delta_0\). For \(m\) selected chirps with \(m\le\sqrt p/2\), their Gram matrix has smallest eigenvalue at least \(1-(m-1)/\sqrt p\) by the row-sum bound. The squared norm of the projection of \(\delta_0\) is at most
\[
        \frac{m/p}{1-(m-1)/\sqrt p}\le 2m/p<1.
\]
This contradicts membership in the span. Consequently \(L\ge q-1\) or \(L+1>\sqrt p/2\). On balanced inputs, where \(p,q\asymp\sqrt N\), this gives the stated \(\Omega(N^{1/4})\) term bound on the no-split branch.

The same calculation excludes a uniformly accurate diagonal approximation at error \(o(p^{-1/2})\) with fewer terms. Indeed, on the selected slice that error gives an approximation to \(\delta_0\) with Euclidean error \(o(1)\), while its squared distance from the span above is at least \(1-2m/p\). This concerns approximating all diagonal entries. It does not constrain approximations or identities for the scalar trace alone.

## A narrower exact trace bound

For an exact scalar comparison, restrict to centered normalized words with homogeneous quadratic phases and no extra scalar phases, and to integer coefficients of absolute value at most \(C\). Scan the entries and determinant of \(g-I\) of each term for a proper gcd. If those scans give no split, over the two prime fields the matrix has the same rank, either two when the determinant is a unit, one when the determinant vanishes and an entry is a unit, or zero. The centered fixed-point trace formula then gives absolute value \(1,\sqrt N,N\), respectively. Its phase is a fourth root of unity by the homogeneous quadratic Gauss evaluation.

When \((u/p)=-1\) and \((u/q)=1\), the target trace is \(S=-N+2q\). Since \(N\) is nonsquare, the rational part of the scalar sum has the form \(a+bN\), with integers \(a,b\) and \(|a|\le CL\). Exact equality forces \(a\equiv2q\bmod N\), hence \(CL\ge\min(2q,N-2q)\). In particular this class needs \(\Omega(q/C)\) terms on balanced inputs. The restriction to exact equality with bounded integer coefficients is essential to this argument. The result leaves scalar identities with general coefficients, and congruences in dyadic precision, open.
