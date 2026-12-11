# Relative approximation and exact factor recovery for two three-square counts

Define the fixed counting function \(P(n)=r_3(n)+r_3(17n)\), where \(r_3\) counts ordered signed representations. For all positive binary inputs it has a fully polynomial randomized approximation scheme. Its zero set is recognizable exactly. Given an oracle returning the exact integer \(P(n)\), one can factor every integer in expected polynomial time, with one oracle query per recursive split. The query has \(O(\log(2N))\) bits for an original input \(N\). The relative estimate and the exact query are different computational guarantees for the same counting function.

## Relative accuracy including the zero set

Remove the largest power of four dividing \(n\), leaving \(u\). Three-square representations scale bijectively across these powers. The two remaining indices \(u,17u\) are congruent modulo eight. If they are seven modulo eight both counts vanish. In every other case Gauss's formulas give \(P(n)=c(H(\Delta)+H(17\Delta))\), where \((c,\Delta)\) is \((24,u)\) or \((12,4u)\). The terms of content one are positive and contribute respectively \(\sqrt\Delta\,L(1,\chi_1)/\pi\) and \(\sqrt{17\Delta}\,L(1,\chi_2)/\pi\), with written Kronecker characters of \(-\Delta,-17\Delta\). This includes the automorphism weights at the two exceptional discriminants. [Mortenson, Theorem 1.4 and §2](https://arxiv.org/pdf/1702.01627#page=3)

Put \(L=\log(32\cdot17\Delta)\). The product \(\chi_1\chi_2\) is the real character of fundamental discriminant \(17\), with the factors at primes dividing \(\Delta\) deleted. This holds also when \(17\mid\Delta\), since the primitive character already vanishes at 17. For \(1<\sigma\le2\), its \(L\)-function is bounded above by \(C\prod_{p\mid\Delta}(1+1/p)\le C(1+\log(2\Delta))\), by expanding the product over squarefree divisors and bounding by a harmonic sum. The fixed primitive character contributes an effective constant.

The logarithm of \(\zeta(\sigma)L(\sigma,\chi_1)L(\sigma,\chi_2)L(\sigma,\chi_1\chi_2)\) has nonnegative prime-power terms since \((1+\chi_1(p)^j)(1+\chi_2(p)^j)\ge0\). All four factors are positive. At \(\sigma=1+L^{-8}\), the larger of \(L(\sigma,\chi_1),L(\sigma,\chi_2)\) is therefore at least \(c_0 L^{-9/2}\). For a nonprincipal written character of period \(q\le17\Delta\), \(|L'(\sigma,\chi)|\le C_0 L^2\) for \(1\le\sigma\le2\). For this bound sum the absolute derivative terms through \(q\), then integrate the tail by partial summation using the bound \(q\) on partial sums. The loss in moving to one is \(O(L^{-6})\). For sufficiently large \(L\) this proves \(P(n)\ge c_1\sqrt u\,L^{-5}\). The constants are effective, and finitely many smaller cases admit direct summation. This gives strict positivity at every retained index.

For \(0<\epsilon\le1\), estimate \(r_3(u)\) and \(r_3(17u)\) to absolute error \(c_1\epsilon\sqrt u/(4L^5)\) each, with aggregate failure probability at most the requested \(\delta\). The resulting sum is within \(\epsilon P(n)\) of the answer on the success event. The bit work is polynomial in \(\log(2n),1/\epsilon,\log(2/\delta)\) and can be bounded uniformly over the random bits. [Direct dyadic sampling](/tmp/dyadic-sampling-for-two-isolated-half-integral-weight-coefficients-discussion.md)

## Packing both exact counts into one query

The [three-square factoring reduction](/tmp/three-square-coefficients-and-ambiguous-quadratic-forms-at-all-inputs-discussion.md) requires \(r_3(m)\) for \(m=sM\equiv3\bmod8\), with \(3\nmid m\). Here \(M\) is the current splitting node and \(s\le41\) a known prime chosen before the coefficient query. Write \(\eta=(-m/3)\). Multiplication of either input by \(3^{2k}\) preserves its Gauss branch. The Hurwitz order formula at \(3\nmid 17m\) gives the local multiplier
\[
  1+(3-\eta)(3^k-1)/2
\]
on \(r_3(m)\); the multiplier for \(r_3(17m)\) uses \(-\eta\) because \((17/3)=-1\). This formula is uniform in the unknown square factors of \(m\). [Prime-square multiplier and its derivation](/tmp/unconditional-additive-estimates-for-individual-three-square-coefficients-discussion.md)

Let \(B=3^k>(2\lfloor\sqrt{17m}\rfloor+1)^3\), choosing the least such power. Each of the two original counts lies in \([0,B)\) by the containing cube. Let \(R_+\) and \(R_-\) denote the original counts whose character values at 3 are \(+1,-1\), respectively. One call returns
\[
                   P(B^2m)=B R_+ +(2B-1)R_- .
\]
Consequently \(R_-\) is the least nonnegative residue of \(-P(B^2m)\bmod B\), and integer subtraction and division recover \(R_+\). The public \(\eta\) identifies \(r_3(m)\). The binary lengths of \(B\), \(B^2m\), and the oracle answer are \(O(\log(2m))\). Substitution for the one original query proves the exact factoring statement, retaining the previously verified conductor handling and class-sampling cost.

The scheme for relative approximation gives an actual efficient estimate at any prescribed inverse-polynomial relative scale. The packed query uses an exact residue modulo \(B\). Obtaining that residue at the quarter-exponent cost remains open.
