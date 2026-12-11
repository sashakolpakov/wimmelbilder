# Relative estimation of an individual three-square count on average

Let \(r_3(n)\) count signed ordered representations of a positive integer by three squares. There is one randomized algorithm which approximates \(r_3(n)\) to relative error \(\epsilon\), with failure probability at most \(2^{-b}\) on **each** input. Its mean bit cost for uniform \(1\le n\le X\), including its own randomness, is polynomial in \(\log(2X),1/\epsilon,b\). The algorithm receives only \(n,\epsilon,b\). For each \(X\), all its inputwise expected costs up to \(X\) obey that polynomial bound outside at most one rational squareclass. The average result includes the cost on that entire remaining class. This follows from Euler products, the imaginary quadratic class-number formula and a factoring-free additive sampler.

## The positive term at the written discriminant

Remove powers of four from \(n\), leaving \(u\). This preserves the count because all three coordinates of a representation of a multiple of four are even. Return zero for \(u\equiv7\pmod8\). Otherwise Gauss's formula is \(r_3(u)=24H(u)\) at \(u\equiv3\pmod8\), and \(r_3(u)=12H(4u)\) in the other admissible cases. Put \(\Delta=u\) or \(4u\), respectively. The positive content-one term of the Hurwitz class number gives
\[
 T=\frac{r_3(u)}{\sqrt u}\ \ge c_0 L(1,\chi_{-\Delta}).
\]
Here \(\chi_{-\Delta}\) is the written Kronecker character, which may be imprimitive. The terms for discriminants \(-3,-4\) include their automorphism weights. [Mortenson, Theorem 1.4 and §2](https://arxiv.org/pdf/1702.01627#page=3)

For the analysis write \(n=dv^2\), \(d\) squarefree. The primitive character of \(-\Delta\) has fundamental discriminant \(-q\) for the field \(\mathbb Q(\sqrt{-d})\), so \(d\le q\le4d\). Let \(L_X=\log(32X)\). The deleted Euler factors cost at most a factor \(C L_X\) in this lower bound. Indeed, if the deleted primes in increasing order are \(p_1,\ldots,p_j\), then \(p_i\ge i+1\), so \(\prod(1-1/p_i)\ge1/(j+1)\), and \(j\le\log_2(4X)\). The fundamental class number is at least one and its unit group has order at most six. Consequently on all positive inputs under consideration,
\[
                    T\ \gg\ \frac{1}{\sqrt d\,L_X}.
\]
These lower bounds need no conductor computation in the algorithm.

## At most one small primitive value

Take two distinct negative fundamental discriminants of absolute value at most \(4X\), with characters \(\chi_1,\chi_2\). Their product is nonprincipal since the squareclasses are distinct, and has a period at most \(16X^2\). Uniformly for \(1\le \sigma\le2\), a nonprincipal character of period \(v\) satisfies \(|L(\sigma,\chi)|\ll\log(2v)\) and \(|L'(\sigma,\chi)|\ll\log^2(2v)\). Sum through \(v\) and apply partial summation with the trivial period bound on the remaining character sums. For \(\sigma>1\) all four Euler products are positive, and
\[
    \zeta(\sigma)L(\sigma,\chi_1)L(\sigma,\chi_2)
                  L(\sigma,\chi_1\chi_2)\ \ge 1 .
\]
At every prime power the logarithmic numerator is \((1+\chi_1(p)^k)(1+\chi_2(p)^k)\ge0\). At \(\sigma=1+L_X^{-8}\), the larger of the two individual \(L\)-values is at least \(c L_X^{-9/2}\). The displacement back to one costs \(O(L_X^{-6})\). Thus at most one negative fundamental discriminant in the entire range can have \(L(1,\chi)<c_1 L_X^{-5}\), for an effective absolute \(c_1>0\). One can decrease the constant on a fixed finite initial range using the fundamental class-number bound. In particular \(T\gg L_X^{-6}\) outside one squareclass. [Related paired three-square estimate](/tmp/paired-three-square-counts-relative-approximation-and-one-query-factor-recovery-discussion.md)

## Stopping without a lower bound as input

For \(0<\epsilon\le1\), at stages \(j=0,1,\ldots\) estimate \(T\) with absolute error at most \(a_j=2^{-j}\) and failure probability at most \(2^{-b-4j-4}\), using fresh draws. The dyadic square-divisor and cotangent sampler takes \(4^j\operatorname{poly}(\log(2n),b,j)\) bounded bit work per stage, including the normalization by \(\sqrt u\). A stop is allowed when the estimate is at least \((1+1/\epsilon)a_j\). Stop unconditionally by the first stage with \(a_j\le\epsilon/(8\sqrt u)\). On the positive branch \(r_3(u)\ge1\). On the event of simultaneous accuracy, either stopping rule gives relative error at most \(\epsilon\). One may run with \(\epsilon/2\) internally to reserve dyadic rounding error in the final rescaling. The union of the stated failure probabilities has mass below \(2^{-b}\). [Additive sampler and bit bounds](/tmp/dyadic-sampling-for-two-isolated-half-integral-weight-coefficients-discussion.md)

By the first stage with \(a_j\le\epsilon T/4\), a successful estimate must stop the procedure. For any later stage \(k\) actually reached, the preceding estimate must have failed its accuracy guarantee. Even conditional on reaching that preceding stage its failure probability is at most \(2^{-b-4(k-1)-4}\). Multiplying by the cost \(4^k\) makes the tail summable. Including earlier stages, the expected work per input is bounded by
\[
      \max(1,(\epsilon T)^{-2})\,
       \operatorname{poly}(\log(2n),b,\log(2/\epsilon)).
\]
This accounts for the rare long runs on ordinary inputs even when the requested confidence is fixed.

## Averaging the exception

All ordinary squareclasses therefore give the asserted polynomial mean work per input. If the remaining squareclass has squarefree kernel \(d\), each of its inputs costs at most \(d\operatorname{poly}(L_X,1/\epsilon,b)\) in expectation, and there are at most \(\sqrt{X/d}\) such inputs. Its contribution to the uniform mean is at most \(\sqrt{d/X}\operatorname{poly}(L_X,1/\epsilon,b)\). The same mean bound, multiplied by \(B\), applies to any input law with point probabilities at most \(B/X\). In particular uniform primes up to \(X\), and products of two distinct uniform primes in \([Y,2Y]\) with \(X=4Y^2\), have \(B\) polynomial in \(\log(2X)\) by the prime number theorem. The success guarantee remains inputwise for all of these laws.

## An additional uniform zero-free hypothesis

A uniform effective bound \((1-\beta)\log q\ge c>0\) for all real zeros of all primitive quadratic characters would upgrade this to a worst-case fully polynomial randomized approximation scheme. For example, this is the real-zero conclusion stated in Guo's 2026 preprint. This application uses that conclusion as an additional input. The average-cost result above has an elementary separate proof. [Guo, Theorem 1.1](https://arxiv.org/pdf/2610.30476#page=2)

To see the implication, combine the real-zero bound with the classical complex zero-free region. A disk about one of radius \(r=c'/\log(2q)\) then has no zeros. Periodic partial summation through \(q^2\) yields \(|L(s,\chi)|\le C\log(2q)\) on the disk, since \(q^{2r}=O(1)\). For a larger absolute constant \(C'\), \(V(s)=\log(C'\log(2q)/|L(s,\chi)|)\) is positive harmonic there. At \(1+r/2\) the Euler inequality \(\zeta(1+r/2)L(1+r/2,\chi)\ge1\) gives \(L(1+r/2,\chi)\gg1/\log(2q)\). Harnack gives \(V(1)\le3V(1+r/2)\). Therefore \(L(1,\chi)\gg\log^{-5}(2q)\) effectively. At written discriminants the extra deletion loss is at most \(C L_X\). Set \(X=n\) and run the additive sampler once at the resulting polynomial precision. This latter implementation has bounded polynomial work over its random bits. [McCurley, explicit zero-free region](https://doi.org/10.1016/0022-314X(84)90089-1)

The precision here is relative. The exact coefficient reductions use arithmetic information in the low bits that these error guarantees do not supply.
