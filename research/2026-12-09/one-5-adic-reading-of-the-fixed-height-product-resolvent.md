# One 5-adic reading of a fixed-height product resolvent

For \(N\ge2\), consider the same rational scalar as in the [real interpolation receiver](factor-recovery-from-fixed-height-product-resolvents.md),
\[
       H_N(s)=\sum_{1\le x,y\le N}\frac{x}{1+(xy-N-s)^2}.
\]
There is an explicit rational \(0<s<1/128\) for which a single 5-adic reading recovers the integer \(\sigma_1(N)\). The shift, scaling, and requested number of base-five digits all have polynomial description length in \(L=\operatorname{bitlen}N\). The query asks for the residue of a rational known to be 5-adically integral. For such a rational the residue modulo \(5^m\) is obtained by inverting its reduced denominator modulo \(5^m\). Ordinary real absolute accuracy is a different reading of the same scalar.

## A rational shift with a prescribed valuation

Put \(D=\lfloor\log_5(N^4+4)\rfloor\), take the least \(m\) with \(5^m>N^2\), and set \(k=D+m\). Compute these integers using exact integer powers. Lift the root \(2\bmod 5\) of \(X^2+1\) to an integer \(0<a<5^k\) with \(a^2=-1\bmod 5^k\). Each step chooses the unique next digit by a linear equation modulo 5 because \(2a\) is a unit. Choose \(d\) from \(1+128\cdot5^k\) and \(1+129\cdot5^k\) so that \(v_5(a^2+d^2)=k\). Both sums are divisible by \(5^k\), and the two values of \(d^2\) differ by \(5^k\) times a unit, so such a choice always exists. Then \(s=a/d\) lies in the required real interval and \(v_5(1+s^2)=k\).

For an integer \(r=xy-N\ne0\) from the specified box, set \(t=D+1\le k\). If \(5^t\) divided \((r-s)^2+1\) in the 5-adic integers, then \(r(r-2s)=0\bmod 5^t\). The two factors differ by the unit \(2s\), so \(r=0\bmod 5^t\) or \(r=2s\bmod 5^t\). The first would make \(5^t\) divide the nonzero integer \(r\). The second would make \(5^t\) divide \(r^2+4\), because \(s^2=-1\bmod 5^t\). Both are impossible since \(0<|r|\le N^2\) and \(0<r^2+4\le N^4+4<5^t\). Thus all false denominators have valuation at most \(D\).

## The exact output contract

Every summand of \(5^k H_N(s)\) is integral at 5. Request its canonical residue modulo \(5^m\). Equivalently request \(H_N(s)\) with additive uncertainty \(5^{m-k}\mathbb Z_5\). Multiply the residue by the known unit \((1+s^2)/5^k\bmod 5^m\). Since \(k-D=m\), all terms with \(xy\ne N\) then vanish, while the terms with \(xy=N\) equal their integer marks \(x\). The output is
\[
      (1+s^2)H_N(s)\equiv \sum_{x\mid N}x=\sigma_1(N)\pmod{5^m}.
\]
The positive integer on the right is at most \(N^2<5^m\), so its canonical residue is the answer. The known divisor-sum algorithm converts it to complete factorization in randomized polynomial time. [Recovery from the divisor sum](semiprime-recovery-2026-12-01/one-global-weighted-binary-power-sum-and-factorization.md#recovery-and-its-invoice)

All arithmetic used to prepare and interpret this query costs polynomially many bit operations in \(L\). The required summation concerns the original physical intervals \(1\le x,y\le N\), with a prescribed 5-adic output. A routine for complete residue classes alone would still have to implement the two interval cutoffs. Evaluating the sum to this 5-adic precision at the desired subexponential cost remains open.

## Pointwise polynomial agreement

On the full row \(x=1\), the normalized marked integrand reduces modulo 5 to the indicator of the single endpoint \(y=N\). If a polynomial \(P(y)\) over \(\mathbb Q_5\) agrees at all the integers \(1,\ldots,N\) even just modulo 5, its forward difference \(\Delta^{N-1}P(1)\) equals one modulo 5. Indeed, the endpoint has coefficient one in that integer linear combination and every earlier evaluation vanishes modulo 5. A polynomial of degree less than \(N-1\) has identically zero forward difference at this order. This proves a degree requirement of \(N-1\) for a single polynomial giving wordwise agreement, including polynomials expressed in a binomial basis. It imposes no bound on computing the aggregate by another representation.
