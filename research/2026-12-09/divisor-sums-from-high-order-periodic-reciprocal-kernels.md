# Divisor sums from high-order periodic reciprocal kernels

Let \(N\ge2\), let \(q=3^m\ge3\), and suppose \(3\nmid N\). At \(q=\Theta(N)\), one signed bivariate rational trace of degree \(O(\log N/\log\log(3N))\) in each variable, supplied to constant absolute error on the scale specified below, determines \(\sigma_2(N)=\sum_{d\mid N}d^2\). Alternatively two positive rank-one traces of order \(O(\log N)\) suffice with explicit precision. Both use the full graph \((x,[N/x]_q)\) over the units modulo \(q\).

The underlying periodization identity and the single-value divisor-sum reduction come from the earlier complete-permutation receiver. Its fixed bidegree suffices at \(q\ge64N^2\). Here increasing the degree allows a smaller modulus. The costs below cover construction and the use of the readings. Evaluating a general joint trace at that cost is a separate problem. [Complete reciprocal receiver](divisor-sums-on-the-complete-dyadic-inverse-permutation.md) · [Fixed bivariate rational function at ternary modulus](semiprime-recovery-2026-12-01/fixed-bivariate-rational-trace-and-factorization.md) · [Fixed-order weighted phase baseline](semiprime-recovery-2026-12-01/periodic-inverse-kernels-and-weighted-phase-baseline.md)

## Removing initial product levels with one polynomial

For even \(j\ge2\) put \(W_j(x)=\sum_{a\in\mathbb Z}(x+aq)^{-j}\) at a unit \(x\). Define the unscaled reading
\[
 R_s=\frac12\sum_{x\in U(q)}W_{2s+2}(x)W_{2s}([N/x]_q)
     =\sum_{v\in\mathcal A}\frac{\sigma_2(v)}{v^{2s+2}},\qquad
 \mathcal A=\{v\ge1:v\equiv N\text{ or }-N\pmod q\},\quad s\ge1.
 \tag{1}
\]
The two residue classes are distinct. Each positive operand pair on them gives exactly two signed pairs with product \(N\bmod q\). Each series converges absolutely, and summing over positive divisor pairs of a fixed \(v\) gives the displayed coefficient.

Write \(t=N/q\) and \(L=\lceil\log_2(2N)\rceil\). Choose an integer \(K\ge\max(1,\lceil t\rceil)\) such that
\[
         (3t/K)^{2K}\le (2^{30\lceil t\rceil+12}N^6)^{-1}.
 \tag{2}
\]
Put \(V=N+Kq\), and form the rational polynomial
\[
 F(z)=\sum_{j=0}^k c_jz^j
     =\prod_{u\in\mathcal A,\ u\le V,\ u\ne N}
                     \frac{u^2z-N^2}{u^2-N^2}.
\]
The list comes directly from two arithmetic progressions. It costs \(O(1+t+K)\) entries. The scalar
\[
      D=\sum_{j=0}^k c_j N^{4+2j} R_{1+j}
       =\sum_{v\in\mathcal A}\sigma_2(v)(N/v)^4 F((N/v)^2)
 \tag{3}
\]
retains the central value with multiplier one. All other terms with \(v\le V\) vanish.

For \(v>V\) the absolute numerator of each factor of \(F((N/v)^2)\) is at most \(N^2\). The \(K\) roots \(u=N+iq\), \(1\le i\le K\), therefore contribute a product bounded by \(t^{2K}/(K!)^2\). Each remaining root above \(2N\) contributes at most one. For the remaining roots below or at \(2N\), bound each ratio by \(N/|u-N|\). At most \(2+4d/q\) elements of the two progressions lie within distance \(d\) of \(N\). Thus the sorted nonzero distances \(d_i\) satisfy \(d_i\ge1\), and \(d_i\ge q(i-2)/4\) for \(i\ge3\). The product of these near-root bounds is at most \(N^2 e^{4t}\), by the exponential series, also for zero or one near root. Using \(\sigma_2(v)<2v^2\), \(K!\ge(K/e)^K\), and \(\sum_{v\ge1}v^{-2}<2\), the total absolute tail is at most
\[
          4N^6 e^{4t}(e t/K)^{2K}<1/32 .
\]
A reading of (3) to absolute error \(1/8\) thus suffices to round to the exact integer.

Doubling \(K\) from its stated lower bound until the rational test (2) passes costs polynomial bit work in the final numerical \(K,L,\log q\). One can take
\[
 K=O\!\left(1+t+\frac{L}{\log(2+L/(1+t))}\right).
\]
Indeed a sufficiently large multiple of \(1+t\) covers the case of bounded \(L/(1+t)\). For a large ratio the displayed choice has \(\log(K/(3t))\) bounded below by a positive constant times \(\log(2+L/(1+t))\), and its prefactor can be increased to meet (2). For \(q=\Theta(N)\) the degree \(k\) is consequently \(O(L/\log(2+L))\).

## One rational trace and its precision

Put \(X=\exp(2\pi i x/q)\). The rational functions \(C_j=(q/(2\pi i))^jW_j\) on this grid are generated from
\[
 C_2(X)=X/(1-X)^2,\qquad C_{j+1}(X)=-X C_j'(X)/j .
\]
Here the recurrence uses the same absolutely convergent periodizations for odd \(j\ge3\). It follows by termwise differentiation, and the initial value is the cosecant partial fraction. Thus \(C_j=A_j(X)/(1-X)^j\) with rational coefficients and degree at most \(j\) in the numerator. Each step multiplies the coefficient norm by at most a polynomial in \(j\) and introduces only the divisor \(j\) in the coefficients. Heights of order \(O(j\log(2+j))\) bits suffice. For even \(j\) write \(B_j=(-1)^{j/2}C_j=(q/(2\pi))^jW_j\).

With \(Y=\exp(2\pi i[N/x]_q/q)\), the integrand for the trace (3), before coefficient rounding, is
\[
 \frac12\sum_{j=0}^k c_j N^{4+2j}(2\pi/q)^{6+4j}
                              B_{4+2j}(X) B_{2+2j}(Y).
 \tag{4}
\]
This is a sum of \(k+1\) separable terms. Collect it over the common denominator \((1-X)^{4+2k}(1-Y)^{2+2k}\), obtaining one bivariate rational function of bidegree at most \((4+2k,2+2k)\). Its exact scalar coefficients involve \(\pi\). A rational-coefficient input with a certified error budget is sufficient. For \(\delta=\min(1,4/q)^{6+4k}\), the denominator on every unit pair has modulus at least \(\delta\) by the sine bound. Round the combined numerator to dyadic coefficients with total coefficient error at most \(\delta/(64q)\). The change in its full trace is then at most \(1/64\), so absolute error \(1/16\) on that rounded trace still permits rounding (3).

Constructing the numerator takes polynomial bit work in \(k,L,\log q\). Each root factor has integer height \(O(\log(2+V))\) bits before division, and clearing their product costs \(O(k\log(2+V))\) bits. The recurrence, common-denominator powers and powers of \(N\) also have polynomial bit height. Evaluate \(\pi\) with guards for these norms, numerical exponents, the number of coefficients, and \(\log(q/\delta)\). These bounds give polynomial absolute-precision bits even in the presence of cancellation. Constant absolute accuracy refers to (4) with its displayed scaling. If the separate unscaled readings \(R_{1+j}\) are used instead, errors at most \(1/[32(1+\sum_j |c_j|N^{4+2j})]\) on each suffice and must be charged.

## Recovering the initial levels with two positive traces

Here only \(R_s,R_{s+1}\) are needed. Choose the even integer \(d=2s+2\ge8\) as the least even integer at least \(1024(1+N/q)L\). Sort the elements of \(\mathcal A\). Group consecutive sites into a pair whenever their gap is less than \(q/2\), leaving the other sites single. The two gap sizes alternate and add to \(q\), so close edges never meet. Stop after the group containing \(N\), including its partner if present. Each group maximum \(b\) is at most \(3N\), because a partner above \(N\) lies below \(N+q/2\), and for \(q\ge4N\) the first site \(N\) is single. The next site after each group is at least \(b+q/2\). Only \(O(1+N/q)\) sites and one lookahead are needed.

Obtain the two unscaled positive readings to absolute error at most \([1024N(3N)^{d+2}]^{-1}\). At a group with maximum \(b\), multiply them by \(b^d,b^{d+2}\), respectively. Subtract the known, previously recovered contributions with exact rational arithmetic. Each remaining measurement error is at most \(1/(1024N)\). In either row the unknown contribution from sites beyond this group is bounded by
\[
    2\sum_{v\ge b+q/2} v^2(b/v)^d
    \le 2(1+q/(2b))^{-d/2}\sum_{v>b}v^2(b/v)^{d/2}
    \le 2 b^3(1+q/(2b))^{-d/2}.
\]
The last inequality follows by integral comparison for \(d\ge8\). Since \(b\le3N\), \(\log(1+q/(2b))\ge1/[6(1+N/q)]\) by \(\log(1+x)\ge x/(1+x)\). The prescribed \(d\) makes this tail smaller than \(1/(1024N)\) for \(N\ge2\).

For a singleton the first row now gives \(\sigma_2(b)\) by nearest-integer rounding. For a pair \(a<b\), define the two unknown column amplitudes \(u=\sigma_2(a)(b/a)^d\) and \(v=\sigma_2(b)\). The two approximate rows are \(u+v\) and \(ru+v\), where \(r=(b/a)^2\). Their absolute errors are below \(1/(512N)\). The inverse matrix has row sums in absolute value \(2/(r-1)\) and \((r+1)/(r-1)\). Both are at most \(1+a\), since \(r-1\ge2/a\). Recover the first integer by dividing its fitted amplitude by \((b/a)^d\ge1\) and rounding, and the second by direct rounding. Both errors are below \(1/2\). Induction makes every subtraction at the next group exact with respect to the recovered integers, including when \(N\) is the first site of a pair.

The precision bill for these two unscaled readings is \(O(d\log(2N))\) fractional bits. Positive rational phase versions using \(B_{2s+2}B_{2s}\) and \(B_{2s+4}B_{2s+2}\) have separate known powers of \(2\pi/q\) in the conversion (1). The conversion guards and all integer-part bits are bounded by \(O(d(\log(2q)+\log(2N)))\). The number of arithmetic operations and bit lengths for all the rational subtractions are polynomial in \(d,L,\log q,1+N/q\). Neither construction calls for the divisors of nearby aliases ahead of the readings. For general positive inputs first remove powers of three and handle a remaining cofactor of one directly. From the recovered \(\sigma_2\) the earlier one-value reduction gives complete verified factorization in expected polynomial additional work.
