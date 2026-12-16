# Incidence of moving rational tensor sections on balanced prime inputs

Let \(p,q\) be independently sampled primes in \([P,2P]\), and write \(N=pq\). Ignore the diagonal \(p=q\), whose probability is \(O(\log P/P)\). For the four rational two-torsion cubics tested here, the probability that any of the 256 probes yields a proper divisor is \(O(P^{-c})\) for some absolute \(c>0\). This holds for both powers \(N\) and \(BN\) with the archive's size rule \(B=2^{2\lfloor\operatorname{bitlength}(N)/8\rfloor}+1\). The bound concerns the actual divisor event, including every proper-subset invariant and all eight offsets. The constant obtained by the elementary argument is very small.

More generally one may simultaneously try every rational split cubic in each of the four slots with three distinct rational roots of height at most \(P^{o(1)}\), every rational scalar center of that height, and all integer offsets \(|j|\) and positive multipliers \(B\) bounded by \(P^{o(1)}\). Height is the maximum of numerator and denominator in lowest terms. Coefficients are taken in the monomial basis, and the probe list consists of the same fixed-degree polynomial functions of tensor coefficients used in the experiment. Exponents \(BN+j\) are positive. The same proper-factor bound holds for this whole menu, so previous tested outputs may determine subsequent choices within it. One may also include a list of \(P^{o(1)}\) further positive multipliers bounded by \(P^{1/2+o(1)}\), written for the public dyad. The binary size rule attains only a bounded number of values on that dyad. The assertions allow a sufficiently large fixed implicit constant depending on the number of slots and the fixed probe degrees.

## The exponential sum for a native probe

Evaluate the tensor at the product of the three rational roots on every selected curve. There are at most 81 evaluation points. On each point its value at integer power \(m>0\) is \(u^m\) with \(u\) a rational sum of the center and at most four roots. Apply the inverse three-point Vandermonde maps and expand any registered probe, a polynomial of degree at most 24. For either fixed parity \(\varepsilon\) of \(m\) the result has the form
\[
       G(m)=\sum_{a\in A} c_{a,\varepsilon} a^m .
\]
Omit zero eigenvalues, interpret a constant monomial as base 1, group identical absolute rational products, absorb their signs using the parity, and delete zero coefficients. The positive rationals \(a\) are distinct. The number of terms is bounded solely in terms of the fixed dimensions and probe degree. Heights of bases, coefficients, denominators, and those of the inverses in the interpolation maps are \(P^{o(1)}\), uniformly over the stated growing menu. This follows from a bounded number of rational multiplications and additions. A formal zero on this parity gives zero at both native primes and cannot produce a proper gcd.

For all sufficiently large \(P\), every surviving base and coefficient is a unit at both primes. At one fixed native prime \(r\), write \(s\) for the other prime. Fermat's theorem reduces the expression at \(m=Brs+j\) to
\[
       G(Brs+j)\equiv\sum_a (c_{a,\varepsilon}a^j)(a^B)^s\pmod r .
\]
The parity is known since both primes are odd. The frequency bases and their ratios are independent of \(s\) once the chart and \(B\) are fixed. For the literal public grid \(-d_i,0,d_i\) with \(d_i=1,2,3,4\), center 1, every one of the 256 gcds at prime 1,000,003 and powers 23 through 30 equals one. This in particular checks formal nonidentity for every literal probe in both parities. [Finite check](elliptic-four-rational-incidence.py)

## Removing primes with short ratio orders

Put \(H=\lfloor P^{1/5}\rfloor\). For two distinct bases write their ratio \(u/v\) in lowest positive terms. If the order of \((u/v)^B\bmod r\) is at most \(H\), then \(r\) divides the nonzero integer
\[
        \prod_{k=1}^{H}(u^{Bk}-v^{Bk}).
\]
Its absolute logarithm is \(O(BH^2\log(2\max(u,v)))\). An integer of log size \(D\) has at most \(D/\log P\) distinct prime divisors in the dyad. There are \(P^{o(1)}\) distinct choices for the rational data, the offsets, the multipliers on the written lists, and the pair of bases. Prime counting in a dyad now bounds the proportion of exceptional native primes by \(P^{-1/10+o(1)}\), even with the additional multipliers as large as \(P^{1/2+o(1)}\).

## Zeros on an interval shorter than a group period

For any surviving native prime, let \(U_m\) bound the maximum density of zeros in an interval of length \(L\asymp P\) of a nonempty sum with at most \(m\) distinct bases from one chart and nonzero coefficients in \(\mathbb F_r\). Here \(U_1=0\). Let the zero set \(Z\) of a sum \(f\) have size \(\delta L\). For a positive lag \(h<L\), form \(f(x+h)-b_m^hf(x)\) using one of the bases \(b_m=a^B\). The new sum has at most \(m-1\) terms. It vanishes on the intersection of \(Z\) with \(Z-h\). For the difference to vanish formally, the ratio of any two chosen bases must have order dividing \(h\), which happens at most \(L/H\) times. At each remaining lag use the bound \(U_{m-1}L\) on the original whole interval, which also bounds its intersections. Counting all ordered increasing pairs of zeros gives
\[
      \delta^2\le L^{-1}+2/H+2U_{m-1}.
\]
Consequently \(U_m\le C_m H^{-1/2^{m-1}}\). No independence between probes is used. Restricting the variable \(s\) to primes costs at most \(O(\log P)\). Summing over the \(P^{o(1)}\) choices, the finite maximum of \(m\), and both possible native primes gives the claimed \(O(P^{-c})\) bound. The identical argument applies to the matched scalar comparison by using positive bases 1 and 2.

This result uses rationally split spectra. The four distinct CM tensor benchmark can have nonrational local spectra. Its independently measured unit determinants on 84 large inputs are a finite certificate for those inputs.
