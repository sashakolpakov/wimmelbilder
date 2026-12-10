# Counting fixed-radix global splits at roots of unity

At the fixed consecutive sites 2 and 3 the probability of a rational split, after exact conditioning on the integer critical square, all real places and the clean prime, is
\[
                         \exp[-\Theta(d\log d)]
                  = n^{-\Theta(\log\log n)} .                             \tag{1}
\]
Here the input is any sufficiently large odd nonsquare composite \(n\), the degree is \(d=2k=\Theta(\log n)\), and the height is a sufficiently large constant times \(d^9\). The upper bound holds at every eligible clean prime. The lower bound holds for each prime good for a fixed nontrivial split of \(n\), and hence for the prescribed random prime. Equation (1) concerns the uniform law on the stated integer polynomials for each prime. It complements the count obtained from integer evaluation sites at growing radix. The counting argument arose in discussion with ROOT. [Fixed-radix integer and real conditions](real-place-square-tests-on-consecutive-evaluation-fields.md) · [Clean-prime construction](removing-trivial-factors-from-consecutive-evaluation-norms.md) · [Growing-radix census](counting-global-splits-after-a-critical-square-and-local-norm-tests.md)

## A numerator bound using conjugate evaluations

Write \(P(Z)=Z^2-5Z\), and let \(F\) be any monic integer polynomial of degree \(d\), irreducible over \(\mathbb Q\), of height at most \(H\ge1\). A rational split in this family yields a monic integer \(G\) of degree \(d\) with \(F(P(Z))=G(Z)G(5-Z)\). Each such \(G\) determines at most one \(F\). Evaluate \(G\) over the roots of \(P(Z)^k-1\). There are \(2k=d\) distinct roots, since the only critical value of \(P\) is \(-25/4\). At each \(k\)-th root of unity \(\zeta\), write \(\beta,5-\beta\) for the two points over it. Then
\[
           G(\beta)G(5-\beta)=F(\zeta)\ne0,\qquad |F(\zeta)|\le T=(d+1)H.
\]
Nonvanishing follows because \(\zeta\) has degree at most \(k<d\). The nonzero integer norm of \(F(\zeta)\) also gives \(|F(\zeta)|\ge T^{-(k-1)}\). The list of values \(G(\beta)\) at all \(d\) points determines \(G\) by monicity and interpolation. All individual magnitudes \(|G(\beta)|\) are bounded by \(V=(12+\sqrt{1+H})^d\). Indeed the roots of \(F\) have modulus at most \(1+H\), so the roots of \(G\) have modulus at most \(5+\sqrt{1+H}\), and \(|\beta|\le6\).

In a number field \(E\) of degree \(e\), suppose an algebraic integer has absolute value bounded by \(D_i>0\) at each real place and at one embedding from each complex pair. Give these places multiplicities \(e_i=1,2\). If any nonzero integer of \(E\) fits the bounds, \(A=\prod_i D_i^{e_i}\ge1\) by its norm. The number of possible values is at most \(5^e A\). To see this, take the real boxes \([-D_i,D_i]\) in the real coordinates and both components of each complex coordinate. Divide each axis into \(\lceil4A^{1/e}\rceil\) equal intervals with disjoint endpoint conventions. The product bound for a difference in one box is at most \((2\sqrt2/4)^e<1\). Distinct algebraic integers would have a nonzero integer difference norm. There is thus at most one value per box, proving the estimate even for very unequal radii.

Take \(k\) odd, as in the explicit fixed-radix family. For each of the \((k+1)/2\) real or conjugate-paired sites \(\zeta\), select either of its two points \(\beta\), respecting conjugation. Put \(|G(\beta)|\) in a dyadic bin \((M/2,M]\). There are \(O(1+\log V+k\log T)\) possibilities because the other factor is at most \(V\). Also record a dyadic upper bound \(D\) for \(\max(1,|F(\zeta)|)\) within a factor two, using \(O(1+\log T)\) choices. The upper radii for the two values of \(G\) are now \(M,2D/M\). Assign the same bounds at the conjugate site. The presence of the norm controls the product of radii even when one factor is very small.

Each irreducible factor of \(P(Z)^k-1\) defines a number field \(\mathbb Q(\beta)\). Apply the box estimate there to the nonzero integer \(G(\beta)\). Taken together, these fields account for every root with its correct embedding multiplicity; their degrees sum to \(d\). This argument permits two points over a site to lie in different irreducible factors. Multiply the estimates over the fields for each assignment of bins that can actually occur. Their combined radius product is at most \(4^k\prod_{\zeta^k=1}\max(1,|F(\zeta)|)\) for any member of that assignment.

For a sharper product estimate, reduce \(F\) modulo \(Y^k-1\). Its \(k\) remaining coefficients have absolute value at most \(2H+1\), by the degree and monicity. Finite Fourier orthogonality and arithmetic-geometric mean give
\[
 \prod_{\zeta^k=1}\max(1,|F(\zeta)|)
 \le \left(1+\frac1k\sum_{\zeta^k=1}|F(\zeta)|^2\right)^{k/2}
 \le (1+k(2H+1)^2)^{k/2}.
\]
Thus the numerator is at most
\[
 5^d 4^k(1+k(2H+1)^2)^{k/2}
 \big[O((1+\log T)(1+\log V+k\log T))\big]^{(k+1)/2}.                 \tag{2}
\]
This counts every global split before imposing a particular integer evaluation, critical root or finite reduction. At \(H=\Theta(d^9)\), its logarithm is at most \((5+o(1))d\log d\). The factors from packing contribute \((9+1/2)k\log d+O(k)\), and the bin choices contribute \((1/2+o(1))k\log d\).

## Denominator and support on the original input

Use the clean-prime family with \(s=2\), the least power of three \(k\ge9\) such that \(6^k\ge n\), its prescribed irreducible binary reduction, and one clean prime \(q\asymp(\log n)^4\asymp d^4\). Here \(F(-6)=n\) and \(4^dF(-25/4)=t^2\) for a positive integer \(t\). A sufficiently large absolute choice \(H=\Theta(d^9)\) meets both the public planting height \(O(dq^2)\) and the sequential sampler's guards. All fields counted in the denominator below also pass the full real-place test.

There are \(\gg q^{d-1}/d\) eligible reductions \(F_q\). In the clean-prime construction each of \(\gg q\) ordered pairs \(u,v\) with \(uv=n\) has \(\gg q^{d-2}/d\) monic irreducible interpolants, and at most two interpolants give the same reduction. For each \(F_q\) fix one of its two root classes modulo \(q\). Put \(R=d-2\) and \(X=(H25^R/6)^{1/2}\). There are \(\gg X/q\) positive odd \(t\) in that class between \(X/\sqrt2\) and \(X\). For each such \(t\), the sequential construction has \(R\) coefficient rows, each of stride \(300q\) in \([-H,H]\). The common slot count is at least \(H/(150q)\). A constant fraction of all rank sequences exist, satisfy both remaining height conditions and pass the real-place test by the convexity estimate. All these representations are distinct. The integer denominator is therefore at least
\[
   \frac{c_0}{d}q^{d-1}\frac{X}{q}
                  \left(\frac{H}{150q}\right)^R
        \ \ge\ \frac{c_1^d}{d} H^{d-3/2}
\]
for absolute \(c_0,c_1>0\). In particular its logarithm is at least \((9-o(1))d\log d\). Dividing (2) by this count gives the upper probability bound \(\exp[-(4-o(1))d\log d]\) at every eligible prime.

For the lower bound fix any nontrivial positive factorization \(UV=n\). A proportion \(1-o(1)\) of the eligible primes avoid \((U-V)(U^2-1)(V^2-1)\), by the clean-prime theorem. For each such prime there are \(\gg q^{d-2}/d\) irreducible interpolants with values \(U,V\bmod q\) at the two sites. That theorem's integral patch realizes every one at the same public height. Each resulting global field automatically passes the critical-square and real-place tests, and any one reduction has at most two such witnesses. Consequently at least \(\gg q^{d-2}/d\) distinct global fields survive. The elementary upper bound \((2H+1)^d\) for the denominator gives a probability at least \(\exp[-(5+o(1))d\log d]\) at every good prime. Averaging under the stated prime law proves (1). No probability lower bound at a prime losing the chosen split is required.
