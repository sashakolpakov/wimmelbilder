# Equal product powers on the proper box and the divisor error term

For binary integers \(N\ge4\) and \(E\ge1\), consider the normalized sum on the ordinary integer lattice
\[
 Z=\sum_{\substack{2\le x,y<N\\xy\ge N}}\left(\frac N{xy}\right)^E .
\]
For every fixed \(0<\delta<2/3\), there is a deterministic fully polynomial relative approximation scheme on **all inputs with \(E\le N^{2/3-\delta}\)**. Choosing \(\delta=1/6\) gives \(E\le\sqrt N\). The cost is polynomial in the input length and \(1/\varepsilon\), with a polynomial that may depend on \(\delta\). The proof uses both orientations in the full proper box. The raw sum of \(x^{-E}y^{-E}\) is obtained by restoring the known scale \(N^{-E}\).

## From a product interval to a positive integral

Write \(L=\lceil\log_2(2N)\rceil\). For this step take \(N\ge10000\) and \(E>4L\). For every integer \(N\le n<2N\), the number of ordered proper-box pairs with \(xy=n\) is exactly \(\tau(n)-2\), where \(\tau\) counts positive divisors. Both orientations involving 1 are removed. Every other coordinate is at most \(n/2<N\). This also counts the jump at \(n=N\) on a composite, with repeated factors allowed. For the discarded region \(xy\ge2N\), the total weight is at most \(N^2 2^{-E}<1\).

Let \(D(t)=\sum_{n\le t}\tau(n)\) for real \(t\). Berkane, Bordellès and Ramaré give the explicit bound
\[
 \left|D(t)-t(\log t+2\gamma-1)\right|
                  \le 0.764\,t^{1/3}\log t\qquad(t\ge9995),
\]
where \(\gamma\) is Euler's constant and \(\log\) is natural. Their convention includes \(n=t\) at an integer. [*Explicit upper bounds for the remainder term in the divisor problem*, equation (1.1) and Theorem 1.2](https://ramare-olivier.github.io/Maths/Divisors-mcom2535.pdf#page=2)

Put \(G(t)=D(t)-2\lfloor t\rfloor\) and \(g(t)=t(\log t+2\gamma-3)\). On the interval of interest,
\[
 |G(t)-g(t)|\le A,\qquad A=(2N)^{1/3}\log(2N)+2 .
\]
The same bound holds at the left limits \(N^-\) and \((2N)^-\), since \(N>9995\). With \(f(t)=(N/t)^E\), the exact retained sum is \(\int_{[N,2N)}f\,dG\). Integration by parts for \(R=G-g\) gives
\[
 \int_{[N,2N)} f\,dR
   =f(2N)R((2N)^-)-f(N)R(N^-)-\int_N^{2N} f'(t)R(t)\,dt .
\]
The left limit at \(N\) preserves the \(\tau(N)-2\) term. Monotonicity gives \(f(2N)+f(N)+\int_N^{2N}|f'|=2\). Thus the following main term and entirely integer error bound satisfy
\[
 \mathcal M=\int_N^{2N}(N/t)^E(\log t+2\gamma-2)\,dt,\quad
 B=2L\left\lceil(2N)^{1/3}\right\rceil+5,\quad
                     |Z-\mathcal M|\le B .
\]
Here \(B\ge2A+1\) also pays for the discarded product tail. An integer cube-root comparison computes the ceiling exactly.

## A relative certificate and its numerical price

Write \(k=E-1\), which is positive in this branch. Substitution \(t=N e^u\) gives
\[
 \mathcal M=N\left[
    (\log N+2\gamma-2)\frac{1-2^{-k}}k
       +\frac{1-(1+k\log 2)2^{-k}}{k^2}\right].
\]
Both terms are positive for the stated \(N\), and the second numerator is at least \(1-(1+\log2)/2>0.15\) for \(k\ge1\). Since \(\log N+2\gamma-2\ge(\log N)/2\), \(1-2^{-k}\ge1/2\), and \(\log N\ge L/2\) for \(N\ge10000\), the main term satisfies
\[
                           \mathcal M\ge NL/(8E).
\]
For a rational \(0<\varepsilon\le1/2\) use the integral if
\[
                              32EB\le\varepsilon NL .
\]
This makes the proved analytic error at most \(\varepsilon\mathcal M/4\). Compute \(\mathcal M\) to additional absolute error at most \(\varepsilon NL/(32E)\). The result then has error at most \(\varepsilon\mathcal M/2\), while \(Z\ge(1-\varepsilon/4)\mathcal M\). In particular its relative error is less than \(\varepsilon\).

For the numerical evaluation one may compute \(E\mathcal M/N\), which is \(O(L)\), to absolute error \(\varepsilon L/32\). The factor \(E/k\) is at most two. Obtain \(\gamma\) within \(\varepsilon/4096\), for example from \(H_j-\log j\) with \(j=\lceil8192/\varepsilon\rceil\), using \(0<H_j-\log j-\gamma\le1/j\) and allowing for logarithm rounding. The harmonic sum has polynomial bit cost in \(1/\varepsilon\). Rational logarithm evaluation at the needed precision has polynomial bit cost as well. For an explicit guard, put \(p=20+\lceil\log_2((L+1)(E+1)/\varepsilon)\rceil\). If \(k\le p\), \(2^{-k}\) is an exact dyadic of \(O(p)\) bits. Otherwise replacing it by zero changes the scaled expression \(E\mathcal M/N\) by at most \(2(\log N+2+1/k+\log2)2^{-p}\). Compute the logarithms with absolute error at most \(2^{-p}\) and carry out the remaining operations on the rational approximations. This stays within the indicated numerical tolerance, including the approximation to \(\gamma\).

## Paying for every requested accuracy

For \(E\le4L\) one can use the elementary row-integration algorithm with its direct fallback. In its equal-exponent subrange take the fixed gap \(1/4\), since \(E+1\le C_0 N^{1/4}\log(2N)\) for an absolute \(C_0\). That method keeps the large-coordinate square as a discrete product and bounds each mixed-row integration error by its first-site envelope. Its deterministic all-tolerance guarantee applies to prime and composite \(N\) alike. A computed estimate of its raw sum can be scaled by \(N^E\) here with polynomial bit cost since \(E\le4L\). [Elementary row method, including the equal- and unequal-exponent ranges](canonical-power-tails-by-row-integration.md)

For \(N<10000\) use direct enumeration under the exponent promise. Otherwise, for \(E>4L\), apply the explicit integral test above. If it fails, \(B\le5N^{1/3}L\) and the promised range imply
\[
            \varepsilon<160 E N^{-2/3}\le160 N^{-\delta}.
\]
Consequently \(N<(160/\varepsilon)^{1/\delta}\). Enumerating the \(O(N^2)\) integer sites and testing the guard now costs polynomial work in \(1/\varepsilon\) for fixed \(\delta\). Ordinary exact rational summation is affordable here because each denominator has \(O(E L)\) bits, a common denominator has \(O(N^2 E L)\) bits, and \(E\le N^{2/3}\). This completes the uniform deterministic scheme. The algorithm only tests its numerical certificate. Knowledge of \(\delta\) is used to bound its fallback cost.

For the raw answer allow binary scientific notation. From a normalized estimate, multiply by \(N^{-E}\) at a fresh relative tolerance, reserving a constant fraction of the requested error for that operation. Reducing \(-E\log_2 N\) to a nearby integer binary exponent and a bounded residual requires guard bits for the bit length of \(E\) and the desired mantissa precision. The possibly enormous expanded denominator need not be written on the integral branch.

The integral exploits the full-box divisor multiplicity on the interval \([N,2N)\). A subbox, a coset or a different guard can change that multiplicity. Unequal exponents can give different weights to pairs with the same product. The separate divisor receiver on this same full box uses much larger exponents to isolate the equality layer. [Two-power divisor receivers](two-affine-powers-on-one-convex-hyperbola-cap.md)
