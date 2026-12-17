# Incidence for a product section with moving elliptic coordinates

Let \(r>3\) be prime. Use an even number \(m\ge6\) of independent marked Hessian origins. Conditional on good starting points, their normalized coordinates \(z\) are uniform on \(\mathbf F_r\setminus\{0,1728\}\). This follows from the equal fibers of \((x,y)\mapsto y^2/x^3\) on units. The next coordinate is \(H(z)=(K-z)^3/(27z^2)\), with \(K=6912\). For each binary word choose either \(z\) or \(H(z)\) on each axis. A hit requires regular nonzero selected values and equality of the products on the first and last \(m/2\) axes. Let \(M=2^m, h=r-2\), and let \(P\) be the probability of at least one hit.

\[
\frac{(M-m-1)(r-3)}{h^2}\max(0,1-m/h)-\frac{9\binom M2}{h^2}
\ \le P\le\ \frac{M+2}{h}.
\]

For the upper bound, every word except the all-ones word contains a raw variable. Fixing the other origins leaves at most one value of that variable. The all-ones word admits at most three values of one remaining variable by the degree of \(H\). For a lower bound on the first moment take all words with at least two raw variables. All other selected variables are nonzero with probability at least \(1-m/h\). Their values fix the product or ratio of the last two raw variables. Of the \(r-1\) unit solutions to that equation, at most two use the excluded value 1728.

Two distinct noncomplementary words agree at some coordinate and disagree at another. Divide the two product equations. The agreeing coordinate disappears; after fixing the remaining \(m-2\) origins the differing coordinate has a prescribed value of \(H(z)/z=(K/z-1)^3/27\) or its reciprocal. There are at most three solutions. Return to the first equation to resolve the agreeing coordinate in at most three ways. This argument uses only nonzero selected coordinates, as required on both events.

For complementary words at least two axes lie on the same side and switch in the same direction, since there are four side-and-direction combinations. Fix the other origins. After interchanging the two equations if necessary, the remaining pair satisfies \(xy=A,\ H(x)H(y)=B\) for specified units. The second equation fixes the cube of \(K^2+A-K(x+A/x)\), as its denominator is \(27^2 A^2\). Each of at most three cube roots yields a quadratic with at most two possible \(x\)'s. This gives at most six ordered pairs. Bonferroni now gives the stated lower bound. In particular \(P=(1+o(1))2^m/r\) as \(m\to\infty\) and \(2^m=o(r)\).

More generally, with consecutive per-axis widths \(w_i\), the degree bound for a tuple with smallest index \(k\) is \(3^k/h\). Summing by the minimum gives
\[
P\le h^{-1}\left[\prod_i w_i+\sum_{j=1}^{\min_i w_i-1}2\cdot3^{j-1}\prod_i(w_i-j)\right].
\]
At a hidden prime the all-binary twenty-curve benchmark therefore has probability at most \((2^{20}+2)/(r-2)\) in this model. When the two primes are both large the proper product-section split probability is bounded by the sum of the two local bounds. Guards and correlated origins selected arithmetically have their own incident events. These estimates are for truly independent starting marks. The modulus-seeded benchmark is a reproducible finite experiment.

At every depth a nonzero iterate stays in the starting coordinate's cube coset, by the displayed formula for \(H(z)/z\). A given pairing at a prime with \(r\equiv1\pmod3\) can therefore hit only when the signed product of all initial values belongs to the cube subgroup. Fix all but one original coordinate. At most \((r-1)/3\) of its \(r-2\) possible values meet this condition, irrespective of depth. Dividing each lane by its own starting value removes this restriction and gives a different section. Its exact binary increment is a cube of a Möbius transformation of the starting coordinate.

Exhaustive computation checked the cubic-ratio and complementary-pair fiber bounds at all 30 primes from 5 through 131. Among 2,048 independent twenty-lane native samples at each of the primes 16,777,259 and 33,554,467, there were respectively 129 and 66 hits. These are sample frequencies; the inequalities above bound population probabilities. [Check and full counts](elliptic-higher-arity-incidence-check.json)
