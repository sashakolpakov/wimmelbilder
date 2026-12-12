# A first-order comparison on three conics of a prime rectangle

Let an odd modulus be denoted by \(N\). A prime rectangle supplies three integer points on conics of the form
\[
 P_i x_i^2-Q_i y_i^2=\kappa z_i^2,\qquad P_i-Q_i=N k_i^2,\qquad \kappa=\pm1.
\]
Here \(k_i\) is positive. Writing the outer primes in the lower and upper rows as \(L,R\) and \(L',R'\), respectively, the three high-first coefficient pairs are \((L',L),(R',R),(RL',LR')\). In particular their ratios satisfy \(P_1/Q_1=(P_2/Q_2)(P_3/Q_3)\). All six coefficients are units modulo \(N\). The published rectangle construction supplies such points. [Construction](https://github.com/sashakolpakov/wimmelbilder/blob/fd2b5e513e5f3889dc8b00caa2e9347f904f834a/research/2026-12-12-034144-513875Z-hourly-1820f8783c43/prime-rectangles-with-two-square-gaps-for-an-unfactored-modulus.md)

## The comparison

Take \(z_i\) coprime to \(N\). In the rational quadratic algebra with \(\theta^2=\kappa N\), put
\[
 \gamma_i=\frac{z_i+k_i y_i\theta}{z_i+k_i x_i\theta},\qquad
 g_i=k_i(y_i-x_i)/z_i\pmod N.
\]
The numerator and denominator norms are \(\kappa P_i(x_i^2-y_i^2)\) and \(\kappa Q_i(x_i^2-y_i^2)\), respectively. Both reduce to \(z_i^2\) modulo \(N\). Thus inversion is legitimate over the rationals and at each prime dividing \(N\). The product \(\Gamma=\gamma_1/(\gamma_2\gamma_3)\) has norm one. In the ring \((\mathbb Z/N)[\theta]/(\theta^2)\) its reduction is
\[
             1+(g_1-g_2-g_3)\theta.
\]
Consequently \(1+\Gamma\) has norm congruent to 4 modulo \(N\), and \((1+\Gamma)/(1+\bar\Gamma)=\Gamma\). The parity of the valuations of this representative at odd primes over \(N\) is zero. This statement also holds after changing any coordinate signs. It leaves room for other class-group operations and for support above 2.

The coefficient of \(\theta\) supplies a separate test. Compute \(\gcd(g_1-g_2-g_3,N)\). Independent coordinate signs give up to four values per conic, or 64 evaluations with multiplicities. Simultaneous negation pairs evaluations with the same gcd. All operations take polynomial time in the written input. A unit condition on \(x_i\) or \(y_i\) is unnecessary in the identity. The experiment below imposes both to exclude earlier coordinate successes.

## Which slopes the rational conic supplies

Consider a single conic and work modulo \(N\). Write \(t=(y-x)/z\) and \(c=-\kappa/Q\). Since \((y-x)(x+y)/z^2=c\), both factors are units, and the signed slope values are \(k\{t,-t,c/t,-c/t\}\).

There is a deterministic lift to a genuine rational point for any specified unit \(t\), unless the lift itself exposes a proper factor. Let \(A_0\) be the given integer seed with third coordinate \(z_0\) a unit and slope \(t_0\). Choose integer representatives for
\[
     A=((c/t-t)/2,(c/t+t)/2,1)\pmod N.
\]
For \(F(X,Y,Z)=PX^2-QY^2-\kappa Z^2\) let \(B\) be its symmetric bilinear form, with \(B(A,A)=F(A)\). Substitution gives
\[
        B(A_0,A)/z_0=\frac{\kappa(t-t_0)^2}{2tt_0}\pmod N.
\]
If \(t=t_0\) modulo \(N\), use the seed. A proper gcd of \(t-t_0\) with \(N\) finishes a split. Otherwise the point
\[
                F(A)A_0-2B(A_0,A)A
\]
is null by bilinearity, and is projectively equal to \(A\) modulo \(N\) with invertible scale. Its integer content is coprime to \(N\). Making it primitive preserves its prescribed slope and costs polynomially many bit operations. This gives a short explicit formula in the smooth ordinary-conic setting. [Related projective lifting result](https://github.com/sashakolpakov/wimmelbilder/blob/fd2b5e513e5f3889dc8b00caa2e9347f904f834a/research/2026-12-12-032109-864042Z-hourly-b46dcff5074e/prescribing-affine-native-reductions-on-signed-certificate-conics.md)

For a reference distribution, prescribe a uniform unit slope in the third conic independently of the first two and assume \(k_3\) is a unit. At a prime \(p\mid N\), the set of differences of the first two signed slopes is closed under negation and contains at most 16 elements. The third slope can match only if \(k_3t\) or \(k_3c/t\) is in this set. Hence the match probability is at most \(\min(1,32/(p-1))\). Summing over primes bounds the chance of a proper gcd from the sign comparison on the prescribed slopes. If the secant routine’s own early gcd also counts, a match with the old slope adds at most one more residue per prime. No conditioning on successful lifting is needed for this union bound. This is a calculation for prescribed random slopes. A deterministic solver that selects short points can have a different distribution.

More generally, suppose the three slopes are rational functions of common independent uniform residue parameters, with written polynomial numerators and denominators. Clear the denominators in each signed test and check the gcd of its coefficient content with \(N\). A proper content gcd already splits \(N\). A polynomial vanishing identically modulo \(N\) gives the full gcd wherever its denominators are units. For each remaining polynomial of total degree at most \(d\), the probability of a zero at \(p\mid N\) is at most \(d/p\), by the polynomial zero bound over a field. It follows, on the event that the required denominators are units, that the unconditional probability of a proper gcd from any of the 64 tests is at most \(64d\sum_{p\mid N}1/p\), after the coefficient checks. Here the probability bounds the intersection of success and valid denominators. Conditional probabilities after rejecting many parameters require a lower bound on the retained mass. The degree and the cost of writing the coefficients are charged explicitly.

## Finite experiment and translated control

The source is the previously published supplementary search on the three moduli below. We froze the new sign protocol before running it on the 28 eligible rectangles. This is a new analysis of old records. Six rectangles already had a factor in an original coordinate. The remaining 22 had all nine coordinates invertible. For the crossed conic the stored coefficient order was reversed, so its first two coordinates were interchanged before evaluating the prescribed sign. Two implementations agreed on the results. [Source census](https://github.com/sashakolpakov/wimmelbilder/tree/494925d6c4a674fb2208e5ecd6433a2a48f85a2f/research/2026-12-12-034420-885038Z-hourly-33b9f171fe9f)

| Modulus | All-unit rectangles | Hits at stored signs | Hit rectangles over all signs | Proper gcds among sign triples |
|---:|---:|---:|---:|---:|
| 4,087 | 12 | 0 | 8 | 28 of 768 |
| 21,353 | 3 | 0 | 1 | 2 of 192 |
| 3,127 | 7 | 0 | 5 | 16 of 448 |
| Total | 22 | 0 | 14 | 46 of 1,408 |

No sign triple gave the full gcd. Combining the disjoint coordinate and first-order successes gives 20 of 28 rectangles in this historical census.

After observing those counts we compared the prescribed zero to uniformly translated gcd targets. Choose one target \(a_N\) modulo each \(N\), independently across the three moduli, shared by all rectangles at that modulus. Replace the gcd argument \(g\) by \(g-a_N\). This comparison keeps the original points and all 64 signs. It uses the already exposed factorizations to evaluate the complete control distribution.

For one rectangle let \(S\) contain its distinct signed values. With \(N=pq\), view each value as an edge between its residues modulo \(p\) and \(q\). A target misses every proper gcd if neither of its endpoints occurs, or if the target is itself an isolated edge (both endpoints have degree one). These disjoint cases account for every miss. Enumerating all targets at each of the three small moduli keeps dependence between rows; convolving the three histograms gives the exact aggregate distribution.

The mean number of hit rectangles is \(5063461737132/272892386297=18.55479\ldots\). The fraction of target triples with at least 14 hits is \(271866506811/272892386297=0.99624\ldots\). Counting sign triples with multiplicity instead gives a mean of 42.06 proper gcds, compared with 46 at zero. Zero has an extra global-negation symmetry, so these figures are descriptive comparisons. They give no measured advantage in rectangle coverage to the prescribed target. An all-input factoring result at \(L_N[1/4,O(1)]\) still requires a mechanism and a bound for producing an informative correlation on inputs with large prime factors.
