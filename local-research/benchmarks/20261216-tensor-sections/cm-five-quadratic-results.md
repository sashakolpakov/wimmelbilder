# Order-five sections from quadratic abscissae

On $3{,}269{,}183=1693\cdot1931$, an abscissa over the Gaussian algebra gave a proper section gcd at two of the first four seeds. One of those two reached 1693 from the section alone. No base-field abscissa at 1931 can supply the required prepared order-five point. On the 28 hard RSA challenges, both quadratic versions finished with **0/28 splits**. Only four of those moduli meet this experiment's public congruence filter.

## The frozen 133-input comparison

We used four identical SHAKE coefficient pairs per covered input in $A_d=(\mathbb Z/n)[w]/(w^2+d)$ for $d=5,1$, the same exponent $(n^4-1)\operatorname{lcm}(1,\ldots,256)$ with every factor five removed, and the same tests in both rings. Each abscissa $x$ is the normalized coordinate of a point on the twist $Y^2=X^3-D^2X$, with $D=x^3-x$. Norm and projective checks distinguish an infinite point in some split component from infinity in every component over one native prime. For finite prepared $Q,2Q$ define $S=x(Q)+x(2Q)$ and $P=x(Q)x(2Q)$ using normalized coordinates. The full-order section is tested when $Q$ has order five on all geometric components. Its reported gcd is $\gcd(n,\operatorname{Re}S,\operatorname{Im}S,\operatorname{Im}P)$; when $S,P$ are scalar on both native axes, it reduces to $\gcd(n,S)$. Setup, single-axis torsion and stability gcds are charged separately.

| Panel | Publicly eligible | At least one split at any stage, $d=5$ | At least one split at any stage, $d=1$ | Inputs with a proper full-order section, $d=5$ / $d=1$ |
|---|---:|---:|---:|---:|
| Generated small | 11/48 | 7/48 | 9/48 | 0/48 / 1/48 |
| Historical solved | 5/28 | 0/28 | 0/28 | 0/28 / 0/28 |
| Generated size-matched | 9/28 | 0/28 | 0/28 | 0/28 / 0/28 |
| Hard RSA | 4/28 | 0/28 | 0/28 | 0/28 / 0/28 |
| Fixed sanity input 247 | 1/1 | 1/1 | 1/1 | 1/1 / 0/1 |

The two full-order Gaussian rows on the generated panel are the same input, small-4. Its supersingular prime 1931 satisfies $\pi^2=-1931=-1$ on $E[5]$, where $\pi$ is Frobenius on $E:y^2=x^3-x$. A nonzero order-five point with base-field abscissa would have $\pi Q=\pm Q$ and therefore $\pi^2 Q=Q$. In the quadratic run, seed 1 produced a horizontal line with nonscalar coefficient at 1931, and the scalarity gcd already gave 1693. Seed 2 produced a vertical scalar line there, and its section gave 1693 without an earlier proper gcd on that trial. Both Gaussian components at the ordinary prime 1693 had a horizontal scalar line on both trials. The earlier base-field campaign had already split this small input during preparation.

On 247, the $d=5$ full-order row had a horizontal scalar line at 13 and a vertical scalar line at 19. An independent grader replayed all 270 prepared small/sanity field components with signed affine arithmetic. Across 336 prepared historical and size-matched field components, the native five-division polynomial had zero hits. The entire fixed panel charged 16.86 CPU s for $d=5$ and 16.82 CPU s for $d=1$. [Frozen protocol](cm-five-quadratic-protocol.md) · [Input-only seal and stage counts](cm-five-quadratic-seal.json) · [Independent native grade](cm-five-quadratic-native-grade.json)

## Exact native probabilities and a paired repeat

For the Kummer line of $E:y^2=x^3-x$ over $\mathbb F_s$, each finite abscissa off the three branch values is the image of exactly two opposite points on one of its two quadratic twists. For a prepared multiplier $e$ prime to five, the number of abscissae giving exact order five is therefore
$$\frac12\sum_{T\in\{E,E^{\rm tw}\}}\left(\#T(\mathbb F_s)[5e]-\#T(\mathbb F_s)[e]\right).$$
The numerator already excludes singular branch values. Divide by $s$ to obtain the rate among all uniform field abscissae. In a split coefficient algebra, the two component abscissae are independent and both must have order five; square the base-field rate. An inert algebra uses one uniform abscissa over the quadratic field. Multiply the two native-axis probabilities.

Given a point of exact order five on each component, the ordinary prime has a scalar horizontal kernel. Indeed $q\equiv1\bmod4$ and $(q/5)=-1$ force one ordinary Frobenius eigenvalue $\pm1$ and the other $\pm2$ modulo five. After squaring, their eigenvalues are opposite signs. Over $\mathbb F_{q^2}$ either horizontal line can occur; over two split copies of $\mathbb F_q$ only one line can occur in either copy. At the viable supersingular prime $p$, a horizontal line has nonscalar constant term, and every nonhorizontal line has nonzero trace. Thus the full-order test gives a proper gcd at every such bank. Among full-order banks one-third have a scalar kernel on the supersingular axis, since two of its six lines are Frobenius-stable and all nonzero five-torsion points have equally many preimages. If $(p/5)=-1$ then $\pi_p^2=-p\ne\pm1$ modulo five, excluding quadratic order-five abscissae.

For small-4, the inert 1931-axis supports 1,787,952 good abscissae out of $1931^2$. On the ordinary side the split Gaussian chart has $648/1693$ per component. The minus-five chart has 1,147,048 good abscissae out of $1693^2$. Before a fresh run we froze the resulting two probabilities using the complete groups of both twists. Across 512 additional paired seeds on this held modulus, the larger predicted rate also gave the larger measured rate.

| Quadratic algebra | Exact full-order section probability | Frozen discovery seeds | Fresh proper sections | Fresh sections scalar on both axes | Repeat CPU s |
|---|---:|---:|---:|---:|---:|
| $w^2=-5$ | $2050866765696/10687557487489$ (0.191893) | 0/4 | 112/512 | 40/512 | 2.456 |
| $w^2=-1$ | $750768196608/10687557487489$ (0.070247) | 2/4 | 40/512 | 13/512 | 2.450 |

The paired outcomes were 7 hits on both, 105 only on minus-five, 33 only on Gaussian, and 367 on neither. The finite confirmation used a separate SHAKE domain and explicitly excluded the original four coefficient pairs. Its only modulus was selected after the initial run, so it tests the population prediction on that modulus. [Exact population calculation](cm-five-quadratic-small4-rates.json) · [Pre-repeat freeze](cm-five-quadratic-small4-repeat-freeze.json) · [All 512 paired outcomes](cm-five-quadratic-small4-repeat.json)

## How much of the larger-input failure is predicted by the source?

For a supersingular prime $p\equiv3\bmod4$, both base-field twists have group $C_2\times C_{(p+1)/2}$: the full rational two-torsion gives the smaller invariant at least two, and this invariant divides $\gcd(p+1,p-1)=2$. Over $\mathbb F_{p^2}$ the twists are $E[p+1]$ and $E[p-1]$ since Frobenius squared is $-p$. At an ordinary prime write $q=A^2+B^2$ with $A$ odd. Frobenius is $\pi=\pm A\pm Bi$ up to conjugation: the endomorphism ring contains the maximal order $\mathbb Z[i]$, and full rational two-torsion selects odd real part. For degree $s=1,2$, the two twists have groups $\ker(\pi^s\pm1)$. If $\pi^s\pm1=a+bi$ their invariant factors are $g=\gcd(a,b)$ and $(a^2+b^2)/g$. This follows from the Smith invariants of multiplication by $a+bi$ on $\mathbb Z[i]$; the kernel is separable since $\pi\nmid\pi^s\pm1$. The signs and conjugation do not affect the unordered pair of invariant factors across twists. PARI independently confirmed all 72 small/sanity twist structures on the 36 prime/degree pairs used in the grade.

For each measured, eligible modulus, insert these groups into the exact formula above. If the corresponding one-seed rate is $p_5$, four independent uniform seeds split by this section with probability $1-(1-p_5)^4$. The following are sums of these probabilities over inputs. Uncovered inputs contribute zero. This grades the specified abscissa source and clock; deterministic SHAKE outcomes are recorded separately.

| Cohort | Eligible inputs with positive five-order rate | Expected inputs with a full-order section, four seeds, $w^2=-5$ | Same, $w^2=-1$ |
|---|---:|---:|---:|
| Historical, 28 | 3/5 | $4.805\times10^{-205}$ | $4.301\times10^{-208}$ |
| Size-matched, 28 | 4/9 | $3.234\times10^{-724}$ | $3.243\times10^{-725}$ |
| Small, 48 | 6/11 | 0.72649 | 0.27779 |
| Sanity, 1 | 1/1 | 0.89295 | 0.59329 |

The large-input factor keys enter only this retrospective grade. There is no corresponding native probability estimate for the hard inputs. The calculated rates identify the cost of acquiring simultaneous five-torsion in the chosen clock, even where local cyclic kernels exist and the supplied abscissa domains contain them. [Exact per-input census and group structures](cm-five-quadratic-haar-census.json)

