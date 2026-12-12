# Factor recovery from one crossing of four first-cutoff readings

Alexander Kolpakov — Thanksgiving 2026

Let \(2J(w)=\min_{uv=w}(u+v)\) over positive integers. We reduce splitting an arbitrary composite to locating one intersection of two secants formed from four values of \(2J\). An attempt uses four different input moduli and, in the comparison version, \(O(\log n)\) successive interrogation points on those same four heights. For inputs with many prime factors it suffices to locate a divisor of \(n^2\); it need not be a divisor of \(n\). The reduction specifies the law of the four inputs and the necessary accuracy. Efficient acquisition of the crossing remains open. [Three-crossing construction](https://github.com/sashakolpakov/wimmelbilder/blob/fabd8cf8503e0b2cd55a9b2b98bd93cb637d12a0/research/2026-12-12-140238-380371Z-hourly-c5cb2580b5a6/factor-recovery-from-comparisons-of-first-cutoff-secants.md) and [two-prime-base precursor](https://github.com/sashakolpakov/wimmelbilder/blob/f65c41745399f3cc72a92dc6d4b1d975c5db29c8/research/2026-12-12-142315-618671Z-hourly-50875851780f/signed-divisor-counts-and-factor-free-cutoff-transcripts.md).

## Packet and measurement

Put \(L=\operatorname{bitlength}(n)\), \(A=9867\), and write \(\Omega(n)\) for the number of prime factors counted with multiplicity. Use the 63 bands
\[
               [c_j,1.01c_j],\qquad c_j=(8/25)(5/6)^j,\quad 0\le j\le62 .
\]
All endpoints are exact rationals independent of \(n\). Preprocess small primes through a fixed bound exceeding \(A/\sqrt{c_{62}}\) and the compact front's seed primes, and handle primality and perfect powers. Small finite sizes can be handled by trial division. Alternate between the following two constructions without attempting to learn \(\Omega(n)\).

* The wide construction takes \(A\sqrt n\le D\le n^{2/3}\) and \(G=L^5\).
* The narrow construction takes \(A n^{1/7}\le D\le n^{18/125}\) and \(G=\lceil n^{1/1000}\rceil\).

In both, \(D\) is known, factored, squarefree and coprime to \(n\). It has \(O(L)\) divisors, which can be listed, and a divisor in \([25y/26,y]\) for every \(A\le y\le D/A\). The published construction gives the wide case. For the narrow case use the same prime-adjoining loop, stopping at \(A n^{1/7}\) with the cap \(T=\lfloor n^{18/125}\rfloor\). The next prime lies between half the proposed upper bound and that bound, which is the lesser of the mesh-overlap limit and \(\lfloor T/D\rfloor\). At a cap-limited step prior to stopping, \(T/D\gg n^{18/125-1/7}/A\), which grows as a fixed positive power. The prime exclusions therefore leave many candidates, and this step brings the product to at least \(T/3>A n^{1/7}\) for large \(n\). The other steps double the logarithm of the suitably rescaled product, as in the original proof; hence the divisor count remains \(O(L)\). All setup costs are polynomial in \(L\) in expectation. [Compact-front algorithm and mesh certificate](https://github.com/sashakolpakov/wimmelbilder/blob/fabd8cf8503e0b2cd55a9b2b98bd93cb637d12a0/research/2026-12-12-134022-721260Z-hourly-6658d0697cb1/factor-recovery-from-coarse-first-cutoffs-with-distinct-prime-padding.md).

Set \(S=n/D\) and select two distinct bands uniformly. In each select a cell of integer prime argument width \(\lfloor S/G\rfloor\), then two distinct uniform admissible primes in the same cell with spacing at least \(\lfloor S/G\rfloor/L^3\). More precisely use the published rejection rule on a uniform cell and two uniform integer slots, rejecting dummy slots, nonprimes and inadequate separation, and checking gcds. This weights eligible ordered pairs uniformly. It does not enumerate the \(G\) cells. Write \(x=\ell/S\), \(F(x)=2J(nD\ell)\) at these four points. Form a line through each band pair.

For a trial \(z\) ask which extrapolated line is higher, using the four rational coefficients of their difference normalized to absolute sum one. Their sum and their first abscissa moment vanish. Assume correct signs when the normalized difference exceeds \(C n^{3/4}\) in absolute value. It suffices to give this guarantee uniformly on the sampled queries, allowing arbitrary decisions inside the margin. A weaker joint condition is a fixed positive fraction of complete 63-band packets good for all band pairs and subsequent probes, with the tested two bands chosen independently of that event. These are guarantees for this sampling law. Accuracy on an arbitrary positive fraction of isolated four-point samples could miss every useful pair in the wide case. Fresh independent bounded-error calls on the good probes can be amplified.

## What one crossing contains

The wide front covers \(p\sqrt x\) for the least prime \(p\mid n\). The narrow front does so when \(\Omega(n)\ge7\), since then \(p\le n^{1/7}\). In the applicable construction the mesh gives an actual factor pair each of whose operands is between \(25/26\) and \(26/25\) times \(n\sqrt x\). Every minimizing pair is at least as close to the square root in logarithmic distance. Both operands are strictly smaller than \(n\). Orient the pair as \((nD/e,\ell e)\); then \(e=s d\), with \(s\mid D,\ d\mid n,\ 1<d<n\). Its height line and its allowed slope parameter are
\[
               nD/e+S e x,\qquad
               (25/26)D/\sqrt x\le e\le(26/25)D/\sqrt x .
\]
The intervals of possible \(e\)'s in adjacent bands have a fixed gap times \(D\), because \(6/5>1.01(26/25)^4\). The real lower envelope has at most \(\tau(nD)\) active lines. For each band, the probability that the selected cell meets a switch is \(O(\tau(nD)L^2/G)\). Indeed prime counts on the whole fixed band and Cauchy–Schwarz give \(\gg S\lfloor S/G\rfloor/L^2\) eligible ordered pairs in its cells; a switch spoils \(O(\lfloor S/G\rfloor^2)\) pairs. Discarding very close pairs costs \(O(S(1+\lfloor S/G\rfloor/L^3))\). All constants may depend on the fixed bands. In the low-multiplicity case \(\tau(n)\le2^6\); in the narrow case the elementary \(\tau(n)=n^{o(1)}\) suffices. Thus with probability \(1-o(1)\) every required secant is a genuine line, even if all 63 bands are drawn conceptually first.

For two such lines, with native divisors \(d_i,d_j\), the crossing is
\[
                   Z=\frac{D^2}{e_i e_j}
                    =\frac{D^2}{s_i s_j d_i d_j}.
\]
It lies in a fixed positive compact subinterval of \((0,1)\). The unnormalized difference is \(S(e_i-e_j)(z-Z)\), with slope magnitude \(\gg n\) and known orientation. At \(0\le z\le1\) its coefficients have absolute sum \(O(G L^3)\) by the within-band spacing. Bisection with outward padding locates \(Z\) to relative error \(O(\rho)\), where
\[
                        \rho=(1+C)G L^3 n^{-1/4}.
\]
Each sign is valid outside an interval of radius a fixed constant times \(\rho\) about the true crossing. An erroneous comparison inside it can leave the true crossing no farther than that radius from the retained bracket. This proves the stated guarantee after \(O(L)\) steps. Alternatively, a direct crossing reading of this accuracy suffices.

If \(\Omega(n)\le6\), the proper native divisors take at most \(2^6-2=62\) values. Among 63 true lines two share the same \(d\). A uniformly chosen band pair has probability at least \(1/\binom{63}{2}\) of having that property on every complete true-line packet. In the wide run, try the \(O(L^2)\) ordered front-divisor pairs. For a correct choice \(d=D/\sqrt{s_i s_j Z}\) lies in a relative \(O(\rho)\) window. Reflect above \(\sqrt n\). All required unknown-divisor blocks of modulus \(n\) cost \(O((1+n^{1/4}\rho)\operatorname{poly}(L))\), polynomial for \(G=L^5\).

If \(\Omega(n)\ge7\), take the narrow run and any two bands. For a correct front guess,
\[
          g=\frac{D^2}{s_i s_j Z}=d_i d_j\mid n^2,\qquad
                  1<g\ll D^2\le n^{36/125}.
\]
In particular \(g<n\) for large \(n\), and every divisor \(1<h<n\) of \(n^2\) gives \(1<\gcd(h,n)<n\). The overlap of factors of \(d_i,d_j\) needs no test. Use the short-window algorithm with the public modulus **\(n^2\)**. On a band \(2^j\le h<2^{j+1}\) the block length is comparable to \(2^{j^2/\operatorname{bitlength}(n^2)}\). A relative \(O(\rho)\) window up to \(O(n^\alpha)\), \(\alpha=36/125=.288\), meets at most
\[
                O\bigl((1+\rho n^{\alpha-\alpha^2/2})\operatorname{poly}(L)\bigr)
\]
such blocks. Here \(\alpha-\alpha^2/2=.246528<.249=1/4-1/1000\). Thus the narrow scan is also polynomial. The unknown-divisor algorithm applies to integer moduli with repeated primes; it lists integer roots and verifies divisibility. [Divisor-window proof](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md).

In either run cap bisection and its padded width, clip to the fixed positive crossing range, bound the candidate divisor windows by the stated domains even on wrong guesses, and return only verified proper divisors. Alternate the two runs and recurse on verified splits; a finite trial-division fallback covers small sizes. This yields expected polynomial work in addition to polynomially many adaptive comparisons in total. A comparison algorithm with uniform \(L_n[1/4,O(1)]\) cost on the specified law would therefore give complete factorization at that cost. The reduction does not evaluate those signs on the unfactored inputs.

## Two specified bands and a front consisting of powers of three

There is another law on which a fixed positive fraction of good **four-point** packets suffices in each applicable run. It uses the bands \(I=[1/64,1/48]\) and \(9I\). It also avoids both the compact-front construction and guessing a pair out of 63 bands. Throughout this alternative strip all native primes through \(100 L^8\) by trial division. This costs polynomial bit work. Assume the remaining composite is sufficiently large.

In the low-multiplicity run set \(D=3^a\) so \(L^8\le S=n/D<3L^8\). On \(I\cup9I\), choosing the power of three nearest in logarithmic distance to \(p\sqrt x\), for the least native prime \(p\), gives a divisor of \(D\). The endpoints allow this since \(p\sqrt x>1,\ p\le\sqrt n\), and \(D\gg\sqrt n\). Both operands of the resulting real candidate are within a factor \(\sqrt3\) of \(n\sqrt x\). Thus the larger operand at a minimum is at most \(n\sqrt{3(9/48)}=3n/4\). The continuous envelope has the same bound even when \(Sx\) is not an integer.

Any minimizing \(e\mid nD\) in either band is \(e=3^j d\) with \(d\mid n\). The operand bounds force \(1<d<n\) since \(Sx>1\). They also give \(4D/3\le e<14D\). If \(j=0\), then \(e=d\le n/p<3D/100\); if \(j=a\) then \(d=e/D<14<p\). Hence both \(3e\) and \(e/3\) are available. Write \(f_e(x)=nD/e+Sex\). The identity \(f_{e/3}(9x)=3 f_e(x)\), applied from each band's minimizers in both directions, proves the exact envelope identity
\[
                              F(9x)=3F(x),\qquad x\in I.
\]
In particular, wherever the low winning line is \(e\), the corresponding high winning line is \(e/3\); they carry the same native divisor. The measured arguments are four genuine primes. None is defined by multiplying another prime by nine.

Here is an elementary way to find the four primes. Divide \(I\) into \(G\) equal cells. Require a legal prime in each of the two outer quarters of \(S\) times each cell and of \(9S\) times each cell. Take the largest dyadic \(G\le L^2\) passing all tests, using a sieve through \(9S/48\). Threshold boundaries can be made half-open. Every such prime is coprime to \(nD\) for large inputs after the stated stripping. For each fixed dyadic \(G\), the ordinary prime number theorem on finitely many fixed relative intervals proves eventual success, uniformly for \(L^8\le S<3L^8\). Hence the chosen \(G\) tends to infinity. If no grid succeeds, a trial-division fallback covers the finite exceptions. Choose a uniform cell and one prime uniformly from each of the four resulting outer quarters. The input sizes and all sieve work are polynomial in \(L\).

When \(\Omega(n)\le6\) there are at most 64 native divisors. For any one \(d\), the range \(4D/3\le3^j d<14D\) admits only a bounded number of \(j\)'s. Thus only \(O(1)\) low cells meet a switch, with both cells included at a shared boundary. With probability \(1-O(1/G)\), both secants are true and the crossing is \(Z=3D^2/e^2\). Every such packet is useful, so an arbitrary fixed positive fraction of jointly accurate four-height packets still suffices. The spacing of the two primes in each band is \(\gg S/G\), so bisection locates the crossing to relative \(O((1+C)G n^{-1/4})\). For each \(j\le a\), search the relative window for \(d=D\sqrt{3/Z}/3^j\) with modulus \(n\), reflecting above \(\sqrt n\). This costs polynomial bit work even if the winning \(d\) is composite.

In the high-multiplicity run take the least \(D=3^a\) with \(D^7\ge n\), so \(n^{1/7}\le D<3n^{1/7}\). Use fixed subbands \([1/64,17/1024]\subset I\) and \([23/128,3/16]\subset9I\); their minimum high-to-low ratio is \(184/17>9\). Draw two prime pairs independently in their respective subbands by the earlier same-cell rule with \(G=\lceil n^{1/1000}\rceil\). For \(\Omega(n)\ge7\) the nearest-power mesh is again available since \(p\le n^{1/7}\) and \(\sqrt3 p\sqrt x<D\). All optimal operands remain below \(n\). The allowed slope ranges \([D/\sqrt{3x},\sqrt3 D/\sqrt x]\) are now strictly separated by a fixed multiple of \(D\). The cell-switch estimate applies with \(\tau(nD)\le(a+1)\tau(n)\). On the true-line event every band pair works. Guess the two powers of three and search for \(d_i d_j\mid n^2\) as before. This time \(\alpha=2/7\) and \(\alpha-\alpha^2/2=12/49<.249\). Both alternative runs use the same two displayed bands, with different explicit sampling laws. Their marginal requirements concern accuracy on all successive probes on a good packet; separate correctness probabilities for unrelated probes do not imply that guarantee.

## Comparisons whose signs can already be evaluated

For a rough semiprime \(n=pq\) in the low-multiplicity power-of-three run, the exact switches themselves are public. Use the **literal** real prime argument \(t=Sx\) in this paragraph. The same interior estimates hold on the entire interval \(S[1/64,3/16]\). In it, the only minimizing slopes are \(p3^j\) and \(q3^k\). In logarithmic slope these two progressions strictly interlace; their residues modulo \(\log3\) differ since \(p/q\) is not a power of three. Truncation at \(0\le j,k\le a\) introduces no extra gap around a winner. Indeed any slope in the relevant range, or within a factor three of it, has both exponents available when attached to either native prime: both primes exceed \(100L^8\), both are at most \(n/p_{\min}<3D/100\), and the slope ranges from \(4D/3\) to \(14D\). The constant endpoints are thus interior for large inputs. Pure allocations cannot win anywhere in the interval.

Two adjacent slopes \(e,e'\) switch at \(t=nD/(ee')\). Since they carry opposite native primes, this is a power of three. Successive products of neighboring slopes differ by exactly a factor three, so all powers of three interior to the range are actual switches. If \(e_i\) is the slope on \((3^i,3^{i+1})\), then
\[
                 e_i e_{i+1}=nD/3^{i+1}, \qquad e_{i+2}=e_i/3 .
\]
These statements apply when the intervening switches lie inside the range, including its partial end cells. Thus if \(i<j\) differ by an odd integer, the two physical lines cross at the public coordinate \(3^{(i+j+1)/2}\). Their orientation follows from \(e_i>e_j\), so every comparison between secants lying wholly in those two cells can be answered exactly from its abscissae. Such a crossing supplies only a public product.

There is a more general formula for queries spanning switches. In a window with consecutive switches \(3^{i+1}\) and \(3^{i+2}\), put \(\Delta_0=e_i-e_{i+1}>0,\ \Delta_1=e_{i+1}-e_i/3>0\). Every slope drop in the window is one of these times a known power of three, by the second recurrence. For any compensated coefficients \(c_h\) at literal arguments \(t_h\), apply the slope-jump formula with kernel \(K(t)=\sum_h c_h(t_h-t)_+\). The signed comparison is exactly \(-A\Delta_0-B\Delta_1\), where \(A,B\) are obtained by summing \(K\) times the known powers of three on the two parities of switches. Only switches between the extreme probe arguments contribute. If all contributing coefficients have one sign after this grouping, or only one switch contributes, the physical sign is known, including the zero case. Opposing coefficients may instead test the unknown slope-drop fraction \(\theta=\Delta_0/(\Delta_0+\Delta_1)\). Because \(\Delta_0+\Delta_1=2e_i/3\), it obeys
\[
                     e_i^2=\frac{nD/3^{i+1}}{1-2\theta/3}.
\]
The denominator lies between \(1/3\) and \(1\). Consequently absolute precision \(n^{-1/4}\operatorname{poly}(L)\) on \(\theta\) suffices for the same divisor-window readout. Knowing all switch positions determines the two coefficients \(A,B\); it leaves the relative sizes of consecutive slope drops to be obtained.

## Checks with known answers

The first construction was tested on one 406-bit product of five primes and on two inputs with seven prime factors counted with multiplicity, of 955 and 878 bits. Across all \(\binom{63}{2}=1,953\) intersections on the first input, 104 pairs carried the same native divisor. In the combined fixed fixtures 424 padded bisection brackets retained their true intersections, allowing deliberately incorrect decisions inside the permitted margin. On the seven-distinct-primes input a recovered product divided \(n^2\) without dividing \(n\). Independent lattice-reduction runs on three 256-integer blocks recovered such roots and agreed with direct enumeration. The two large finite fronts covered their actual least native primes but did not meet the asymptotic universal \(A n^{1/7}\) stopping bound at those sizes. These fixtures use known factors to grade heights and crossings. They do not supply the measurements.

A separate 239-bit power-of-three fixture used \(D=3^{110}\) and \(G=32768\). All 131,072 required outer quarters contained an admissible prime. On 16 seeded packets the graded slopes were \(e,e,e/3,e/3\), and 16 direct scans using finely rounded crossings returned a verified native divisor. Those scans used substantially finer rounding than the comparison-margin theorem requires and do not benchmark its full-width lattice cost.

On that same input a separately registered test predicted the signs before loading the grading primes. There were four active ternary intervals in the stated range and four opposite-orientation interval pairs. The 28 predicted signs on those pairs matched the physical secants, including all four ties. A wider check on the same input gave 63 matching signs across nine opposite-orientation pairs. Reuse of the input and overlap of the two ranges preclude treating these as independent population trials.
