# Factor recovery from comparisons of first-cutoff secants

Alexander Kolpakov — Thanksgiving 2026

For an odd nonsquare integer \(w\), let \(J(w)\) be the minimum of \((u+v)/2\) over positive factor pairs \(uv=w\). We give an all-input factoring reduction that uses one-bit comparisons of four first cutoffs at a time. Each comparison has rational coefficients with zero sum and zero first moment. A comparison may give either answer when its margin is small. Its acquisition from the unfactored inputs remains open.

## The comparison and the recovery theorem

Let \(n\) be the residual integer to split, \(L=\operatorname{bitlength}(n)\), and \(D\) a public factored multiplier. Put \(S=n/D\), \(x=\ell/S\) and \(F(x)=2J(nD\ell)\), with \(\ell\) a prime coprime to \(nD\). The reduction samples two primes in each of three fixed bands for \(x\),
\[
 I_1=[.08,.085],\qquad I_2=[.16,.17],\qquad I_3=[.32,.34].
\]
Decimals here denote exact rationals. Write \(l_i(z)\) for the line through the two sampled values of \(F\) in band \(i\), evaluated at a public rational \(z\). To compare \(l_i(z)\) and \(l_j(z)\), form their difference as a linear combination of the four values of \(F\) and divide the coefficients by their sum of absolute values. The resulting weights \(c_a\) have \(\sum |c_a|=1\), \(\sum c_a=0\), and \(\sum c_a x_a=0\). Equivalently the test compares the means of two positive two-point laws with the same barycenter when \(z\) is between the inner sample points of the two bands. The general four-point definition also applies at exterior trial points.

**Theorem.** Suppose the sign of this normalized comparison is available whenever
\[
                  \left|\sum_a c_a F(x_a)\right|> C n^{3/4}
\]
for a fixed constant \(C\). It suffices to have this guarantee on a fixed positive fraction of the six-prime packets in each applicable sampling law below, simultaneously for the trial points in a packet. On the remaining packets arbitrary answers are allowed. A probabilistic comparison on a good packet suffices if fresh calls are correct with probability at least \(2/3\) at every adaptively queried test outside the margin. Then complete integer factorization requires polynomial expected work and polynomially many comparisons, in addition to their cost. Every written argument has \(O(\log n)\) bits. A uniform \(L_n[1/4,O(1)]\) comparison algorithm preserves that resource bound for the full factorization.

The data may alternatively be six readings of \(A+Bx+\lambda F(x)\) on a packet, each with absolute error at most \(|\lambda| C n^{3/4}\), for arbitrary common \(A,B\) and \(\lambda\ne0\). Neither the offset nor the gain is needed. In this formulation the reading lengths and their manipulation are charged. Multiplicative accuracy relative to the entire shifted reading would be a different contract. The six-reading reduction only needs the stated joint event on a positive fraction of packets. Marginal guarantees with arbitrary dependence need not provide this event.

## Producing separated active lines

After primality, perfect-power and small-prime tests, use the enumerable squarefree front from the coarse-cutoff construction. In its wide version, \(A_0\sqrt n\le D\le n^{2/3}\); in the shorter version, \(A_0 n^{1/3}\le D\le n^{2/5}\), where \(A_0=9867\). There are \(O(L)\) divisors of \(D\). For each real \(y\in[A_0,D/A_0]\), one can find a divisor of \(D\) in \([25y/26,y]\). Generation and listing cost polynomial expected bit work. The wide front is used for semiprimes, the short front for inputs with at least three prime factors counted with multiplicity. The algorithm alternates the two without needing to recognize these classes. All gcd exits are verified. [Compact-front proof and source](https://github.com/sashakolpakov/wimmelbilder/blob/a8a7a062236fa6acfa7f4dafcd38c8912e7203a6/research/2026-12-12-134022-721260Z-hourly-6658d0697cb1/factor-recovery-from-coarse-first-cutoffs-with-distinct-prime-padding.md).

If \(p\) is the least prime factor of \(n\), apply the mesh at \(y=p\sqrt{x}\). The small-prime preprocessing ensures the lower endpoint, and the applicable front ensures the upper endpoint. Writing \(k=D\ell\), this gives a pair \(((n/p)b,pk/b)\) with both operands in the ratio interval \([25/26,26/25]\) times \(\sqrt{nk}=n\sqrt{x}\). Any minimizing pair is at least as close to the square root in logarithmic distance, by strict monotonicity of the hyperbolic cosine on the positive axis. In particular both its operands are less than \(n\) in all three bands.

Exactly one operand contains \(\ell\). Orient the pair as \((d,e\ell)\), so that \(de=nD\). On primes in the bands,
\[
      F(x)=\min_{de=nD}(d+Se x).
\]
The real envelope on the right extends the function for purposes of counting its linear pieces. It has at most \(\tau(nD)\) pieces. Every active \(e\) satisfies
\[
       (25/26)D/\sqrt{x}\ \le e\le (26/25)D/\sqrt{x}.
\]
The three allowed slope intervals are disjoint by fixed margins. For an active line from each band we have \(e_1>e_2>e_3\), each adjacent difference is bounded below by a fixed multiple of \(D\), and each \(d_i=nD/e_i\) is a fixed fraction of \(n\). Also \(1<\gcd(e_i,n)<n\), since otherwise one operand of the original pair would be a multiple of \(n\).

In each band use cells of integer-prime argument width \(h=\lfloor S/G\rfloor\), cutting the last at the boundary. In the wide version take \(G=L^5\); in the short version take \(G=\lceil n^{1/200}\rceil\). Choose a uniform cell and two uniform slots in it, using dummy slots for boundary cells. Retain distinct primes, in order, separated by at least \(h/L^3\). Exclude primes dividing \(D\) and handle a native gcd as above. Select the three pairs independently. Cell indices are sampled as binary integers, with no pass over the \(G\) cells.

Here is the probability calculation for sufficiently large \(n\). Ordinary prime counts on each entire fixed-relative band give \(P\gg S/L\) admissible primes. Removing the primes of \(nD\) changes this count by \(O(L)\). A band has \(O(G)\) cells. Cauchy–Schwarz gives \(\gg Sh/L^2\) ordered distinct prime pairs in the same cell. The near-diagonal pairs discarded by the spacing requirement number \(O(S(1+h/L^3))\). Thus the pair draw succeeds in polynomial expected time and is uniform over its eligible pairs. A cell meeting a breakpoint of the real envelope contributes at most \(O(h^2)\) pairs, with two boundary cells charged for a breakpoint exactly on an endpoint. The chance of meeting such a cell is
\[
                         O(\tau(nD)L^2/G)=o(1).
\]
For a semiprime \(\tau(nD)=O(L)\); in the short version use the elementary \(\tau(n)=n^{o(1)}\). With probability \(1-o(1)\) all three sampled secants are actual factor-pair lines. This conclusion uses no independence between a comparison device's good packets and the breakpoint event. A positive fraction of good packets still have all three required lines. The estimates are uniform over the allowed public \(D\).

## Recovering a divisor from three horizontal coordinates

When the sampled pairs lie on their respective lines, their intersection abscissae in the normalized coordinate are
\[
 x_{ij}=\frac{d_j-d_i}{S(e_i-e_j)}
        =\frac{D^2}{e_i e_j},\qquad
            e_2=D\sqrt{\frac{x_{13}}{x_{12}x_{23}}}.                 \tag{1}
\]
All three abscissae stay between fixed positive constants and below \(1\). A crossing between two sampled lines can be measured without observing the envelope at their intersection. A third branch may be below both there.

For \(0\le z\le1\) the sum of the absolute values of the four *unnormalized* test coefficients is at most \(C_1 G L^3\), since each pair in the normalized coordinate has spacing at least \(c/(G L^3)\). The unnormalized difference on the true lines is exactly \(S(e_i-e_j)(z-x_{ij})\). Its slope has magnitude at least \(c_1 n\). Hence the normalized sign is correct outside a horizontal interval of radius
\[
                      \rho=C_2(1+C)G L^3 n^{-1/4}                   \tag{2}
\]
around the crossing. The constants are absolute apart from the displayed dependence on the input error contract. For six noisy affine-shifted readings, the same reasoning holds after a common orientation sign; a comparison at \(z=0\) fixes that orientation for large inputs. Overall sign reversal has no effect on the crossing positions. Bisection for \(O(L)\) steps, with outward padding by \(\rho\) at the end, suffices: each comparison is consistent with the true point to within \(\rho\), and the distance from the point to the retained interval never exceeds \(\rho\). An equivalent implementation retains overlapping brackets. Independent stochastic comparisons can use \(O(\log(2L))\) repetitions per trial, with a union bound over the three adaptive searches. Use the same preassigned work caps on every packet, including those that yield arbitrary answers. Fixed finite initial sizes may be covered by an interleaved trial division.

Intersect the three resulting intervals with the known positive compact range before dividing. If they are \([a,b],[c,d],[f,g]\) for \(x_{12},x_{13},x_{23}\), the middle slope parameter lies in
\[
          \left[D\sqrt{c/(bg)},\ D\sqrt{d/(af)}\right].
\]
The logarithmic width is \(O(\rho)\); rational arithmetic and outward integer square roots suffice. For each \(s\mid D\), search for \(v\mid n\) with \(sv\) in that interval. For the true \(e_2\) there is such a proper \(v\): since \((n,D)=1\), take \(s=(D,e_2)\). Reflect an interval above \(\sqrt n\) by \(v\mapsto n/v\). In a band \([2^j,2^{j+1})\) this takes \(O(1+2^{j-j^2/L}\rho)\) aligned unknown-divisor blocks, each handled in polynomial bit work. In the wide construction the worst band factor is \(O(n^{1/4})\), which pays for (2) with polynomial overhead. In the short construction \(v\le e_2=O(n^{2/5})\), so the band factor is at most \(O(n^{6/25})\). Its product with (2) is \(O(L^3 n^{-1/200})\). Output only verified proper divisors and recurse. [Divisor-window algorithm and integer root verification](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md).

There is a two-band version if the vertical gain is known. The difference \(Z=e_1-e_2\) of the two slopes in the original prime coordinate and the opposite intercept difference \(W=d_2-d_1\) survive arbitrary affine drift. The identity \(e_1e_2=nDZ/W\) and the quadratic formula recover both parameters. The third band in (1) eliminates the gain itself.

## What a widened product can return

A direct replacement of exact equality by a narrow interval of native products has a test on these same inputs. Take a balanced semiprime \(n\) and use the wide front. Find a public divisor \(a\mid D\) within a fixed relative factor of \(L^4\) using its mesh. Choose the nearest odd integer \(u\) to \(a/\sqrt{x}\), and the nearest odd integer \(v\) to \(n/u\). The actuated operands \(X=(k/a)u,\ Y=av\) are positive odd integers with \(k\mid XY\). They satisfy
\[
   0<|uv-n|\le u=O(L^4),\qquad
   (X+Y)/2\le \sqrt{nk}+O(n/L^8+L^4).
\]
Indeed \(X/\sqrt{nk}=1+O(1/a)\), and replacing the real partner \(nk/X\) by \(Y\) costs at most \(a\). The half-sum excess of the exactly matched real partner is quadratic in that relative displacement. For large balanced inputs \(1<u<P^-(n)\), so the residual cannot vanish. It is smaller than \(P^-(n)\), and consequently both native operands are coprime to \(n\). All steps are polynomial in \(L\).

For a uniform prime in one entire band the probability that a true operand has logarithmic displacement less than \(L^{-3}\) from \(\sqrt{nk}\) is \(O(L^{-1})\). Orient its prime-free operand as \(d\mid nD\). Each such \(d\) allows at most \(O(1+SL^{-3})\) prime slots, and there are \(O(L)\) possible \(d\) and \(\gg S/L\) eligible primes. Away from this event the exact half-sum exceeds \(\sqrt{nk}+c n/L^6\). Thus the explicit relaxed pair undercuts the true minimum by more than the \(n^{3/4}\) measurement tolerance on a fraction tending to one. This test concerns the relaxed minimum under the sole extra product restriction \(k\mid XY\) and the uniform single-prime law in a band. Signed corrections that isolate equality, jointly addressed native operands and the four-point comparator itself require their own analysis.

### Balanced and coprime native operands at a supplied address

There is also a polynomial-bit construction when both native operands must be balanced and coprime, for moduli and sieving limits of polylogarithmic size. More generally write \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\). For every given modulus \(M\le\exp(O(Q))\), two prescribed unit residues modulo \(M\), and roughness limit \(z\le\exp(O(Q))\), the following construction takes \(\exp(O(Q))\) bit operations. The native operands \(u,v\asymp\sqrt n\) have the specified residues and have no prime divisor at most \(z\). Both \((u,v)\) and \(((k/a)u,av)\) are coprime pairs. Their native product satisfies
\[
                     0<n-uv\le n^{1/4}\exp(O(Q))<n^{1/3}
\]
for sufficiently large \(n\). Their actuated half-sum again falls below the true cutoff by more than the measurement tolerance for a fraction tending to one of the uniform band primes on balanced semiprimes. This construction uses the elementary difference-of-squares geometry of almost squares with an adjustable rational slope. [Chan, *Finding Almost Squares*](https://arxiv.org/abs/math/0502199).

Take \(a\mid D\) just below \((4/5)\sqrt k\) using the mesh, put \(b=k/a\), and choose a power of two \(S_0\in[L^4,2L^4)\). Take the odd integer \(R\) nearest to \(S_0a/b\), so \((R,S_0)=1\) and \(R\asymp S_0\). Put \(P=\operatorname{lcm}(2,M)\) and lift the two specified residues to odd units \(A,B\pmod P\). Let \(D'\) be the largest divisor of \(RS_0\) coprime to \(P\), found by repeated gcd division. Take the first integer \(j>2\sqrt{RS_0n}\) in the class \(S_0A+RB\pmod P\) which is coprime to \(D'\). One occurs within \(P RS_0\) by imposing \(j=1\pmod {D'}\). The line \(S_0u+Rv=j\) with these native addresses is nonempty by Bézout; its integer solutions advance by \((PR,-PS_0)\).

Write \(h=2S_0u-j\), so \(4RS_0uv=j^2-h^2\). Start with the first allowed \(h>h_*:=\sqrt{j^2-4RS_0n}\), advancing by \(2PRS_0\). Test the first \(T\) slots as specified below. Since \(h_*=O(n^{1/4}(RS_0)^{3/4}\sqrt P+P RS_0)\), throughout these slots
\[
 n-uv=O(PT h_*+P^2 RS_0 T^2),\qquad
 u/\sqrt n=\sqrt{R/S_0}+O(n^{-1/4}\exp(O(Q)))
\]
for \(T\le\exp(O(Q))\). In particular \(u\) lies between \(.7\sqrt n\) and \(.9\sqrt n\), and \(v\) between \(1.1\sqrt n\) and \(1.5\sqrt n\) for large \(n\). The actuated operand \(bu\) is within a multiplicative \(1+O(L^{-4})\) of \(\sqrt{nk}\). Since the native residual is negative, its partner \(av\) is smaller than \(nk/(bu)\), so the half-sum is at most \(\sqrt{nk}+O(n/L^8)\). Nonzero residual smaller than the least prime factor of the balanced input proves \((uv,n)=1\).

For completeness put \(Z=\max(z,L^3)\). In the consecutive slot index each odd prime forbids at most two residues through divisibility of \(uv\). Primes of \(P\) forbid none. At primes dividing \(RS_0\) outside \(P\), the choice of \(j\) keeps the constant operand residue nonzero. The prime two is already excluded. This is a sieve of dimension at most two: for squarefree \(d\) the divisible count differs from its CRT density times \(T\) by at most \(2^{\omega(d)}\), and the surviving density product for primes through \(Z\) is \(\gg 1/\log^2(2Z)\) by the Mertens product bound. Use the lower-bound fundamental lemma at level \(Z^s\) with a sufficiently large fixed \(s\). The total endpoint error is \(O(Z^s(1+\log Z))\), since \(2^{\omega(d)}\le\tau(d)\). Taking \(T=\lceil Z^{s+3}\rceil\) gives \(\gg T/\log^2(2Z)\) surviving slots uniformly. [Kurlberg, Lester and Rosenzweig, Theorem 2.2](https://kurlberg.github.io/eprints/2dscar.pdf#page=9).

A common prime of \(u,v\) divides \(j\). As \(k=ab\) is squarefree, extra primes that can spoil coprimality of the actuated pair divide \(k\). Each prime greater than \(Z\) dividing \(jk\) excludes at most \(O(1+T/Z)\) slots: a constant operand residue at a prime of the step is already a unit. There are \(O(L)\) such primes, so the deletion is smaller than the survivor count. The algorithm finds a pair by scanning the slots with small-prime tests and gcds; it requires no factorization of \(j\). Thus even a test using all subexponential unit addresses one at a time can encounter explicitly constructed spurious balanced pairs at the cubic-root strip width. An estimate formed by signed cancellation across such addresses or widths is a distinct measurement.

### Two public sign probes distinguish the relaxed minimum

The same construction tests the compensated measurement itself. In the balanced semiprime law let \(F_H(x)\) be twice the least actuated half-sum with \(|uv-n|\le H=\lfloor n^{1/3}\rfloor\) and an available public allocation \((bu,av)\), \(ab=k\). Allow all allocations, or a menu containing the allocation from the preceding construction. One may require the balanced, coprime, rough and addressed native operands just described. Modify \(S_0\) to have size \(L^{10}\), which leaves the cost and the \(n^{1/4}\exp(O(Q))\) native residual bound unchanged. The upper half-sum error becomes \(O(n L^{-20})\). Conversely AM–GM gives \(F_H(x)\ge 2\sqrt{k(n-H)}=2n\sqrt x-O(H)\). Uniformly over the allowed unit addresses, including a different choice at every queried prime, we therefore have
\[
                         F_H(x)=2n\sqrt x+O(n L^{-20}).
\]
This pointwise conclusion alone would allow an affine error to cancel. The following pair of public probes checks what survives that cancellation.

Let \(c_i,c_j\) be the public left endpoints of two selected cells in normalized coordinates, and put \(g=\sqrt{c_i c_j}\), \(G=L^5\). Use the two probes \(\lfloor Gg\rfloor/G\pm2000/G\), which fall strictly between the two bands for large inputs. Each relaxed secant differs from its smooth secant for \(2n\sqrt x\) by \(O(nL^{-12})\) on \([0,1]\), by the pair-spacing bound. The smooth secant in band \(i\) differs from the tangent at \(c_i\) by less than \(30n/G\) there, by the mean-value theorem and the bounded second derivative on the bands. The two smooth tangents intersect at \(g\), and their slope difference exceeds \(n/2\) for the stated bands. Thus the signs for the two relaxed extrapolations are opposite at the two probes, in the orientation determined by the bands.

Condition on the second prime pair. If it lies on one true line, it fixes \(e_j\). The first band allows at most \(\tau(nD)=O(L)\) possibilities for \(e_i\). Each potential true crossing \(D^2/(e_i e_j)\) is then fixed. The derivative of \(\sqrt{c_i c_j}\) in \(c_i\) is bounded above and below by positive constants, so at most \(O(1)\) first-band cells put \(g\) within \(2010/G\) of each candidate. Each cell has probability \(O(L^2/G)\) under the retained-prime-pair law, by the total pair count and the per-cell bound \(h^2\). Including both possible failures of single-line sampling costs another \(O(L^3/G)\). Consequently, except with probability \(O(L^{-2})\), both probes give the same true sign. At each one its normalized true margin is \(\gg n/(G^2 L^3)=n/L^{13}\) up to an absolute constant, which exceeds \(Cn^{3/4}\) for every fixed \(C\) and sufficiently large inputs. At least one of two precomputable, equal-barycenter tests therefore has the wrong sign if the cubic-width relaxed minima are substituted. The proof applies to each of the three band pairs, jointly by a union bound. It concerns the minimum statistic; other uses of the sampled distribution require a separate analysis.

## Finite checks

On seven small physical fixtures, including repeated native primes, the six-reading decoder with an unknown negative gain and an affine offset recovered a factor on five of seven preassigned prime selections with exact readings. With the error alternating in sign across the six readings at magnitude \(\lfloor n^{3/4}\rfloor\) within each packet it recovered three; with seeded bounded errors it recovered four. Five fixtures had a selectable packet with three appropriately separated factor-pair lines. Across those five, twenty bit-decoder runs using 123 comparisons each recovered a verified factor, with both global orientations and with deliberately wrong answers in a prescribed horizontal ambiguity band. This small menu uses a toy front and a proof-side grade for the selected runs. The two missed selections and inconclusive outputs are retained.

On a separate 239-bit balanced semiprime the public generator used the actual wide front and the first eligible same-cell pair in each of the three stated bands. Both orientations of 816 fine comparisons recovered a verified factor. At alternating full error \(\pm\lfloor n^{3/4}\rfloor\) the six-value interface produced an interval of 126-bit width containing the true 138-bit parameter; this broad interval was left unsearched. A separate rounded-crossing control used a lattice search and verified the recovered factor. The sign and scalar readings in these controls were supplied by the reference calculation.

Six deterministic tests on the published 161-bit wide front produced coprime-to-\(n\) relaxed witnesses below the exact cutoff by more than \(n^{3/4}\). The balanced construction was also tested on a 511-bit semiprime in three bands at moduli 1, 31 and 128, with native addresses whose product agrees with \(n\) modulo the auxiliary modulus. All nine pairs were coprime, rough through 4096 on the native operands, and had residual strictly between zero and \(n^{1/3}\) in absolute value. All nine actuated half-sums undercut the reference by more than \(n^{3/4}\). These controls check the two constructive alternatives and their scope. They do not supply the compensated sign on unknown native cutoffs.

On the 511-bit input a separate six-prime packet tested the two public probes for every pair of bands. The test enclosed each relaxed minimum between AM–GM and an explicit eligible witness, then propagated the bounds through the signed coefficients. The enclosures certified opposite relaxed signs at the two probes in each of the three cases; both exact signs agreed and both true margins exceeded the stated tolerance. The exact signs came from the held factorization, which was excluded from choosing the probes.
