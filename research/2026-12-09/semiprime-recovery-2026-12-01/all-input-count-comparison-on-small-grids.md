# Factoring from labeled triangular counts of modular squares

For a balanced semiprime, two positive counts at width comparable to \(\sqrt N\) suffice to identify a prime divisor. This note extends that reduction to every positive integer using \(O(\log N)\) explicit dilations. The new arithmetic input is a comparison between two sums of ordinary counts, or a sufficiently precise estimate of each count. Its cost is open. [Two-count semiprime reduction](factor-residues-from-fractional-window-counts.md)

## Counts and access

Write \(n=\lceil\log_2 N\rceil\), and let \(R_N(x)=\#\{z\bmod N:z^2=x\bmod N\}\). For a unit \(u\), define the nonnegative integer
\[
 K_u(y,B)=\sum_{0\le i,j<B} R_N(u^{-1}(y+i-j)).
\]
An arm has total mean \(B^2\) over a uniform start. It counts roots over the whole residue ring, including nonunits. The requested starts have the form \(y=t s^{-1}\bmod N\) for a public small prime \(s\) and a recorded uniform \(0\le t<s\).

The following numerical assumption suffices. Given \(N,u,y,B\), return \(K_u(y,B)\) to additive error \(B^{3/2}/256\) with probability at least \(2/3\) on that input, with independent fresh randomness. Assume a uniform cost bound across calls. A second sufficient assumption, which only requests a bit, appears below.

First remove small primes through \(\max(4096,100(n+1)^2)\) by trial division. Use polynomial-time primality testing. It remains to split an odd composite with least prime divisor \(p\) above that cutoff. The analysis targets \(C=N/p\), whose value the worker does not know. This choice works also on prime powers. Fixed finite input sizes can be handled directly.

## Using a few dilations to distinguish large denominators

Write \(e(z)=\exp(2\pi \mathrm{i}z)\) and use the Fourier coefficient normalized by \(1/N\) with a negative sign in the phase. A nonzero additive frequency reduced to \(a/m\), with \(m\mid N\), \(m>1\), \((a,m)=1\), has coefficient
\[
 \widehat{R_N}(a/m)=N^{-1}\sum_{z\bmod N}e(-az^2/m)
   =m^{-1/2}\overline{\varepsilon_m}(a/m)_{\!J},
\]
where \((\,\cdot\,/m)_J\) denotes the Jacobi symbol, and \(\varepsilon_m=1\) for \(m=1\bmod4\) and \(\mathrm{i}\) for \(m=3\bmod4\). The constant coefficient is one. Each numerator here is coprime to its own denominator. Reindexing \(R_N(x/u)\) multiplies this coefficient by \((u/m)_J\), including for nonsquarefree \(m\). This is the classical complete quadratic Gauss sum evaluation. [Demirci Akarsu and Marklof, equation (2.3)](https://people.maths.bris.ac.uk/~majm/bib/gauss.pdf)

Choose \(j=\lceil\log_2(4(n+1))\rceil\) independent uniform units \(d_1,\ldots,d_j\bmod N\); a proper gcd during these draws already splits \(N\). For \(e\in\{0,1\}^j\) form \(u_e=\prod_i d_i^{e_i}\bmod N\). For each \(b\in\{0,1\}^j\) consider the centered measurement
\[
 H_b(y)=2^{-j}\sum_e (-1)^{b\cdot e}\frac{K_{u_e}(y,B)}{B^2}
                     -\mathbf1_{b=0}.
\]
Elementary character orthogonality retains exactly those denominators \(m>1\) for which \((d_i/m)_J=(-1)^{b_i}\) for all \(i\). The same \(d_i\)'s are used throughout the trial. There are fewer than \(8(n+1)\) arms and just as many choices of \(b\). A numerical error of \(1/(256\sqrt B)\) per normalized arm causes at most \(1/(256\sqrt B)\) error in each \(H_b\). The weaker direct reading is the sign of \(H_b\), allowing either sign inside that band. This is a single comparison of two sums of positive counts with an explicit baseline in the \(b=0\) case.

The competing large denominators are \(N\) and \(N/p'\) for each distinct prime divisor \(p'\ne p\). Their prime-exponent parity vectors differ from that of \(C\). The differences are the single coordinate of \(p\), or the two coordinates of \(p,p'\), respectively. CRT gives independent uniform local Legendre signs for a uniform unit. Consequently, for any one competitor the probability of matching all \(j\) signs of \(C\) is \(2^{-j}\). A union bound over at most \(n\) competitors gives probability above \(3/4\) that \(C\)'s list of signs differs from all theirs. This includes the possibility that \(C\) is square and has only positive Jacobi signs. The worker tries every \(b\).

## Bounding every other denominator

Take a favorable width \(0.45C\le B\le0.55C\). Smoothing a numerator \(a/m\) multiplies its coefficient by \(|D_B(a/m)|^2/B^2\), where \(D_B(z)=\sum_{i=0}^{B-1}e(iz)\). For \(w=B\bmod m\), finite Parseval gives
\[
 \sum_{a=1}^{m-1}|D_B(a/m)|^2=w(m-w)\le m^2/4.
\]
Hence the absolute contribution from the entire denominator \(m\), uniformly in the start, is at most \(m^{3/2}/(4B^2)\).

After the successful separation, all remaining \(m\ne C\) in this measurement have \(m=N/v\) where \(v\) has at least two prime factors counted with multiplicity. Write \(k=\omega(N)\), \(X=kp^{-3/2}\). Summing over ordered tuples drawn from the \(k\) primes gives
\[
 \sqrt B\sum_{m\ne C\ {\rm retained}}\frac{m^{3/2}}{4B^2}
 \le \frac{p^{3/2}}{4(0.45)^{3/2}}\frac{X^2}{1-X}<0.00084 .
\]
Indeed \(k\le n\) and \(p>100(n+1)^2\). This estimate allows repeated primes in \(v\), handles all smaller denominators at once, and requires no random choice of start.

## Decoding and cost

At denominator \(C\), the frequencies \(\pm1/C\) both have modulus \(1/\sqrt C\) before smoothing. Their real sinusoid has amplitude at least \(0.48/\sqrt B\) on the favorable width. The absolute contribution of the other primitive numerators at \(C\) is at most \(0.266\) times this amplitude, by deleting the zero and the two leading terms from full-grid Parseval. Primitivity of the Jacobi character is unnecessary. Dropping nonunit numerators can only decrease the absolute tail bound. [Amplitude and sign-grid estimates](factor-residues-from-fractional-window-counts.md)

For \(y=t s^{-1}\bmod N\) and \(h=-C^{-1}\bmod s\), the leading phase in cycles is \(ht/s+t/(sC)\) plus a constant. For \(s\ge257\) and \(C>4096\) the total uncertainty relative to leading amplitude is bounded by
\[
       0.266+(0.00084+1/256)/0.48+2\pi/C<0.30 .
\]
Thus at \(|\cos(2\pi ht/s+\phi)|>0.30\) the comparison has the ideal sign. The real sign sequence consequently has Fourier coefficient of magnitude above \(0.52\) at \(\pm h\), even allowing a further \(1\%\) probability of wrong signs per grid. All other nonzero pairs have magnitude below \(0.48\). These are the same bounded-variation and Parseval estimates as in the two-count decoder.

Try powers of \(1.1\) rounded to integers up to \(N\) as widths, sharing the arms and labels over all choices of \(b\). In this general construction one can discard \(B<0.44\sqrt N\), since \(C=N/p\ge\sqrt N\). At a fixed width and \(b\), \(O(\log(s/\delta))\) independent labeled signs give the winning pair at modulus \(s\) with error probability at most \(\delta\). Squaring its inverse gives \(C^2\bmod s\). Collect primes \(s\) starting at 257 until their product exceeds \(N^2\), checking gcds along the way. Their sizes are \(O(n)\), and CRT gives the ordinary integer \(C^2\). Verify an exact square root and proper divisibility. Assign total decoder error at most \(1/4\) across the moduli of the correct guess. Incorrect guesses can only produce a verified split or a retry.

For the numerical interface, take independent medians at each arm to make the probability of any inaccurate reading in the polynomial-size trial at most \(1/16\). A uniform expected per-call cost bound also suffices by capping each call at a large constant times the bound before amplification. For the direct comparison interface, a uniformly bounded call returning the correct sign outside its band suffices; fresh pointwise success at least \(2/3\) outside the band can likewise be amplified. Each trial succeeds with constant probability, counting early gcds, separation, and decoding. Recursing on verified proper factors has \(O(\log N)\) nodes including multiplicity. Thus a uniform \(L_N[1/4,O(1)]\) implementation of either reading would give the same expected bound for complete integer factorization.

For distinct \(p<q<2p\), \(C=q\) and only a constant number of width guesses near \(\sqrt N\) are needed. The earlier positive two-arm identity also suffices there and avoids the larger signed family entirely. Publicly drawing \(u z^2\bmod N\) cheaply implements a record from an arm. The needed reading measures a fluctuation of order \(B^{3/2}\) in a count with mean \(B^2\). Acquiring this precision in quarter-exponent work remains the missing arithmetic step. [Computed portion of the balanced counts](partial-counts-on-fractional-square-grids.md)

## Two ordinary starts per bit

There is a second access condition with larger error tolerance and only two specified integer starts per bit. It applies both to the two positive semiprime arms and to the general projected counts above. Its guarantee is pointwise at these particular starts. The preceding random-grid condition allows errors averaged over grid labels.

On the successful sector and width we have, at every \(y\),
\[
 H_b(y)=M \cos(2\pi y/C+\phi)+E(y),\qquad
 M\ge0.48/\sqrt B,\quad |E(y)|\le0.266M+0.00084/\sqrt B .
\]
Here \(\phi=0\) or \(-\pi/2\) from the coefficient at \(+1/C\). Try both values. In the positive semiprime pair take \(H=(C_B-B^2)/B^2\), and omit the smaller-denominator error. Earlier factor-bit masks used binary phase decoding on labeled spectral powers. Here the measured quantities are ordinary root counts. [Previous binary quadrature](fixed-bin-factor-bit-readings.md)

Let \(P=N/C\), initially known to be odd. To lift a known \(r=P\bmod 2^{a-1}\), \(2\le a\le n\), set
\[
 y_a=\lfloor N/2^a\rfloor,\qquad \Delta=\lfloor B/2\rfloor,\qquad
 \theta=2\pi r/2^a+\phi .
\]
The two candidates for \(P\bmod 2^a\) differ by half a cycle. Use the reading at \(y_a\) if \(|\cos\theta|\ge|\sin\theta|\), with predicted sign \(\operatorname{sgn}\cos\theta\) for the smaller candidate. Otherwise use \(y_a+\Delta\), with predicted sign \(\operatorname{sgn}(-\sin\theta)\). Exact comparisons on dyadic octants suffice. Agreement chooses \(r\), disagreement chooses \(r+2^{a-1}\).

Indeed \(y_a/C=P/2^a+O(1/C)\), and the shift adds a quarter cycle to within \(0.025+1/C\) cycles. The chosen nominal projection has magnitude at least \(1/\sqrt2\). Its sign, adjusted by the unknown bit, is consequently the true sign with normalized margin at least
\[
 \sqrt B\,|H_b|
 \ge 0.48\big(1/\sqrt2-0.05\pi-4\pi/4096-0.266\big)-0.00084>0.1339 .
\]
Thus an error of \(0.1B^{3/2}\) in the centered weighted count still gives the correct bit. At \(a=n\) the residue specifies \(P\) itself. Check proper divisibility as above. All possible starts are public in advance, including those used after an incorrect guess. Pointwise sign success at least \(2/3\) beyond the band can be amplified independently. More generally, bias at least \(\eta\) above \(1/2\) there costs \(O(\eta^{-2}\log n)\) repetitions per sign, allowing \(\eta^{-1}=\exp(O(Q_N))\) if each reading also costs \(\exp(O(Q_N))\). No guarantee for an individual start follows from average accuracy over a different set of queries.

The [finite check](verify_dilated_square_count_layers.py) enumerates modular square records on five small inputs and verifies every sector at every start. Its independent integer reference follows from \(\mathbb E[R_N(x)\mid x\bmod m]=R_m(x)\): subtracting the proper-divisor layers recursively gives the exact additive layer for denominator \(m\). The check recovered the expected CRT squares for \(17\cdot23,\ 17^2\cdot23,\ 17\cdot23^2,\ 13\cdot17\cdot19,\ 23^3\). It also decoded each complementary factor from the ordinary dyadic starts and checked the \(0.1B^{3/2}\) margin by exact integer comparisons. The check supplies the favorable width, sector and phase from the test factors.

## One ordinary interval comparison per observation

The following version asks for the sign of a single *unweighted* count relative to a public threshold. Given \(u,x,B\), define the integer
\[
 K^{\rm box}_u(x)=\#\{0\le z<N: u z^2\bmod N\in[x,x+B)\bmod N\},
 \qquad S_u(x)=K^{\rm box}_u(x)-B .
\]
The width is at most \(N\), so the interval has \(B\) residues including wraparound. Conditional on being able to compare this one integer with the thresholds below at \(L_N[1/4,O(1)]\) cost, complete integer factorization has the same expected cost. Even a band of uncertainty of radius \(\sqrt B/128\) around each threshold is admissible.

To prove this, let \(v\) be uniform on \(0,\ldots,B-1\), let \(e\) be uniform on the dilation labels, and put \(\sigma_e=(-1)^{b\cdot e}\). At any fixed \(x\),
\[
 \mathbb E_{e,v}\,\sigma_e S_{u_e}(x-v)=B H_b(x).
\]
Choose one new public shift \(r\) uniformly modulo \(N\), shared by the entire trial and independent of the dilations. At \(x=r+y_a\) the shift adds \(2\pi r/C\) to the unknown constant phase. Try 256 evenly spaced phases. The nearest guess loses at most \(\pi/256\) in the cosine bound. At each selected start \(y\in\{y_a,y_a+\Delta\}\), the bit's signed mean \(BH_b(r+y)\) therefore still has magnitude above \(0.127\sqrt B\).

For every individual dilation \(u\), \(\mathbb E_r S_u(r)^2\le(n+2)B\) at a favorable width. Indeed different reduced additive denominators are orthogonal over \(r\). A denominator \(m>1\) contributes at most \(w(m-w)/m\le\min(B,m/4)\), with \(w=B\bmod m\) as before. The denominators \(N\) and \(N/p'\) together cost at most \((k+1)B\). The remaining sum, divided by \(B\), is at most
\[
        \frac{p}{1.8}\,\frac{(k/p)^2}{1-k/p}<1
\]
by the same ordered-prime-tuple bound and the original trial-division cutoff.

Let \(L=1000(n+1)^2\lceil\sqrt B\rceil\) and let \(\operatorname{clip}_L\) truncate a real number to \([-L,L]\). The clipping loss is at most \(S^2/(4L)\). For any of the at most \(2n\) possible starts \(y\), the expected loss averaged over \(r,e,v\) is at most \((n+2)B/(4L)\). By Markov's inequality and a union bound, with probability greater than \(0.975\) over \(r\), every one of these starts satisfies
\[
 \mathbb E_{e,v}\left|S_{u_e}(r+y-v)-\operatorname{clip}_L(S_{u_e}(r+y-v))\right|
 \le0.02\sqrt B .
\]
This is conditional on any fixed choices of the generators. It covers the successful width and every possible position used by the bit decoder there.

For one observation draw fresh \(e,v\) and a uniform integer \(A\in[-L,L)\). Request just the sign of
\[
              K^{\rm box}_{u_e}(r+y-v)-(B+A+\tfrac12).
\]
Multiply the returned sign by the known \(\sigma_e\). Since the count is integral, its exact sign averaged over \(A\) is \(\operatorname{clip}_L(S_{u_e})/L\). Thus the mean of the signed observation has the needed polarity with magnitude above \(0.10\sqrt B/L\). The threshold, interval and multiplier are all public. For sufficiently large inputs these thresholds are within \(o(B)\) of \(B\), since \(B\ge0.45\sqrt N\).

If the comparison is arbitrary in the stated gray band, midpoint counting shows that the signed-mean loss is at most \((2\sqrt B/128+1)/L\). For \(B\ge4096\) this costs at most \(0.03125\sqrt B/L\); smaller sizes can be handled directly. Outside that band, pointwise correctness with probability \(2/3\) can be amplified on the same query until its error is at most \(0.01\sqrt B/L\), at a cost of \(O(\log(n+1))\) calls. The signed mean still has magnitude greater than \(0.048\sqrt B/L=\Omega(n^{-2})\). An input-independent symmetric sign-flip channel with fixed error below \(1/2\) would simply rescale the exact mean.

Use \(O(n^4\log(n/\delta))\) fresh observations per bit to obtain the bit polarities with high probability. One may precollect both positions for every bit and then decode. Only polynomially many widths, sectors and phase guesses occur, and a putative split is verified by integer division. Constant success probability at the favorable choices and the earlier recursion prove the conditional cost. The decoder receives one reported count comparison per observation. Its proof gives the distribution of the required comparisons and leaves their arithmetic acquisition unpaid.

The finite check above also computes the expected signed comparisons at a fixed nonzero shift in each of its five examples. It sums the randomized thresholds exactly by the clipping formula and recovers the same five complementary factors from those expectations. As with its other tests, it enumerates the raw data for validation.
