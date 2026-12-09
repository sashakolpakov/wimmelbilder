# First-harmonic score coins for Menon lag progressions

Let \(n=pq\) for distinct odd primes with \(p<q\le Rp\), where \(R\) is fixed. Put \(s=\lceil\sqrt n\rceil\), \(W=n^{1/4}\), and take an even integer \(M\) between fixed positive multiples of \(n^{3/4}\). The smaller-prime Menon grid has size \(B=p-1\). For a written progression \(a,a+g,\ldots,a+(c-1)g\), with positive integer parameters and last member at most a binary horizon \(H\), define
\[
 z=z_B=\frac{\exp(2\pi i/M)}{B-(B-1)\exp(2\pi i/M)},\qquad
 F_{a,g,c}(B)=\frac1c\sum_{j=0}^{c-1}z^{a+gj}
       =z^a\frac{1-z^{gc}}{c(1-z^g)},\qquad
 S_{a,g,c}(B)=|F_{a,g,c}(B)|^2.                         \tag{1}
\]
These are the first-harmonic progression mean and its nonnegative score. The grid size is not supplied. An exact algorithm returns a bit of probability \(S_{a,g,c}(B)\); on every head it also returns a verified proper factor of \(n\). It may discover a factor on a tail and withhold it. The result is a score coin, not a sample from the physical trajectory or a scalar evaluation of its probability. [Progression characteristic function](periodic-lag-labels-for-two-menon-hitting-times.md#the-progression-average-of-each-harmonic)

Up to a polynomial in the written bit lengths, with constants depending on the fixed balance and period bounds, its expected work is at most
\[
 1+\frac{g}{W}+\frac{W}{c}
       +W\min\!\left\{1,C_R\left(\frac{M}{gcs}\right)^2\right\}. \tag{2}
\]
Complete factoring provides the alternative cap \(W\) times that polynomial. If \(H\asymp\sqrt n\) and the progression is a nonempty residue class in \([1,H]\), so \(c\ge H/(2g)\), (2) becomes \((1+g/W)\operatorname{poly}(\text{written bits})\). In particular any prescribed \(g=O(W)\) costs polynomial expected work. This is an exact source at the supplied stride; it does not choose a useful stride. The positive-threshold change below removes the logarithmic threshold sum from the corresponding signed-harmonic search. [Signed resonance search](searching-resonance-windows-for-exact-periodic-lag-labels.md)

## Searching only where a head is possible

Small inputs are handled by direct factoring. Otherwise the balance promise gives a public interval \([b_-,s]\) containing \(B\), with \(b_-\asymp_R s\) and \(b_-\ge2\). For example a sufficiently conservative fixed lower multiple of \(s/(R+1)\) suffices. For real \(B\) in this interval let \(\psi(B)=\arg z_B\) be the continuous phase inherited from \(\psi(1)=2\pi/M\), and put \(w(B)=g\psi(B)/(2\pi)\) and \(A=gs/M\). Since \(M\gg s\),
\[
 \psi'(B)=\frac{\sin(2\pi/M)}{1+4B(B-1)\sin^2(\pi/M)},\qquad
 \frac1{2M}\le\frac{\psi'(B)}{2\pi}\le\frac1M,\qquad
 w(B)\asymp_R A.                                                \tag{3}
\]
All statements hold after increasing the fixed small-input cutoff. The upper phase bound follows also by integrating down to \(B=1\). For \(0\le r\le1\),
\[
 |1-r\exp(2\pi i x)|\ge2\|x\|,
 \qquad |F_{a,g,c}(B)|\ge\lambda
       \ \Longrightarrow\ \|w(B)\|\le\frac1{c\lambda}.          \tag{4}
\]
Here \(\|x\|\) is distance to the nearest integer; (4) uses \(|z|^a\le1\) and \(|1-z^{gc}|\le2\). It preserves the actual numerator and progression count in (1): it is only an envelope used for the search.

Draw one uniform tape \(V\in(0,1)\). The desired bit is \(\mathbf1_{\{V\le S_{a,g,c}(B)\}}\). Expose only the dyadic band
\[
       \lambda^2\le V<4\lambda^2,\qquad \lambda=2^{-j},\quad j\ge1.
                                                                  \tag{5}
\]
Its probability is \(3\lambda^2\). A certified bound \(|F|<\lambda\) permits an immediate tail. A factor discovery permits exact completion of the comparison with the original tape. Thus the search uses no signed-coin squaring or Bernoulli factory.

If \(\lambda\le1/W\), factor directly. These bands together have probability \(O(W^{-2})\) and contribute \(O(W^{-1})\) times the bit polynomial. On all other bands the threshold has \(O(\log n)\) bits.

Suppose first that \(A\ge1/8\). Enumerate the integers in the public range from zero through \(\lceil A\rceil+1\). Invert, for each, a phase interval of radius \(\min(1/2,1/(c\lambda))\), clipping to \([b_-,s]\). There are \(O(1+A)\) intervals. By (3), their total length is
\[
               O_R\!\left(\frac{s}{c\lambda}\right).             \tag{6}
\]
For the saturated radius this bound holds because \(c\lambda\le2\). Otherwise each interval has length \(O(M/(gc\lambda))\) and \(1+A=O(A)\). Certified phase enclosures and monotone bisection give outward-rounded integer intervals: phase error below \(g/(100M)\) moves an inverse endpoint by less than one, and outward padding adds \(O(1+A)\) total length. Their computation costs a bit polynomial per interval. No exact decision whether a transcendental endpoint is integral is needed.

Shift the candidate \(B\)-intervals by one to obtain ranges for \(p\); clip to the public smaller-prime range, then apply \(x\mapsto n/x\). Balance bounds its derivative by a fixed constant. Cover the resulting larger-divisor intervals by complete small-root search blocks of radius \(\lfloor W/32\rfloor\). Each block lists every divisor \(q\ge\sqrt n\) in it in polynomial bit work, and each listed candidate is verified by division. The number of blocks and interval-processing cost are bounded by
\[
               O_R\!\left(1+A+\frac{W}{c\lambda}\right).          \tag{7}
\]
A miss on all blocks proves that the true \(B\) is outside every possible-head interval. Return a tail. A discovery supplies both factors and hence the exact probability in (1). [Complete divisor-window terminal](unwrapping-a-central-menon-phase-to-locate-the-larger-prime.md#preparing-a-public-range-of-quotas)

The expectation of the inverse-width term in (7) is now finite without a logarithmic loss:
\[
 \sum_{j\ge1}3\,2^{-2j}\frac{W}{c\,2^{-j}}
                         =\frac{3W}{c}.                         \tag{8}
\]
Stopping at the direct-factor bands only decreases this sum. The remaining terms give \(O(1+g/W)\), since \(s/M\asymp1/W\).

If \(A<1/8\), the nearest integer in (4) is zero and \(w(B)\gg_R A\). Thus
\[
             |F_{a,g,c}(B)|\le L_0:=\frac{C_R M}{cgs}.            \tag{9}
\]
Use a tail whenever \(\lambda>L_0\); otherwise factor directly and compare the original tape. The bands that can trigger this branch have total probability at most \(\min(1,4L_0^2)\). Its expected factoring cost is therefore
\[
             O\!\left(W\min\{1,C_R(M/(cgs))^2\}\right),          \tag{10}
\]
not the linear threshold bound for a signed score. Combining the branches proves (2). With \(H\asymp s\) and \(c\ge H/(2g)\), one has \(W/c=O(g/W)\) and \(M/(cgs)=O(1/W)\), giving the stated useful-range cost.

## Exact-real comparisons and binary exponents

After factor discovery, evaluate (1) by certified binary powering. One has
\[
 |z|^2=\frac1{1+4B(B-1)\sin^2(\pi/M)}<1,
 \qquad |1-z^g|\ge1-|z|\gg_R M^{-2}.                            \tag{11}
\]
Consequently the denominator has a polynomial bit guard, uniformly in binary \(g\). The last exponent is bounded by \(H+g\); absolute evaluation to \(b\) bits costs a polynomial in the written lengths and \(b\). Large exponents do not require numerical iteration or a relative approximation to an exponentially small score. Conditional on (5), the remaining tape is uniform on an interval of length \(3\lambda^2\). Start with \(O(j+1)\) guard bits; further ambiguity has an exponentially decreasing tail. This pays expected exact comparison work, including on the direct-factor bands of arbitrary \(j\). Boundary equality with the uniform tape has probability zero. Every head follows verified factor discovery; the displayed expected cost does not claim a lower bound on the head probability.

## Exact stride prefixes retain a divisor-weighted sum

There is an exact identity for the proposed stride-selection step. Fix \(a=1\), put
\[
 c_g=1+\left\lfloor\frac{H-1}{g}\right\rfloor,
 \qquad F_g=\frac1{c_g}\sum_{j=0}^{c_g-1}z^{1+gj},
 \qquad A_K(d)=\sum_{\substack{1\le g\le K\\g\mid d}}\frac1{c_g^2},
 \quad 1\le K\le H.
\]
Set \(\gcd(0,0)=0\) and let every positive integer divide zero. Expanding the two finite sums and writing \(x=gj\), \(y=gk\) gives
\[
       \boxed{\displaystyle
       \sum_{g=1}^{K}|F_g|^2
        =|z|^2\sum_{x,y=0}^{H-1}
                   z^x\overline z^{\,y}\,A_K(\gcd(x,y)).}        \tag{12}
\]
In particular all floor carries in \(c_g\) are retained. The right side is a positive Gram sum in its original form, with a truncated divisor weight after collecting equal pairs. Merely grouping equal values of \(\lfloor(H-1)/g\rfloor\) leaves order \(\sqrt H\) groups in a stride range of that size; it gives no bit-polynomial contraction at \(K\asymp n^{1/4}\), \(H\asymp\sqrt n\).

With \(H\asymp\sqrt n\), one may draw \(g\) uniformly through a written \(K=O(W)\) and apply the score coin. This gives an exact coin for \(K^{-1}\sum_{g\le K}|F_g|^2\) in polynomial expected work. Repeating to a head selects \(g\) proportionally to its score, but its expected number of trials is exactly \(K/\sum_{g\le K}|F_g|^2\); the first head already exposes a factor. The raw prefix sum, a suitably normalized prefix oracle, or a stride draw with this acceptance cost removed is not supplied by (12). Evaluation with \(B\) known would not acquire the sum at the unknown \(z_{p-1}\). This note proves the individual positive coin and its expectation bound, not an all-input quarter-exponent factorization algorithm.
