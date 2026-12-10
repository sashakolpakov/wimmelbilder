# Exact four-bit sampling at one shared Menon lag

Let \(n=pq\) for distinct unknown odd primes \(p<q\le Rp\), with \(R\) fixed and known. Write \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil\). Fix an even integer period \(M\asymp G^3\) with known scale bounds. A uniform divisor chooses one of the four equiprobable grid sizes \(B=1,p-1,q-1,(p-1)(q-1)\). On that grid let \(T_j\) be the position of success \(j\) on one Bernoulli trajectory of rate \(1/B\). Set
\[
 X_j=\mathbf1_{\{T_j\le js,\ [T_j]_M<M/2\}},\qquad
 K=5^{16}(16nM(4H+1))^8,\qquad H\ge1,
\]
where \([\,\cdot\,]_M\) is the least nonnegative residue. Choose **one** uniform \(D\in\{1,\ldots,H\}\), independent of the trajectory. The requested output is \((X_K,X_{K+D},X_{K+2D},X_{K+3D})\), with \(D\) hidden.

For every fixed \(\delta>0\), this four-bit word has an exact sampler using expected bit work polynomial in \(\log(2nMH)\) throughout
\[
                         G^{1+\delta}\le H\le G^{2-\delta}.
\]
The constants may depend on \(\delta,R\) and the period bounds. The proof couples the entire shared-lag word to a public distribution and corrects the differences on a rare factorization branch. [Shared-gap model and four-sign moment](shared-quota-gaps-in-four-menon-observations.md#four-equally-spaced-observations-can-distinguish-the-two-gap-laws)

The final section extends this polynomial bound to a growing record of \(k\) equally spaced observations. Some words then have zero probability in the public circle model. The correction samples those words with their physical probabilities.

## The public distribution

For independent uniform \(u,\alpha\) on \(\mathbb R/\mathbb Z\), take the four half-circle bits at \(u+j\alpha,\ 0\le j\le3\). Write \(\sigma_j=2x_j-1\) for the signs of a word \(x\). Translation by \(1/2\) kills odd sign moments. Each pair has independent uniform positions, since every nonzero integer multiple of the uniform \(\alpha\) is uniform. For the fourth moment, let \(f\) be the half-circle sign and write \(C(\alpha)=\int_0^1\prod_{j=0}^3 f(u+j\alpha)\,du\). This function is even and \(1/2\)-periodic. On \([0,1/4]\) the moving boundaries retain their order between \(0,1/6,1/4\), so \(C\) is linear on each of the two intervals. At those three endpoints its values are \(1,-1/3,1\), respectively. At \(1/6\) four of the six equal intervals have a negative sign product, and at \(1/4\) there are always two signs of each kind. Integration gives mean \(1/3\). Expanding the four bit indicators in signs therefore gives the rational word probabilities
\[
                \nu_x=\frac{1+\prod_{j=0}^3\sigma_j/3}{16}\ge\frac1{24}.
\]

## A coupled mismatch trial with known factors

Test \(s,s+1\) for proper divisibility of \(n\) and complete the physical draw directly if a factor appears. Otherwise the smaller stochastic size \(B=p-1\) is at most \(s-2\), and both larger sizes are at least \(s+1\). At \(B=p-1\) let \(S_j=T_{K+jD}-T_K,\ 0\le j\le3\). Conditional on \(D\), the three successive displacements use independent groups of \(D\) waits. In particular
\[
       \mathbb E(|S_j-jDB|\mid D)\le B\sqrt{jD}.
\]
Use the cropped-anchor flag at \(T_K\). It guarantees \(T_K\le K(s-1)\) and a uniform residue conditional on the flag. Let \(Z=[T_K]_M\) on the flag and choose \(Z\) uniform on the grid independently on its failure. Then \(Z\) is uniform and independent of \(D\) and the later waits. Except on flag failure or \(S_3>K\), all four physical times meet their respective horizons. The probability of this exception is at most
\[
                  b_0=(n+3Hs)/K+4M/\sqrt K
\]
by the flag bound and Markov's inequality. Jitter \(Z\) by an independent uniform \(W\in[0,1)\) to set \(u=(Z+W)/M\). The four circle bits at \(u+S_j/M\) agree with the uncensored grid bits at \(Z+S_j\) exactly, since the two half-period boundaries are grid boundaries. [Cropped-anchor construction](joint-half-period-bits-at-two-central-menon-hitting-times.md#the-first-time-and-the-two-larger-grids)

Write \(\beta=B/M\). Generate a further independent uniform \(V\in[0,1)\). The variable \(t=(D-1+V)\beta\) is uniform on \([0,H\beta)\). On \(t<\lfloor H\beta\rfloor\), set \(\alpha=\{t\}\). On the remaining portion take a fresh uniform \(\alpha\) on the circle. This produces an exactly uniform \(\alpha\) independent of \(u\). The refresh probability is at most \(1/(H\beta)\), and off the refresh the circular distance between \(\alpha\) and \(D\beta\) is at most \(\beta\). In particular \(\alpha\) can retain the required dependence on \(D\) in this coupling.

Given two displacements, their half-bits from an independent uniform circle point differ with probability at most twice their circular distance. Apply this to \(S_j/M\) and \(j\alpha\), using the triangle inequality through \(jD\beta\) off the refresh. Union over the three positive \(j\), adding the physical exception and refresh probabilities. The physical word and the continuum word have mismatch probability at most
\[
          b_0+12\beta+9\beta\sqrt H+\frac{1}{H\beta}.
\]
Here \(2\sum_{j=1}^3j=12\) and \(2\sum_{j=1}^3\sqrt j<9\). For a public rational upper bound use
\[
 B_-=\max(2,\lfloor\sqrt{n/\lceil R\rceil}\rfloor-1),\qquad
 b=b_0+\frac{12s+9s\lceil\sqrt H\rceil}{M}+\frac{M}{HB_-}.
\]
Indeed \(B_-\le p-1\le s\) and \(B_-\asymp_R G^2\) for large inputs. The square root of \(K\) is an integer.

With the factors given, one coupled trial has polynomial expected bit work. Draw the single \(D\) and generate the anchor and three conditional waiting-time sums through the common cap \((K+3H)s\), using a binary binomial count and hypergeometric bisection for each. One overflow suffices to determine all subsequent physical misses. A censored anchor fails the anchor flag. Even on overflow the public word only needs \(Z,W,D,V\) and the possible fresh circle angle. The test for refreshing compares \(V\) to a rational of polynomial bit length. To evaluate the four circle bits, dyadic enclosures for the tapes to \(\ell\) bits give absolute errors \(O((1+\beta)2^{-\ell})\). Each \(u+j\alpha\) is uniform modulo one, so the measure of the ambiguous boundary strips pays polynomial expected refinement work. Half-open endpoints fix the convention at the null equalities. [Binary-sized physical draws and flag coins](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction)

## Sampling the signed correction

Let \(P_x\) be the physical word probability on the smaller role. In a known-factor coupled trial let \(a_x\) be the probability of physical \(x\) and a different public word, and \(d_x\) the probability of public \(x\) and a different physical word. These are directly samplable event indicators with \(P_x-\nu_x=a_x-d_x\) and \(a_x,d_x\le b\).

Open an independent gate with public probability \(\gamma=\min(1,96b)\). On closure draw from \(\nu\). On opening factor \(n\), and if \(\gamma=1\) draw the physical word directly. Otherwise propose \(x\sim\nu\) and accept it with probability
\[
          \frac12\left(1+\frac{a_x-d_x}{\gamma\nu_x}\right).
\]
Toss a fair coin to select between a coin of mean \(a_x/(\gamma\nu_x)\) and the complement of a coin of mean \(d_x/(\gamma\nu_x)\). Both scaled means are at most \(1/4\). A fixed-gap linear Bernoulli factory implements each from fresh corresponding mismatch indicators with \(O(1/(\gamma\nu_x))\) expected trials and the same factor times a bit polynomial in auxiliary work. Its multiplier is a known rational with polynomial bit length. The proposal's mean acceptance is exactly \(1/2\), since \(\sum_x(a_x-d_x)=0\). Retry on rejection. The accepted open-branch probabilities are \(\nu_x+(P_x-\nu_x)/\gamma\), so mixing the two branches returns \(P\) exactly. As \(\nu_x\ge1/24\), the gate pays for all the coupled trials, even for a word with zero mismatch probability. [Fixed-gap linear factory with bit-work proof](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

Choose the original grid role uniformly. At size one draw \(D\) and evaluate the deterministic times. At either larger size use the zero word except for the rare event of some hit. Conditional on every \(D\), its probability is at most \(b_1=4(s+1)^2/K\) from the binomial variance bound at quotas at least \(K\). On a gate of probability \(\min(1,2b_1)\), factor and restore the hit contribution. For a gate of size one draw directly. Otherwise scale the any-hit coin by the inverse gate probability, and, on its success, draw physical records until a hit and return that word. This retry is reached exactly with the original any-hit probability; all remaining branches return zeros. [Joint rare-hit correction](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction)

Let \(F(n)\) bound the expected cost of verified complete factorization. The total expected work is at most a bit polynomial times
\[
  1+\min\{1,96b+2b_1\}F(n).
\]
Use the unconditional Lenstra–Pomerance algorithm, which gives \(F(n)=\exp((1+o(1))\sqrt{\log n\,\log\log n})\); verify the prime factors and their product. Its running time enters only on a gate opening. For \(G^{1+\delta}\le H\le G^{2-\delta}\), the gate bound is \(O_R(G^{-\delta/2}+G^{-\delta}+G^{-1})\), and \(F(n)=G^{o(1)}\), proving polynomial expected bit work. At \(H\asymp G^2\) the waiting-time contribution to this coupling bound can be constant. [Lenstra and Pomerance, *A rigorous time bound for factoring integers*, §10](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)

## A growing word with the same gap throughout

For \(k\ge2\) take \(K=5^{4k}(16nM(kH+1))^8\) and return \((X_{K+jD})_{0\le j<k}\), still with just one hidden uniform \(D\). For fixed \(\delta>0\) in the same range \(G^{1+\delta}\le H\le G^{2-\delta}\), this has expected bit work polynomial in \(k,\log(2n)\). The word length enters the following construction through an arrangement of lines and an explicit bound on the probability of a mismatch.

### The words of positive area

Use independent uniform \(u,\alpha\) in the unit square and the bits at \(u+j\alpha\), \(0\le j<k\). To tabulate this public law \(\nu\), cut the \(\alpha\)-axis at 0, 1 and every \(r/(2d)\) in the unit interval for \(1\le d<k\). Between consecutive cuts the circle boundaries
\[
                      u=(b/2-j\alpha)\bmod1,\qquad b\in\{0,1\},\quad 0\le j<k,
\]
keep their order and none wraps past 0. Use 0 and 1 as the fixed edges of the square. Any two distinct cuts differ by at least \(1/(4k^2)\) by the denominator bound. On a strip, the gap between successive boundaries is affine. For a nonempty cell it is positive at one or both endpoints by one-sided evaluation. Each such nonzero endpoint gap is at least \(1/(4k)\), since at a single endpoint of denominator \(q\le 2k\) all boundary values are multiples of \(1/(2q)\). Integrating the affine gap gives cell area at least \(1/(32k^3)\).

There are \(O(k^2)\) strips with \(O(k)\) cells each. Label a cell at its rational midpoint in the strip and between the two boundaries there. Add its rational trapezoid area to the corresponding word. All comparisons and sums have polynomial bit cost, including the common denominator obtained from the polynomial list of areas. The table samples \(\nu\) exactly and gives each positive mass explicitly. Its support has \(O(k^3)\) words, each with mass at least \(\rho=1/(32k^3)\). Boundaries have area zero.

### Correcting words missing from the public table

At \(B=p-1\), use the same joint trial of the physical word \(W\) and circle word \(Y\) as above. The cutoff for all waits is now \((K+kH)s\). The anchor contributes at most \((n+kHs)/K+4M/\sqrt K\) to the exceptional probability, including the bound for the sum of the increments. At the \(j\)-th comparison the mean absolute error of the elapsed time, conditional on \(D\), is at most \(B\sqrt{jH}\). The error in the circle displacement from the shared slope jitter is at most \(jB/M\) off the single refresh. Hence the mismatch probability \(e=\Pr(W\ne Y)\) satisfies the public rational bound
\[
   e\le b_k=\frac{n+kHs}{K}+\frac{4M}{\sqrt K}
        +\frac{M}{HB_-}
        +\frac{2s}{M}\left(k\lceil\sqrt{kH}\rceil+k^2\right).             \tag{1}
\]
The displacement estimates are conditional on the shared gap. The refresh term averages over its uniform draw. In the coupled trial the \(k\) circle comparisons have only polynomial total refinement cost: at each position a tape error of order \(k(1+B/M)2^{-\ell}\) can affect only a boundary strip of that width, since the marginal circle point is uniform. All \(k\) physical observations are generated on the same waiting sequence.

Open a gate of probability \(\gamma=\min(1,4b_k/\rho)\). On closure return \(y\sim\nu\). On opening factor \(n\). If \(\gamma=1\) return the physical draw directly. Otherwise draw \(y\sim\nu\) on this branch, set \(d_y=\Pr(Y=y,W\ne Y)\), and replace the proposed word with probability \(d_y/(\gamma\nu_y)\le1/4\). This is a fixed-gap linear factory on fresh coupled trials with a known rational multiplier. On replacement, use a fresh coupled trial conditional on \(W\ne Y\), obtained by rejection, and return its physical word. On retention, return \(y\).

Indeed, defining \(a_x=\Pr(W=x,W\ne Y)\), the open branch retains mass \(\nu_x-d_x/\gamma\) and replaces total mass \(e/\gamma\). The incoming replacement mass at \(x\) is \(a_x/\gamma\), including when \(\nu_x=0\). After averaging over the two branches the output has mass \(\nu_x-d_x+a_x=\Pr(W=x)\). When \(e=0\) no replacement occurs. Otherwise, unconditionally the conditional trial is requested with probability \(e\), paying its \(1/e\) expected attempts. The unconditional factory work is at most a bit polynomial times
\[
                      \gamma\sum_{y:\nu_y>0}\nu_y\,\frac1{\gamma\nu_y}
                                  =|\operatorname{supp}\nu|.
\]
This bound depends on the public support size, even if the physical law assigns mass to exponentially many additional words.

Grid size one uses the original shared \(D\) directly. For either larger grid the any-hit probability is at most \(k(s+1)^2/K\) by the same conditional variance estimate at each position. Scale its indicator on the gate of twice this bound, capped at one, and complete the draw as in the four-bit proof. Overall the work is bounded by
\[
 \operatorname{poly}(k,\log(2nMH))\left[1+
 F(n)\min\{1,\;128 k^3 b_k+2k(s+1)^2/K\}\right].                     \tag{2}
\]
In the stated range, \(b_k\) is bounded by a polynomial in \(k\) times \(O_R(G^{-\delta/2}+G^{-\delta}+G^{-1})\). Since \(F(n)=G^{o(1)}\), (2) proves the claimed polynomial expected cost without a restriction on how \(k\) grows. For \(\delta>1/2\) the interval is empty when \(G>1\). The output consists of the observations at one hidden repeated gap. Selecting a gap that reveals a factor remains a separate problem.
