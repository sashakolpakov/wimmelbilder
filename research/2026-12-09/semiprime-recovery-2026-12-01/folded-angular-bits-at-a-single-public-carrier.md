# Folded angular bits at a single public carrier

Let \(N\ge9\) be odd and composite. Use the coherent angular bank with spatial rows \(2\le h\le H\), power multiplier \(h/(h-1)\), and the following two public parameters,
\[
                 d=(N-1)/2,\qquad B=16H+1 .
\]
Here \(B\) is the number of phases \(bN+d\) averaged inside each cell before taking power. Write \(k\) for the integer angular label after summing the power over all spatial rows. For a semiprime \(N=pq,\ p\le q\), the single height \(H=\lfloor\sqrt N\rfloor\) gives
\[
                           \Pr\{|2k+1|=p\}>0.53 .
\]
The inequality includes \(p=3\), equal prime factors and all factor ratios. Thus separate, fresh one-bit readings of the digits of \(|2k+1|\), each within \(1/100\) of its true probability, would give the factor by majority vote. The readings need no common hidden draw. For arbitrary odd composites, queries for residues on polylogarithmically sized grids suffice at inverse-logarithmic accuracy. Some coarser readings at this same large carrier have exact classical samplers. [Bank definition and row powers](an-angular-factor-label-for-all-factor-ratios.md) · [Exact coarse samplers at this carrier](exact-coarse-angular-readings-at-the-half-input-shift.md)

## Two lifts with the same magnitude

The total mass \(M_h\) at each row is independent of \(d\). For \(h\mid N\) it is \(\varphi(h)/(h-1)\), which is one at a prime row. For \(H\ge3\) the combined mass of \(h\nmid N\) is at most
\[
             S_0=\frac{2\zeta(2)}{3}\frac{H^2}{B^2}
                    \le \frac{\zeta(2)}{384}.
\]
Indeed the proof for \(B=H\) uses geometric summation at each nontrivial unit phase of denominator \(h/(h,N)\). Its pointwise bound is proportional to \(B^{-1}\), giving exactly this change in power. This includes partial gcd rows.

At a prime row \(p\mid N\), \(k\equiv d\bmod p\) has probability \((p-1)/p\). Since \(N/p\) is odd, the possible integer lifts in that residue are exactly \(k=(jp-1)/2\) with \(j\) odd. Given the residue, their probabilities are
\[
 w_p(j)=\operatorname{sinc}^2\big((j-1/p)/2\big)
       =\frac{4\cos^2(\pi/(2p))}{\pi^2(j-1/p)^2}.
\]
Both \(j=1\) and \(j=-1\) give \(|2k+1|=p\). Their total conditional probability is at least \(8/\pi^2\). To check the endpoint uniformly, put \(x=1/p\le1/3\). The ratio of that total to \(8/\pi^2\) is \(\cos^2(\pi x/2)(1+x^2)/(1-x^2)^2\). Use \(\cos^2(\pi x/2)\ge1-5x^2/2\) and \((1-5x^2/2)(1+x^2)-(1-x^2)^2=x^2(1-7x^2)/2\ge0\).

For a semiprime the only divisor row in \([2,\lfloor\sqrt N\rfloor]\) is \(p\). Its relative mass is at least \(1/(1+S_0)\). The resulting lower bound is \(16/[3\pi^2(1+\zeta(2)/384)]>0.53\). Every digit of the folded integer consequently agrees with the corresponding digit of \(p\) with probability greater than \(0.53\). With \(n=\lceil\log_2(2N)\rceil\), take \(O(\log(2n))\) independent responses for each of the first \(n\) digit positions. Hoeffding's inequality and a union bound give all the digits with probability at least \(3/4\), including the allowed \(1/100\) bias. Verify by division.

## All-input reduction with small residue queries

For an arbitrary odd composite let \(p_0\) be its smallest prime divisor. Among the public powers of two up to \(2\lceil\sqrt N\rceil\) is the first \(H\ge p_0\). On that scale \(H<2p_0\), so every divisor row is prime. There are at most \(n\) such rows, each of mass one, including \(p_0\). Therefore
\[
                  \Pr\{|2k+1|=p_0\}
              \ \ge\ \frac{16}{3\pi^2(n+S_0)}
              \ >\ \rho,\qquad \rho=\frac1{4n}.
\]
The choice of odd \(B\) also gives positive normalization on every tried scale \(H\ge2\): for odd \(N\), row two has a nonzero Dirichlet sum at its single unit. This avoids a promise of nonempty power for the other scales.

At a public modulus \(m\) and residue \(y\), consider just the bit
\[
                      \mathbf1_{(2k+1)^2\equiv y\bmod m}.
\]
It is a function of \(k\bmod m\), with no sign convention for \(k\). Suppose fresh bounded bit responses at the favorable height have probabilities within \(\rho/8\) of these values for all the specified queries. At each modulus, estimate each probability to additional error \(\rho/8\) by independent repetitions. Take a union bound over the polynomial number of queries for the whole pass. The list of residues with estimated probability at least \(\rho/2\) then includes \(p_0^2\bmod m\), and has size at most \(4/\rho\) because each listed residue has true mass at least \(\rho/4\). Cap each list at \(D=\lceil4/\rho\rceil\), abandoning a height on overflow. Different queries may use different hidden rows. Only the common integer \(p_0^2\) in the lists is used.

Here is an explicit polynomial cost for joining the lists. Set \(X=N,\ U=\lceil16(D+1)^2(n+2)\rceil\). For each prime \(\ell\le U\) take as \(m\) its highest power at most \(U\). Sieve these pairwise coprime moduli; their product \(M\) is \(\operatorname{lcm}(1,\ldots,U)\ge2^U/(U+1)\). Indeed the prime-adic valuation of \(\binom Uj\) is a sum of at most \(\lfloor\log_\ell U\rfloor\) carries, so every binomial coefficient divides the lcm. There are polynomially many queries even when every residue at every modulus is tested individually.

At each \(m\), form the monic product of \(Y-y\) over its list, and multiply by a power of \(Y\) to obtain degree \(D\). Combine the coefficients by CRT into one monic \(F\in\mathbb Z[Y]\). Any common candidate \(x\) satisfies \(M\mid F(x)\). Take the coefficient vectors after \(Y\mapsto XY\) of \(M,MY,\ldots,MY^{D-1},F(Y)\). Their determinant is \(M^D X^{D(D+1)/2}\). LLL gives a nonzero combination, corresponding before scaling to a polynomial \(G\), with
\[
       \|G(XY)\|_2\le2^{D/4}M^{D/(D+1)}X^{D/2}
                      < M/\sqrt{D+1}.
\]
The last inequality follows by taking binary logarithms and using the displayed \(U\). For every common \(0\le x\le X\), Cauchy–Schwarz gives \(|G(x)|<M\) and \(M\mid G(x)\). Hence all such candidates are integer roots of \(G\). List them by rational polynomial factorization. For every positive square root test whether it divides \(N\) properly. The lattice dimension, coefficient lengths, number of candidates and total bit work are polynomial in \(n\). This is the small-root argument with slack in the modulus size. [Earlier CRT list construction for factor cosines](factor-cosines-without-a-consistent-prime-label.md) · [Coppersmith's small-root method](https://cr.yp.to/bib/2001/coppersmith.pdf)

The same \(d\) is used at every height and modulus for the current \(N\). Public moduli have \(O(\log\log N)\) bits. Trying every height, verifying the outputs, and repeating a fresh pass gives a split in a constant expected number of passes under the reading hypothesis. A uniform expected \(W\) per answer at the favorable height suffices if other heights are also capped: cap a call at \(32W/\rho\) and use zero on timeout, budgeting the extra error \(\rho/32\) by tightening statistical accuracy from \(\rho/8\) to \(\rho/16\). This retains the list guarantees without assuming correctness on other heights. Even factors, primality tests and recursion cost polynomial overhead. Thus \(W=L_N[1/4,O(1)]\) would suffice for expected factoring at the requested exponent.

## What can be read at this carrier

The semiprime sampler for \(k\bmod3\) and for \(\gcd(2k+1,m)\) at public \(m\) coprime to \(N\) is exact in polynomial expected bit time, including the correction for the unknown prime row. On the event \(|2k+1|=p\) the gcd with any such \(m\) equals one. If \(3\nmid N\), the squared fold is also always one modulo three on that event. Already modulo five, the corresponding squared fold distinguishes \(p\equiv\pm1\) from \(p\equiv\pm2\) when \(5\nmid N\). The proved samplers do not supply this distinction on arbitrary inputs. The cost of obtaining a sufficiently informative family of these bits remains open.

In fact the information required to sample the raw residue has a two-way description for **any** \(m\ge1\) on this semiprime law. From \(k\bmod m\) one knows \(2k+1\bmod 2m\). Report its unordered sign class, the set consisting of that residue and its negative. The true class \(\{p,-p\}\bmod 2m\) occurs with probability greater than \(0.53\), including when the two members coincide. Independent draws even within total variation \(1/100\) recover this one class by majority with error \(\delta\) in \(O(\log(2/\delta))\) draws.

Conversely, supply any integer \(a\) in that class. In the exact correction sampler use the public reference output \((ja-1)/2\bmod m\), where signed odd \(j\) has mass \(4/(\pi^2j^2)\). Since \(a\) is odd and \(a\equiv\pm p\bmod 2m\), this has precisely the same distribution as \((jp-1)/2\bmod m\), by the symmetry \(j\leftrightarrow-j\). The divisor probes, their correction after a hit, and the nondivisor rows are unchanged. Thus the supplied class gives exact residue sampling in expected \(\operatorname{poly}(\log N+\log(2m))\) bit work. A class prediction wrong with probability at most \(\delta\) gives total variation at most \(\delta\) for one draw, using fresh sampler coins and any odd default representative on malformed predictions. This identifies the accuracy needed to transfer a prediction. It does not compute the sign class from \(N\).
