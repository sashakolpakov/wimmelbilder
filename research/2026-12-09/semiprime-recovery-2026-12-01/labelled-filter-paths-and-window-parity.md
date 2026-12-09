# Which labelled readings reveal a factor frequency?

Let \(N=pq\) for distinct odd primes. The four public cyclic filters have Fourier responses \(A_i(k)\). At every bin their total gain \(S(k)=\sum_i|A_i(k)|^2\) lies between \(4N(1-\epsilon_N)\) and \(4N(1+\epsilon_N)\). Write \(\rho=(1+\epsilon_N)/(1-\epsilon_N)\). Consider the shifted Jacobi spectrum \(G(k)=J(k+a)\), where \(J=(\cdot/N)\) and \(a\) is a hidden CRT shift. All bit costs below concern classical algorithms. [Original pooled bound](paired-frequency-readings-and-cyclic-masks.md) · [Signed reference readings and their acquisition](three-anchor-labelled-fourier-readings.md)

## Keeping every filter label

Suppose a recorded photon has numerical frequency \(k\), which stays fixed through \(t\) stages. At each stage the preceding channel labels can determine the next bank and a unitary recombination of its four outputs. Let \(w_\pi(k)\) be the product of the selected channel powers along a path \(\pi\). The joint law of a detected record is proportional to \(|G(k)|^2 w_\pi(k)\), with one normalization over all bins and paths. The blank comparison replaces \(|G(k)|^2\) by one. These specifications include the measurement normalization and exclude mixing different numerical frequencies.

**The entire real record has the blank law conditioned on \(\gcd(k+a,N)=1\).** Thus at a bright bin even the full conditional label sequence is independent of the hidden shift. The total variation distance between the two joint laws equals the probability of a dark bin in the blank experiment.

Indeed the total outgoing power at each node remains in the same gain interval after a unitary recombination. Backward induction bounds \(\sum_\pi w_\pi(k)\) between \([4N(1-\epsilon_N)]^t\) and \([4N(1+\epsilon_N)]^t\) for every \(k\). There are \(p+q-1\) dark bins. Putting \(\delta=(p+q-1)/N\), the distance is at most

\[
  \frac{\rho^t\delta}{1-\delta+\rho^t\delta}.
\]

For independent new detected records, allowing the next protocol to depend on previous records, sum these per-record bounds by coupling along equal histories. On balanced inputs, quarter-budget depths and quarter-budget numbers of records give a total difference \(N^{-1/2+o(1)}\). This bounds the change in success probability of *any* subsequent statistic relative to running it on the blank experiment. An efficient implementation of the blank experiment is a separate computational question. Absolute phase, an added coherent reference, absolute photon counts and measurements at different coupled frequencies have other laws.

## A long product of reference-arm signs

Take \(a=(h\bmod p,0\bmod q)\), with \(h\) a public unit. Interference with the public reference \(J\) gives the signed difference \(D_h(k)=G(k)J(k)=\chi_p(k(k+h))\,\mathbf1_{q\nmid k}\), after division by the known gain. The following exact identity includes the zero sites:

\[
  \prod_{j=0}^{m-1}D_h(k+jh)=D_{mh}(k)
       \prod_{j=1}^{m-1}\mathbf1_{\gcd(k+jh,N)=1}.
\]

Each interior \(p\)-character occurs twice and its square tests whether that site is a \(p\)-unit. The \(q\)-indicators cover \(j=0,\ldots,m-1\). A terminal \(q\)-zero alone therefore leaves the product unchanged.

For \(1\le m<N\), first test \(\gcd(m,N)\). In the unit case the existing sampler supplies the endpoint sign \(D_{mh}(K)\) at a uniform numerical \(K\) on its common good setup. This setup costs expected polynomial work and is good with probability \(1/2\), which the procedure does not observe. For supplied \(p,q\ge N^\beta\), write \(x=Kh^{-1}\bmod N\). Apply the monic small-root search to \(z+x+j_0\) on successive blocks of interior indices starting at \(j_0\). On a block of length at most \(\max(1,\lfloor N^{\beta^2}\rfloor)\), it lists every \(z\) for which a prime factor of \(N\) divides \(z+x+j_0\). Verify all listed indices and gcds, including a possible multiple of \(N\). The full product therefore costs \(O((1+m/N^{\beta^2})\operatorname{poly}(\log N))\) in expected work on the good setup. In particular it covers width proportional to \(N^{1/4}\) in polynomial work for \(p,q\ge\sqrt N/2\), using the balanced parameter in the earlier interval search. This computes one addressed parity. [Existing interval search](translate-bank-incidence-and-search.md#three-paid-searches) · [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)

There is a corresponding readout for the matched reference experiment. Its joint mass before filter reweighting is proportional to \(\prod_{j<m}|G(x_j)+b_jJ(x_j)|^2\) with \(x_j=k+jh,\ b_j=\pm1\). Assume \(m+1<p,\ m<q\). At a uniform proposed \(k\), a \(q\)-zero among the \(m\) sites makes the block dark. In its absence, accept with probability one if all \(m+1\) \(p\)-sites are units, \(1/2\) for a zero at either endpoint, and \(1/4\) for an interior zero. These probabilities multiply the normalized total powers \((G(x_j)^2+J(x_j)^2)/2\) over the block. For an accepted all-unit \(p\)-block the branch parity is the signed endpoint product. For an accepted block with a \(p\)-zero the branch parity is fair. The zero checks on all \(m+1\) sites can return a proper factor, distinguishing the two local primes in the comparison law using the naming unit. A global endpoint zero can be handled directly, testing whether it lies in the \(q\)-window as well.

The acceptance probability is exactly
\[
   (1-m/q)\left(1-(3m+1)/(4p)\right).
\]
This gives the joint address and branch parity without materializing the \(m\) branch labels. Restoring all filter gains multiplies the unnormalized bin weight by \(\prod_{j<m}S(x_j)\). The resulting two laws have total variation at most \(\min(1,\rho^m-1)\). This is \(o(1)\) for quarter-subexponential \(m\); the available flatness bound alone does not give this comparison for \(m\) as large as \(N^{1/4}\).

## A pair of one-bit window readings that suffices

Define the bright-window flag
\[
  F_m(k)=\mathbf1_{\gcd(k+j,N)=1\ \text{for }0\le j<m}.
\]
This is a property of raw power at adjacent bins of the public Jacobi reference. From the signed experiment with \(h=1\), for \(m\ge2\) it also equals \(\prod_{j=0}^{m-2}D_1(k+j)^2\) times the final-bin brightness flag \(\mathbf1_{G(k+m-1)^2+J(k+m-1)^2>0}\). The earlier signed differences check all \(m\) \(p\)-sites. At the final bin the two \(p\)-sites cannot both vanish, so total brightness checks precisely its \(q\)-site. With \(p=5,q=7,m=3\), starts \(2\) and \(12\) give the same first two differences \((+1,-1)\). The second window ends at \(14\), so only the first window is all-unit. Even retaining all \(m\) signed differences can leave an ambiguity. For \(m=2\), starts \(3\) and \(13\) both give \((-1,0)\), while only the first window is all-unit. A single random branch label and a signed power difference are distinct observations.

**Sufficient experiment.** Request a width \(m\) and a displacement \(d\). At a fresh, hidden uniform \(K\), receive only the bit \(F_m(K)F_m(K+d)\). The numerical address and the location of any dark site can both be discarded. Polynomially many calls and polynomial bit work suffice to find a checked divisor with bounded error. A small constant uniform error in the conditional mean of each bit is tolerable.

To see the contrast, name the smaller prime \(p\) for this paragraph. For some dyadic \(m\) we have \(p/4\le m\le p/2\). Modulo \(p\) the bright starts form a cyclic interval of length \(p-m\); the corresponding length at \(q\) is \(q-m\). With normalized Fourier coefficients on \(\mathbb Z/N\), CRT and the geometric sum give

\[
 |\widehat F_m(q)|=(1-m/q)\frac{\sin(\pi m/p)}{p\sin(\pi/p)}
        \ \ge\ \frac{1}{2\sqrt2\,\pi}.
\]

The mean of the requested bit is \(C_m(d)=\mathbb E_K F_m(K)F_m(K+d)\). Its Fourier coefficients are the nonnegative numbers \(\mu_\xi=|\widehat F_m(\xi)|^2\), whose sum is at most one. In particular \(\mu_q\ge1/(8\pi^2)>1/80\). A search over dyadic \(m\le N/2\) includes the indicated width without knowing \(p\). The mass is concentrated enough that there is a classical decoder from bounded noisy observations. This application uses a joint all-unit flag and requires no postselection on a rare Fourier bin. [Previous conditional strip measurement](zero-bin-distance-and-rectangular-lag-search.md)

Here is the search explicitly. At scale \(R\le N/2\), a power of two, split \([0,N)\) into consecutive half-open cells of length \(R\), truncating the last one. For a cell starting at \(a\), take its center \(c=a+\lfloor R/2\rfloor\bmod N\), including in the truncated cell. The frequency tent \(w(\xi)=(1-\operatorname{dist}_N(\xi,c)/R)_+\) is at least \(1/2\) on that cell. For \(R=1\) it is its singleton indicator. The nonnegative kernel
\[
 K_R(d)=R^{-1}\left|\sum_{j=0}^{R-1} e^{2\pi i jd/N}\right|^2
\]
has sum \(N\) and Fourier coefficients \((1-\operatorname{dist}_N(\xi,0)/R)_+\). Draw \(d\) with weight \(K_R(d)/N\). Since \(F_m\) is real, \(\mu_\xi=\mu_{-\xi}\). The bit times \(\cos(2\pi cd/N)\) therefore has mean \(\sum_\xi\mu_\xi w(\xi)\).

For a public exact proposal, give \(d=0\) weight \(R\), and give the shell \(L\le\operatorname{dist}_N(d,0)<2L\) weight per point \(\min(R,\lceil N^2/(4RL^2)\rceil)\), with dyadic \(L\ge1\). This dominates \(K_R(d)\) by the geometric sum. Its total weight \(W\) is \(O(N)\) by summing separately below and above \(N/R\). Shell populations are explicit and require \(O(\log N)\) integer weights. Multiply the observation by \(WK_R(d)/(N\,\text{weight}(d))\). The resulting variable is uniformly bounded. Constant absolute numerical error in its value can be obtained with polynomial bit work, using \(O(\log N)\) guard bits for small sine denominators. Uniform bit-mean bias contributes at most its own magnitude to a tent estimate by normalization of \(K_R\).

Start at the largest dyadic \(R\le N/2\). Retain cells with estimated mass at least \(\tau/4\), where \(\tau=1/80\), and take their children on the original dyadic grid before truncating to \([0,N)\). Use total error at most \(\tau/8\), allowing, for example, bit-mean error \(\tau/64\). A heavy frequency remains in a retained cell at every depth. Each retained tent has weighted mass at least \(\tau/8\); a frequency belongs to at most six positive tents per depth, including the wrap at the short last cell. Thus \(48/\tau\) bounds the number retained on the successful estimation event. Abort an over-cap search. Fresh samples, bounded-variable concentration and a union bound over the capped tests give \(O(\log^2N\,\log((2+\log N)/\eta))\) calls over all widths for failure probability \(\eta\), with absolute constants. At unit width test all surviving frequencies by gcd. The recovered frequency \(q\) passes that test. [Earlier heavy-frequency decoder](hidden-root-moments-and-quadratic-phase-readings.md#sufficient-accuracy-on-the-actual-distribution-of-tags)

## The width still to acquire

Writing \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the two flags can actually be evaluated in quarter time for \(m\le N^{\beta^2}\exp(O(Q_N))\) with a supplied divisor-size bound as above. It suffices to test the two windows by the monic search at one uniform \(K\), or return an encountered proper factor. On balanced inputs the headroom over \(N^{1/4}\) here is subpolynomial. For such widths a uniform window hits a nonunit with probability at most \(m(1/p+1/q)\). A union over both windows and quarter-many fresh trials keeps this probability \(N^{-1/4+o(1)}\). This counts the dark-site event on that source.

At \(m\) comparable to the smaller prime, the coefficient is large enough for the decoder, but this block implementation takes a polynomial power of \(N\) on balanced inputs. Conversely the proved fast parity computation does not supply the requisite large-width flag even though signs at the two endpoints are available. The open acquisition is a constant-precision joint brightness statistic at the longer width, or another affordable reading with a sufficiently large coefficient at a proper-divisor frequency. No \(L_N[1/4]\) factoring bound follows yet.

A different readout uses one anonymous window and the parity of its number of dark sites. It yields a spectral line near the **sum** of the factors and admits a public sampler at three particular long widths. [Single-window proof and finite experiments](one-dark-parity-reading-and-the-factor-sum.md)
