# Periodic lag labels for two Menon hitting times

Let \(n=pq\) for distinct odd primes \(p<q\), let \(s=\lceil\sqrt n\rceil\), and let one uniform divisor determine a grid of size \(B=1,p-1,q-1,\varphi(n)\) with equal probabilities. On the chosen grid, each independent word equals zero with probability \(1/B\). Write \(T_j\) for the time of the \(j\)-th zero on the same trajectory. For even \(M\ge2\), a binary horizon \(H\ge1\), and \(K=(16nM(H+1))^8\), use the bits
\[
       X_j=\mathbf1_{\{T_j\le js,\ [T_j]_M<M/2\}} .
\]
Independently choose \(D\) uniformly in \([1,H]\cap\mathbb Z\). Given \(1\le g\le H\), an exact sampler returns \((D\bmod g,X_K,X_{K+D})\). It also supplies the exact pair conditional on **any written residue** \(D\bmod g\) at the same cost. One may sample the label first from its exact prior by taking an independent uniform integer through \(H\) and retaining only its residue. The random lag used to generate the physical bits is conditional on that label. [Two-time observation law](joint-half-period-bits-at-two-central-menon-hitting-times.md)

Up to a polynomial in the bit lengths of \(n,M,H\), expected work is bounded by
\[
    1+\sqrt{M/H}+n^{1/4}\min(1,g^2/H).
\]
Direct complete factoring caps the whole bound at \(1+n^{1/4}\). With a supplied valid lower bound \(2\le P\le p\) another bound is
\[
     1+n^{1/4}\min\{1,g^2/H+M/((P-1)H)\}.
\]
For example, under fixed balance \(q\le Rp\), one may take even \(M\asymp n^{3/4}\), \(H\asymp\sqrt n\), and every \(g\le n^{1/8}\) with polynomial expected bit work. This includes prescribing a particular pattern of low binary digits by taking \(g\) to be a power of two. At \(g=H\) a specified label determines the full lag, and the displayed estimates then include the general factorization cost.

## A uniform anchor and its physical correction

Write the specified progression as \(D=a+gj\), \(0\le j<c\), with \(1\le a\le g\). Thus \(c\ge\lfloor H/g\rfloor\ge H/(2g)\). Test \(s,s+1\) by division first, and choose among the four grid roles. At size one, sample the lag on its progression and compute both outputs directly. On the two larger stochastic roles, a hit at either date has probability at most \(8n/K\). Their ordinary output is the zero pair. The existing rare-event correction samples the actual pair by opening a gate of probability at most \(16n/K\), factoring there, and using the exception event that either date hits. The bound holds after conditioning on each lag. [Hit bounds and correction](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction)

For the smaller-prime role put \(B=p-1\), \(S=T_{K+D}-T_K\). Conditional on \(D\), the increment is a sum of \(D\) independent positive geometric waits of mean \(B\), and is independent of the anchor. Use the aligned-block flag of the two-time sampler on \(T_K\), cropped at \(K(s-1)\). The flag fails with probability at most \(n/K+4M/(B\sqrt K)\); when raised, the anchor residue is uniform. Define \(Z=[T_K]_M\) on a flag and replace it by a fresh uniform residue otherwise. This gives a uniform \(Z\) independent of \((D,S)\). The ideal pair consists of the half-interval bits at \(Z\) and \([Z+S]_M\). It agrees with the physical pair outside the exception \(E\) that the anchor flag fails or \(S>K\). In particular both times hit on \(E^c\). By Markov's inequality,
\[
          e:=\Pr(E)\le b_0=(n+Hs)/K+4M/\sqrt K .
\]
The bound is public and \(n^{1/4}b_0=O(1)\). [Anchor flag and its distribution](joint-half-period-bits-at-two-central-menon-hitting-times.md#the-first-time-and-the-two-larger-grids)

## The progression average of each harmonic

Let \(w(z)\) be \(+1\) on the first half of the residues and \(-1\) on the second. Its circular autocorrelation at displacement \(s'\) has Fourier coefficients \(u_h=|\widehat w(h)|^2\) with normalized transform. They sum to one by Parseval, are zero for even \(h\), and for odd \(h\bmod M\) equal
\[
                     u_h=\frac{4}{M^2\sin^2(\pi h/M)} .
\]
For one ideal output \(x\in\{0,1\}^2\) put \(\sigma_x=1\) on equal bits and \(-1\) on unequal bits. Translation by \(M/2\) exchanges both bits and preserves their product. The ideal probability of \(x\) therefore equals \((1+\sigma_x C_a)/4\), where
\[
    C_a=\sum_h u_h\,\operatorname{Re}F_h,\qquad
    F_h=\phi^a\frac{1-\phi^{gc}}{c(1-\phi^g)},\qquad
    \phi=\frac{\exp(i\theta)}{B-(B-1)\exp(i\theta)} .
\]
Here \(\theta=2\pi h/M\) in centered representatives, and only \(h\ne0\) of odd parity is used. The formula follows by averaging the geometric characteristic function \(\phi^{a+gj}\) across the progression exactly.

For every such harmonic,
\[
              |F_h|\le A=\frac{2048}{c}\left(g+\frac{M}{gB}\right).
\]
Indeed, if \(gB|\theta|\le1/4\), the second-order remainder for the characteristic function of the sum of \(g\) waits gives
\[
  |1-\phi^g|\ge gB|\theta|-(gB\theta)^2\ge(3/4)gB|\theta|.
\]
Its second moment is at most \(2g^2B^2\). Otherwise \(|\phi|^g=(1+4B(B-1)\sin^2(\theta/2))^{-g/2}\). Since \(B\ge2\) and \(\sin(|\theta|/2)\ge|\theta|/\pi\), the quantity added to 1 is at least \(2B^2\theta^2/\pi^2\ge1/(8\pi^2g^2)\). Thus \(-\log|\phi|^g\ge1/(32\pi^2g)\), using monotonicity and \(\log(1+t)\ge t/2\) at the stated lower endpoint. It follows that \(1-|\phi|^g\ge1/(64\pi^2g)\). The resulting bound on \(2/[c(1-|\phi|^g)]\) is \(128\pi^2g/c<2048g/c\). In the small-angle case \(1/|\theta|\le M/(2\pi)\) suffices.

One sample \(h\sim u_h\) has polynomial expected bit cost. Draw \(j\ge0\) with probabilities \(2^{-j-1}\), draw \(\ell\) uniformly on \([2^j,2^{j+1}-1]\), and give it a fair sign. Reject invalid even \(\ell\) or \(\ell>M/2\). Merge the two signs at the Nyquist residue. The unconditioned proposal mass \(v_h\) at a valid residue is at least \(2^{-2j-2}\); \(u_h\le1/\ell^2\le4v_h\). Retaining with probability \(u_h/(4v_h)\) therefore succeeds once in four trials on average. Certified sine evaluation followed by comparison with a fresh uniform tape implements this coin, with \(O(\log M+j)\) guard bits in addition to the requested absolute precision.

## Exact sampling of the residual four-point law

Set \(\eta=\min(1,16b_0+2A)\). The next section constructs a gate of this probability with the factors available upon opening. On closure return two independent fair bits. When \(\eta=1\), simply generate the true pair with the factors. On an open gate with \(\eta<1\), write \(P_x\) for the true probability at \(x\). We must sample the four weights \(1/4+(P_x-1/4)/\eta\). The following construction also verifies their nonnegativity.

Propose \(x\) uniformly. Choose fairly between two score experiments.

* Draw a harmonic from the distribution above. Use the real score \(2\sigma_x\operatorname{Re}(F_h)/\eta\), of absolute value at most one. Binary powering and division evaluate it with polynomial bit work in the written lengths and the requested precision. The denominator bound just proved and the positive rational \(\eta\) cost only polynomially many guard bits; \(|\phi|\le1\) and the powers are at most \(H+g\).
* Simulate an \(8e/\eta\) coin using independent exception indicators in the fixed-gap linear Bernoulli factory. Its mean is at most \(1/2\). On failure use zero. On success generate a fresh coupled physical and ideal pair conditional on \(E\), by repeating independent trials up to their first exception. Use the difference of their membership indicators for \(x\), taking physical minus ideal.

Let \(Y\in[-1,1]\) denote the resulting score. Because the two coupled pairs agree outside \(E\),
\[
             \mathbb E[Y\mid x]=4(P_x-1/4)/\eta .
\]
Accept \(x\) with probability \((1+Y)/2\), proposing afresh on rejection. The mean acceptance is \(1/2\) after summing over \(x\), and the accepted output has exactly the required weights. Uniform-tape comparisons allow lazy evaluation of the real coin. The factory uses \(O(1/\eta)\) expected trials on the open branch. Conditional exceptional retries cost \(1/e\) in mean when needed and are triggered with probability \(8e/\eta\). At \(e=0\) no such retry is triggered. The gate pays for both costs, including the mean two proposals. [Fixed-gap factory with bit-work bounds](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md#selecting-a-changed-cell-with-the-original-coin)

Each known-factor trial draws the uniform progression index directly. The ideal pair needs \(S\bmod M\) even when \(S>K\). To sample the whole sum of \(D\) waits, start with \(2BD\) slots and double the examined horizon until the \(D\)-th success has occurred. Sample independent binomial counts on each new interval, then locate the success by hypergeometric bisection inside its interval. By Markov's inequality the probability of needing a horizon beyond \(2^j\cdot2BD\) is at most \(2^{-j-1}\). The expected bit cost is polynomial in the written lengths. The same method samples the anchor. The cropped flag's endpoint ratios are computed as in the two-time construction, so the coupled physical and ideal outputs are available in every trial. [Binary count and position draws](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

## Opening the gate without the smaller prime

Write \(\eta=\min(1,h_0+h_1/(p-1))\) with \(h_0=16b_0+4096g/c\) and \(h_1=4096M/(gc)\). Draw a uniform tape \(V\) on \((0,1)\) and expose its dyadic band \([2^{-j},2^{1-j})\), \(j\ge1\). If \(2^{-j}\le2h_0\), factor directly by a deterministic factorial-block search through \(\sqrt n\). These bands have total probability at most \(\min(1,4h_0)\). Otherwise search for a factor through \(\min(\lfloor\sqrt n\rfloor,\lfloor1+2^{j+1}h_1\rfloor)\). If this search misses, \(h_0+h_1/(p-1)<V\); if it finds a factor, compare \(V\) to \(\eta\) exactly. The same comparison follows every direct factorization. The latter search through a written cutoff costs its square root up to bit-polynomial factors. Summing the dyadic costs gives \(O(1+\sqrt{h_1})\) times such a factor. With a supplied \(P\), one may instead factor only on a preliminary gate of size \(\min(1,h_0+h_1/(P-1))\), comparing the same tape to the actual threshold afterward. Substitution of \(c\ge H/(2g)\) yields both stated invoices. [Complete bounded-prime search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

## Adaptive disclosures on the same lag

The pair can be returned first. One may then ask for further residues of that same \(D\), choosing each modulus from the pair and prior answers. Interval partitions can also be interleaved, provided a proposed integer is mapped to its containing interval at the charged lookup cost. Fix a bound on the number of questions. For congruence questions alone, if the combined least common multiple along each realized path is bounded by \(G\le H\), the joint construction costs at most
\[
     \bigl(1+\sqrt{M/H}+n^{1/4}\min(1,G^2/H)\bigr)
        \operatorname{poly}(\log(2n),\log(2M),\log(2H))
\]
in expectation per allowed question, as well as the initial pair draw and the cost of computing the requested tests. Choices of incompatible moduli on different branches do not need a common refinement.

Maintain the cell of possible lags, an interval intersected with one congruence. Its \(c\) members have the form \(a+gj,\ 0\le j<c\), where \(a\) now denotes the first member. The preceding conditional sampler still applies. Its proof requires \(a\ge1\) and \(a+g(c-1)\le H\), including in the binary power in \(F_h\). Congruence intersections use ordinary possibly noncoprime Chinese remaindering. Singletons may be handled by direct factoring; empty children are never proposed. Counts, uniform draws, and interval intersections use integer arithmetic in the written bit lengths.

Let \(x\) be the returned pair and \(P_x(A)\) its probability under a uniform lag in the current cell \(A\). To generate the next answer, draw a uniform lag in \(A\) only as a proposal. Find the proposed child \(A'\) and draw a fresh pair conditional on that child. Accept the child precisely when this draw equals \(x\), retaining the original \(x\). Otherwise repeat at \(A\). The probability of acceptance per trial is \(P_x(A)\). Conditional on acceptance the child has probability \(|A'|P_x(A')/(|A|P_x(A))\), the required posterior transition. Cells with \(P_x(A)=0\) are never reached with that pair. This argument reconstructs the joint answers on one latent lag without requiring a full lag sample in advance.

For the cost bound fix the caller's independent random tape, letting its choices and stopping depend only on the reported transcript. At a given depth and fixed \(x\), the active cells are disjoint. A particular path to \(A\) with output \(x\) has probability \(|A|P_x(A)/H\). The conditional expected cost of the refinement is its uniform proposal cost divided by \(P_x(A)\); summing over paths cancels this divisor. Thus at each depth one need only sum the conditional pair costs with weights \(|A'|/H\) over child cells, separately for the four \(x\)'s. Private retries are invisible to the caller. For pure congruences, \(c'\ge H/(2g')\) in every child, proving the stated bound with \(g'\le G\).

For mixed interval and congruence questions let \(\mathcal A_x\) comprise the nonempty children of the active cells at that depth for a fixed pair and caller tape. The more general bound for each such frontier, up to bit-polynomial factors and the lookup costs, is
\[
    1+\sqrt{\frac MH\sum_{A'\in\mathcal A_x}\frac1{g'}}
      + n^{1/4}\min\left(1,\frac1H\sum_{A'\in\mathcal A_x}g'\right).
\]
Indeed the cost in a child with \(c'\) sites involves \(\sqrt{M/(g'c')}\) and \(n^{1/4}\min(1,g'/c')\). Weight by \(c'/H\), use \(\sum c'\le H\) and Cauchy–Schwarz, then sum the bound for the four possible pairs. This is an analysis over potential cells; the algorithm visits only proposals at its current cell. The bit and lookup costs include any larger written moduli and their arithmetic. Revealing enough compatible residues to specify the exact lag eventually gives singleton cells and incurs the corresponding cost.
