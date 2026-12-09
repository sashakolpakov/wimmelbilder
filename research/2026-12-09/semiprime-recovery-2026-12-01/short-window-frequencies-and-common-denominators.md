# Recovering a divisor from short-window frequencies

For \(N=pq\) with distinct odd primes, the [public multiplicative tables](multiplicative-mask-tables-and-binary-frequency-sampling.md) specify a signed function on residues. They cost polynomial work in \(n=\lceil\log_2 N\rceil\) to generate as compact data. The preceding reduction asked for a classical draw from their full \(N\)-point Fourier power. Here a different sufficient operation uses a random interval of length
\[
 b=\lceil\sqrt n\rceil,\qquad
 W=2^{\lceil n/2+4b+3\log_2(n+1)\rceil}
   =N^{1/2}\exp(O(\sqrt{\log N})).
\]
For sufficiently large inputs \(W<N\); bounded inputs can be handled directly. Only about half the original number of address bits enter the frequency. With \(b\) such draws, simultaneous rational approximation recovers a verified divisor with constant probability in polynomial additional bit work. The use of simultaneous approximation after several period measurements has precedent. Here the comparison law comes from the concrete classical tables and random intervals. [Seifert's period-finding construction](https://eccc.weizmann.ac.il/eccc-reports/2000/TR00-078/index.html)

**Operation still required.** Draw a fresh public table and a uniform start \(A\bmod N\). For its signed function \(g\), sample \(h\in\{0,\ldots,W-1\}\) with probabilities proportional to
\[
 \left|\frac1W\sum_{t=0}^{W-1}g((A+t)\bmod N)e^{-2\pi iht/W}\right|^2 .
\]
Use any default bin on a zero window. Error at most \(1/(100b)\) in total variation averaged over the fresh independent inputs suffices on the orientation where \(p\) is smaller. An expected \(L_N[1/4,O(1)]\) classical implementation must have its work paid on both orientations and all tables. Ordinary signed samples of local averages are already available by [square-denominator sampling](square-denominator-readings-on-translated-intervals.md). They implement a different probability law.

## Law of one reading

Choose the naming unit \(d\) uniformly among units of Jacobi sign \(-1\). Use the same \(d\) throughout a batch. Its local positive prime \(p\) is the smaller factor with probability \(1/2\). Analyze that branch, so \(q\ge\sqrt N\). Put \(G=(\mathbb Z/N)^\times,\ H=\ker(\chi_p|_G)\). For each of \(H,G\), the public table consists of \(k+1\) uniform independent elements and maps \(k\) bits to their selected product times the zeroth element; take \(k=\lceil2\log_2 N\rceil\). Write \(\mu_H,\mu_G\) for the distributions over the bits for fixed tables.

Use \(f=\phi(\mu_H-\mu_G)\), where \(\phi=|G|\). The stored function \(g=N(\mu_H-\mu_G)\) has the same normalized power on every window. The table variance calculation gives
\[
 \mathbb E\|f-\chi_p1_G\|_{2,N}^2\le 2N2^{-k}.
\]
Indeed distinct bit strings have independent uniform outputs after averaging over the offset and all generators. The two table errors are independent and centered. Write \(s(x)=\chi_p(x)\) on all residues. The squared average difference of \(s\) and \(\chi_p1_G\) is at most \(1/q\). For a uniform interval start, the expected normalized squared error on the interval is precisely the expected global squared error, bounded by \(4N2^{-k}+2/q\). Each interval has \(\|s\|_{2,W}^2\ge1-1/p-1/W\). By Parseval, normalizing the two Fourier vectors and comparing their squared moduli gives power-law distance at most \(2\|f-s\|_{2,W}/\|s\|_{2,W}\), with the same bound for a zero table and arbitrary fallback. Thus on average replacing \(f\) by \(s\) costs \(O(\sqrt{N2^{-k}}+q^{-1/2})\) in total variation.

For \(s\), the squared window norm differs from \(1-1/p\) by at most \(1/W\). Weighting each starting position by this squared norm relative to its mean changes the start law by \(O(1/W)\) in total variation. This reweighting is for the proof only. The prime Gauss expansion of \(s(A+t)\) has \(p-1\) nonzero harmonics, all of coefficient magnitude \(1/\sqrt p\). Uniform averaging of the **unnormalized** power over \(A\bmod N\) eliminates their cross terms. Under the reweighted start law the exact bin mixture is consequently as follows. Draw \(j\) uniformly from \(1,\ldots,p-1\), then draw \(h\) with probability
\[
 \left|D_W(j/p-h/W)\right|^2,\qquad
 D_W(z)=W^{-1}\sum_{t=0}^{W-1}e^{2\pi itz}.
\]
Each component sums to one by Parseval. The total variation cost of these comparisons, for \(b\) independently regenerated tables and starts, is \(O(b(\sqrt{N2^{-k}}+q^{-1/2}+1/W))=o(1)\). The allowed error in the requested operation adds at most \(1/100\).

## A polynomial decoder for the ideal mixture

Set \(R=100b\). The finite geometric sum gives \(|D_W(z)|\le\min(1,1/(2W\|z\|_{\mathbb R/\mathbb Z}))\). Summing the inverse squares outside radius \(R\) costs at most \(2/(R-1)\) in probability per draw. With probability at least \(1-2b/(R-1)\), there are integer lifts \(j_i'\equiv j_i\bmod p\) for which every sample satisfies \(|h_i-Wj_i'/p|\le R\).

Apply ordinary \(3/4\)-LLL to the explicitly given rank-\((b+1)\) integer lattice
\[
 (Rc,\; ch_1-Wz_1,\ldots,ch_b-Wz_b),\qquad c,z_i\in\mathbb Z.
\]
Its basis uses only \(R,W,h_i\). For \(c=p\), the lifted numerators give a vector of norm at most \(Rp\sqrt{b+1}\). The first reduced basis vector has norm at most \(K Rp\), with \(K=2^{b/2}\sqrt{b+1}\), by the usual LLL shortest-vector bound. The integer \(c\) is its first coordinate divided by \(R\). As \(W>KRp\), a nonzero returned vector must have \(0<|c|\le Kp\). [LLL approximation and bit complexity](https://pages.cs.wisc.edu/~cs812-1/lec38.pdf)

To bound false denominators, fix \(c\) in this range with \(p\nmid c\). A vector as short as the bound, on the stated near-harmonic event, implies
\[
 \|c j_i/p\|_{\mathbb R/\mathbb Z}\le 2KpR/W
 \quad\text{for every }i .
\]
Multiplication by \(c\) permutes the nonzero residues modulo \(p\). At most \(2\lfloor 2Kp^2R/W\rfloor\) of them satisfy this inequality. The chance that any such \(c\) satisfies all constraints is at most
\[
 2Kp(6KpR/W)^b=o(1).
\]
This union is taken under the original independent law of the \(j_i\), before imposing the near-harmonic event. To see the decay, use \(p\le 2^{n/2}\), \(\log_2K=b/2+O(\log n)\) and \(b^2\ge n\): the logarithm of the right-hand side is at most \(n/2-3.5b^2+O(b\log n)\). Outside both exceptional events the recovered \(c\) is divisible by \(p\). Also \(K<q\) for all sufficiently large inputs on this branch. Thus \(\gcd(c,N)\) is a proper divisor.

Trying a fresh naming unit after a failed batch gives constant expected batches, provided the frequency draws are acquired as stated. No hidden numerator, factor label, or numerical value of \(p\) is supplied to the decoder. The compact tables, the interval choices and the lattice calculation have polynomial cost; the required classical frequency sampler remains open. Materializing \(W\) entries already exceeds the quarter budget.

## How far a uniform bin can go

The decoder only uses the bin and the shared naming convention. An alternative sampler may discard the table and the interval start altogether if it attains the required **marginal** bin law with independent resets conditional on that naming unit. The explicit table operation above is sufficient.

For any shorter width \(2\le W_0\le p\), this marginal task has an inexpensive approximation. Orthogonality of the \(p\) additive characters, with \(0\le t,t'<W_0\), gives the exact ideal bin probability
\[
 \frac{p}{(p-1)W_0}-\frac{\mathbf1_{h=0}}{p-1}.
\]
Its total variation distance from a uniform bin is \((1-1/W_0)/(p-1)\). To compare a uniform bin to the averaged table law at this width, add the table approximation and normalization errors from above with \(W_0\) in place of \(W\); for \(W_0\ge3\) the window norm remains bounded away from zero. Independent uniform bins therefore already approximate this shorter marginal on large balanced inputs. This calculation concerns the law after the table and start are discarded.

At the width used by the decoder, the \(R\)-neighborhoods of the \(p-1\) harmonics cover at most \(p(2R+2)\) bins. Even granting a perfect test for membership, \(T\) uniform proposals hit one of them with probability at most \(Tp(2R+2)/W\). For \(T=L_N[1/4,O(1)]\) this tends to zero at the displayed width on the smaller-prime branch. The actual target law hits this set with probability tending to one. Thus a procedure that returns one of its uniform proposals must change how it proposes bins to reach the required law within budget. Adaptive nonuniform proposals remain a separate possibility.
