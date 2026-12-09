# Uniform lag intervals on one Menon trajectory

Let \(n=pq\) for distinct unknown odd primes \(p<q\). Choose a uniform divisor of \(n\) and retain its Menon grid. The four grid sizes \(B\) are \(1,p-1,q-1,(p-1)(q-1)\). On a grid of size \(B\) each successive word is zero independently with probability \(1/B\). Write \(T_j\) for the time of zero number \(j\), starting at time one. Take an even integer \(M\ge2\) and \(H\ge1\), set \(s=\lceil\sqrt n\rceil,\ K=(16nM(H+1))^8\), and define the bit
\[
 X_j=\mathbf1_{\{T_j\le js,\ (T_j\bmod M)<M/2\}},
\]
using least nonnegative residues. Independently choose a uniform lag \(U\in\{1,\ldots,H\}\). Given a partition of these integers into \(C\) consecutive intervals, the sampler returns the interval containing \(U\) together with a joint draw of \((X_K,X_{K+U})\). In particular \(C=1\) gives the two bits with the lag hidden. [Fixed-lag joint experiment](joint-half-period-bits-at-two-central-menon-hitting-times.md)

Beyond selecting a cell and reading its endpoints, the expected bit work is at most
\[
 \operatorname{poly}(\log(2n),\log(2M),\log(2H))
 \left(1+\min\{n^{1/4},\,\sqrt{CM/H}\}\right).
\]
If an integer lower bound \(2\le P\le p\) is supplied, another bound on the factor outside the polynomial is \(1+n^{1/4}\min\{1,CM/[H(P-1)]\}\). A binary interval lookup suffices for an indexed partition. The construction also works when a uniform lag can be mapped directly to its cell endpoints and label. Costs of reading or constructing the partition may be added separately.

## Renewal at one endpoint beyond the cell

Sample a cell by mapping a uniform integer in \(\{1,\ldots,H\}\) to its label. Discard that integer. Given a cell \([a,a+h-1]\), a fresh rank \(U\) uniform there has the correct conditional law. Conditional on \(B\), let \(S_t=T_{K+t}-T_K\), with \(S_0=0\). The first \(a-1\) new waits give a shift \(S_{a-1}\). Let \(V\) be the total length of the *next \(h+1\)* waits, independent of the shift. Given \(V=v\), the \(h\) successes preceding its terminal slot occupy a uniform \(h\)-subset of \(\{1,\ldots,v-1\}\). Consequently
\[
                W=S_U-S_{a-1}\ \big|\ V=v
                    \quad\text{is uniform on }\{1,\ldots,v-1\}.
\]
This includes \(h=1\). The negative-binomial mass at \(v\) is \(\binom{v-1}{h}B^{-(h+1)}(1-1/B)^{v-h-1}\). Dividing by \(v-1\) and using \(\binom{v-1}{h}/(v-1)=\binom{v-2}{h-1}/h\) leaves \(1/(hB)\) times the normalized mass of \(h\) waits at \(v-1\). Hence \(\mathbb E[1/(V-1)]=1/(hB)\). The extra terminal success leaves every rank in the cell on the uniform interior grid.

Test \(s,s+1\) for proper divisibility of \(n\) and use direct simulation if a factor appears. Otherwise the smaller stochastic size \(B=p-1\) is at most \(s-2\) and both larger sizes are at least \(s+1\). At \(B=1\) draw \(U\) in the cell and compute the two deterministic times. At either larger size use the ordinary pair \((0,0)\), with an exception if either time meets its horizon. Conditional on every lag, this exception has probability at most \(8n/K\) by the variance bound for the two times. [Bounds for the first time and the larger grids](joint-half-period-bits-at-two-central-menon-hitting-times.md#the-first-time-and-the-two-larger-grids)

At \(B=p-1\), use the first-time flag from the same construction. It guarantees \(T_K\le K(s-1)\), makes its residue uniform, and fails with probability at most \(n/K+4M/(B\sqrt K)\). Require in addition \(S_{a+h}=S_{a-1}+V\le K\). Markov's inequality bounds failure by \((H+1)s/K\). In \(\{1,\ldots,V-1\}\) keep the initial \(\lfloor(V-1)/M\rfloor M\) sites, a union of complete periods. The probability of losing \(W\) at this step is at most \((M-1)\mathbb E[1/(V-1)]=(M-1)/(hB)\).

Conditional on the shift and \(V\) satisfying the cap, and on \(W\) being kept, \(S_U\bmod M\) is uniform. The independent flagged first time has uniform residue \(Z\). Both physical times hit, and \(Z\) and \(Z+S_U\bmod M\) are independent uniform residues. Thus the ordinary law on the smaller role consists of two independent fair bits. Its exception mass is at most
\[
   b_p=e_0+\frac{A}{p-1},\qquad
   A=\frac{M-1}{h},\qquad
   e_0=\frac{16n}{K}+\frac{4M}{\sqrt K}+\frac{(H+1)s}{K}.
\]
All statements about that ordinary law concern a fixed cell label. The precise rank within the cell has been averaged out.

## Implementing the correction and retaining the physical bits

Choose the ordered grid role uniformly. For an exceptional event of mass \(e\) with a known upper bound \(b\), use a gate of probability \(\eta=\min(1,2b)\). A closed gate returns the ordinary pair. With the factors available on opening, draw the physical pair directly if \(\eta=1\). Otherwise a fixed-gap linear factory gives a coin of mean \(e/\eta\le1/2\) using \(O(1/\eta)\) mean fresh exception trials. On its failure return an ordinary pair. On success repeat physical trials until an exception and return the pair on that trial. The unconditional probability of entering the last loop is \(e\), paying its mean \(1/e\) trials whenever reached. This restores the exact law on each cell and role. [Gated factory and cost](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction)

A known-factor trial can use a fresh \(U\) uniform in the cell and sample independent waiting-time sums with group sizes \(K,\ a-1,\ U-a+1,\ a+h-U\). These give \(T_K,S_{a-1},W,V-W\), respectively. Every sampled time may be capped by a single overflow symbol above \(J_*=(K+H)s\). Use a terminal binomial count and hypergeometric bisection for each positive group size, and time zero for an empty group. The first three times determine the physical bits by comparing the first time and their sum to their respective horizons. An overflow in either relevant sum certifies a miss. The look-ahead group \(a+h-U\) stays available even when \(a+h=H+1\). Overflow in this last group makes the cap \(S_{a+h}\le K\) fail but permits the second physical bit to be evaluated from the earlier groups. Thus even on exceptional trials all necessary outputs and flags are decided in polynomial expected bit work. The first-time flag itself uses the two endpoint masses of the complete time block by unimodality. [Capped times and exact flag coins](joint-half-period-bits-at-two-central-menon-hitting-times.md#paying-for-the-correction)

For either larger grid a gate using \(b=8n/K\) pays for deterministic factorization in \(n^{1/4}\operatorname{poly}(\log n)\) work when open. For the smaller grid one may substitute \(P\) for \(p\) if a bound is supplied. Alternatively use \(b=b_p\) itself as follows. Generate the dyadic band \([2^{-j},2^{1-j})\) of an independent uniform gate tape, with probability \(2^{-j}\), \(j\ge1\). If \(2^{-j}\le4e_0\), factor directly. This costs full factorization on a set of probability at most \(8e_0\). On every other band, opening requires \(p\le1+4A2^j\), by \(2^{-j}\le2(e_0+A/(p-1))\). Search deterministically through \(\min(\lfloor\sqrt n\rfloor,\lfloor1+4A2^j\rfloor)\). A miss certifies closure. A factor permits exact comparison of the same tape with \(\eta\), including when \(\eta=1\). Factorial-block searches cost the square root of their cutoff times a polynomial in the written bits and \(j\). Summing over the bands costs \(O(1+\sqrt A)\) times the bit polynomial, since \(e_0 n^{1/4}=O(1)\). The factory cost is paid by the true gate probability regardless of additional factor discoveries on closed branches. [Complete small-factor search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

Each cell of length \(h\) is proposed with probability \(h/H\). Cauchy–Schwarz gives \(\sum_{\rm cells}\sqrt h\le\sqrt{CH}\), yielding the first claimed bound, with full factorization also available. For the supplied-\(P\) bound, \(\sum_{\rm cells}(h/H)(M-1)/h=C(M-1)/H\). If \(H(p-1)\ge4M\), the unconditional change \(X_K\ne X_{K+U}\) has probability bounded below by an absolute constant on inputs passing the divisibility precheck. Apply the one-cell proof, use \(e_0\le1/16\), and retain the half of ordinary smaller-role pairs that differ. Repeating the exact joint source until a change then samples its normalized label and bits at constant expected overhead under the same promise.

## The effect of revealing the precise lag

For a quantitative comparison, replace only the smaller-prime pair by two independent fair bits, leaving \(U\) and all other roles exactly distributed. Put \(B=p-1,\ G=M/B\), and retain the full \(U\). Conditional on \(U=t\) and the smaller role, the flip probability is
\[
                 2\|t/G\|+O(\sqrt H/G+e_0),
\]
where \(\|x\|\) is distance to the nearest integer. Indeed a uniform first residue changes half at displacement \(d\) with probability \(2\|d/M\|\). Replacing the first time by its flagged law and imposing \(S_t\le K\) costs at most \(e_0\). The function of \(d\) is \(2/M\)-Lipschitz, and \(\mathbb E|S_t-tB|\le B\sqrt t\).

The mean over \(t=1,\ldots,H\) of \(|2\|t/G\|-1/2|\) is \(1/4+O(1/G+G/H)\). Comparing on each interval of length \(1/G\) with its endpoint incurs \(O(1/G)\) by Lipschitz continuity. The integrand has period one and mean \(1/4\). The integration range contains at most one incomplete period. Therefore for \(G\to\infty,\ H/G\to\infty,\ H/G^2\to0\), the joint laws of the exact lag and the flip indicator alone differ by at least \(1/16-o(1)\) in total variation. The factor \(1/4\) comes from the prior probability of the smaller-prime role, and the other roles cancel at each lag. In the same regime the one-cell construction bounds the anonymous pair's discrepancy from this replacement by \(e_0+G/H=o(1)\).
