# Can several labelled Jacobi readings expose the factor sum?

Let \(p,q\) be uniformly sampled distinct primes in \((x,2x]\), let \(N=pq\), and write \(n=\log x\). Set \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(Y_N=\exp(CQ_N)\) for a fixed \(C>0\). Consider the classical [many-grid decoder](weak-labelled-readings-on-many-rational-grids.md). It uses the strength of the correct Fourier coefficient on each auxiliary prime grid. A reading may have an arbitrary phase there.

For the small-shift readings below, the fraction of these semiprimes reaching the decoder's sufficient threshold is at most
\[
 \exp\!\left[-c\,\frac{n\log n}{\log Y}\right]+x^{-c'},
 \qquad Y=\exp(CQ_{x^2}),
\]
for constants \(c,c'>0\). This allows **both individual prime signs at every queried address**. It also allows \(\exp(O(Q_N))\) different predeclared complete experiments or that many fresh draws of input-independent mask randomness. Their union still has probability \(\exp[-\omega(Q_N)]\). This prices retries, which the [one-grid second moment](local-jacobi-grid-second-moment.md) alone does not.

### Which readings this covers

For a prime \(B\in[Y_N,2Y_N)\), \(c_B=N\bmod B\), and a label \(j\bmod B\), fix at most \(d\) pairs \((u,a)\), with \(0\le u<B\) and \(|a|\le B^L\). Here \(d,L\) are fixed and the choices can be functions of \(B,j,c_B\). At each such site read either or both signs
\[
 \left(\frac{\lfloor uN/B\rfloor+a}{p}\right),\qquad
 \left(\frac{\lfloor uN/B\rfloor+a}{q}\right).
\]
Give zero its usual Legendre-symbol value. Form any specified complex function \(f_B(j)\) of absolute value at most one from those signs and \(B,j,c_B\). The publicly acquired Jacobi symbols are the products of the two signs. Naming the two factors in the other order, even at the input's choice, adds at most two complete experiments. A randomized rule in this statement must freeze to functions of the declared arguments when its independent tape is fixed.

On the doubled grid take \(Z_B(j)=(-1)^j f_B(j\bmod B)\). Put \(V_B=|\widehat Z_B(1+p+q)|^2\) with the DFT normalized by grid length. The argument applies to any fixed positive multiple of \(\sqrt{n/Y_N}\) as a threshold on the log-weighted mean of \(\sqrt{V_B}\). In particular it applies to both the realized-batch and mean-word sufficient amplitudes in the previous decoder. A different decoder could still use information below those amplitudes.

### Simultaneous moment at distinct grid primes

Take \(h\) distinct grid primes \(B_i\in[Y,3Y]\), with \(h\log Y\le c_0n\) for a sufficiently small constant \(c_0=c_0(d,L)>0\). Then, uniformly in the primes and the declared functions,
\[
 \mathbb E_{p,q}\prod_{i=1}^h V_{B_i}
 \ \ll\ \prod_{i=1}^h\frac{4}{B_i-1}
       + x^{-17/25+o(1)}\exp(O_{d,L}(h\log Y)).
 \tag{1}
\]
The constants in the \(O\) notation are independent of \(h\). Here is why individual signs, nonlinear combinations and overlapping numerators are allowed.

Use the finite uniform residue model and nonnegative sieve weights \(W(l),W(m)\) of the [one-grid proof](local-jacobi-grid-second-moment.md#uniform-residues-with-a-nonnegative-sieve-weight). The two integer variables are independent before conditioning. On the event that both are odd units at every \(B_i\), condition on all prime-power components away from the selected primes. At each \(B_i\) also fix \(lm\bmod B_i\) and \((l/B_i)\). These conditions are proof devices. An algorithm need not compute them. Both sieve weights are then fixed. If a sieve divisor contains some \(B_i\), its divisibility test vanishes.

At an address \(u\), let \(r\) be the least residue \(uc_B\bmod B\) and \(v=Ba-r\). For odd unit \(l\) the individual sign equals \((B/l)(v/l)\), by multiplicativity and \(B\lfloor ulm/B\rfloor=ulm-r\). If \(v=0\) the sign is zero. Otherwise factors of \(v\) away from the selected grid primes are handled by the conditioned components and quadratic reciprocity. A factor \(B_i\) anywhere in any numerator uses just \((l/B_i)\) and \(l\bmod 4\). The sign for \(m\) uses the same data since \((m/B_i)=(lm/B_i)(l/B_i)\). Thus the entire collection of words is fixed, even when a site on one grid uses another grid prime in its numerator.

At each \(B_i\), the residue \(b=l\bmod B_i\) is still uniform on its quadratic-residue coset and \(m\bmod B_i=c_{B_i}/b\). These remaining choices are independent across the selected primes. The sum \(b+c_{B_i}/b\) has at most two preimages per value. Passing from the sum to the ordinary \(B_i\)-point frequency \((1+l+m-B_i)/2\bmod B_i\) is a bijective affine change. Each bin has conditional probability at most \(4/(B_i-1)\). By Parseval each fixed word has total power at most one. Conditional independence therefore bounds the mean product by the product of the \(h\) displayed factors. Setting the test to zero outside the odd-unit event and restoring the weights multiplies this bound by at most \((\mathbb E W)^2=1/G^2\). For public whole Jacobi readings one can omit the quadratic signs from the conditioning and replace 4 by 2.

To pass to the interval \((x,2x]\), expand the \(h\) Fourier powers as a normalized sum over a pair of labels per grid. Fix \(l,m\bmod B_i\) on each grid to specify their phases and the chosen addresses. For one pair of labels on \(B_i\), a period in each variable is at most \(8 B_i[B_i(1+B_i^L)]^{2d}\). Across the \(h\) grids the product of these bounds is \(\exp(O_{d,L}(h\log Y))\). The entire-word period is never used in this transfer. For each pair of residues modulo the combined period and each fixed tuple of four sieve divisors, interval and uniform probabilities differ by at most \(2/x\), by counting in one progression for each variable. The numbers of residue choices and of initially fixed grid orientations together are \(\exp(O_{d,L}(h\log Y))\). The Fourier pair counts cancel their own normalization. The absolute coefficient mass of the four sieve divisors is at most \(z^8\), where \(z=\lfloor x^{1/25}\rfloor\). The absolute transfer error is at most \(x^{-17/25}\exp(O_{d,L}(h\log Y))\).

The weights are nonnegative and equal one on these primes. Their normalization has \(G\gg\log x\); restricting the interval variables to distinct prime pairs costs \(O((\log x)^2)\) once, independent of \(h\). This proves (1). The sieve calculation is elementary and uses the usual squared upper-bound sieve. [One-grid calculation](local-jacobi-grid-second-moment.md#transfer-to-actual-primes) · [Lester, Selberg sieve lectures](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/SelbergSieve_lecture_2.pdf#page=1)

### From the moment to an input and retry bound

Since \(Y_N/Y=1+o(1)\) uniformly on the ensemble, every permitted band lies in \([Y,3Y]\) for large \(x\). Its sum of log-prime weights is comparable to \(Y\) by the prime number theorem. If the weighted amplitude passes the stated threshold, weighted Cauchy–Schwarz implies
\[
 L_0:=\sum_{Y\le B\le3Y}V_B \ \ge\ c_1 n/\log Y .
\]
The word at a given prime must use the same declared local rule across all the windows containing that prime. Dependence of the rule on the exact real value \(Y_N\) could otherwise introduce arbitrary additional information about \(N\).

Choose \(h=\lfloor c_2 n/\log Y\rfloor\), where \(c_2\) is sufficiently small. Since \(0\le V_B\le1\), the sum of \(\prod_i V_{B_i}\) over ordered distinct \(h\)-tuples on this event is at least \(\prod_{j=0}^{h-1}(L_0-j)\ge(c_1 n/(2\log Y))^h\). Each previously selected index removes at most one from the remaining sum. There are at most \((C_1Y/\log Y)^h\) such tuples. Applying (1) and dividing by the deterministic lower bound gives
\[
  \Pr(\mathrm{pass})\ \le\ (C_2/n)^h
           +x^{-17/25+o(1)}\exp(O_{d,L}(h\log Y)).
\]
Taking \(c_2\) small enough gives the claim. The same proof applies directly to a bounded mean word of this local form. If a mean word achieves twice the realized threshold, Jensen's inequality and boundedness also give a realized crossing probability of at least a constant times \(\sqrt{n/Y}\), as in the earlier decoder.

For a fixed library of complete experiments, the union bound costs the library size once. A choice among \(R\) options *separately on every grid* can cost \(R^h\) in (1). These are different uses of a bank. For fresh independent-of-input random masks, average the fixed-tape bound before taking a union over retries. Equivalently, outside an exceptional input fraction at most the square root of the joint bound, the conditional crossing probability is at most that same square root. These estimates exclude a uniform quarter-cost guarantee by the specified threshold and family. Full-address processing, input-dependent masks outside a predeclared library, and earlier factor exits are separate events.

### A public reading beyond the small-shift hypothesis

The reading \(J_N(\lfloor jN/B\rfloor+\lfloor\sqrt N\rfloor)\) is classically computable at all the labelled sites and depends on a global property of \(N\). The proof above supplies no bound for it. In the [reproducible seven-channel experiment](check_combined_grid_readings.py), 24 disjoint prime pairs were sampled from \([2^{29},2^{30})\), with seed 20261205. The target frequency was scored only after the public tables were built. The comparison averages over the legal traces \(u+(N\bmod B)/u\) of uniform nonzero \(u\bmod B\), with the same frequency indexing as the target.

| Reading | \(B|\widehat Z|^2\) at target, band \([512,1024)\) | Compatible-frequency comparison |
|---|---:|---:|
| Majority of the three local signs \(J_N(k),J_N(k+1),J_N(k+2)\) | 0.9864 | 0.9980 |
| \(J_N(k+\lfloor\sqrt N\rfloor)\) | 1.0038 | 0.9995 |
| Seven-channel maximum, normalized to unit total power | 1.0018 | 0.9994 |

For the maximum, the displayed power table \(P(k)\) is the largest power at each bin across all seven readings, divided by its all-bin average. The decoder can use \(A(k)=\sqrt{P(k)/B}\) directly, since \(\sum_k A(k)^2=1\). This score exists without constructing a single time-domain word that has these magnitudes. The experiment found no appreciable enrichment at this scale. Its finite data do not settle the global-shift question asymptotically.

### What a more informative label would buy

Suppose a numerical label supplies a list of \(k_B\) possible residues of \(s\) at each auxiliary prime, guaranteed to contain the truth. A sufficient quantity for the same interpolation method, allowing different weights on different grids, is
\[
 I=\sum_B\frac{\log_2 B}{k_B}\ \ge\ 64\log_2(2U),\qquad |s|\le U.
\]
Indeed choose an integer \(D\ge2\max k_B\) and use multiplicity \(m_B=\lfloor D/k_B\rfloor\) throughout each list. The true value of the interpolation polynomial is divisible by an integer of log-size at least \(DI/2\); the logarithm of the unscaled lattice index is at most \(D^2I\). With degree \(d'=\lceil D\sqrt{2I/\log_2(2U)}\rceil\), the coefficient scaling and first-LLL-vector bound of the [previous decoder](weak-labelled-readings-on-many-rational-grids.md#decoding-measured-words) give
\[
  \log_2 |P(s)|\le \tfrac12\log_2(d'+1)+d'/4
            +D^2I/(d'+1)+(d'/2)\log_2 U < DI/2
\]
if \(P(s)\ne0\), a contradiction. All operations take polynomial work in the largest grid and \(\log U\) for primes up to a quarter-scale bound and \(D=2\max k_B\). For example, on all prime grids \([Y,2Y)\), lists of size at most \(B/(K\log N)\) suffice with a large enough absolute \(K\). This is one concrete target for acquiring labelled data.

Even a specific, stronger type of supplied label falls short of this *list criterion*. Suppose it gives the exact 2-primary and 3-primary components of \(p\) in \(\mathbb F_B^\times\). Write \(B-1=et\) with \(e=2^{v_2(B-1)}3^{v_3(B-1)}\). The known multiplicative coset contains \(t\) possibilities, so the traces \(u+c_B/u\) form a list of size at least \(t/2\). Using **all** prime grids \(B\le Y\), their guaranteed lists satisfy
\[
 I\ll (\log Y)^3(1+\log\log(3Y))=o(\log N).
\]
For each \(e=2^a3^b\), the number of \(j\le T\) with \(ej+1\) prime is \(O(T/\log T)\) for \(T\ge2\), by Brun–Titchmarsh and \(e/\varphi(e)\le3\). Summing over dyadic \(T\) gives \(\sum_{j\le Y/e:\,ej+1\ {\rm prime}}1/j\ll1+\log\log(3Y)\). There are \(O((\log Y)^2)\) choices of \(e\), and \(\log B\le\log Y\), proving the bound. This calculation prices a receiver that uses just the sets on separate grids. The same labels also have arithmetic correlations across the grids which that receiver discards. [Brun–Titchmarsh inequality in Lenstra and Pomerance](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36)
