# How often a public prime grid gives both factor cosines

Let \(X=2^t\) and \(X\le p<q<2X\) be distinct primes. Write \(N=pq\). On an odd prime grid \(\ell<X\), the two target functions of the label \(v\in\mathbb F_\ell\) are
\[
 c_p(v)=\cos(2\pi pv/\ell),\qquad c_q(v)=\cos(2\pi qv/\ell).
\]
Use normalized inner products. A bounded reading is a function \(f\) with \(|f(v)|\le1\). Its score at \(a\) is \(|\langle f,c_a\rangle|\). The two scores of a given reading use the **same function and the same labels**. Large scores can occur without an observable indication that the hidden factors attained them.

Fix \(0<\eta<1\), \(3\le P\), and \(2P\le X^{1-\eta}\). Suppose the marginal law of the readings emitted at each prime \(\ell\in[P,2P]\) uses the product residue \(N\bmod\ell\). If the rule emits at most \(T\) readings in expectation on each integer input in the product range, then, on uniformly counted prime pairs and the rule's randomness,
\[
 \Pr(\text{some reading scores at least \(\gamma\) at either factor})
 \ \ll_\eta\ \min\{1,T/(P\gamma^2)\}.                                      \tag{1}
\]
Conversely, for a fixed prime in the shell, a public randomized rule gives **both** scores at least \(\gamma\) on every fixed semiprime with probability \(\gg\min\{1,T/(\ell\gamma^2)\}\) after \(T\) masks, for \(0<\gamma\le1/200\) and integer \(T\ge1\). Generating one mask and evaluating it at one requested label costs \(O(\min(\ell,\gamma^{-2})\,\mathrm{poly}(\log N,\log(1/\gamma)))\) expected bit operations at the precision used below. These bounds refer to the correlation event. The construction names a list of candidate residues when it generates a mask.

## Counting the upper bound

For each grid and product residue \(b\), let \(K_{\ell,b}\) be the finite measure giving the expected number of emitted masks in each set of functions, and let \(w_\ell(b)\) be its total mass. The precise locality and budget assumption is
\[
 \sum_{\ell} w_\ell(h\bmod\ell)\le T
 \quad\text{for every integer }X^2\le h<4X^2.
\]
The actual marginal expected counts on input \(h\) must equal those measures. The emissions at different grids may be dependent. Averaging the budget over integers \(h\) gives \(\sum_\ell \ell^{-1}\sum_b w_\ell(b)\le 2T\) for large \(X\), since each class occurs at least half its uniform share. This step prices the choice of grid.

Parseval gives \(\sum_{r\bmod\ell}|\langle f,c_r\rangle|^2\le1\) by writing each cosine as the average of two additive characters. For fixed nonzero \(b\) and a specified mask, at most \(2/\gamma^2\) ordered pairs of residues \((x,b/x)\) put either coordinate in a class scoring at least \(\gamma\). Each unit class modulo \(\ell\) contains \(O_\eta(X/(\ell\log X))\) primes from the dyad by Brun–Titchmarsh. There are \(\asymp X^2/\log^2 X\) unordered distinct prime pairs in total. Bounding their count by ordered pairs, integrating over the mask measure and summing over all \(b,\ell\) bounds the expected number of hits by
\[
 O_\eta\!\left(\gamma^{-2}\sum_\ell \ell^{-2}\sum_b w_\ell(b)\right).
\]
The averaged budget proves (1). The same bound, with a constant depending also on \(c<1\), applies after conditioning on \(q-p\ge cX\) for fixed \(0<c<1\), by the prime number theorem on two disjoint macroscopic subintervals. The prior local Jacobi argument also uses a product residue and Parseval. It treats a hidden sum at subpower grids with additional Jacobi-symbol dependence. Here the targets are the two individual factors, the grids may have polynomial size, and the choice of grid is included. [Local Jacobi-grid moment](local-jacobi-grid-second-moment.md) · [Brun–Titchmarsh, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

For a reading law depending on \(h\bmod D_\ell\) with \(D_\ell=\ell^{a_\ell}\le X/2\), \(a_\ell\ge1\), the same proof gives
\[
 O\!\left(\frac{T}{\gamma^2}\max_\ell
   \frac{1}{\ell}\left(\frac{D_\ell}{\varphi(D_\ell)}
              \frac{\log X}{\log(X/D_\ell)}\right)^2\right).
\]
Each good \(x\bmod\ell\) has \(D_\ell/\ell\) lifts; each lift and the product residue specify the second coordinate modulo \(D_\ell\). Use Brun–Titchmarsh at \(D_\ell\), then average the budget with weights \(1/D_\ell\). The target label still ranges modulo \(\ell\). Both bounds require the stated marginal locality; using other arithmetic information from \(N\) to choose or construct the readings changes the model.

### Adaptive choices across several grids

There is also a version for an adaptive reader. Fix the dyad \(X\). The reader chooses its next integer modulus from its coins and its earlier answers \(h\bmod d_i\). It may emit arbitrary bounded functions on cyclic grids at intermediate times. For a particular emission on a grid of size \(m\ge P\), let \(D=\operatorname{lcm}(m,d_1,\ldots,d_j)\), including every query used to specify the function. Suppose \(D\le X/2\) at every emission and the expected number of emissions is at most \(T\) on each integer \(h\) in the product range. Then
\[
 \Pr(\text{some emitted function scores at least \(\gamma\) at \(p\) or \(q\)})
 \ll \frac{T}{P\gamma^2}\,
 \sup_D\left(\frac{D}{\varphi(D)}\frac{\log X}{\log(X/D)}\right)^2 .
\]
Here \(m\) may be composite. For instance, a function on several coprime grids can be regarded as a single function on their product under CRT, with the target the corresponding cyclic character at \(p\) or \(q\).

To see this, fix the random tape and conceptually refine an emission node by the residue modulo its output grid. A consistent refined transcript describes one whole residue class \(b\bmod D\) in the integer input range: induction along the path fixes each successive modulus, and CRT combines the answers. At this node both the grid and the function are fixed. For genuine input pairs \(b\) must be a unit. At most \(2/\gamma^2\) classes of the first coordinate modulo \(m\) need be counted, allowing the target at either coordinate; \(y=b/x\bmod m\) is a permutation of the units. Each class has at most \(D/m\) lifts, and a unit lift of \(x\) fixes \(y\bmod D\). Applying the two progression bounds at \(D\) and dividing by the number of prime pairs bounds the node's contribution by a constant times
\[
 \frac1D\frac{1}{m\gamma^2}
       \left(\frac{D}{\varphi(D)}\frac{\log X}{\log(X/D)}\right)^2 .
\]
On the uniform integer input, each such node is visited with probability at least \(1/(2D)\), including cases where other nodes were visited on the same path. Summing these probabilities counts emissions. Integrating over the tape proves the claim. In particular \(D/\varphi(D)\le1+\log_2 D\), by bounding the \(i\)-th distinct prime below by \(i+1\) in the Euler product. At grids \(m=N^{1/4+o(1)}\), \(T,\gamma^{-1}=\exp(O(Q_N))\), the upper bound is \(N^{-1/4+o(1)}\) even allowing this adaptive choice, since \(\log(X/D)\ge\log2\). The hypotheses apply to the information used to form each emitted function. A later verification can use all of \(N\). A reading that uses its label to query new input-dependent arithmetic outside the fixed transcript requires separate analysis.

The reader may also learn high bits of \(h\) by interval tests. Here is a bound that allows a larger combined modulus. Refine each emission transcript into cells \(h\in J\), \(h\equiv b\bmod D\), including the final grid \(m\mid D\). Take \(J\) to be a half-open interval with integer endpoints, intersected with \([X^2,4X^2)\), and write \(H=|J|\). Interval comparisons along a path give exactly this geometry; a query with several interval answers can be refined by the actual interval. Count masks emitted at unit cells, \(\gcd(b,D)=1\), with \(P\le m\le X\) and \(H/D\ge U\ge2\). Their probability of a score at least \(\gamma\) at either factor is
\[
 \ll \frac{T(\log X)^2}{P\gamma^2}\left(1+\frac{X}{U}\right).
\]
Indeed one such cell has integer-input probability at least \(H/(6X^2D)\). For each of the at most \(1/\gamma^2\) scoring first-coordinate residues modulo \(m\), there are at most \(1+X/m\) possible first coordinates in the dyad. Each one that is a unit determines the second coordinate modulo \(D\); that coordinate also lies in the interval \(J/p\) of length at most \(H/X\). It therefore has at most \(1+H/(XD)\) possibilities. Interchange the factors to count a hit on either, then divide by \(\asymp X^2/(\log X)^2\). Comparing this upper bound with the integer-input probability gives the displayed estimate after summing over visits. No estimate for primes in short progressions is needed. For example, at \(P=X^{1/2+o(1)}\), \(T,\gamma^{-1}=X^{o(1)}\), cell sizes \(U\ge X^{1/2+\nu}\) with fixed \(0<\nu<1/2\) give probability at most \(X^{-\nu+o(1)}\). This result allows both high and low input information but requires this many consecutive lifts in each counted transcript. It bounds the unit-cell score event only.

## Attaining the order of the bound for both factors

Fix an odd prime \(\ell\nmid N\). Draw \(k\) independent uniform units \(r_j\bmod\ell\), set \(s_j=N/r_j\bmod\ell\), and put \(V_j=c_{r_j}+c_{s_j}\). Draw independent coefficients \(e_j\) uniformly from \(\{-1,0,1\}\). With \(H=16\sqrt{k}\), emit the real function
\[
 f(v)=\max\{-1,\min\{1,H^{-1}\textstyle\sum_j e_j V_j(v)\}\}.
\]
The inverse pairs are the ordinary modular hyperbola. Its sampling is already used in the trace sieve. The calculation below concerns the two coefficients of a single bounded function after clipping. The earlier crossed-readings calculation treats a different source. [Modular-hyperbola sampling](sieved-sampling-benchmark-for-a-factor-sum-reading.md) · [Crossed Fourier readings after clipping](factor-coefficients-after-clipping-crossed-fourier-readings.md)

With probability \(1-(1-2/(\ell-1))^k\) some \(r_j=\pm p\bmod\ell\). On that event fix the first such \(j\) for the proof. Then \(V_j=c_p+c_q\), including when the two cosines coincide. Conditional on every residue drawn, put \(U(v)=\sum_{i\ne j}e_i V_i(v)\). At each label, the terms are independent, centered and bounded by 2. For \(k\ge2\), Hoeffding's inequality gives
\[
 \Pr(|U(v)|>H-2)\le2\exp(-(H-2)^2/(8(k-1)))<1/256 .
\]
For \(k=1\), \(U=0\). By averaging over labels and Markov's inequality, with probability at least \(3/4\) the exceptional labels have total fraction at most \(1/64\).

Hold these other coefficients fixed and try the three values \(e_j=-1,0,1\). Outside the exceptional labels each increment in \(e_j\) changes the reading by \(V_j/H\). On all labels the change differs from \(V_j/H\) by at most \(2/H\), since clipping is monotone and 1-Lipschitz. For \(a=p,q\), \(\langle V_j,c_a\rangle\ge1/2\) by cosine orthogonality. Each of the two **signed** inner products therefore increases by at least \(15/(32H)\) per increment. Its absolute value can be at most \(1/(5H)\) for at most one of the three choices. At least one choice makes both absolute scores exceed \(1/(5H)\). Thus one mask works with probability at least \([1-(1-2/(\ell-1))^k]/4\).

Take \(k=\min\{\ell,\lfloor(100\gamma)^{-2}\rfloor\}\). The exact successful scores exceed \(1/(80\sqrt{k})\ge5\gamma/4\). Rounding the returned function to uniform error at most \(\gamma/8\) preserves the target threshold. Computing each cosine and \(H\) with \(O(\log(k+1)+\log(1/\gamma))\) guard and precision bits suffices using bounded arguments. Modular inverses, elementary real arithmetic and uniform residue proposals have the displayed expected bit cost. Independent repetitions give the asserted lower bound on each fixed input. The analysis uses hidden factors to identify a witnessing list index; mask construction does not use that index.

## What an exact match buys

For \(\ell\equiv3\bmod4\), put \(\epsilon=(N/\ell)\) and find \(u^2=\epsilon N\bmod\ell\) by modular powering. The single public reading \(c_u\) equals **both entire target functions** exactly when \(q\equiv\pm p\bmod\ell\). For the plus congruence \(q\equiv p\), Hensel lifting gives two known possible values for \(p+q\bmod\ell^2\). For \(q\equiv-p\), lifting the roots of \(-4N\) gives two possible values for \(q-p\bmod\ell^2\). The critical-value construction was already available in the prime-power method. [Prime-power grids](when-prime-power-grids-give-factor-residues.md)

At the inverse-search scale \(P\asymp\sqrt X/(SA)\) of the large-prime shell proof, \(\log S=O((\log X)^{1/4}(\log\log X)^{3/4})\) and \(A=S^{o(1)}\). For an absolute \(c>0\), a \(\Theta(1/\log X)\) fraction of all balanced pairs have \(q-p\ge cX\) and a shell prime \(3\bmod4\) dividing the gap. Choose a uniform such **progression prime** in the shell, drawing integers and testing only primality and the class modulo four before using \(N\). There are \(\asymp P/\log P\) choices. On the counted inputs each draw hits a divisor of the gap with probability \(\gg\log P/P\). Thus \(1\le T\lesssim P/\log P\) independent proposals yield joint probability \(\gg T/P\) over pairs and proposals of the far gap and a correct doubled-modulus branch (a fair root sign costs another factor two). The matching upper \(O(T/P)\) follows already from (1) at a fixed threshold. One prime draw costs expected \(\mathrm{poly}(\log N)\); a cap of sufficiently many constant multiples of \(\log P\) integer proposals preserves a constant fraction of each prime's probability. Here local labels genuinely supply a trace congruence. At this scale, even \(T=\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) trials have joint probability \(N^{-1/4+o(1)}\) at fixed threshold. [Large-prime shell and trace verification](large-critical-prime-shell-and-factor-sum-join.md)

Much smaller grids have a different coverage law. Almost every balanced pair has a useful prime somewhere in a suitable subpower range, even among pairs with a macroscopic gap. The modulus that works is hidden. An expected quarter-time factoring result still requires sufficiently frequent verified hits on each remaining input. Equation (1) bounds the specified individual correlation event; decoding several weak readings jointly or using the full integer to produce a nonlocal reading would require a separate analysis. [Density-one subpower coverage](density-one-coverage-for-early-critical-prime-routes.md) · [Balanced-period Fourier reduction](balanced-period-fourier-reduction.md)

## From one sufficiently large grid to a verified divisor

There is a concrete distinction between the cost of finding a useful mask and the cost of recognizing its signal. Suppose a bounded function on \(\mathbb F_\ell\) is evaluable at requested labels to uniform error \(\gamma/8\), and has score at least \(\gamma\) at a proper divisor \(d\) of \(N\). Here the way the function uses \(N\) is unrestricted. At least one of the two complex Fourier coefficients at \(\pm d\bmod\ell\) has magnitude at least \(\gamma\). The rounded function retains a coefficient of magnitude at least \(7\gamma/8\). The randomized significant Fourier transform lists all coefficients above \(\gamma/2\) with constant success and \(\mathrm{poly}(\log\ell,1/\gamma)\) work and queries for a bounded function (rescale by 2 if necessary). Try both signs of the returned residues. A proper gcd with \(\ell\) can be returned first; use \(\ell\nmid N\) for the rest of the argument. [Akavia, Theorem 3.16](https://people.csail.mit.edu/akavia/AkaviaPhDThesis.pdf#page=61) · [Previous bounded-reading decoder](labeled-fejer-readings-for-semiprimes.md)

For a candidate \(r\in[0,\ell)\), test \(r\) itself, then write \(d=r+\ell z\). Try \(\beta=i/n\) for \(1\le i<n\), \(n=\lceil\log_2 N\rceil\). For \(d\ge\ell\ge3\) one of these trials has \(N^\beta\le d<2N^\beta\): take \(i=\lfloor n\log_N d\rfloor\). Split \(0\le z\le 2N^\beta/\ell\) into blocks of length \(\max(1,\lfloor N^{\beta^2}/4\rfloor)\). At block start \(z_0\) use the monic linear polynomial \(w+z_0+r\ell^{-1}\bmod N\). For the true \(z\), its value at \(w=z-z_0\) has gcd at least \(d\) with \(N\). The small-root algorithm finds such offsets in polynomial bit time per block. For every candidate \(d'\), including \(r\), require \(1<d'<N\) and exact divisibility before returning it. The number of blocks per size band is \(O(1+N^{\beta(1-\beta)}/\ell)\le O(1+N^{1/4}/\ell)\); all rational-power comparisons can use integer powers. [Cohn–Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2) · [Prior residue verification across factor sizes](when-prime-power-grids-give-factor-residues.md)

In particular, if \(\ell=N^{1/4}\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and both \(1/\gamma\) and the per-label cost are \(\exp(O(Q_N))\), verification of **one mask** fits that budget. The reduction works regardless of the factor ratio. For the explicit inverse-pair mask one can also test its named residues directly at this scale. A procedure producing a mask with the stated score on each fixed remaining input with probability \(\exp(-O(Q_N))\) at that work per attempt would pay for independent restarts. The local rule above falls short: on balanced pairs, with that many proposals and inverse threshold on this grid scale, (1) gives at most \(N^{-1/4+o(1)}\) population probability for even one qualifying score.
