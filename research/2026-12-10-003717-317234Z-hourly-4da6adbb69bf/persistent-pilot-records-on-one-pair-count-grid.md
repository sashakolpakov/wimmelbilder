# Persistent pilot records on one pair-count grid

Let \(n=pq\) for unknown distinct odd primes \(p<q\le Rp\), with fixed known \(R\). Put \(G=\lceil n^{1/4}\rceil,\ s=\lceil\sqrt n\rceil,\ b_- =\max(2,\lfloor\sqrt{n/\lceil R\rceil}\rfloor-1)\), and take an even period \(M\asymp G^3\) with fixed known scale bounds. Choose one grid size \(B\) uniformly among \(1,p-1,q-1,(p-1)(q-1)\). Fix \(0<\delta<1\). Independently of the grid choose one integer pilot \(T\) uniformly from a prescribed nonempty full residue class in \([M^2,2M^2)\), of integer stride
\[
                         1\le d\le M b_-G^{-\delta}.
\]
Both \(T\) and the grid are retained throughout. In each round the caller supplies an integer \(0\le a\le G^{4-\delta}\). Independently on the retained grid, draw the elapsed time \(H_a\) through \(a\) successes at rate \(1/B\), taking \(H_0=0\). Draw \(D=1+\operatorname{Bin}(T+H_a,B^{-2})\), the count of paired successes plus one. On a fresh path of independent rate-\(1/B\) trials let \(T_j\) denote the time of success \(j\). Return the four bits
\[
  X_i=\mathbf1_{\{T_{K+iD}\le (K+iD)s,\ [T_{K+iD}]_M<M/2\}},\quad 0\le i\le3,
  \qquad K=5^{16}\big(16nM(4(2M^2+1)+1)\big)^8.
\]
Here \([\cdot]_M\) is the least nonnegative residue. The auxiliary elapsed time, the paired successes and the waiting path use independent trials conditional on the parameters that specify them. Each round uses fresh trials. In particular the second record after a first query at \(a=0\) can use a fresh elapsed offset of any allowed size while retaining the first record's pilot. [Single-record pair-count clock](a-pair-count-clock-for-critical-shared-menon-gaps.md)

**Theorem.** There is an exact online sampler for these records with expected bit work at most \((1+\mathbb E N)\operatorname{poly}(\log(2n))\) for a caller stopping after \(N\) records with finite mean. The caller's own work is additional. The next offset and stopping decision may depend on all preceding returned bits. The sampler keeps its internal correction flags private. The case \(d=1,a=0\) gives any number of records on the same unrestricted hidden pilot and grid. One may also return the residue of a uniform pilot modulo a written admissible \(d\) before producing the records, by drawing a residue with its public class-size weight and applying the theorem to that class.

## Linking the pilot to two uniform random variables

Test \(s,s+1\) for proper divisibility and complete the experiment directly on a hit. A fixed initial range also uses direct factorization. On the smaller stochastic role \(B=p-1\) we then have \(b_-\le B\le s-2\) and \(b=B/M\asymp_R G^{-1}\). Write the progression as \(t_0+dj,\ 0\le j<J\). Draw \(v'\) uniformly on \(I=[t_0/M^2,(t_0+dJ)/M^2)\) and \(A\) uniformly on \([0,1)\), independently. The length of \(I\) is \(1+O(d/M^2)\), since the interval of eligible integers has length \(M^2\). For large inputs \(I\subset[1,3]\) and \(|I|\ge1/2\).

For the mathematical definition of the physical pilot, intersect \(I\) with the partition at all integer multiples of \(b\). Let \([l,r)\) be the cell containing \(v'\) and put
\[
       v=l+(r-l)A,\qquad T=t_0+d\left\lfloor (M^2v-t_0)/d\right\rfloor .       \tag{1}
\]
Given the cell, \(v\) is uniform on it. Thus \(v\) is uniform on \(I\), and (1) makes \(T\) exactly uniform on the prescribed progression. In a complete cell \(v/b\equiv A\pmod1\) and \(|v-v'|\le b\). The sampler tests whether \(v'\) lies within \(s/M\) of either endpoint of \(I\). On this event it factors, determines (1), and uses that pilot for all rounds. This costs one factorization with probability \(O_R(G^{-1})\). Off this event the cell is complete for every possible smaller grid. Formula (1) then defines the retained pilot without requiring its value on the ordinary branch.

## Conditional comparison for a fresh record

Fix the two retained uniform values off the endpoint event. The reference word uses a fresh uniform circle site \(u\) and independent standard normals \(Z_0,Z_1,Z_2,Z_3\). Starting at \(u\), use the three successive circle displacements
\[
                A+a/M+\sqrt{v'}Z_0+\sqrt{v'}Z_i,\qquad i=1,2,3.
\]
Read the four half-circle bits. The term involving \(Z_0\) is shared within this record and is redrawn in the next. Conditional even on \(Z_0\), the three fresh wrapped normals have density at least \((6\pi)^{-1/2}e^{-1/8}\) at every site by the nearest integer translate. Thus every reference word has a known constant lower bound \(\rho>0\), uniform in the retained values and the offset. A draw uses ordinary random bits.

With the factors known, couple the physical and reference record at these same retained values. First draw \(H_a\) and put \(w=(T+H_a)/M^2\). Then
\[
 \Pr(H_a>M^2)\le aB/M^2,\qquad
 \mathbb E|H_a-aB|/(MB)\le\sqrt a/M.
\]
Use the exact local comparison of the binomial pilot count to a real normal, standardized as \(Z_0\). Given \(D\), independently couple each of the three positive waiting-time sums \(W_i\) to its matched normal, standardized as \(Z_i\). These standardized marginals are independent normals conditional on \(H_a\) and the retained inputs, since at each draw the standardized marginal is the same for every preceding history. Relative to its own matched real normal a jittered binomial of variance \(m\ge1\) has coupling failure at most \(C m^{-1/5}\), and for a sum of \(D\) geometric waiting times the bound is \(C D^{-1/5}\). Each coupling draws both exact marginals. Here the binomial variance is at least \(c_R G^2\) since \(T\ge M^2\). Uniformly in \(H_a\), the probability of \(D<c'_R G^2\) is exponentially small by the binomial lower tail. The probability of at least one local failure is \(O_R(G^{-2/5})\). [Local estimates and sampling of the overlap densities](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

On matches with \(H_a\le M^2\), one has \(1\le w\le3\). The binomial mean and standard deviation give
\[
 bD=w/b+\sqrt w\,Z_0+O_R\big(G^{-1}(1+|Z_0|)\big),\qquad
 b\sqrt{D(1-1/B)}=\sqrt w+O_R\big(G^{-1}(1+|Z_0|)\big).
\]
For the first expression the exact normal coefficient is \(\sqrt w\sqrt{1-B^{-2}}\), and the added one and integer rounding cost at most \(3b/2\). For the second, multiply the first bound by \(b\) and use \(|\sqrt{x}-\sqrt w|\le|x-w|\) at \(x\ge0,w\ge1\). Each \(W_i/M\) is within \(1/(2M)\) of \(bD+b\sqrt{D(1-1/B)} Z_i\) on a match. To compare the shared drift to \(A+a/M\), its circle distance is at most
\[
                d/(MB)+|H_a-aB|/(MB),
\]
by (1). Also \(|w-v'|\le b+d/M^2+H_a/M^2\). The expected absolute changes in the normal terms on replacing \(\sqrt w\) by \(\sqrt{v'}\) are bounded by a constant times \(b+d/M^2+aB/M^2\), dropping exceptional indicators and using conditional normal marginals.

Independently draw the cropped anchor at \(T_K\). On its good flag retain its uniform grid residue, and otherwise refresh it uniformly. Jitter by an independent uniform fraction of a site to obtain \(u\), which leaves the uncensored half-bit unchanged after integer displacements. The flag fails with probability at most \(n/K+4M/\sqrt K\). Conditional on every \(D\), each of the four deadlines fails on the smaller grid with probability at most \(n/K\) by the variance of \(T_j\) at \(j\ge K\) and \(B\le s-2\). This argument allows unbounded elapsed offsets. Since two shifts by circle distance \(h\) from the independent \(u\) disagree on a half-bit with probability at most \(2h\), summing the three partial-displacement estimates gives conditional word mismatch at most
\[
 C_R\big(G^{-2/5}+G^{-1}+d/(MB)+aB/M^2+\sqrt a/M+n/K+M/\sqrt K\big)
          =O_R(G^{-2/5}+G^{-\delta}).                                    \tag{2}
\]
Constants also depend on the fixed scale bounds. This bound holds at every retained pair in the interior and every allowed \(a\). [Cropped-anchor coupling](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

## Correcting and retaining the physical pilot

Choose a rational \(0<\eta<\min(\delta,2/5)\) and the dyadic gate \(\gamma=2^{-\lfloor\eta\lfloor\log_2G\rfloor\rfloor}\). For sufficiently large inputs (2) is below \(\rho\gamma/16\). Until factors are discovered, use an independent gate on each query. On closure return a reference word. On the first opening factor, recover \(T\) from (1), and **on this opening** draw the residual distribution described next. Cache the factors and the integer \(T\). All later rounds use exact physical simulation with the same \(T,B\).

For a word \(z\) write \(\nu_z,P_z\) for its conditional reference and physical probabilities, and \(a_z,d_z\) for mismatch probabilities into and out of \(z\) in the coupling. Propose \(z\) from \(\nu\) and accept with probability \(\tfrac12[1+a_z/(\gamma\nu_z)-d_z/(\gamma\nu_z)]\). To make either ratio coin, scale its mismatch indicator by \(1/\gamma\) with the fixed-gap linear factory, race this scaled coin against a reference \(z\)-coin, and convert the winning odds to the required ratio coin. Both odds are at most \(1/16\). Choose fairly between the first ratio coin and the complement of the second. The mean acceptance is \(1/2\), giving open-branch masses \(\nu_z+(P_z-\nu_z)/\gamma\). Its expected \(O(1/\gamma)\) trials are paid by the gate. This computation needs only samples at the retained pair and the current offset. [Finite-law correction using samples](one-hidden-rank-mark-on-the-critical-pair-count-clock.md#the-size-coin-gives-the-joint-marked-law)

Given the two uniform values, each uncached round mixes to \(P\) exactly. A cached round also has law \(P\). Conditional on the entire earlier internal history the next visible kernel, for the chosen \(a\), is therefore the physical kernel at the same \(T,B\). This proves the adaptive joint law by induction, including after averaging over the retained values. The conditional estimate (2) applies at the chosen offset after every visible history.

At size one draw one ordinary uniform \(T\) on the progression and keep it. Here \(H_a=a\) and the quota is \(1+T+a\). At either larger size also draw and keep one such \(T\). Conditional on every quota and offset, the probability of a nonzero word is at most \(e_1=4(s+1)^2/K\) by the variance bound on the four deadlines. Until factor discovery use the zero word on closure of a \(2e_1\) gate, capped at one. On an opening factor and scale the nonzero-word indicator by the inverse gate probability. On success draw a fresh physical word conditional on being nonzero by rejection, and otherwise return zeros. If the gate has size one simply use the physical law. The unconditional reach of the rejection pays its cost. Cache factors after this opening and use the retained \(T\) on subsequent rounds. On all roles the gate and any factor discovery remain internal.

The precision work for locating the cell and rounding (1) is paid once. The uniform \(v'\) is near one of \(O(1+M/B)\) cell boundaries with probability at most their number times a constant times the requested uncertainty. The derived \(v\) is uniform on \(I\), so the same bound uses \(O(1+M^2/d)\) boundaries for the pilot floor. Affine evaluation of \(v\) then needs only \(O(\log n)\) initial guards and a number of further bits with a geometric tail. The unconditional mean work for these two computations is polynomial in \(\log n\) even if the round at which they are first needed depends on earlier records, since they are performed at most once. The endpoint test has the same precision property. For subsequent public and coupled word comparisons the fresh independent uniform anchor bounds the boundary-strip probability uniformly for every fixed pair of retained values. Conditional on a query, known-factor sampling of \(H_a\) by doubling waiting-time horizons has polynomial mean work in the written sizes. Markov's inequality at dyadically increasing multiples of \(1+aB\) bounds all fixed moments of the excess bit length, which also pays for the random pilot horizon and quota. The count-coupling precision estimates then apply conditionally on these integers.

Verified complete factorization has expected cost \(F(n)=n^{o(1)}\). The initial endpoint event pays \(O_R(G^{-1})F(n)\), and at any requested uncached round the factor gate costs at most \((\gamma+2e_1)F(n)\) in expectation given the past. All other per-round work has the uniform conditional mean bound above, apart from the one-time pilot computation. Summing only over requested rounds proves the theorem. The reference shift \(a/M\) is computed from the query. The elapsed times \(H_a\), pilot integer, grid size and quotas are hidden in the experiment. [Factorization and gate estimates](exact-four-bit-sampling-at-one-shared-menon-lag.md#sampling-the-signed-correction)
