# Persistent Menon dilations of one real pilot

Let \(n=pq\), where \(p<q\le Rp\) are unknown distinct odd primes and \(R\) is fixed and known. Put \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), \(L=\lceil\log_2(2n)\rceil\). Choose an even \(M\asymp G^3\) with fixed known scale bounds, put \(N=M^2\), and choose \(P=M\) or \(P=4M\) for the session. Fix a positive rational \(\epsilon\le1\). Independently choose one grid size \(B\) uniformly among \(1,p-1,q-1,(p-1)(q-1)\) and one real \(X\) uniformly on \([N,(1+\epsilon)N)\). Retain both throughout.

At each requested positive binary integer \(m\), put
\[
 T_m=\lfloor m^2X\rfloor,\qquad P_m=mP,\qquad H_m=2m^2N+1,
 \qquad K_m=5^{16}\big(16nP_m(4H_m+1)\big)^8 .
\]
Draw one gap \(D_m=1+\operatorname{Bin}(T_m,B^{-2})\) by counting paired successes. On a fresh independent Bernoulli path of rate \(1/B\), let \(T_j^{\rm hit}\) be the time through the \(j\)-th success. Return four bits at quotas \(j=K_m+iD_m\), \(0\le i\le3\), each indicating \(T_j^{\rm hit}\le js\) and \([T_j^{\rm hit}]_{P_m}<P_m/2\). Brackets denote the least nonnegative residue. Repeated requests at any scale use fresh counts and paths conditional on the same \(B,X\). [Base pair-count clock](a-pair-count-clock-for-critical-shared-menon-gaps.md)

**Theorem.** These records have an exact online sampler from ordinary random bits. There is a fixed polynomial \(h\) such that, for any adaptive caller observing the returned records, the expected bit work through its stopping time \(J\) is at most
\[
       h(L)+\mathbb E\sum_{i=1}^{J}h\big(L+\operatorname{bitlen}(m_i)\big).
\]
Constants may depend on \(R,\epsilon\) and the scale bounds. In particular, with a supplied bit cap \(b\) the bound is \((1+\mathbb E J)h(L+b)\). The caller's own computation is additional. The construction shares two real random variables across the public reference records. Their arithmetic work and the later recovery of every required pilot floor are included. [Persistent conditional correction](persistent-pilot-records-on-one-pair-count-grid.md)

## A phase that dilates before the clock is rounded

Check \(s,s+1\) for proper divisibility, using known-factor simulation on a hit. A fixed initial range of inputs can also use the factors. Otherwise the smaller stochastic grid has \(B=p-1\asymp_R s\) and \(B\le s-2\). The two larger stochastic grids have \(B\ge s+1\). Choose the grid role at setup using two fair bits, without determining its numerical value.

On the smaller role independently draw \(v'\) uniformly on \(I=[1,1+\epsilon)\) and \(A\) uniformly on \([0,1)\). For the mathematical definition of \(X\), write \(\beta=BP/N\asymp_R G^{-1}\). Partition \(I\) at the integer multiples of \(\beta\), let \([l,r)\) be the cell containing \(v'\), and set
\[
                      v=l+(r-l)A,\qquad X=Nv.                            \tag{1}
\]
Conditional on the cell, \(v\) is uniform there. Thus \(X\) has the required uniform law at this grid. Test whether \(v'\) is within \(sP/N\) of an endpoint of \(I\). On this public event factor once, compute the cell, and use (1) for the entire session. Its probability is \(O_{R,\epsilon}(G^{-1})\). Else the cell is complete at every possible smaller grid size, so \(v/\beta\equiv A\pmod1\), and always \(|v-v'|\le\beta\). The ordinary sampler can use \(v',A\) without identifying the cell.

On a requested scale define the reference by a fresh uniform circle site \(u\) and independent standard normals \(Z_0,Z_1,Z_2,Z_3\). Read the four half-circle bits starting at \(u\) and using successive displacements
\[
          mA + (M/P)\sqrt{v'}\,(Z_0+Z_i),\qquad i=1,2,3.               \tag{2}
\]
Conditional on the two retained uniforms and on the fresh shared noise \(Z_0\), each independent displacement has a wrapped normal density bounded below everywhere by a fixed positive constant. Indeed its standard deviation is in \([1/4,\sqrt2]\), and one may keep only the nearest translate of the Gaussian density. The initial half-bit is fair. Every reference word therefore has a public positive lower bound \(\rho\) on its probability, uniformly over the scale and the retained values. Each comparison can use ordinary uniform and Gaussian tapes. Compute the full position including its fresh anchor before testing against the half boundaries. Conditional on the displacements this position is uniform modulo one. A width \(2^{-t}\) boundary strip costs \(O(2^{-t})\) probability, and multiplication by \(m\) requires only \(\operatorname{bitlen}(m)+O(t)\) input bits of \(A\). This cost bound is uniform even at prescribed retained values.

## A known-factor trial at any binary scale

Fix the two retained values outside the endpoint event. Set \(w=T_m/(m^2N)\), \(r_m=B/(mP)\), and \(c_0=M/P\). We have \(1\le w\le2\), \(|w-v'|\le\beta+1/(m^2N)\), and by the order of operations in \(T_m\),
\[
          \left\|\frac{T_m}{BmP}-mA\right\|\le\frac1{BmP},             \tag{3}
\]
where the norm is distance to the nearest integer. In fact \(mX/(BP)\equiv mA\pmod1\) on the complete cell.

With the factors, couple the binomial \(D_m-1\) to its matched real normal, standardized as \(Z_0\). Given \(D_m\), independently couple each fresh elapsed time \(W_i\) through \(D_m\) successes to its matched normal, standardized as \(Z_i\). The binomial and negative-binomial couplings jitter the integer uniformly within half a site and match to the normal outside an event of probability \(O(V^{-1/5})\) for binomial variance \(V\), or \(O(D_m^{-1/5})\) for the waiting sum. Their exact sampling and precision cost is polynomial in the written sizes. Here \(V\asymp_R m^2G^2\), and uniformly in \(T_m\), \(D_m\gg_R m^2G^2\) outside an exponentially small lower tail. The probability of any failure is \(O_R((mG)^{-2/5})\). Each standardized normal has the same standard marginal conditional on the previous draws when it is generated, so the four have the independent joint law prescribed for (2). [Exact jittered-count couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

On the binomial match, rounding the normal and adding the initial one give
\[
   r_m D_m=\frac{T_m}{BmP}
           + c_0\sqrt w\sqrt{1-B^{-2}}\,Z_0+O(r_m).
\]
Multiplying by \(r_m\) gives the corresponding square \(r_m^2D_m=c_0^2w+O(r_m(1+|Z_0|))\), since \(r_m=o(1)\). Dividing a difference of squares by \(r_m\sqrt{D_m}+c_0\sqrt w\ge1/4\), and using \(1-\sqrt{1-1/B}=O(1/B)\), yields
\[
 |r_m\sqrt{D_m(1-1/B)}-c_0\sqrt{v'}|
   \le C_R\left[r_m(1+|Z_0|)+1/B+\beta+1/(m^2N)\right].            \tag{4}
\]
On a waiting-time match \(W_i/P_m\) is within \(1/(2P_m)\) of \(r_mD_m+r_m\sqrt{D_m(1-1/B)}Z_i\). Equations (3) and (4) bound its circle distance to (2) on matches by an expression with expectation \(O_R(G^{-1})\), since \(r_m=O_R(1/(mG))\) and all the required normal absolute moments are bounded. For this expectation bound the nonnegative error expression may be integrated over the full normal law.

Independently use the cropped anchor at \(K_m\): on the good flag keep its uniform grid residue and otherwise refresh it uniformly. Jitter this site by a uniform fraction of a site to obtain \(u\). The integer half-bits are unchanged by this positive jitter. The flag fails with probability at most \(n/K_m+4P_m/\sqrt{K_m}\). On the smaller grid the variance of each hitting time at a fixed quota \(j\ge K_m\) gives \(\Pr(T_j^{\rm hit}>js)\le n/K_m\), also after conditioning on \(D_m\), since the clock and path trials are independent. For the three partial sums of the displacements, a circle error of size \(e\) can change a half-bit at an independent uniform anchor with probability at most \(2e\). Combining the errors gives a uniform conditional mismatch bound between the physical word and (2) of
\[
 C_R\big((mG)^{-2/5}+G^{-1}+n/K_m+P_m/\sqrt{K_m}\big)
                         =O_R(G^{-2/5}).                              \tag{5}
\]
Here and below constants may also depend on the two scale bounds. This comparison is for every allowed interior pair \(v',A\), even when a query is chosen using previous returned measurements. [Cropped anchor](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

## Correcting the current word while retaining the real pilot

Choose an independent gate at each uncached smaller-grid query with probability \(\gamma=2^{-\lfloor\lfloor\log_2G\rfloor/8\rfloor}\). For large inputs (5) is at most \(\rho\gamma/16\). On closure return (2). On the first opening factor, determine the cell of (1), and evaluate the physical pilot floor for this request. Write \(\nu_y,P_y\) for the reference and physical word probabilities conditional on \(v',A\). At this opening draw from the residual law \(\nu+(P-\nu)/\gamma\). To do this let \(a_y,d_y\) be the probabilities of coupled mismatches into and out of \(y\). Propose \(y\) from the reference and accept with probability \((1+a_y/(\gamma\nu_y)-d_y/(\gamma\nu_y))/2\). Either ratio coin is obtained by a fixed-gap linear factory on the mismatch indicator, followed by an odds race against a reference \(y\)-coin and fixed-gap conversion of the winning odds. Indeed the scaled mismatch is at most \(\rho/16\) and the ratio at most \(1/16\). The mean acceptance is \(1/2\), hence the gate pays for the expected \(O(1/\gamma)\) trials on opening. Cache the factors and the affine description of \(X\) in (1). All subsequent words are direct physical draws at their own scales on this same \(X\). The current query mixes to its physical law at the fixed retained variables whether the cache had already been populated or was empty. Induction over the caller's history gives the required session law. [First-opening correction](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot)

At size one take one directly uniform \(X\) on its prescribed interval and use \(D_m=1+T_m\) at each request. At either larger grid retain one directly uniform \(X\). Conditional on any quota and scale the probability of a nonzero word is at most \(e_m=4(s+1)^2/K_m\), by the variance bound for a hitting time below its deadline when \(B\ge s+1\). Until the first opening use the zero word on closure of a gate at \(2e_m\). On opening factor, produce the nonzero-event indicator scaled by the inverse gate probability, and on a head sample conditional on a nonzero word by rejection; otherwise return zeros. Its unconditional reach probability pays the rejection. Cache the factors and continue on the same pilot. An initial bounded range may be treated directly. Every gate, cell and factor discovery is internal.

## Paying for floors chosen after earlier records

Each required pilot can be computed from one uniform tape \(U\) by \(X=C+DU\), with known rational \(C,D\), \(0<D\le 2N\), and \(O_R(L)\)-bit coefficients (with the fixed interval understood). For the smaller role \(U=A\) once the cell in (1) is known. Determining that cell when needed is a one-time operation. The \(O_R(G)\) possible boundaries and the uniform density of \(v'\) give a geometric precision tail beyond \(O_R(L)\) bits. This unconditional bill holds even when factor discovery depends on earlier records, because cell determination is required at most once. At each role the marginal density of \(X\), after averaging the entire initial setup, is uniform on an interval of length \(\epsilon N\).

Here is an adaptive floor procedure that also permits unbounded bit lengths. For a request of bit length \(b\), let \(Q_b=2^{2b}\). Every rational boundary \(j/m^2\) for scales of that length has reduced denominator at most \(Q_b\). Distinct such rationals are separated by at least \(Q_b^{-2}\), by cross multiplication. Use the same first \(t_b=C_1(L+b)\) digits of \(U\) on every request of this length, for a sufficiently large integer \(C_1\). The resulting rational enclosure of \(X\) has width at most \(2N2^{-t_b}<1/(4Q_b^2)\). Thus it contains at most one possible rational boundary, across *all* scales of length \(b\). For the current \(m\) test by integer arithmetic whether the enclosure crosses a multiple of \(1/m^2\). If no cut is present the floor is known.

At the first ambiguous request of this length the rational cut \(r=j/m^2\) is identified. Compare the actual \(X\) to \(r\) by further refinement. Store a rational midpoint on the determined side of \(r\) **inside the original enclosure**, with \(O_R(L+b)\) bits. This point gives exactly the same integer floor as \(X\) for every later \(m\) of this bit length, since there is no other cut in the enclosure. A cut at an endpoint uses the side containing the interval interior. The equality of the continuous \(X\) to any rational cut has probability zero simultaneously for all scales. Enclosures before a stored representative are reproducible from the retained tape. Representative slots can be assigned deterministic addresses of size \(\operatorname{poly}(L+b)\) by reserving \(O_R(L+j)\) bits for each earlier length \(j\).

To bound the one possible long refinement at length \(b\), there are \(O((N+1)Q_b^2)\) reduced rationals of denominator at most \(Q_b\) within distance one of the support of \(X\). This follows by counting numerators one denominator at a time. At depth \(t_b+u\), a still ambiguous comparison places \(X\) within \(2N2^{-t_b-u}\) of such a rational. By its unconditional marginal density, the probability that **any** query of length \(b\) ever needs this refinement is at most
\[
 C_\epsilon (N+1)Q_b^2\,2^{-t_b-u}\le C_{R,\epsilon} 2^{-b-u}.
\]
The choice of \(C_1\) uses \(N=O_R(2^{2L})\). Thus all work beyond the ordinary polynomial cost per request, summed over the possible refinements and over **every** bit length, has polynomial unconditional expected cost in \(L\). This bound uses no independence assumption about a chosen scale and the retained pilot. For a fixed bit cap a single starting enclosure at that cap and a single representative would also suffice.

All other known-factor calculations at a requested scale have expected bit work polynomial in \(L+\operatorname{bitlen}(m)\). The horizons, quotas and period have written lengths on that scale, and a geometric tail for the excess bit length of an unbounded waiting time follows by Markov's inequality at doubling horizons. The normal comparisons and binomial draws apply conditionally on these integers. A verified complete factorization costs \(n^{o(1)}\) in expectation, paid by the initial endpoint event or by the appropriate query gate. Summing conditional costs only over requested queries, and adding the unconditional cell and floor charges above, proves the theorem. The placement of the floor in (3) is part of the experiment. A separate receiver treats a persistent integer pilot multiplied by \(m^2\). [Integer-pilot receiver](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md)
