# Capped dilations on one finite Menon pilot

Let \(n=pq\) for unknown distinct odd primes \(p<q\le Rp\), with \(R\) fixed and known. Put \(s=\lceil\sqrt n\rceil,\ G=\lceil n^{1/4}\rceil\), choose an even \(M\asymp G^3\) with fixed known scale bounds, and put \(P=4M,\ N=M^2\). Supply positive integers \(J,H\) in binary. One session chooses \(B\) uniformly among \(1,p-1,q-1,(p-1)(q-1)\), independently of a uniform integer \(U\in[JN,2JN)\). Retain this grid and this mesh pilot \(X=U/J\) at every query.

At a requested integer scale \(1\le r\le H\), let \(T_r=\lfloor r^2X\rfloor\) and draw \(D=1+\operatorname{Bin}(T_r,B^{-2})\). Set \(H_r=2r^2N+1,\ K_r=5^{16}(16nrP(4H_r+1))^8\). On one independent Bernoulli path of rate \(1/B\), the four outputs at \(j=K_r+iD,\ 0\le i\le3\), indicate that the time through \(j\) successes is at most \(js\) and its least residue modulo \(rP\) is below \(rP/2\). Each query uses fresh path and gap randomness conditional on the same \(B,U\). [Finite-mesh experiment](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md#a-written-finite-mesh-and-constant-success-per-session)

**Theorem.** Let \(b_-\) be any public positive integer lower bound for \(p-1\). One can take \(b_-=\max(1,\lfloor\sqrt{n/R}\rfloor-1)\asymp_R s\), using a fixed rational upper bound for \(R\) if needed. Let \(F(n)\ge1\) bound the expected bit cost of a verified complete factorization. Define
\[
      e_H=\min\left(1,\ G^{-2/5}+\frac{H}{JPb_-}\right),
      \qquad L_*=\lceil\log_2(2nJH)\rceil .
\]
There is an exact sampler for all adaptive requests within the cap. For a stopping time \(S\) of finite mean its expected bit work is at most
\[
   (1+\mathbb E S)\operatorname{poly}(L_*)
     + O_R\!\left(F(n)\min\{1,G^{-1}+e_H\mathbb E S\}\right).
                                                               \tag{1}
\]
The caller's own work is additional. In particular if verified factorization has \(F(n)=n^{o(1)}\), then the whole scale range \(1\le r\le H\) is accessible at polynomial expected cost per requested record whenever \(H\le JPb_-/F(n)\). The sampler uses the written cap and \(b_-\) to choose its gates. It needs no numerical evaluation of \(F(n)\).

## Rounding one phase across all requested scales

Test \(s,s+1\) for a proper factor and handle any fixed initial range directly. On the remaining inputs the smaller stochastic grid \(B=p-1\) satisfies \(B\le s-2\), and each larger stochastic grid satisfies \(B\ge s+1\). Choose the role using two fair bits. At the smaller role put \(q_0=JPB\) for the mathematical coupling. Draw \(v'\) uniformly on \([1,2)\) and independent \(A,E\) uniformly on \([0,1)\). Cut the integer pilot interval \([JN,2JN)\) at the multiples of \(q_0\), selecting the block containing \(JNv'\). In a full block with left endpoint \(u\), set \(U=u+\lfloor q_0A\rfloor\). In a clipped block \([l,h)\) use \(U=l+\lfloor(h-l)E\rfloor\). The blocks are selected in proportion to their lengths, and every site of a selected block is uniform. This defines the exact pilot once for the session. On every complete block and at every scale,
\[
   \left\|\frac{T_r}{rPB}-rA\right\|
       \le \frac r{q_0}+\frac1{rPB},\qquad
   \left|\frac{T_r}{r^2N}-v'\right|
       \le \frac{PB}{N}+\frac1{r^2N},                              \tag{2}
\]
where the first norm is distance to the nearest integer. Indeed \(u/q_0\) is integral, \(|\lfloor q_0A\rfloor/q_0-A|\le 1/q_0\), and rounding \(r^2U/J\) loses at most one site. [Complete integer blocks](individual-integer-dilations-of-one-retained-pair-clock.md#assigning-exact-lattice-phases-inside-full-blocks)

If \(v'\) is within \(Ps/N\) of an endpoint of \([1,2)\), factor, recover the block and simulate at the pilot just defined. This public event has probability \(O_R(G^{-1})\), uniformly in \(J\). Else the block is complete, and the ordinary branch uses a fresh Haar circle anchor and three displacements
\[
                  r A+\frac MP\sqrt{v'}(Z_0+Z_i),\qquad i=1,2,3,
\]
with four independent standard normals. Take all four half-circle bits. Every word has a positive probability lower bound \(\rho\) independent of \(r,v',A,J\). Conditional on \(Z_0\), each independent wrapped normal has standard deviation between \(1/4\) and \(\sqrt2/4\) and its density is bounded below by the nearest translate.

With the factors given and the retained values fixed in the interior, the binomial count has variance \(\asymp_R r^2G^2\). Outside an exponentially small lower tail \(D\gg_R r^2G^2\). The jittered count and the three conditional waiting sums match their respective normals except with probability \(O_R((rG)^{-2/5})\). The complete-block comparison bounds the remaining expected errors in the three normalized displacements on matches by a constant times the sum of the two right sides of (2), \(B/(rP)\), and \(1/B\). In that comparison the normalized drift is \(T_r/(rPB)\) and the normal scale before the finite-\(B\) adjustments is \(\sqrt{T_r}/(rP)\). The second part of (2) controls its replacement by \((M/P)\sqrt{v'}\). A fresh uniform anchor converts these displacement errors to bit mismatch probabilities. The cropped-anchor and deadline failures cost \(O((n+H_rs)/K_r+rP/\sqrt{K_r})\). Thus at any uncached smaller-grid request the known-factor coupling has conditional mismatch at most \(C_R e_H\) with an effective constant, including the trivial bound one when the cap is large. Precision and expected trial work are polynomial in \(L_*\). [Uniform-scale comparison and anchor](individual-integer-dilations-of-one-retained-pair-clock.md#conditional-simulation-at-the-requested-multiple) · [Exact normal couplings](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

## The factorization invoice

Choose a public dyadic gate probability \(\gamma\) by rounding \(16 C_Re_H/\rho\) up to a power of two and capping at one. Upper dyadic bounds within a constant factor for \(G^{-2/5}\) and the constants suffice. If \(\gamma=1\), factor at the first smaller-grid request and directly simulate the session at its decoded pilot. Otherwise a closed gate returns the reference word. At the first opening factor, compute \(U\), and use fresh coupled trials to draw the residual word of law \(\nu+(P_{\rm phys}-\nu)/\gamma\) at the same retained values. In detail, the probabilities of oriented mismatches into and out of each word \(y\) are each at most \(\rho\gamma/16\). Their coins scaled by \(1/\gamma\), then divided by \(\nu_y\ge\rho\) via an odds race and a fixed-gap conversion, use \(O_R(1/\gamma)\) expected trials. Propose \(y\sim\nu\) and accept with probability one half plus half the difference of the two ratio probabilities. The mean acceptance is one half. The gate pays for these trials and mixes the opening and closed laws to the exact physical kernel. Cache \(B,U\) after opening. Every later request then has its direct physical law at the same session values. [First-opening residual](persistent-pilot-records-on-one-pair-count-grid.md#correcting-and-retaining-the-physical-pilot)

At size one use a uniform \(U\) directly. At either larger role retain an independent uniform \(U\), use the zero word on a closed gate and the usual scaled any-hit coin on opening followed, on a head, by conditional physical rejection. A gate at \(8(s+1)^2/K_r\) suffices on the remaining inputs by the hitting-time variance bound. Its unconditional nonzero mass pays for the conditional draw, and factors are cached at the first opening. This gate is \(O_R(e_H)\). Thus in all roles, conditional on the setup and past internal history, an uncached round has at most \(O_R(e_H)\) probability of opening. The endpoint event contributes \(O_R(G^{-1})\) once. The probability of ever paying for factorization is at most one and also at most \(O_R(G^{-1}+e_H\mathbb E S)\), by summing before each requested round. The factoring randomness can be fresh at discovery.

Recovering the block and its pilot after a data-dependent opening uses the location of \(v'\) among \(O(1+N/(PB))\) cuts and the location of \(A\) or \(E\) among at most \(q_0+1\) cuts. Their unconditional extra precision past \(O_R(\log(2nJ))\) bits has a geometric tail. They need be resolved at most once. At every scale the reference arithmetic includes \(O(\log(2H))\) starting guard bits for \(rA\), with fresh anchor and comparison tapes paying for further precision. All factor-known counts, waits and floors use binary horizons, and all later queries reuse the exact same finite \(U\). Summing these costs proves (1).
