# Shared-process pair-count increments at elapsed-success offsets

Fix a known balance bound \(R\), an unknown semiprime \(n=pq\) with distinct odd primes \(p<q\le Rp\), and \(0<\delta<1\). Put \(G=\lceil n^{1/4}\rceil\), \(s=\lceil\sqrt n\rceil\), and take an even \(M\asymp G^3\) with fixed known scale bounds. Use
\[
 K=5^{16}\bigl(16nM(4(2M^2+1)+1)\bigr)^8.
\]
A uniform divisor chooses one grid size \(B\in\{1,p-1,q-1,(p-1)(q-1)\}\). Let \(C_t\) be **one** Bernoulli counting process of rate \(B^{-2}\). Independently let \(W_j\) be the time through \(j\) successes on **one** rate-\(1/B\) waiting trajectory. For a supplied nonnegative integer \(T\) and a supplied integer \(0\le a\le G^{4-\delta}\), independently draw \(H_a\), the time through \(a\) successes at rate \(1/B\), with \(H_0=0\). Return
\[
 X_0=\mathbf1_{\{W_{K+1+C_T}\le(K+1+C_T)s,\ [W_{K+1+C_T}]_M<M/2\}},
 \quad
 X_1=\mathbf1_{\{W_{K+1+C_{T+H_a}}\le(K+1+C_{T+H_a})s,\ [W_{K+1+C_{T+H_a}}]_M<M/2\}}.       \tag{1}
\]
The two observations share their count prefix and their waiting path. The elapsed offset is hidden and depends on the grid; it is not a prescribed deterministic pilot increment. The pilot \(T\) may also be drawn from any supplied grid-independent distribution with a paid sampler. Its written bit length is charged. [Persistent-pilot model with fresh records](persistent-pilot-records-on-one-pair-count-grid.md)

**Theorem.** The exact physical pair (1) has an algorithm of expected bit cost polynomial in \(\log(2n)+\log(2+T)\), with constants depending on \(R,\delta\) and the scale bounds. It need not disclose factors. More generally, before imposing the bound on \(a\), its cost is bounded by a bit polynomial times
\[
 1+F(n)\min\!\left(1,\frac{\sqrt{as}+1}{M}+\frac nK+\frac M{\sqrt K}\right),       \tag{2}
\]
where \(F(n)=n^{o(1)}\) is an unconditional expected cost for verified complete factorization. The polynomial also charges \(\log(2+a)\). The theorem does not supply (1) with a caller-prescribed deterministic increment in place of \(H_a\).

## The exact increment law

Conditional on \(B\), the increment \(C_{T+H_a}-C_T\) is independent of \(C_T\). If \(S\) is the waiting displacement between the two quotas in (1), then, conditional on \(H_a=h\), it is a sum of \(\operatorname{Bin}(h,B^{-2})\) independent positive geometric waits of mean \(B\). Random stopping of the waiting path at the first quota preserves the independence of the subsequent waits. Consequently \(S\) is independent of \(C_T\) and of the waiting prefix, conditional on the grid.

For one elapsed success, define
\[
 r=\frac{B^2-1}{B^2+B-1},\qquad \theta=1-r=\frac B{B^2+B-1}.
\]
Composing the geometric generating function for \(H_1\) with that of one paired-success waiting contribution gives
\[
 \mathbb E z^S=
 \frac{(B^2-1)-(B^2-B-1)z}{(B^2+B-1)-(B^2-1)z}
 =r+\frac{\theta^2z}{1-rz}.                                      \tag{3}
\]
Thus \(S=0\) with probability \(r\); otherwise it is a positive geometric variable of rate \(\theta\). For \(a\) elapsed successes the increments in (3) are independent. In particular
\[
                 \mathbb E S=a,\qquad
                 \operatorname{Var}S=2a(B-B^{-1}).               \tag{4}
\]
These identities also hold at \(B=1\), where \(S=a\). Given the grid, an alternative exact draw is \(N\sim\operatorname{Bin}(a,\theta)\), followed by the time through \(N\) successes at rate \(\theta\), with zero when \(N=0\). This draws the required displacement marginal; it does not return the discarded elapsed offset or a full count path.

Given factors, a coupled trial has polynomial expected bit work in the written lengths. Draw \(C_T\sim\operatorname{Bin}(T,B^{-2})\), the actual elapsed offset \(H_a\), and \(J\sim\operatorname{Bin}(H_a,B^{-2})\). Independently draw the anchor \(W_K\), the waiting prefix through \(1+C_T\) successes, and a sum of \(J\) further geometric waits. This retains the actual second quota \(K+1+C_T+J\), needed for its deadline. The alternative sampler following (4) alone supplies the displacement marginal, not that quota. Binary-size binomials and waiting times are sampled without enumerating their trials. Doubling horizons and hypergeometric location give waiting times whose excess bit lengths have exponentially decaying tails. The bounds apply conditionally to the random \(H_a,J\) and prefix count, whose bit lengths have bounded polynomial moments. [Binary counts and waiting-time precision](critical-shared-menon-lags-and-a-gaussian-comparison.md#a-local-gaussian-coupling-for-two-count-laws)

## A public pair and a uniform coupling bound

First test \(s,s+1\) for proper divisibility, and use direct known-factor simulation on a hit. Handle a fixed bounded initial range directly. On the smaller grid, \(B=p-1\le s-2\). The cropped-anchor flag at \(W_K\) fails with probability at most
\[
                         n/K+4M/\sqrt K.
\]
On the flag its residue is exactly uniform; off the flag replace it by a fresh uniform residue. Add the actual waiting prefix through \(1+C_T\) successes, reduce modulo \(M\), and jitter by an independent uniform fraction of one grid step. The resulting circle site \(U\) is uniform and independent of \(S\). On the flag it preserves the actual uncensored first bit and, after the integer shift \(S\), the second bit. [Exact cropped-anchor flag](periodic-lag-labels-for-two-menon-hitting-times.md#a-uniform-anchor-and-its-physical-correction)

Use the public reference pair
\[
             Y=(f(U),f(U+a/M)),\qquad f=\mathbf1_{[0,1/2)}.
\]
If \(h=[a]_M/M\) and \(d=\min(h,1-h)\), its four known rational masses are
\[
              \nu_{00}=\nu_{11}=\tfrac12-d,
              \nu_{01}=\nu_{10}=d.                              \tag{5}
\]
Some may vanish. There is no uniform positive-atom assumption.

Conditional on either random quota \(j\ge K\), Chebyshev's inequality bounds a smaller-grid deadline failure by \(n/K\), uniformly in \(T,a\). The counts are independent of the waiting path, so the bound remains valid at these random indices. Two half-bits shifted from a uniform circle site by a difference \(x\) disagree with probability at most \(2|x|\). Equations (4) and (5) therefore give the explicit mismatch bound
\[
 \Pr(X\ne Y)\le e_0:=
        \frac{2\sqrt{2as}}M+\frac{3n}K+\frac{4M}{\sqrt K}.         \tag{6}
\]
The bound does not depend on the pilot value or on a lower bound for a positive reference atom. A computable rational bound \(e\le1\) is obtained by replacing each square root in a numerator by its ceiling and \(\sqrt K\) in the denominator by its floor, then clipping the resulting upper bound at one. Its extra cost is \(O(1/M+M/K)\). At the asserted range of \(a\), \(e=O_R(G^{-\delta/2}+G^{-1})\).

## Exact finite-law correction when reference atoms can vanish

Here is the correction used with (5). It also explains why tiny rational atom masses do not impose a numerical rejection cost. Let \(P\) be the physical law on a finite alphabet of size four, let \(\nu\) be the explicitly known reference, and suppose a known-factor coupled trial obeys \(\Pr(X\ne Y)\le e\). Write
\[
 d_y=\Pr(Y=y,X\ne y),\qquad e_* =\Pr(X\ne Y).
\]
Draw \(y\sim\nu\). For its positive atom put
\[
                    \gamma_y=\min(1,2e/\nu_y).
\]
On closure return \(y\). On opening, factor \(n\) if needed. With probability \(d_y/(\gamma_y\nu_y)\), replace \(y\) by the physical coordinate of a fresh coupled trial conditional on \(X\ne Y\); otherwise retain \(y\).

For \(\gamma_y<1\), the replacement probability is \(d_y/(2e)\le1/2\), obtained from the ordinary \(d_y\)-indicator by a fixed-gap linear Bernoulli factory. It costs \(O(1/e)\) coupled trials, paid by the probability \(\nu_y\gamma_y=2e\) of reaching that atom's open branch. For \(\gamma_y=1\), repeatedly draw the coupling until \(Y=y\), then use its mismatch indicator. This is an exact coin of probability \(d_y/\nu_y\), even at one. Its mean cost \(1/\nu_y\) is paid by the reach probability \(\nu_y\). A reference atom of mass zero is never proposed. The final mismatch-conditional trial is requested with total unconditional probability \(e_*\), paying its \(1/e_*\) mean rejection cost; at \(e_*=0\) it is never requested. Each fresh trial is charged when reached, so outcome-dependent trial costs cause no extra factor. [Fixed-gap factory and coupled replacement](exact-four-bit-sampling-at-one-shared-menon-lag.md#correcting-words-missing-from-the-public-table)

The output probability at any symbol \(x\), including one with \(\nu_x=0\), is
\[
 \nu_x-d_x+\Pr(X=x,X\ne Y)=P_x.
\]
The total factor-gate probability is at most \(\sum_y\min(\nu_y,2e)\le8e\). All other unconditional expected coupled work is bounded by an absolute constant. Gates and (5) are rational; lazy comparisons and the established coupled-trial precision bounds give polynomial expected bit work. A rare atom with \(\gamma_y=1\) may require a long conditional retry, but its unconditional work is already charged above.

## The other grid roles and the complete invoice

At \(B=1\) the timestamps in (1) are \(K+1+T\) and \(K+1+T+a\), so both bits are computed directly. After the initial divisibility checks either larger grid has \(B\ge s+1\). Conditional on every quota, its probability of a hit is at most \((s+1)^2/K\). The union for the two bits is at most \(e_1=2(s+1)^2/K\). Use the zero pair as baseline and open a gate of probability \(\min(1,2e_1)\). On opening factor and restore the nonzero-pair contribution by scaling its indicator and then sampling a fresh physical pair conditional on being nonzero. The unconditional reach pays the conditional retry. A gate of size one uses direct simulation. [Rare-hit correction](exact-four-bit-sampling-at-one-shared-menon-lag.md#sampling-the-signed-correction)

Choose the original role uniformly and apply its construction. The factorization gates remain internal. The total expected work is a bit polynomial times \(1+\min(1,8e+2e_1)F(n)\), proving (2). Since \(F(n)=n^{o(1)}\), the negative fixed power in (6) pays it in the stated range. The factorization bound is unconditional and verified; no smoothness promise is used. [Lenstra–Pomerance factorization bound](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)

One can retain the chosen grid and any already written pilot across several records, using fresh count and waiting paths for each record. Until factor discovery use the indicated per-record gates; on a first opening complete that record by its correction, cache factors, and subsequently simulate the physical kernel. The conditional bounds are uniform in the pilot and allowed offset. Therefore adaptive choices and stopping after \(N\) records cost \((1+\mathbb E N)\operatorname{poly}(\log(2n))\), additionally charging the caller's work and any larger written pilot lengths. This statement does **not** retain one count or waiting path across different records. Their sharing in (1) is within each returned pair.

For a deterministic pilot increment \(\Delta\), the corresponding displacement instead has mean \(\Delta/B\) and variance \(\Delta(2-B^{-1}-B^{-2})\). Its first-harmonic characteristic is \([1+(\phi_h-1)/B^2]^\Delta\), where \(\phi_h\) is the geometric-wait characteristic. At \(\Delta\asymp M^2\), the drift \(\Delta/(BM)\) remains unknown and the damping is of constant order. Substituting \(a\) for \(\Delta/B\) would require an additional hidden-grid operation. The source above acquires the actual elapsed-success increment; it does not supply that deterministic-increment law or a narrow-pilot oracle.
