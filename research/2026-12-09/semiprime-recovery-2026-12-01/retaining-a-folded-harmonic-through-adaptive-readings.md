# Retaining a folded harmonic through adaptive readings

Let \(N=pq\) with distinct odd primes of ratio less than two, in either order. Let \(D\) be a public power of two bounded below by a constant times \(\sqrt N\), with \(D/\sqrt N=N^{o(1)}\). The reference draws one uniform odd \(j\in[1,p-1]\) and keeps \(m=[qj]_D\) throughout. Fix a dyadic \(2\le L\mid D\) and an odd residue \(r_0\bmod L\) occurring in the reference. The target \(\mu\) is the conditional law of \(z=(m-r_0)/L\bmod M\), \(M=D/L\). The baseline \(\nu\) makes \(z\) uniform modulo \(M\).

A public policy makes at most \(T\ge1\) queries. At each query it specifies positions of binary digits of \(z\), using the answers already returned. The simulator samples **one** baseline \(z\). Before disclosing each answer it tests the shape of the whole prefix, including the positions just requested. It may stop there with a verified divisor. The reference uses the same public stopping rule. The joint guarantee includes the earlier answers and the position of a factor exit.

## The available test of a single frequency

Write \(e_c(x)=\exp(2\pi i x/c)\). For any named frequency \(h\bmod M\) and tolerance \(\eta>0\), the earlier rectangle test returns a verified divisor whenever
\[
 d_h=\left|\mathbb E_\mu e_M(hz)-\mathbb E_\nu e_M(hz)\right|>\eta .
\]
Indeed \(e_M(hz)=e_D(h(m-r_0))\). For \(h=0\) the two expectations agree. Otherwise the baseline mean is zero. Conditional on \(r_0\), the possible \(j\)'s form an arithmetic progression of step \(L\) and length at least \(\lfloor(p-1)/L\rfloor\). Its geometric sum gives the public resonance test with multiplier \(hL\bmod D\), independent of the starting point. Thus \(0\le d_h\le1\). With \(P_*=\lfloor\sqrt{N/2}/(2L)\rfloor\ge1\), \(K_0=\lceil\sqrt{2N}\rceil\) and \(R=\lceil D/(2P_*\eta)\rceil\), the test's sufficient public area condition is \(2K_0R/D+3(R/L)^2\le N^{1/4}/16\), for sufficiently large balanced inputs and \(R<\sqrt{N/2}\). It has polynomial bit cost per frequency under these conditions. When \(\eta^{-1}=\exp(O(Q_N))\), a sufficiently small fixed \(c>0\) allows \(L\le c\eta N^{1/4}\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). [Single-frequency screen and low-residue law](classical-fresh-harmonic-bin-on-balanced-inputs.md#a-longer-low-block-on-the-same-label)

## The cost of the unresolved digit gaps

Take one prospective reply to the next query. Its prefix specifies \(b\) distinct positions. Repeated positions count once. A conflicting reply has zero mass under both laws. Every feasible prefix \(E\) of this shape has baseline probability \(a=2^{-b}\). With normalized Fourier coefficients on \(\mathbb Z/M\), free choice of each remaining digit gives
\[
 \frac{|\widehat{1_E}(h)|}{a}
       =\prod_{i\ {\rm free}}|\cos(\pi 2^i h/M)|.
\]
The prescribed values affect only the phase. Free positions strictly above the highest prescribed digit can be dropped by working on the shorter dyadic period and lifting its frequencies back to modulus \(M\). The empty shape needs no test. Binary products and dyadic frequency lifts also occur in the earlier public mask samplers. [Dyadic lift for Walsh power](walsh-odd-grid-sampler.md#a-positive-proposal-from-the-dyadic-grid) · [Digit-mask frequency prefixes](digit-mask-frequency-prefixes.md)

The following discrete proposal \(\pi\) for a single Fourier index satisfies \(|\widehat{1_E}(h)|\le aK\pi(h)\) for **every** reply of the given shape. Start from \(t=0\) and construct the frequency fraction through inverse doublings, processing digit runs from highest to lowest on the shortened period. A fixed run of length \(w\) chooses a uniform branch \(t'=(t+j)/2^w\), \(0\le j<2^w\), at cost factor \(2^w\) in \(K\). For a free run of length \(g\), put \(m_g=2^g\). Its contribution on branch \(t'=(t+j)/m_g\) is
\[
 \prod_{i=0}^{g-1}|\cos(\pi 2^it')|
   =\frac{|\sin(\pi t)|}{m_g|\sin(\pi t')|},
\]
with its continuous value at a vanishing denominator. Set \(v=\min(j,m_g-1-j)\). Use \(V_g(j)=1\) for \(v\le1\), and \(V_g(j)=2^{-\lfloor\log_2 v\rfloor}\) otherwise. The contribution is at most \(V_g(j)\). For \(v\ge2\), use \(m_g\operatorname{dist}(t',\mathbb Z)\ge v\) and \(|\sin(\pi t')|\ge2\operatorname{dist}(t',\mathbb Z)\). For the two ends use the cosine product. Sample \(j\) with probability \(V_g(j)/Z_g\), where \(Z_g=\sum_j V_g(j)\le4+2g\). To do this, group \(v\)'s by dyadic interval, then sample uniformly within the chosen shell of indices. The weights have polynomial bit length. Each final frequency has a unique sequence of branches. Multiplying their bounds gives
\[
       K=2^b\prod_{\rm free\ runs} Z_g .
\]
A long internal gap incurs a factor linear in its number of digits. The actual positions, including the gap immediately above the low residue, determine the bound. The proposal uses polynomial expected bit work in \(\log D\) per draw.

## Screening before each answer

Let \(0<\epsilon,\gamma<1/2\). For the prospective shape use \(\eta=\epsilon/(2K)\). Draw \(\lceil(2K/\epsilon)\log(1/\gamma)\rceil\) independent frequencies from \(\pi\), and test each. Stop immediately on a verified factor. If none is found, return the requested digits of the stored address. This decision uses the past and the positions of the next query. The digit values about to be returned are still undisclosed. One collection of screens covers all possible replies at this step.

Let \(\mu_E,\nu_E\) be the prefix probabilities within the fixed \(r_0\) experiment **before any screening**, including the probability of the earlier answers. Condition on independent policy coins so that a consistent sequence of replies specifies its own query positions. Fourier inversion gives \(|\mu_E-\nu_E|\le aK\,\mathbb E_\pi d_h\). If the difference exceeds \(\epsilon a\), then \(\Pr_\pi(d_h>\eta)>\epsilon/(2K)\), since \(d_h\le1\). For each such child prefix the probability that its incoming parent screen allows disclosure is at most \(\gamma\). This calculation uses its original prefix mass even after a rare earlier answer.

For a stopped or completed history with prefix \(E\), its probabilities in the two experiments are \(s_E\mu_E\) and \(s_E\nu_E\). Here \(s_E\) is the probability, over the independent screens along that fixed history, that the earlier replies were disclosed and the indicated final decision was made. A stopped history includes the factor returned, with a separate weight for each possible factor. The factorization holds because each test precedes its next reply. For prefixes with \(|\mu_E-\nu_E|\le\epsilon\nu_E\), summing the absolute terminal differences gives at most \(\epsilon\), as baseline terminal probabilities sum to one. For every remaining prefix the sum of its terminal weights is at most \(\gamma\), by the incoming screen. At each depth the unscreened prefix masses sum to at most one under each law. Summing over depths bounds the remaining absolute differences by \(2(T+1)\gamma\). The empty prefix has zero discrepancy. Thus stopped total variation is at most \(\epsilon+2(T+1)\gamma\), retaining the entire disclosed history. Averaging over independent policy coins preserves the bound.

For total variation \(\delta\), take \(\epsilon=\delta/3\), \(\gamma=\delta/[6(T+1)]\), \(0<\delta\le1/2\). If the low block is also emitted, first draw \(r_0\) uniformly on the odd residues modulo \(L\). The additional variation is at most \(L/(8P)\) with \(P=(p-1)/2\), which is \(o(\delta)\) in the quarter regime below. A uniform upper bound \(K_*\) on all allowed shapes suffices for the area condition using \(\eta=\epsilon/(2K_*)\). Excluding the policy's own work, at most
\[
 O\bigl(TK_*\epsilon^{-1}\log((T+1)/\delta)\bigr)
\]
polynomial-work rectangle tests and frequency proposals suffice. If \(T,K_*,\delta^{-1}\le\exp(O(Q_N))\), this lies within quarter cost. An overlap or repeat does not raise \(b\). A transcript that eventually fixes a long dense segment can have \(K\ge2^b\).

## Real two-impulse clicks

There is also a version for binary readings with law \(\Pr(S=\sigma\mid m,u)=(1+\sigma\cos(2\pi u m/D))/2\), \(\sigma=\pm1\). The pair of real two-impulse powers, with the second impulse summed or subtracted, gives these probabilities after normalization. Assume fresh independent click coins conditional on the fixed address and the chosen lag at each step. This specifies one click per query. [Single-frequency two-impulse intensity formula](common-frequency-readout-from-square-window-jumps.md#two-powers-give-the-relative-phase)

For a fixed depth-\(t\) history its likelihood as a function of \(z\) is the product of the \(t\) displayed factors at its own adaptive lags. Each factor's three Fourier terms at \(0,+u,-u\bmod M\) have magnitudes \(1/2,1/4,1/4\) before coalescing. The known \(r_0\) changes phases. Independently choose one term from each factor with those probabilities and add the frequencies modulo \(M\). The resulting proposal dominates the absolute Fourier coefficients of the whole likelihood, including repeated or coincident frequencies. It is common to the two prospective signs. Thus a prefix discrepancy above \(\epsilon 2^{-t}\) is detected with single-test probability above \(\epsilon 2^{-t}/2\) using \(\eta=\epsilon 2^{-t}/2\). Repetition as above makes the chance of passing a bad incoming screen at most \(\gamma\).

Actual baseline prefix probabilities may differ from \(2^{-t}\). In the good-terminal part of the proof we instead sum \(s_E\epsilon 2^{-t}\). This is at most \(\epsilon\) because \(s_E2^{-t}\) are the terminal probabilities with the same screens and **independent fair replies**. The bad-terminal estimate is unchanged. At its known baseline address the simulator can draw the indicated coin by interval evaluation of cosine against a uniform binary real. Evaluation to \(b\) bits costs polynomial bit work in \(b\) and the input length, and the probability of requiring \(b\) extra comparison bits is \(O(2^{-b})\). The maximum screen size parameter is \(K_*=2^T\) for these histories, so \(T=O(Q_N)\) is admissible when the other cost conditions hold. This produces short classical click transcripts or a verified factor. A guaranteed accurate intensity at each query, or enough common-address bits to finish the unrestricted divisor decoder, requires a separate argument.
