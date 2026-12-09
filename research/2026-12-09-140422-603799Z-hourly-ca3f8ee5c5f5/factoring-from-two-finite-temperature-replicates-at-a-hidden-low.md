# Factoring from two finite-temperature replicates at a hidden low

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(e_b(x)=\exp(2\pi i x/b)\). For a positive binary integer \(m\) and a small prime \(t\), choose a uniform unit \(u\bmod n\), represented in \([0,n)\). Conditional on this same \(u\), draw \(J_1,J_2\bmod n\) independently from the law with weights
\[
 \left|\sum_{z^2=1\bmod n^2}e_{n^2}((u+nJ)z)\right|^{2m}.
\]
This is the stationary normal high digit after equality of \(m\) copies at the prescribed low. The sole output is
\[
                     [\,2(J_1-J_2)\,]^{\rm signed}_n\bmod t.                 \tag{1}
\]
The inner representative lies in \([-(n-1)/2,(n-1)/2]\). Each call uses a fresh hidden low. The caller never has to coordinate lows across recording primes. [Equality-powered normal and physical realizations](equality-powers-of-centered-digits-and-physical-differences.md)

**Theorem.** Fresh samples of (1) at \(O(L)\) public dyadic powers \(m\le 32Ln^2\) and primes \(t\le\operatorname{poly}(L)\) give verified complete factorization with polynomial expected overhead. On each recursive input, total variation error at most \(2^{-22}/L\) per output law suffices. With factors supplied, (1) has an exact expected polynomial-bit sampler. The reduction applies without a balance, squarefreeness, or known prime-count hypothesis.

## A positive difference at a hidden low

For each whole prime power \(D=p^e\parallel n\), put \(P_D=n/D\). Let \(r_D\) be the signed representative of \(2P_D^{-2}u\bmod D\). In the local digit \(k\bmod D\) defined by
\[
           2P_D^{-2}(u+nJ)\equiv r_D+Dk\pmod {D^2},
 \qquad -(D-1)/2\le k\le(D-1)/2,
\]
the weights are \(w(k)=\cos^{2m}(\pi(k+r_D/D)/D)\). Indeed the two local roots of one contribute opposite characters under CRT and give this cosine after taking the squared magnitude. The local digit change has unit slope \(2P_D^{-1}\) in \(J\bmod D\), so the product law has independent coordinates conditional on \(u\). The \(r_D\) themselves are independent uniform signed units at a fresh low. The conditional distribution of \(k\) depends only on \(r_D\). For two draws at the same low, subtraction gives
\[
    2(J_1-J_2)\equiv
      \sum_{D\ {\rm whole\ prime\ power\ of}\ n}P_D(k_{1,D}-k_{2,D})
        \pmod n.                                                            \tag{2}
\]
Modulo each \(D\), all terms except its own vanish.

Write \(\alpha=m/D^2\ge1,\ \eta=r_D/D\) and \(w_0=w(0)\). Integration of \(\tan x\ge x\) between the two absolute cosine arguments gives
\[
   w(k)/w_0\le e^{-\pi^2\alpha(k^2+2k\eta)} .
\]
For \(k=1,-1\), the sum of these bounds averaged over all \(D\) signed residues \(r_D\) is
\((1-e^{-2\pi^2\alpha})/[D\sinh(\pi^2\alpha/D)]\le1/(\pi^2\alpha)\)
by geometric summation. Restricting to units costs at most \(D/\varphi(D)\le3/2\), also for higher powers of \(p\). For \(|k|\ge2\) the total relative mass is at most \(2e^{-2\pi^2\alpha}/(1-e^{-4\pi^2\alpha})<1/(2\alpha)\). Since \(w_0\) is maximal, these bounds show both
\[
      \mathbb E_{r_D}\Pr(k\ne0\mid r_D)\le D^2/m,\qquad
      \sum_k w(k)/w_0<4 \quad\hbox{at every }r_D.                            \tag{3}
\]
For the pointwise bound keep the three terms \(0,\pm1\) at most one each before adding the tail. This extends the mean estimate to whole prime powers. [Mean modal concentration](mean-modal-concentration-and-critical-temperature-doubling.md)

Test for primality and perfect powers, and trial-divide through \(2^{15}L\). Consider a remaining integer with at least two distinct prime bases exceeding this bound. Let \(D_*\) denote its largest whole prime power. Among the prescribed dyadic powers there is one in
\[
                         16L D_*^2\le m\le32L D_*^2.                          \tag{4}
\]
At \(D=D_*\), put \(B=D^3/(32m)\). Then \(32\le B<D\). At the negative endpoint choose \(r=r_D\) with \(1\le D+2r\le B\). There are at least \(B/8\) unit choices. Indeed the odd integers in \([1,B]\) give an interval of at least \((B-1)/2\) consecutive \(r\)'s, and among \(s\) consecutive integers at most \(s/p+1\) are multiples of \(p\). The probability of these choices is at least \(B/(8D)\).

At such \(r\), the two positive angles \(\pi|r|/D^2,\ \pi|r+D|/D^2\) are increasing and at most \(\pi/D<\pi/4\). Integrating \(\tan x\le2x\) gives
\[
     \log(w_0/w(1))\le 2\pi^2m\,\frac{(r+D)^2-r^2}{D^4}
            =2\pi^2m\,\frac{D+2r}{D^3}<1.
\]
By (3), the ordered pair \(k_{1,D}=1,\ k_{2,D}=0\) now has conditional probability at least \(e^{-1}/16\). At all other prime powers both replicas stay at zero with probability at least \(1-2\sum_{D'\ne D_*}D'^2/m\ge7/8\), by (3), (4) and \(\omega(n)\le L\). The events at these disjoint sets of prime powers are independent after averaging their independent \(r_D\)'s. Thus (2) gives the exact signed integer \(P_*=n/D_*\), which lies strictly between 1 and \(n/2\), with probability at least
\[
         \frac78\frac{e^{-1}}{16}\frac{D_*^2}{256m}
                  \ \ge\ \gamma,\qquad \gamma=\frac{2^{-20}}{L}.             \tag{5}
\]
Every recording prime sees \(P_*\bmod t\) with at least this probability. Other integers mapping to the same residue can only increase it.

## Recovering the divisor from short residue lists

Take \(s=\lceil16/\gamma\rceil,\ d=2s\). Sieve odd primes through a numerical bound \(K=\operatorname{poly}(L)\) so that their product \(M\) has \(\log_2M\ge8(s+1)(L+1)\). For example \(K=(100(s+L+1))^3\) suffices. The least common multiple of \(1,\ldots,K\) contains every binomial coefficient in row \(K\), by the prime-power floor formula for its valuation. It is at least \(2^K/(K+1)\). The extra prime powers in this least common multiple beyond the prime product contribute at most \(\sqrt K\log_2 K\) bits, and omitting the prime 2 costs one further bit. A proper gcd with any sieved prime already splits the input.

For each dyadic \(m\) through \(32Ln^2\), sample (1) independently at each of the sieved primes and list residues of empirical frequency at least \(\gamma/2\). Each list \(S_t\) has at most \(s\) entries. At a power satisfying (4), even the allowed error leaves probability at least \(3\gamma/4\) for the desired residue at every prime. A multiplicative Chernoff bound with \(C\gamma^{-1}\log(2K)\) samples per prime, for an absolute sufficiently large \(C\), puts it on every list at this one power with probability at least \(9/10\). Only the desired residue needs concentration. The empirical list size is bounded deterministically at all powers.

Use the integer coefficient lattice for \(\deg G\le d\) cut out by \(G(a)=0\bmod t\) for all \(a\in S_t\). Its index is at most \(M^s\), since each evaluation imposes at most a factor \(t\). Weight coefficient \(i\) by \(n^i\). The resulting lattice has determinant at most \(M^s n^{d(d+1)/2}\). A first LLL vector gives a nonzero \(G\) satisfying, for \(0\le z\le n\),
\[
       |G(z)|\le \sqrt{d+1}\,2^{d/4} M^{s/(d+1)} n^{d/2}<M.
\]
The last inequality follows from \(s/(d+1)<1/2\) and the chosen bit length of \(M\). When all lists contain \(P_*\bmod t\), \(M\mid G(P_*)\), so \(G(P_*)=0\) over the integers. Compute the lattice by integer normal forms, list every integer root by univariate polynomial factorization, and test its gcd with \(n\). The matrix dimensions, coefficient bit lengths and degrees are polynomial in \(L\). These operations are valid even on trials with incorrect lists. [Coefficient lattice for residue lists](factor-recovery-from-relative-harmonic-normalizations.md)

Try all powers, verify each split, and restart independently if none succeeds. The mean number of batches per split is at most \(10/9\). If the sampler costs at most \(T(n)\) in expectation on fresh calls, the split costs \(\operatorname{poly}(L)(1+T(n))\) in expectation. Complete recursion takes polynomially many splits and primality or perfect-power tests. Thus a uniform all-input quarter-scale supplier preserves that scale for complete factorization. Conversely, with factors given, draw the unit low by CRT, run the known exact binary-power digit sampler twice at this common low, and compute (1). This takes expected \(\operatorname{poly}(L,\log(2m),\log(2t))\) bit work. [Known-factor full sampler](equality-powers-of-centered-digits-and-physical-differences.md#exact-full-draws-with-binary-exponent-and-known-factors)

## Raw high digits and one agreement bit

Use the canonical lifts \(0\le J_i<n\) and form \(V=2(J_1-J_2)\) as an ordinary even integer in \((-2n,2n)\). On the positive switch event (5), \(V=P_*\pmod n\). As \(P_*\) and \(n\) are odd and \(0<P_*<n/2\), its only possibilities are \(P_*-n\) and \(P_*+n\). At least one has mass \(\gamma/2\). Thus raw residues \(J_1,J_2\bmod t\) suffice. Form \(V\bmod t\), retain its heavy residues at empirical threshold \(\gamma/4\), and expand each list by the two offsets \(+n,-n\). Each expanded list has at most \(8/\gamma\) entries. With independent calls and total variation error at most \(\gamma/8\), the same Chernoff argument finds \(P_*\) using the coefficient lattice.

A one-bit experiment accepts independent caller-selected dithers \(a,b\) and returns whether \([J_1+a]_t\) and \([J_2+b]_t\) both belong to the same side of \(I=\{0,\dots,(t-3)/2\}\). The canonical lifts are taken modulo \(t\) directly. For each call sample \(a,b\) independently and uniformly modulo the odd prime \(t\). Encode the agreed answer by \(+1\) and disagreement by \(-1\). With \(g=2\,1_I-1\), this is \(g(J_1+a)g(J_2+b)\). Define \(\widehat g(l)=t^{-1}\sum_x g(x)e_t(-lx)\). At \(k\ne0\bmod t\), averaging first over the independent dithers gives
\[
 \mathbb E\big[g(J_1+a)g(J_2+b)e_t(-2k(a-b))\big]
        =|\widehat g(2k)|^2\,\mathbb E[e_t(kV)].
\]
For \(l\ne0\bmod t\), the geometric-sum formula gives
\(|\widehat{1_I}(l)|=|\sin(\pi l(t-1)/(2t))|/(t|\sin(\pi l/t)|)\ge1/(2t)\).
Indeed for \(1\le l<t\) the numerator is either \(|\sin(\pi l/(2t))|\) or \(|\cos(\pi l/(2t))|\), and the denominator uses their doubled product. Consequently dividing the dither score by \(|\widehat g(2k)|^2\) costs a factor at most \(t^2\). The mode \(k=0\) is known exactly.

Estimate all these characteristic coefficients to absolute error \(\gamma/16\). An error probability at most \(\gamma/(128t^2)\) in the bit under a coupling with its ideal response, averaged over the uniform dithers and the hidden law, contributes at most \(\gamma/64\) bias after division. The same bias bound follows from the corresponding averaged absolute error in conditional bit means. Independent bounded-variable estimates and a union bound take \(\operatorname{poly}(K,L)\) calls for success probability \(9/10\) over all recording primes at the desired power. Character evaluations and divisions to absolute error \(\gamma/128\) in the bounded score take polynomial working precision. Normalized inverse DFT gives every residue mass within \(\gamma/16\), using these budgets with spare precision. Retain masses estimated at least \(\gamma/4\). On the successful event at most \(16/(3\gamma)\) residues survive per prime and a desired raw residue of mass \(\ge\gamma/2\) survives. After expanding by \(\pm n\), cap at \(s\) entries, abandoning a power on overflow. This yields the same verified-factor conclusion.

For the written-low version, sample the uniform unit \(u\) explicitly and multiply the signs from two independent single-site threshold calls at that \(u\). Uniform residue sampling with gcd rejection costs \(n/\varphi(n)=\prod_{p\mid n}(1-1/p)^{-1}\le1+\omega(n)\) trials on average, by ordering the primes so that the \(i\)-th is at least \(i+1\). The two calls share \(u\) and have separate normal draws and dithers. Per-call errors in their bit means add in the bounded product; mean costs need only hold on the stated input distribution. For the hidden-low experiment the remaining source is this shared-low joint response. All three versions with known factors follow by postprocessing the same two exact digit samples.

The experiment and its all-input reduction arose in joint discussion of the finite-temperature normal laws.
