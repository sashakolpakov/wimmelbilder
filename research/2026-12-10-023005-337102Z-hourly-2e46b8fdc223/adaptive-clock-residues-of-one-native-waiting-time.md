# Adaptive clock residues of one native waiting time

Let \(n\ge3\) be odd and \(B=\varphi(n)\). One native trial draws a uniform unit modulo \(n\) and succeeds when that unit equals one. Let \(W\) be the **uncensored** time of the \(K\)-th success on one trajectory, with a binary integer \(K\ge n^8\). This includes the large anchor quotas in the native waiting-time experiment. A caller may request \([W]_m\) at positive integer moduli chosen from the previous answers, with arbitrary repetitions and a visible stopping rule. [Native waiting-time definition](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

Put \(L=\lceil\log_2(2n)\rceil\), \(l=\lceil\log_2(2L)\rceil\). Compute
\[
      B_s=n\prod_{p\mid n,\ p\le L^2}(1-1/p),\qquad
      b_-=(1-1/L)B_s .
\]
Trial division with removal of each full prime power prices this in \(\operatorname{poly}(L)\) bit work. Indeed the sum of the reciprocals of the remaining prime divisors is at most \(L/L^2\); the elementary product lower bound gives \(B/2\le b_-\le B\). For an absolute constant \(C\), there is an exact sampler for the joint answers whenever the least common multiple \(A\) of the moduli requested so far satisfies at each step
\[
                   A\le \frac{b_-\sqrt K}{C(Ll)^{1/4}} .                \tag{1}
\]
For \(k\) requests its expected work through stopping is \(\operatorname{poly}(S)(1+\mathbb E k)\), where \(S\) bounds the bit lengths of \(n,K\), the moduli and any written endpoint data on every path. The sampler maintains the one current least common multiple and its residue. It can answer affine interval marks instead, retaining the full residue privately, with the ordinary cost of evaluating the marks. The caller may choose the endpoints and strides from earlier replies. A variant using only elementary trial factorization has the same work bound if \((Ll)^{1/4}\) in (1) is replaced by \(\sqrt L\).

## A uniform relative estimate for all intermediate clocks

Write \(f_a(y)=a\Pr(W\equiv y\bmod a)\), so \(f_1(0)=1\). For \(e(x)=\exp(2\pi i x)\), Fourier inversion gives
\[
    f_a(y)=\sum_{-a/2<h\le a/2}e(-hy/a)
           [1+B(e(-h/a)-1)]^{-K}.
\]
The modulus of the \(h\)-th characteristic factor is \([1+4B(B-1)\sin^2(\pi h/a)]^{-K/2}\). On the signed range \(\sin(\pi|h|/a)\ge2|h|/a\), \(B\ge2\), and \(\log(1+x)\ge\tfrac12\min(1,x)\). Thus for some effective \(c>0\), with \(s_a=B\sqrt K/a\), this modulus is at most \(\exp[-c\min(K,s_a^2h^2)]\). Summing first the Gaussian range and then the saturated tail, for \(s_a\ge1\) we obtain
\[
       \sup_y |f_a(y)-1|\le C_1 e^{-c_1 s_a^2}+a e^{-cK}.             \tag{2}
\]
The first term comes from a one-dimensional Gaussian series; it has no prefactor \(a\). The possibly very large binary quota is allowed in the second term since (1) gives \(a\le n\sqrt K\le K\).

Use the dyadic gate \(\gamma=2^{-4\lceil\sqrt{Ll}\rceil}\). Fix \(C\) in (1) sufficiently large that (2) is at most \(\gamma/16\) for every admissible \(a\), for all large \(n\). Indeed \(s_a^2\ge C^2\sqrt{Ll}\) and \(K\ge n^8\). All these constants can be chosen by the preceding inequalities. For the elementary variant use \(\gamma=2^{-2L}\) and \(s_a^2\ge C^2L\). For each of the finitely many remaining \(n\), the same estimates apply for large enough \(K\), on enlarging \(C\) for the Gaussian term; the bounded exceptional pairs \((n,K)\) can be handled by finite exact convolution at the queried moduli. In particular in either variant, uniformly over the growing transcript,
\[
             1-\gamma/16\le f_a(y)\le1+\gamma/16                       \tag{3}
\]
whenever the Fourier algorithm is used. [Separate-clock Fourier estimate and finite rational convolution](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#exact-separate-clock-laws)

## Extending the stored residue

Start with \((A,w)=(1,0)\). For the next requested modulus \(m\) put \(a=\operatorname{lcm}(A,m)\). If \(a=A\), return \([w]_m\). Otherwise the compatible lifts are exactly \(y=w+Aj\), \(0\le j<a/A\). Given \([W]_A=w\), the probability of such a lift equals
\[
                 \frac Aa R(y),\qquad R(y)=\frac{f_a(y)}{f_A(w)} .      \tag{4}
\]
The average of \(R\) over uniform lifts is one by congruence projection. By (3), \(|R-1|<\gamma/4\) on every lift, even at an adaptively selected stored residue.

When the factors are unknown, open a fresh independent gate of probability \(\gamma\). On closure draw one uniform lift. On opening compute verified complete factors of \(n\) and use rejection on uniform lifts with acceptance
\[
                  \tfrac12[1+(R(y)-1)/\gamma].
\]
These probabilities are in \([3/8,5/8]\), with mean \(1/2\). The accepted density relative to uniform is \(1+(R-1)/\gamma\). Mixing with the closed branch gives (4), including at the **first** opening. Cache the factors. On subsequent extensions with factors already known, rejection on uniform lifts with acceptance \(R(y)/2\) gives (4) directly, again with mean \(1/2\). Update \((A,w)\) to \((a,y)\) and return \([y]_m\), or the requested function of that residue.

Fix the caller tape and a realized history of stored residues. All previous requested answers follow from the latest stored congruence along that path. In the native process the conditional law on its compatible lifts is therefore precisely (4). The algorithm implements this kernel whether factors were known at the start of the request or were acquired on the gate. Induction gives the native joint law on every visible prefix, also when only interval marks were released. In particular extending the clock does not reselect the timestamp independently. A comparison of fixed individual clock marginals would not determine (4).

## Bit work and the two-clock scale

With factors the sums in (4) can be evaluated to \(b\) absolute bits in \(\operatorname{poly}(S+b)\) work, uniformly in the written residue. For a modulus under (1), \(s_a\ge1\); retain \(|h|\le C_2\sqrt{b+\log(2a)+1}\). For \(b+\log(2a)+1\le cK/4\) the Gaussian and saturated Fourier tails total less than \(2^{-b-2}\) on increasing \(C_2\). Otherwise enumerate all modes, since \(a\le K=O(b+\log(2a)+1)\). Compute each factor by range-reduced trigonometric evaluation and binary powering. The denominator has modulus at least one and the power base has modulus at most one. Allow \(O(\log(2K)+\log(2n)+\log(2a))\) guard bits for the division, the \(K\)-fold power and summation. Real parts suffice, including an even modulus's Nyquist frequency. Estimate both terms of the quotient; (3) bounds its denominator away from zero. The scaled residual additionally requires \(O(\log(1/\gamma))=O(L)\) bits. Comparison to a fresh uniform threshold is exact by certified enclosures, with geometric excess-precision tails for each fixed proposed lift. This also works when the current \(K\) is very large relative to \(n\). [Precision for binary powers and finite geometric-wait Fourier sums](sampling-a-mixed-clock-residue-from-low-totient-bits.md#deterministic-partial-totients-and-a-single-random-comparison)

Lenstra and Pomerance give complete factorization with expected time \(\exp((1+o(1))\sqrt{\log n\log\log n})\); primality and multiplication verify the output. The factor \(\gamma\) pays this expected work at each reached extension where the factors remain unknown. In the elementary variant it pays \(O(\sqrt n\operatorname{poly}(L))\) by trial division. The rejection and accuracy costs are bounded for every state by the same polynomial in \(S\), including the first residual branch. Summing these conditional bounds over reached requests gives the stated finite-mean stopping bound under (1), without summing over possible caller-chosen moduli. [Lenstra and Pomerance, *A Rigorous Time Bound for Factoring Integers*, §10, Algorithm 10.4](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)

For comparison the mixed-residue receiver uses a product \(dq_j\asymp64n\sqrt K\) on its one common waiting time. The ratio of that product to the aperture in (1) is \(\Theta((n/B)(Ll)^{1/4})\), with \(1\le n/B\le L+1\). This places the two scales within a polylogarithmic factor while preserving the distinction between an adaptive exact source under (1) and the larger same-timestamp receiver. Earlier clipped Menon-grid results covered divisors of one preselected modulus on a deadline-clipped record. Here the observed variable is the uncensored native anchor and different branches may choose different final least common multiples. [Two-clock receiver](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md) · [Clipped fixed-modulus source](uniform-residues-from-clipped-menon-waiting-times.md)

## Full native records with later anchor queries

Use the native pilot model with one retained \(U\), even \(M\asymp n^{3/2}\), \(P=4M\), and an adaptively requested positive scale \(r\) as a signed combination of at most \(d\) written generators, for fixed \(d\). At this record the ordinary period is \(R=rP\), the anchor quota is \(K_r\), and the physical endpoints are \(W_{K_r+iD}\) for \(0\le i\le3\), with the same paired-success count \(D\) in all three gaps. One can return the four uncensored residues modulo \(R\) and subsequently answer adaptive clock queries about **this record's** \(W_{K_r}\). The budget (1) uses \(K=K_r\) and the least common multiple of \(R\) and all extra moduli for that record. Queries may revisit any named record, interleave records, and influence which native scale is requested next. The native quota is \(K_r=5^{16}[16nR(4(2r^2M^2+1)+1)]^8\); in particular \(R\) itself satisfies (1) for large \(n\), uniformly in \(r\). [Native full-record source and its Gram cost](full-modular-waiting-times-on-native-pilot-scales.md)

From each four-residue sample of that source, keep the three successive modular differences **jointly** and discard its original anchor and any internal deadline flags. Given \(U,r,D\), these differences are formed from disjoint groups of geometric waits after the first \(K_r\) waits. The integer anchor is independent of the entire group and of \(D\), and its law at the written scale does not depend on \(U\). Start a fresh coherent clock session at that \(K_r\), request its residue modulo \(R\), and add the three differences successively to this residue modulo \(R\). The resulting four endpoints have the correct joint law. Later queries extend the same clock session by (4). Equivalently, even after the original four uncensored residues have been returned, one may initialize (4) at the observed pair \((R,[W_{K_r}]_R)\). Conditional on this residue and the written scale, the remaining lift of the anchor is independent of the pilot and of all three differences. This last initialization therefore accommodates literal post-hoc queries. The observation contract here consists of uncensored endpoint residues and anchor marks.

At each new record use independent auxiliary randomness for its anchor session. On a fixed caller tape and transcript the scales and selected records are fixed; the physical process has exactly the independence just proved on that sequence. Equivalently, the outer controller is an adaptive caller of the full-record source, using independent tapes to make and extend its anchor sessions. Induction gives the required dependence also across changes of scale and returns to prior records. If \(h\) native records and \(k\) extra clock queries have been reached, put \(G_h=I+\sum_{t\le h}a_ta_t^\top\) for the coefficient rows of the native requests alone. The expected work is \(\operatorname{poly}_d(S)\mathbb E[1+h+k+(\det G_h)^{1/4}]\) when finite. Here \(S\) includes the written bounds of the native source and the bit lengths of the record selectors, extra moduli and marks. For example sessions can be stored by their written names in a binary trie; with a declared selector bit cap, creation-order indexing need only retain the records addressable under that cap. Each initial or later anchor call has the uniform conditional cost already proved.
