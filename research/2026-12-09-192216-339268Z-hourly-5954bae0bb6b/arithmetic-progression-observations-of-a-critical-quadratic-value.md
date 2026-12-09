# Arithmetic-progression observations of a critical quadratic value

Let \(n=pq\) be a product of two distinct odd primes, without the factors, and put \(L=\lceil\log_2(2n)\rceil\). Draw a critical projective line of weight \(D=\gcd(v,n)\) with reference \((1,0)^t\), and then a uniform primitive generator \((u,v)^t\). Fix a unit \(c\bmod n\) and write
\[
                 Q=u^2-cv^2,\qquad X=[AQ+B]_n .
\]
After receiving the full \(u\), one may supply the affine mark and a positive binary stride \(k\), residue \(r\), and canonical window \(0\le a\le d\le n\). There is an exact sampler in polynomial expected bit work for the joint observation
\[
        \left(u,\ \mathbf1_{\{a\le X<d,\ X\equiv r\pmod k\}}\right). \tag{1}
\]
The numerical size of \(k\), or the number of sites in this progression, is not charged. Its written bits are charged.

More generally, supply a finite list of pairwise disjoint sets
\[
 S_i=\{x\in[a_i,d_i)\cap\mathbb Z:x\equiv r_i\pmod {k_i}\},
                    \qquad i=1,\ldots,m.                         \tag{2}
\]
There is an exact polynomial-expected sampler of \(u\) and the label \(i\) containing the **one original value** \(X\), or an outside label if none contains it. The running time is polynomial in the total written list size and \(L\). The list may depend on \(u\), but it is fixed before its label is produced.

These statements also hold when the original line/generator record is conditioned on \(0<\gcd(v,n)<n\). This genuinely selects a proper transverse divisor without returning its identity. The proof gives a constant-cost normalization for that event, but not for an arbitrary narrow progression class.

The source uses the [original-quadratic single-bit contractor](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md) and the [positive-channel completion for a finite threshold bank](listed-threshold-banks-for-an-original-critical-quadratic-value.md). It extends their observation sets, rather than assuming that one can normalize a sequence of separately drawn bits.

## 1. One progression retains the small Gauss score

The base source returns the exact transverse coordinate and handles exposed factors and nonunit \(u\). Its only unfactored branch is the fair mixed slope law: \(T=v/u\) is zero at one of \(p,q\), chosen fairly, and uniform among units at the other. The exceptional \(1/(2\ell-1)\) flags at a prime \(\ell\) are acquired by ordinary uniform-gcd tickets. Both-zero and both-unit slope branches already supply a full quadratic value or a known point.

A proper gcd of \(A\), or of any \(k_i\), with \(n\) supplies both prime factors, so the whole target record can then be sampled. If \(n\mid A\), the mark is constant. If \(n\mid k_i\), the canonical window contains at most one site; replace it by that singleton interval or discard it if empty. Thus in the remaining calculation \(A,u,c,k_i\) are units modulo \(n\). This reduction uses the actual integer gcd; a large stride coprime to \(n\) need not be reduced modulo \(n\) when describing its canonical sites.

Consider one set \(S\) from (2), and let \(M=|S|\), computed by integer division. Write its sites as \(r+kz\), where \(z\) runs through a consecutive interval of \(M\) integers; the initial representative \(r\) is arbitrary. In the branch with zero slope at \(p\), the target output satisfies
\[
                 r+kz\equiv Au^2+B\pmod p.
\]
Since \(k\) is a unit, this fixes one \(z_0\bmod p\). Put \(z=z_0+pt\). The allowed \(t\)'s are a consecutive interval \(K\), whose length \(h\) satisfies
\[
                        |h/q-M/n|\le1/q.                        \tag{3}
\]
Modulo \(q\), the random index \(t\) is of the form
\[
                  \alpha+\beta V^2,\qquad
             \beta\in\mathbb F_q^*,\quad V\sim\operatorname{Unif}(\mathbb F_q^*).
                                                                    \tag{4}
\]
Indeed the original quadratic coefficient is divided by the known units \(k,p\) modulo \(q\). No roots or progression sites are listed.

The supplied-factor, one-frequency quadratic Gauss score from the base source therefore applies to \(K\) unchanged. Add the deterministic correction \(h/q-M/n\), and choose the two orientations fairly. It gives a real random score \(Z_S\) such that
\[
 \mathbb E Z_S=\Pr(X\in S)-M/n,\qquad
       |Z_S|\le4L/\sqrt{\min(p,q)}.                              \tag{5}
\]
Its evaluation to any prescribed absolute precision takes polynomial bit work once the factors are known. The estimate is independent of the stride's numerical size. For the singleton reduction it is exactly the base interval score.

Consequently the nested prime searches, rational error strips and positive completion of the base source produce the bit (1). The nominal uniform probability is now \(M/n\). Every other part of the bit proof is unchanged, including the pointwise score bound on a first-factor branch and the cancellation of rare search work.

## 2. A disjoint list gives a coherent categorical law

Disjointness in (2) can be checked in polynomial bit work: intersect two physical windows, solve their two progression congruences by gcd and the integer CRT, and test whether the resulting progression has any site in the overlap. Pairwise tests suffice. Empty sets are removed; if none remain, return the outside label.

Order the remaining sets by their supplied indices and add the outside category. For the first \(j\) categories the uniform reference mass is
\[
                    s_j=\frac1n\sum_{i\le j}|S_i|.
\]
Disjointness makes these counts additive. The true cumulative mass is the probability of their union. Sum the scores (5), or choose one of the \(j\) scores uniformly and multiply it by \(j\). This yields a supplied-factor cumulative score with absolute bound
\[
                         4mL/\sqrt{\min(p,q)}.                  \tag{6}
\]
Only the numerical number of written sets has entered.

Use the finite-bank construction with
\[
 R_0=(256mL)^2,\qquad R_j=4^jR_0,\qquad
 g_j=8mL/\sqrt{R_j}=2^{-j}/32.
\]
The nominal cumulative masses \(s_j\) replace interval endpoints divided by \(n\). Categories of zero uniform size, including an empty outside category, can be omitted. All remaining nominal boundaries are strictly between zero and one.

The quantile strips and their connected components are purely one-dimensional probability intervals, so the argument does not require the categories themselves to be contiguous physical intervals. At a factor-discovery component, the direct-value channel draws an actual mixed \(X\), determines its category by the arithmetic tests (2), and accepts just the consecutive range of category labels specified by that component, including its clipped edge categories. Each nonclipped boundary channel uses the corresponding cumulative score (6). The three mean channel masses sum to the component width \(w\). Their acceptance probability is \(w/3\), and the reach probability \(w\) pays the entire repetition cost.

There are at most \(m\) cumulative boundaries. A later search is reached with probability at most \(4m g_j\), while its cost is \(\sqrt{R_{j+1}}\operatorname{poly}(L)\). The resulting total remains polynomial in \(m,L\) and the input bits. All uniform site counts, congruence intersections and score coefficients have polynomial bit length, so the exact lazy comparisons retain the base source's expected precision bound.

An arbitrary overlapping list does not automatically satisfy this theorem. One may first supply its disjoint Boolean atoms when they are themselves a written list of progression windows; the actual atom inventory is charged. No polynomial bound in the original number of overlapping sets is asserted.

## 3. What can be normalized without a rare-event cost

At a squarefree critical prime \(\ell\), the event \(v=0\bmod\ell\) has probability exactly \(1/2\). The two primes are independent. Therefore
\[
 \Pr(v=0\bmod n)=1/4,\qquad
 \Pr(0<\gcd(v,n)<n)=1/2.                                      \tag{7}
\]
Because \(c\) is a unit, \(Q=u^2\bmod n\) is exactly the first event in (7).

The mode in (7) can be identified within the existing latent construction without producing \(v\) or naming a hidden prime. When \(u\) is a unit and no ticket exposes a factor, the two anonymous fair local choices say whether zero, one or two slope components vanish. At an exposed-factor branch the local choices are explicit. If \(u\) has a proper gcd with \(n\), those factors permit the same check. If \(u=0\bmod n\), both components of \(v\) are units, so the proper-divisor mode is rejected.

Rejecting records with both zero components removes the known all-planted atom, with acceptance \(3/4\). Rejecting all but the mode with exactly one zero component has acceptance \(1/2\). For these conditioned versions, select an accepted mode before returning \(u\); the user then supplies the observation list. On an accepted proper mode, sample the requested progression category by the mixed contractor if the factors remain unknown, or directly if they are known. These are exact joint laws for the original \(u\) and category under the stated condition. Fresh retries pay constant expected overhead. The selected prime's identity is not an output.

This is a concrete relative-normalization gain: excluding the known atom, and even selecting the actual proper transverse-divisor mode, is affordable. It does not supply a full quadratic value. On the proper mode such a full value, together with \(u\), would reveal the factor through \(\gcd(Q-u^2,n)\).

## 4. The remaining class-probability invoice

For any of the acquired categorical laws, rejection into a specified positive-mass category of probability \(\pi\) costs at most the unconditioned polynomial bound divided by \(\pi\). This follows by the renewal identity for independent complete attempts; a runtime may depend on its own success. There is no zero-mass oracle and no normalized sampler for an empty category. A supplied lower bound on \(\pi\) gives the corresponding usable bound.

The same statement holds with a previously drawn \(u\) fixed: repeat its conditional category construction, with cost divided by the actual conditional mass \(\pi(u)\). A refinement already compiled into a finite disjoint progression partition can be sampled and rejected into the old class. For example, canonical threshold cuts inside one old progression give such a partition with its original stride. The conditioning cost is still \(\pi(u)^{-1}\); it is not removed by repeatedly asking unconditioned bits.

For one full canonical residue class of a unit stride \(k\), its uniform reference mass is \(1/k+O(1/n)\). In the fair proper mixed law, (5) gives
\[
       \pi(u)=1/k+O(1/n)+O\!\left(L/\sqrt{\min(p,q)}\right).
\]
Thus when \(kL\ll\sqrt{\min(p,q)}\), its conditioning invoice is of order \(k\), up to polynomial bit factors. For larger strides the formula is an absolute error bound, not a positivity or relative-accuracy certificate. A class may be empty of the actual quadratic image. Selecting the class containing \(u^2\) can preserve a large known atom in the unconditioned law; the positive removal in (7) removes that atom rather than converting it into useful proper-divisor mass.

These progression observations and the constant-cost proper-mode selection are finite positive sources. They do not close the all-input classical \(L_N[1/4,O(1)]\) factoring objective. The binary-stride score reduction and the normalization audit were developed with ROOT.
