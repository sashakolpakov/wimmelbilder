# Completing a dyadic slope with small box discrepancy

Given \(m\ge1\), one can select an odd \(\beta\bmod 2^m\) in expected polynomial bit work such that **every** lower dyadic modulus \(H=2^\ell\), \(1\le\ell\le m\), satisfies
\[
 \left|\#\{j\in I:[c-\beta j]_H\in J\}-|I||J|/H\right|
       \le C m^2\log(m+2).
 \tag{1}
\]
Here \(I,J\) are intervals of residues, cyclic intervals are allowed, \(c\) is any shift, and the bound measures error in the count. One slope works simultaneously for all choices. There is also a prescribed-prefix version. Fix the lowest \(k\) bits to an odd \(b\bmod B,\ B=2^k,\ 1\le k\le m\). Let \(A\) be the maximum partial quotient over the continued fractions of \([b]_{2^i}/2^i,\ 1\le i\le k\). Set
\[
 A_0=A+2,\qquad V=m^2+mA_0 .
\]
In expected polynomial bit work one can complete the prescribed bits so that (1) holds with right side \(CV\log(V+2)\). The numerical size of the bound reflects the quality of the frozen levels, while computing and verifying it uses binary integers. This quantifies the conditioned slope choice in the dyadic fiber discussion.

## Continued fractions and box counts

For \(0<\alpha=[\beta]_H/H<1\) use its finite simple continued fraction with last partial quotient at least two. Write \(a_i\) for the positive partial quotients and \(p_i/q_i\) for the convergents, starting with \(p_0/q_0=0/1\). The last denominator is \(H\). For each nonfinal convergent,
\[
 \frac1{q_{i+1}+q_i}\le |q_i\alpha-p_i|
       \le\frac1{q_{i+1}}\le\frac1{a_{i+1}q_i}.
 \tag{2}
\]
These inequalities follow by inserting the next complete quotient, between \(a_{i+1}\) and \(a_{i+1}+1\), in the convergent formula. Denominators grow at least as the Fibonacci sequence, so a level has at most \(2m+2\) partial quotients. Only the initial denominator one can repeat.

For any block of \(q_i\) successive indices, compare the rotation by \(\alpha\) to the equally spaced \(q_i\)-grid with step \(p_i/q_i\) and the same starting point. Each point moves by circular distance at most \(1/q_{i+1}\le1/q_i\). Only a constant number of grid points near the two interval boundaries can change membership; the grid itself has count error at most two. The final denominator gives a full grid exactly. Greedy division of any length at most \(H\) into convergent-denominator blocks uses at most \(1+\sum_i a_i\) blocks, since a residual below \(q_{i+1}\) takes at most \(a_{i+1}\) blocks of length \(q_i\). This proves an absolute count error \(O(1+\sum_i a_i)\), also with either slope sign, arbitrary initial shift and wrap. The modulus one is trivial.

## Free choice of all bits

For a uniform odd \(\beta\bmod 2^m\), let \(X_t\) count the partial quotients at least \(t\) over all \(m\) levels, \(t\ge1\) integer. At a level \(H\), (2) implies that such an occurrence has \(q=q_i<H\) with \(\|q\beta/H\|\le1/(tq)\), where the norm is distance to the nearest integer. Write \(q=2^s q'\) with \(q'\) odd and \(\nu=H/2^s\). Then \(q'\beta\bmod\nu\) is uniform among odd residues. Their minimum distance from zero after division by \(\nu\) is \(1/\nu\). Consequently the fraction within distance \(\delta\) is \(O(\delta)\): it is zero for \(\delta<1/\nu\), and otherwise each endpoint interval has \(O(\delta\nu)\) residues. Summing over \(q<H\) and allowing the duplicate initial denominator gives \(\mathbb E X_t=O(m^2/t)\).

Take \(T=\lceil C_1m^2\rceil\) for a sufficiently large absolute constant. The probability of any quotient above \(T\) is at most \(1/8\). The expected sum with quotients truncated at \(T\) is \(\sum_{t=1}^T\mathbb E X_t=O(m^2\log(m+2))\). Markov's inequality gives, with probability at least \(1/2\), the same order for the entire untruncated sum. Testing actual continued fractions therefore gives (1), with constant expected trials.

## Prescribed low bits

First, for each frozen modulus \(B'\), and any integers \(q,h\ne0\) with \(h\equiv bq\bmod B'\),
\[
                          |qh|\ge B'/A_0 .                       \tag{3}
\]
For \(|q|\ge B'\) this follows from \(|h|\ge1\). For \(1\le |q|<B'\), use positive \(q\) by simultaneous sign change, put \(\alpha=[b]_{B'}/B'\), and choose the last \(i\) with \(q_i\le q<q_{i+1}\). For any integer \(p\), \(|q\alpha-p|\ge |q_i\alpha-p_i|\). Indeed express \((p,q)\) in the unimodular basis of consecutive convergents \(i,i+1\). If the second coefficient vanishes the assertion is immediate. Otherwise the two coefficients are nonzero with opposite signs by the denominator bounds; the two convergent errors have opposite signs or the final error is zero. Now (2) gives \(q_{i+1}+q_i\le(A+2)q_i\le A_0q\). Applying this to \(p\) with \(h/B'=q\alpha-p\) proves (3), without a coprimality restriction on \(q\).

Choose the remaining high bits uniformly. For a partial quotient at least \(t\) at level \(H\), again write its denominator \(q=2^s q'\), \(\nu=H/2^s\), and put \(\theta=t2^s\). Equation (2) supplies a signed odd \(h=q'\beta-p_i\nu\) (use \([\beta]_H\) in this formula), with
\[
      q'>0\ {\rm odd},\quad q'<\nu,\quad
      |q'h|\le \nu/\theta,\quad h\equiv q'\beta\pmod\nu .       \tag{4}
\]
If \(\nu\le B\), use (3) at \(\nu\), which gives \(a_{i+1}\le A_0/2^s\) by taking \(t=a_{i+1}\). Such occurrences contribute at most \((2m+2)A_0\) to the sum at **each** level, even above \(B\).

For \(\nu>B\), (4) requires \(\nu\ge B\theta/A_0\) by (3) at \(B\). For each admissible pair with \(h\equiv b q'\bmod B\), the conditional probability of its congruence modulo \(\nu\) is exactly \(B/\nu\): \(q'\) is odd and all higher bits are fresh. We bound the number of pairs before drawing them. Split \(q'\) into dyadic intervals \([Q,2Q)\); for each there are two sign rectangles with \(0<\pm h\le Y=\nu/(\theta Q)\). Write \(u=QY/B=\nu/(B\theta)\), so \(u\ge1/A_0\) at the levels under consideration.

Each rectangle contains at most \(O(u+\sqrt{A_0u})\) points of the lattice \(h\equiv bq'\bmod B\) with the displayed coordinate ranges. If \(Q\ge B\), fix \(h\); its residue determines \(q'\bmod B\) since \(b\) is odd. There are at most \(Y(1+Q/B)\le2u\) points. If \(Y\ge B\), fix \(q'\) and use the symmetric estimate \(Q(1+Y/B)\le2u\). Otherwise rescale by \(Q,Y\). The lattice has covolume \(1/u\); let \(\lambda\) be its shortest nonzero sup norm. If \(\lambda\ge1\), a unit rectangle contains \(O(1)\) points by packing. If \(\lambda<1\), a shortest vector is off both axes because axial vectors before scaling have length at least \(B\). Equation (3) thus implies \(\lambda\ge1/\sqrt{A_0u}\). Lines parallel to the shortest vector meeting lattice points in the rectangle number at most \(1+2\lambda u\): determinants with that vector vary over a range of length at most \(2\lambda\) and are integer multiples of \(1/u\). Each line contains at most \(1+1/\lambda\) points. Their product is \(O(1+u+1/\lambda)\), as required; the constant term is absorbed because \(u\ge1/A_0\).

There are at most \(m+1\) dyadic bins. Multiplying this lattice estimate by \(B/\nu\) bounds the expected number of candidate pairs at fixed \(\nu,s\) by
\[
 C_2m\left(\theta^{-1}+\sqrt{A_0 B/(\theta\nu)}\right).
\]
For fixed \(s\), sum over dyadic \(\nu>B\) with \(\nu\ge B\theta/A_0,\ 2^s\nu\le2^m\). The first part is \(O(m^2/\theta)\). The geometric sum in the second part is at most
\[
 C_3 m\sqrt{A_0/\theta}\min(1,\sqrt{A_0/\theta})
 \le C_3m A_0/\theta .
\]
Finally sum over \(s\ge0\) using \(\sum_s2^{-s}=2\). Each occurrence is accounted for by (4), up to the harmless duplicate denominator one. The expected number of quotients at least \(t\) with \(\nu>B\), across **all** levels, is \(O(V/t)\). No independence between these occurrences has been used.

As before choose \(T=\lceil C_4 V\rceil\), truncate and apply Markov. With probability at least \(1/2\), the total sum of the quotients with \(\nu>B\) is \(O(V\log(V+2))\); the \(\nu\le B\) sum per level is already bounded above. Therefore the maximum total at any one level is \(O(V\log(V+2))\), proving the prescribed-prefix claim.

## Bit costs

The test is deterministic once the bits are drawn: run the Euclidean algorithm at all levels, sum each one's partial quotients, and compare the maximum to the stated threshold with a sufficiently large absolute constant. Constants in the estimates are effective; for example a signed rectangle pair costs at most \(16(u+\sqrt{A_0u})\) lattice points in the count above, and the geometric sum has ratio \(2^{-1/2}\). Taking \(10^6V(1+\lceil\log_2(V+2)\rceil)\) as the per-level test threshold suffices, as does the same threshold with \(V=m^2\) for free choice. One trial uses \(O(m)\) fresh bits and polynomial bit work in \(m\), including the frozen-level scan and the entire certificate. Successful slopes can be verified without random sampling. The algorithm selects a slope from the allowed completions; the guarantee for that slope controls all interval boxes and shifts simultaneously.
