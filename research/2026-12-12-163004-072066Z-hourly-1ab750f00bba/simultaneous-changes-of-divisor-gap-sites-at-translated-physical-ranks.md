# Simultaneous changes of divisor-gap sites at translated physical ranks

Alexander Kolpakov — Thanksgiving 2026

Fix a composite integer \(n\) coprime to six. Write \(p\) for its least prime, \(q=n/p\) and \(s=(p-1)/2\). Supply positive pads \(m_i\) preserving the least prime and signed integers \(t_i\). All experiments share one initial uniform rank \(U\). For pad \(m_i\) the second rank is
\[
                  U_i=\{U+t_i/(m_i n)\}.
\]
We give two exact samplers on the unfactored input. The first returns the changes in **both** sites at all these ranks. The second returns all the changes in the second sites conditional on any prescribed rational value of the original first angle. Its cost is independent of how precisely that angle has been localized, apart from the bit cost of writing it. The expected number of trial divisions is \(O((1+\sum_i |t_i|)\log(2n))\). The other work is polynomial in the written data and this bound. The magnitude of each shift numerator is charged. All returned differences are residues modulo their own pads. No independence between pads or shifts is assumed.

## The physical translations

The two native gaps on \(nm,3nm\) at address \(nm-1\) are \([mq,mn)\) and \([3mq,mn)\). The physical residues are
\[
 x_m(U)=[\lfloor m(n-q)U\rfloor]_m,\qquad
 y_m(U)=[\lfloor m(n-3q)U\rfloor]_m .
\]
Writing \(V=\{2qU\}\), their underlying angles are \(X=\{sV\}\) and \(Y=\{(s-1)V\}\). This representation also applies simultaneously across all the written pads. [Full first residues and conditional second-site reports at a common rank](https://github.com/sashakolpakov/wimmelbilder/blob/5b2322bfcc1ed36d1724ed44d9346084f8f9a3b4/research/2026-12-12-155415-035647Z-hourly-4f573bf75db5/full-first-residues-and-conditional-second-site-reports-at-a-common-rank.md).

Label the two coordinates by \(c=1,3\), respectively. At pad \(m=m_i\) and shift numerator \(t=t_i\), put \(z=\{m(n-cq)U\}\). The residue change is the reduction modulo \(m\) of
\[
                          \lfloor z+t-ct/p\rfloor .                 \tag{1}
\]
Indeed the unreduced linear form advances by \(m(n-cq)t/(mn)=t-ct/p\). Reducing the translated rank modulo one makes a whole-multiple-of-\(m\) change in the integer form. Formula (1) uses the same initial \(U\) in every component. This matters at overlapping carry events.

## Restoring the joint law from one carry event

Suppose a vector on a probability space has a known reference value outside \(E_1\cup\cdots\cup E_d\). Let upper bounds \(b_i\ge\Pr(E_i)\) satisfy \(B=\sum_i b_i\le1\). With probability \(1-B\) return the reference vector. Otherwise choose \(i\) with probability \(b_i/B\), accept with probability \(\Pr(E_i)/b_i\), then draw from the original law conditional on \(E_i\). Zero weights are omitted. On an acceptance, keep the resulting vector with probability \(1/\#\{j:E_j\text{ holds}\}\). Every rejection returns the reference vector. For each \(i\), the unconditional measure presented to this last test is exactly the original measure restricted to \(E_i\). A point in exactly \(k\) events is proposed with multiplicity \(k\) and kept with probability \(1/k\). This restores the entire joint law, even when some points inside the union also yield the reference vector.

Delete indices with \(t_i=0\), whose changes vanish. For both sites together take \(A=4\sum_i|t_i|\); if this is zero the answer is deterministic. First divide \(n\) by the integers through \(\min(A,\lfloor\sqrt n\rfloor)\) in order. A hit identifies \(p\), after which the original rank can be drawn directly. Otherwise \(p>A\). Each component differs from its unreduced reference integer \(t_i\) exactly when
\[
 z\in[0,c|t_i|/p)\quad(t_i>0),\qquad
 z\in[1-c|t_i|/p,1)\quad(t_i<0).                                \tag{2}
\]
Its probability is \(c|t_i|/p\) since \(z\) is uniform. Their sum is \(A/p<1\). These bounds use the unreduced changes even when a pad of one hides a carry.

A Bernoulli of parameter \(A/p\) can be drawn while discovering \(p\) only if needed. Retain a uniform binary ticket \(Z\) and test all prospective least divisors \(d\le\lfloor\sqrt n\rfloor\) satisfying \(dZ\le A\), in increasing order. A miss returns the reference vector. On a hit, test \(pZ\le A\) with the same ticket. For a finite implementation inspect \(b=\operatorname{bitlen}(n)+2\) initial bits and use their lower dyadic endpoint in the scan inequality. A candidate \(d\) is tested with probability at most \(\min(1,A/d+2^{-b})\). Summation over \(d\) costs \(O((1+A)\log(2n))\) in expectation. If the enclosing dyadic cell straddles \(A/p\), additional bits decide it with the geometric tail at a single fixed rational boundary. The initial direct scan through \(A\) is included in the bound. This procedure gives an exact gate even on inputs having more than two prime factors.

When the gate succeeds we know \(p\). Choose a site and shift with weights \(c|t_i|\). To draw the true common rank conditional on (2), write \(U=(h+z)/(m_i(n-cq))\), with \(h\) an independent uniform integer in \([0,m_i(n-cq))\) and \(z\) uniform in the specified interval. Read every change on this same rank and use the reciprocal multiplicity above. All the digit decisions can be made on one finite rational mesh. For instance, in \(U\) the unshifted and shifted floor breakpoints have denominators dividing \(p m_j(n-c'q)\), for \(c'=1,3\). Their least common multiple, also including the endpoints of the chosen conditioning interval for \(U\), has polynomial bit length. A uniform cell in that interval correctly samples the full vector, with lower endpoints included. The direct branch uses the same mesh without conditioning. This proves the first claim.

## Prescribing the original first angle

Now fix rational \(X=x\in[0,1)\). Use the regular conditional law \(V=(j+x)/s\) with \(j\) uniform on the integers \([0,s)\). For each pad, the fine phase of its second site equals
\[
 \{m_i(s-1)(j+x)/s\}=(h_j+\phi)/s,\qquad
 h_j=[m_i(s-1)j+\lfloor m_i(s-1)x\rfloor]_s,\quad
 \phi=\{m_i(s-1)x\}.
\]
Every prime dividing a preserving pad is at least \(p>s\); hence \(m_i(s-1)\) is invertible modulo \(s\). Each site individually runs through the whole translated grid. For an event \(z\in[a,b)\), its eligible \(h_j\) form the consecutive integer range from \(\lceil sa-\phi\rceil\) through \(\lceil sb-\phi\rceil-1\), clipped to \([0,s)\). Pick an eligible integer uniformly and invert the displayed congruence to draw the **same native index** \(j\) conditional on this event. Every other shift is then evaluated at that index.

For the second sites set \(a_i=3|t_i|+3\) on nonzero shifts, and \(A=\sum_i a_i\). When \(p\le A\) direct conditioning uses one uniform \(j\). When \(p>A\), the number of eligible points of (2) is at most \(s(3|t_i|/p)+1\). As \(1/s\le3/p\), \(b_i=a_i/p\) bounds its conditional probability for **every** \(x\). The same gate with total \(A/p\) and the same multiplicity rule now apply to the finite space of indices. After a hit, the exact acceptance for an event of cardinality \(N_i\) is \(pN_i/(s a_i)\). Overlap is counted using the unreduced formula (1). The bound on trial divisions stays uniform in the prescribed angle. In particular this supplies a joint sample of potentially high-frequency, strongly correlated changes without enumerating \(s\) or the pad residues. The reference implementation handles this rational-first-angle kernel directly with integer and rational arithmetic.

## What the first-site translation can expose

At one public pad \(m=n\) use the fixed positive shift \(1/n^2\). The unreduced first-site change is \(\lfloor\{nX\}+1-1/p\rfloor\in\{0,1\}\). Under uniform \(X\) its deficit has probability \(1/p\). Condition instead on a written first residue at the preserving pad \(n^3\). For an integer \(2\le b<\lfloor\sqrt n\rfloor\), choose
\[
          v=\lfloor n^2/(b+1)\rfloor+1 .
\]
The whole half-open interval \([v/n^2,(v+1)/n^2)\) lies strictly between \(1/(b+1)\) and \(1/b\), since \(1/[b(b+1)]>2/n^2\). Prescribing \(\lfloor n^3X\rfloor=v\) therefore gives \(x_n(U)=0\) and places \(\{nX\}\) in that interval. The shifted first site is then exactly \(1\) if \(p>b\), and \(0\) otherwise. Binary search followed by integer division recovers the least prime using \(O(\log n)\) such reports. The previously priced canonical first conditioning supplies this entrance event. It does not supply the mark at the translated rank. The inexpensive conditional result proved above concerns the changes of the second sites.

There is also an exact cancellation at a larger translation. At rank shift \(1/m\), the first change equals \([n-q]_m\) at every rank, and the second equals \([n-3q]_m\). Thus one first-site change for a prime \(m>n\) identifies \(q\) immediately. In the shift units of (1) this has numerator \(n\). Both observations describe receivers from stronger data. The priced small-shift experiments do not establish an all-input factoring method at the quarter-exponent target.

## Exact checks

One registered test checked twelve signed, multi-pad profiles across six native inputs, including a repeated prime power. It partitioned the uniform temporal angle at all possible carry edges and graded the changes against the two literal physical ranks on each of 85,342 atoms. In all eight profiles with \(p>4\sum_i|t_i|\), the weighted proposals and reciprocal multiplicity reproduced the entire law, including 11,730 partition atoms covered by more than one event. The prescribed-first-residue receiver returned the native least prime on all six grading fixtures.

A separately registered test used four native integers, three signed profiles and four rational first angles. All 96 inverse congruence cells and 32 complete event-mixture histograms matched the directly graded common indices. Of 576 callable draws, 200 cleared without a native factor, 192 used a direct conditional draw and 184 opened the sparse event gate, of which 79 kept their proposed changes. The computations are finite forward checks of the joint samplers and of the stronger receiver supplied with its requested conditional data.

The unconditional implementation was also exercised on 16 profiles with 1,024 seeded calls. These produced 503 clearances, 256 direct rank draws, 240 retained proposals and 25 overlap rejections. Two additional constant profiles and 24 pairs of exact conditioning endpoints passed. The pad-one cases count actual carries even where reduction hides them.
