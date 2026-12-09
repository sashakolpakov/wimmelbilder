# Signed product measurements with an independent candidate check

The [finite-precision witness theorem](finding-positive-addresses-with-finite-precision.md) uses measurements both to find and to certify an address. Its parity example is easy if a separate exact point check is available. Half the addresses have positive weight, so random proposals need just two checks in expectation. The following calculation keeps that extra operation throughout both the upper and lower bounds.

## A family with a hidden prefix

An address has \(\ell\) prefix bits and \(k\ge1\) suffix bits. The unknown prefix is \(p\), the unknown nonzero suffix mask is \(s\), and \(\sigma\) is an unknown sign. For \(0<\varepsilon\le1/16\), set \(\tau=\varepsilon/4\). The weight at \((i,x)\) is zero for \(i\ne p\), and at \(i=p\) it is \(\sigma(-1)^{s\cdot x}+\tau\). Every population has the same strictly positive total \(\tau2^k\) and absolute mass \(A=2^k\).

There are two one-bit operations. The point check tells whether a proposed address has positive weight. An aggregate query specifies a nonzero signed integer pair at each digit. For the resulting product \(h\) and \(F=\sum w h\), YES is allowed only for \(F>0\) and required for \(F>\varepsilon A\prod_i\|h_i\|_\infty\). Either bit is permitted in the intervening positive range. A guarantee must hold for every permitted response rule.

On this family, the optimal worst-case expected query count for success probability at least \(2/3\) is

\[
 \Theta\!\left(1+\ell+\min\{2^\ell,\ \varepsilon 2^k\}\right).
\]

### Upper bound

Uniform full-address proposals cost \(2^{\ell+1}\) point checks in expectation. A second algorithm finds the prefix using aggregates. Take \(b=\min(k,\lfloor\log_2(1/(4\varepsilon))\rfloor)\) and assign \((2(b+1),1)\) to each of \(b\) suffix positions. On the remaining \(k-b\) positions use Walsh pairs \((1,\pm1)\) corresponding to a candidate group of masks. Give the prefix unit weights. On the matching group the normalized parity contribution has magnitude at least

\[
 2^{-b}\bigl(1-1/[2(b+1)]\bigr)^b > 2^{-b-1}\ge 2\varepsilon .
\]

The offset changes this by at most \(\tau\). Every unmatched group with a nonzero Walsh pattern has exactly zero response, because a Walsh coordinate kills the constant offset and a mismatched coordinate kills the parity term. Visit all nonzero groups before the zero group. If no nonzero group matches, the zero group must match. Its possible offset at an unmatched input therefore cannot mislead the search. On a match, two opposite queries determine the sign regardless of behavior in the error range.

There are \(O(1+\varepsilon 2^k)\) groups. Orient the matched query so the response is positive, and flip the sign assigned to the one-bit value at each prefix position in turn. All nonzero weights have prefix \(p\), so the response is multiplied by \((-1)^{p_i}\) with its absolute magnitude preserved. This recovers \(p\) in \(\ell\) queries. Now a uniform suffix passes the independent point check with probability \(1/2\). Choose between this algorithm and uniform full-address proposals using the public parameters.

### Lower bound

Take \(p,s,\sigma\) independently uniform over their respective possibilities. Use the allowed oracle which returns YES exactly above the positive threshold. Couple the learner to a transcript on which every aggregate and point check returns NO. For each fixed aggregate query, the normalized absolute parity contributions summed over all suffix masks are at most one. This follows by multiplying the one-digit identities \(|a+b|+|a-b|=2\max(|a|,|b|)\). The prefix contribution has magnitude at most one for every \(p\). Thus at most \(1/(\varepsilon-\tau)\) suffix masks can change that response from NO. Each point check can encounter only one prefix.

Fix the learner's random seed and cap its run. If its all-NO path contains \(n_A\) aggregate and \(n_V\) point checks, its average success probability is at most

\[
 \frac{n_A}{(\varepsilon-\tau)(2^k-1)}
  +\frac{n_V}{2^\ell}+2^{-(\ell+1)} .
\]

The first two terms bound the chance of encountering a mask or prefix on which the transcript could diverge. A fixed final guess on the reference transcript has unconditional probability \(2^{-(\ell+1)}\) of being positive, including the independent sign. The bound survives averaging over the seed. Separately a binary decision tree of depth \(n\) can output at most \(2^n\) distinct prefixes. Recovering a uniform \(p\) at fixed confidence therefore costs \(\Omega(\ell)\) bits. Truncating at twelve times the worst-case expected query count loses at most \(1/12\) success probability. These bounds and the constant cost of improving on a blind guess give the claimed order, also for \(\ell=0\).

All costs here count the two kinds of oracle calls. Writing the full address or a list of digit weights has its own cost. The largest integer in the upper construction has size \(O(k)\). For fixed \(\varepsilon\) and \(\ell=k\), the query count grows as \(2^{(\ell+k)/2}\). The finite family establishes no lower bound on arithmetic inputs with a different record law.

### Comparing the two operations on the same inputs

| Operations available to the learner | Worst-case expected calls at fixed confidence |
| --- | ---: |
| Aggregate bit only | \(\Theta(1+\ell+\varepsilon2^k)\) |
| Exact point check only | \(\Theta(2^\ell)\) |
| Both operations | \(\Theta(1+\ell+\min\{2^\ell,\varepsilon2^k\})\) |

The aggregate-only procedure can finish the search after learning \(p\). Start with the original, unoriented pairs from the matching group. At suffix positions where a trial \(x\) has a one, swap the two entries of the pair. Each swap multiplies the parity contribution by \((-1)^{s_i}\) and preserves its magnitude. The constant contribution depends on the sum of the entries and stays the same. Before swaps, the matching parity coefficient without \(\sigma\) is positive. After the swaps, the strong sign is that of \(\sigma(-1)^{s\cdot x}\). Thus one aggregate query tests the trial suffix once the group is known. A uniform suffix succeeds with probability \(1/2\). For the two single-operation lower bounds, set the unavailable query count to zero in the all-NO transcript bound above. The prefix-bit information bound continues to apply.

For a concrete exponent comparison, let \(n\) be an external size parameter and write \(Q_\alpha(n)=n^\alpha(\log n)^{1-\alpha}\). Take \(\ell=\lceil Q_{1/4}(n)\rceil\), \(k=\lceil Q_{1/3}(n)\rceil\), and \(\varepsilon=1/16\). The same hidden populations and the same success criterion then cost \(\exp(\Theta(Q_{1/3}(n)))\) aggregate calls if that is the sole interface, and \(\exp(\Theta(Q_{1/4}(n)))\) calls when the exact point check is available. The latter rate is achieved by uniform point proposals alone. All query descriptions in the upper bounds have polynomial bit length in \(n\). A source holding the hidden parameters can compute the required aggregate responses by multiplying the displayed digit factors. The learner sees the reported bits. These exponents measure the cost of learning through the specified interfaces as a function of \(n\).

## Certification from the aggregate alone

A separate example isolates the effect of the point check on correctness. Let \(K=2^d\ge2\). Give every address weight one except for one unknown missing point \(y\) with weight zero. Every table has \(A=S=K-1\). Divide the product query by the product of its digit suprema, so \(\max_x|h(x)|=1\), and put \(R=\sum_x h(x)\). A single response rule, common to all missing points, returns YES exactly when \(R>\max_x h(x)\). A YES implies \(R-h(y)>0\) for every \(y\). On a NO, \(R-h(y)\le\max h-\min h\le2\), so the common rule is permitted if \(\varepsilon\ge2/(K-1)\).

Under this rule all transcripts have the same law. An algorithm that never returns a false witness must have zero probability of returning each possible missing point, so it can only abstain. A uniform guess on this family already succeeds with probability \(1-1/K\), and an independent point check can certify it.

Conversely, for any nonzero real signed table with \(S\ge0\), some weight is at least \(A/(2K)\). Use the [interlaced singleton tests](exact-prefix-signs-from-nonzero-digit-weights.md) with \(B=8K\). At that address each normalized verification sum is at least \(3A/(8K)\), forcing YES if \(\varepsilon\le1/(4K)\). An acceptance anywhere certifies positivity by the interpolation identity. Exhaustive testing therefore costs at most \(K(d+1)\) aggregate queries at this precision. These two bounds locate the precision threshold up to constants for sound witness recovery with unlimited queries.
