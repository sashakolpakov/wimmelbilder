# Adaptive centered prefixes with minimum tags revealed at the end

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Let \(G_1,\ldots,G_n\) be independent positive geometric waits of rate \(1/B\), and write
\[
 X_j=\sum_{i\le j}(G_i-B),\qquad
 M=\min_{i\le n}G_i,\qquad T=\{i:G_i=M\}.
\]
An exact sampler can answer value-adaptive requests for \(X_j\), \(0\le j\le n\), and disclose the actual pair \((M,T)\) after the caller stops. Through a declared cap of \(Q\) requests, the expected bit work is \((1+Q)\operatorname{poly}(L)\). Indices may depend arbitrarily on the earlier numerical replies and the caller's independent randomness. The caller does not receive tags, hidden branch outcomes, or computation-time observations before stopping. No further path query after tag disclosure is included in this contract.

The result uses the [arbitrary-order centered path](arbitrary-order-queries-of-one-centered-native-waiting-path.md), the first layer of [minimum-layer sampling](minimum-layers-and-the-surviving-centered-waiting-path.md), and the shifted-survivor construction described below. ROOT and the implicit-center and biased-conic agents independently checked the shifted-geometric comparison and the adaptive contact estimate. The native minimum-layer team supplies the packet construction in its [shifted-pivot and tagged-partition companion](centered-prefixes-after-revealing-the-minimum-layers.md).

## The hidden tagged path

First sample \(M,T\) without disclosing them. Conditional on this pair, the tied waits equal \(M\), and the others are \(M+G'_i\), where the \(G'_i\) are independent fresh rate-\(1/B\) geometric variables. The first-layer sampler has polynomial expected work, and the size \(K=|T|\) has every fixed moment bounded by a polynomial in \(L\). Indeed it is a rate-\(1/B\) binomial count on \(n\) sites conditioned nonempty; \(n/B\le L+1\) and \(1-(1-1/B)^n\ge1-e^{-1}\). The minimum is independent of that count and has geometric rate \(1-(1-1/B)^n\).

When a survivor exists, partition \([1,n]\) into contiguous packets with one survivor each. If the survivors are \(s_1<\cdots<s_r\), set \(s_0=0\), use packets \((s_{i-1},s_i]\) for \(1\le i<r\), and use \((s_{r-1},n]\) for the last packet. For \(r=1\) this is the single packet \([1,n]\). Thus all leading ties go to the following survivor, and trailing ties go to the last survivor. A packet containing \(k\) ties has centered sum
\[
                 (k+1)M+G'-(k+1)B.                         \tag{1}
\]
At most \(K\) packets have \(k>0\). Their locations and tie counts can be stored using the sparse rank tree of the minimum-layer source; no numerical array of \(n\) packets is initialized.

For completeness, an exact draw of \(G'-cB\), \(c\ge1\), costs \(\operatorname{poly}(c,L)\). At a trial parameter \(x\in[n/(L+1),n]\), its interpolated mass is
\[
 p_{x,c}(z)=x^{-1}(1-1/x)^{cx+z-1}{\bf1}_{z\ge1-cx}.
\]
Propose half the time uniformly on the integers \([1-cn,0]\), and half the time from a positive geometric of mean \(n\). On the negative part the target mass is at most \(1/x\); on the positive part its ratio to that geometric mass is at most \(n/x\). An envelope \(H=2c(L+1)\) therefore suffices. Use rejection with the true ratio divided by \(H\).

At a partial-totient cutoff \(D\le n\), the interval for \(B\) has width at most \(nL/D\). The moving support test confines an ambiguous negative proposal to at most \(cnL/D+2\) sites, whose proposal probability is \(O((L+1)/D)\). On the allowed side,
\[
 \partial_x\log p_{x,c}(z)
 =c\log(1-1/x)+\frac{(c-1)x+z}{x(x-1)}.
\]
The derivative of the acceptance probability is bounded by
\(\operatorname{poly}(L)(c+|z|/n)/n\). The proposal has \(\mathbb E|z|=O(cn)\). Holding the same acceptance threshold across doubled cutoffs therefore gives an averaged comparison guard \(\operatorname{poly}(c,L)/D\), paying the trial-division work at the next cutoff. The known-parameter final comparison and the proposal bit lengths have geometric precision tails. The acceptance probability \(1/H\) costs only another polynomial in \(c,L\). This is the shifted-geometric argument; it does not assume a coupled draw at two different shifts.

Independently sample this shifted variable at each nontrivial packet. The remaining packets use one persistent arbitrary-order path of centered fresh geometric waits. Combining that path's prefix sums with the stored nontrivial packet sums and the known \(M\)-contribution gives every packet-end prefix on one exact latent physical path. The cost through \(Q\) queries is \(\operatorname{poly}(K,L)+(1+Q)\operatorname{poly}(L)\), including index arithmetic. Its unconditional expectation is polynomial as claimed by the moment bound for \(K\).

A query at a packet end is answered by this construction. On the first requested cut strictly inside a packet, factor \(n\) by trial division and retain the factors. This unmasks each stored \(G'-cB\), and gives all tied centered values \(M-B\). The persistent ordinary survivor path is retained. All later queries are answered on this same path; no earlier value is resampled. If every site is tied, factor immediately. That event has probability
\[
 \frac{B^{-n}}{1-(1-1/B)^n}\le\frac{B^{-n}}{1-e^{-1}},           \tag{2}
\]
so its factor work is paid. At termination disclose the originally sampled \(M,T\).

Every conditional law used here is exact. In particular, the packet-end process is not an independent approximation to the tagged path. The only remaining cost to justify is factoring on an interior packet cut chosen from earlier numerical answers.

## Adaptive contact with a minimum site

Fix the caller's independent tape and analyze the ideal, unconditioned physical path, with the tags not observed. Pad the horizon to a power of two \(N_0\in[n,2n)\). Use the dyadic construction from the arbitrary-order path theorem, with terminal length
\(h_0=2^{\lceil\log_2((C_0(L+\log_2(2N_0)))^4)\rceil}\).
Bounded initial inputs or the case \(N_0<h_0\) can use direct factorization, since then \(\sqrt n\le\operatorname{poly}(L)\). Below \(h_0\le N_0\).

Augment each prefix request at a cut \(j\) by materializing the complete terminal blocks containing the adjacent gap indices \(j\) and \(j+1\), omitting an index outside \([1,n]\). This augmentation is for analysis and need not be run by the packet sampler. It is necessary even when \(j\) is a dyadic boundary: such a cut can lie inside a packet without entering a terminal block during ordinary descent. There are at most \(2Q\) new terminal materializations.

Conditional on the revealed totals and all previously materialized blocks, the interior of a previously untouched terminal block is a uniform positive composition of its raw total \(W\) into \(h_0\) parts. This remains true when its address was chosen from earlier prefix answers. No earlier request could have seen an interior prefix of an untouched block, since every such request would already have materialized it. Totals of ancestors and disjoint pieces affect its interior only through its own total.

Call a terminal total good when its centered value \(t\) is at least \(-h_0\beta/2\), where \(\beta=n/(L+1)\le B\). Then
\[
                  W=h_0B+t\ge h_0B/2.
\]
For a uniform positive composition, the largest atom of any coordinate is \((h_0-1)/(W-1)\le3/B\), after enlarging a bounded initial range if necessary. Consequently, for a fixed positive integer \(R\), at each new good terminal materialization,
\[
 \Pr(\text{some coordinate is at most }R\mid\text{past and total})
                         \le\frac{3h_0R}{B}.                    \tag{3}
\]
We use this conditional estimate on good totals without conditioning on a global event about other, unvisited totals. Summing over the at most \(2Q\) reached materializations gives \(6Qh_0R/B\).

The entire fixed ideal tree has at most \(2N_0\) nodes of length at least \(h_0\). The geometric lower-tail estimate used in the path theorem bounds a failure of the good-total condition at a node of length \(h\) by \(2\exp[-c h/(L+1)^2]\). Thus, by increasing \(C_0\),
\[
 \Pr(\text{any relevant bad total})
     \le4N_0\exp[-c h_0/(L+1)^2]\le n^{-4}.                    \tag{4}
\]
This union is over the fixed complete tree, so it also covers adaptively selected terminals. Separately,
\[
 \Pr(M>R)=(1-1/B)^{nR}\le e^{-R}.
\]
Take \(R=\lceil8\log n\rceil\). If a requested cut is inside a packet, then at least one of its two adjacent sites is tied at the minimum. If all relevant totals are good and \(M\le R\), one of the augmented touched blocks therefore contains a coordinate at most \(R\). Equations (3)--(4) yield
\[
 \Pr(\text{an interior packet cut among the requests})
       \le\frac{6Qh_0R}{B}+n^{-4}+n^{-8}
       \le\frac{Q\operatorname{poly}(L)}n+2n^{-4}.             \tag{5}
\]
The right side may of course be capped at one. This is an adaptive bound on this particular contact event, not a lower bound for all factoring procedures using centered samples.

## Exactness and the expense of the exceptional branch

Until the first interior cut, every reported number is the true prefix of the same physical path. The caller has no tag or hidden-branch information, so its index choices have exactly the law used in the ideal-path analysis. On that first cut the sampler factors and answers correctly rather than rejecting or changing the path. Thus the stopping coupling justifies applying (5) to the actual implementation. The analysis does not condition the caller's history on an absence of tags or on a successful approximation.

A single trial factorization costs \(O(\sqrt n\operatorname{poly}(L))\). Multiplying by (2) and the bound in (5) gives \((1+Q)\operatorname{poly}(L)\). After factors are retained, unmasking the polynomially many special packets and using the existing ordinary survivor path have the previously charged expected costs. Minimum and tie-count tails pay their written sizes. Every reported centered answer has absolute value bounded by \(W_n+n^2\), whose logarithm has an exponential tail above \(O(L)\). This pays all additions, output lengths, and adaptive choices of intervals. Repeated cuts use the stored value and need not trigger further work.

Finally the tags are disclosed. A new request at a tagged site, together with an adjacent prefix if necessary, would reveal \(G_i-B=M-B\), hence \(B\); that continuation is not supplied by the theorem. The proven operation is an exact value-adaptive prefix transcript followed by the correct minimum tags, in that order. It enlarges the acquired joint law but does not close the all-input \(L[1/4,O(1)]\) factoring goal.

## Bounded interleaving with disclosed layers

There is a stronger contract with a numerical layer cap \(R\). Allow up to \(R\) successive minimum-layer disclosures and up to \(Q\) centered prefix queries, in any interleaving chosen from the preceding answers. A new interior cut is admitted only when both its adjacent gap indices are still unpeeled at that time. Cuts at \(0,n\) and previously answered cuts are always admitted. Remaining undisclosed layers may be emitted after irrevocable query termination. The joint law is exact with expected work
\[
                       (1+Q+R)\operatorname{poly}(L).             \tag{6}
\]
Here \(R\) is charged numerically. This statement does not promise a low-cost query across an already identified tied gap.

The bounded-interleaving construction and the following residual-composition argument were proposed by the native minimum-layer team and checked independently with the implicit-center and biased-conic agents. For \(R=0\), use the ordinary arbitrary-order centered path and emit no layers. If \(R\ge\sqrt n\), factor at initialization, whose cost is paid by \(R\), and use the factored operations. Otherwise pre-generate the first \(R\) minimum layers secretly, stopping at exhaustion. Their expected work is \(R\operatorname{poly}(L)\). With \(r\) remaining sites, the next tie count has conditional mean \((r/B)/(1-(1-1/B)^r)\le1+r/B\le L+2\), since \((1-1/B)^r\le(1+r/B)^{-1}\). Consequently \(\mathbb E K\le R(L+2)\) for the number \(K\) of final peeled sites. Its higher fixed moments are also polynomial in \(R,L\). On no exhaustion, assign the final peeled sites to survivor packets as above, using their actual individual raw levels. A packet of \(k\) removed sites and one final survivor has centered sum
\[
       \sum_{\text{removed in packet}}G_i+m_R+G'-(k+1)B,
\]
where \(m_R\) is the last pre-generated level. Use the shifted-pivot source and the persistent final-survivor path. The sharper shifted-geometric invoice \(O((1+\sqrt c)\operatorname{poly}(L+\log c))\) from the companion makes the total pivot work linear in \(K\): summing \(1+\sqrt{k+1}\) over nontrivial packets costs \(O(K)\). Thus initialization has expected \(R\operatorname{poly}(L)\) work. Store the exceptional packet weights and removed-site counts in cached balanced prefix-sum and rank trees. Each query uses \(O(L)\) tree operations and a bounded number of queries on the ordinary survivor path; it does not scan the \(K\) removed sites. The maximum raw wait has an exponentially decaying tail beyond \(n\) times a polynomial in \(L\), paying the stored weighted-sum bit lengths as in the minimum-layer source. Expose only each next requested layer, and retain all other tags internally. Factor and unmask on the first admitted query inside a final packet.

We bound that exceptional branch for \(R<\sqrt n\). Put \(U=A(R+L)\) for a sufficiently large absolute constant \(A\). For large inputs, \(U/B\) tends to zero uniformly in this range because \(B\ge n/(L+1)\). By raw time \(U\), the number of fired sites is binomial with mean at most \(nU/B\le(L+1)U=o(n)\). The probability that at least \(n/2\) sites have fired is exponentially small in \(n\). While at least \(n/2\) sites survive, each new raw row is nonempty with conditional probability at least \(1-e^{-1/2}\). A binomial lower comparison for the first \(U\) rows then gives, after enlarging \(A\),
\[
 \Pr(\text{fewer than }R\text{ layers appear by raw time }U
           \text{, or exhaustion occurs by then})\le n^{-4}.          \tag{7}
\]
In particular, except on this event the pre-generated final level satisfies \(m_R\le U\) and there is a final survivor. Exhaustion at any later level is also contained in the event that fewer than \(R\) nonempty rows appeared by \(U\), unless all \(R\) requested layers were already reached. Thus any initialization that exhausts in at most \(R\) layers is paid by the same exceptional bound.

For the contact analysis use a fixed partition of \([1,n]\) into consecutive blocks with lengths between \(h=\lceil C L\rceil\) and \(2h\), merging a short last block into its predecessor. Bounded small inputs can be factored directly. Expose all their raw totals only in the proof. With \(C\) large, a geometric lower-tail bound and a union bound imply that every total \(W_I\) is at least \(|I|B/2\), except on probability \(n^{-4}\).

Whenever an admitted prefix cut is queried, inspect in the proof both adjacent blocks in full if not inspected before. There are at most \(2Q\) first inspections. Conditional on the full fixed skeleton of totals, earlier inspected interiors, and the layers actually disclosed so far, an uninspected block still has uniform positive geometric-composition residuals. To see this, write \(m\) for the last disclosed level, \(r\) for its remaining coordinates, and \(A_I\) for the sum of its already removed coordinates. Their raw residual values exceed \(m\), and their shifted positive residuals have fixed sum
\[
                    W_I-A_I-rm
                   \ \ge\ |I|(B/2-m).                           \tag{8}
\]
Every removed coordinate is at most \(m\), which proves the inequality. The revealed layers impose precisely those removed values and the condition that all remaining coordinates exceed \(m\); they impose no constraint involving the undisclosed future layers. Prefix replies outside the block impose no further internal condition once the skeleton is fixed.

At a first inspection with current \(m\le U\), (8) is at least \(|I|B/4\) for large \(n\). If \(r\ge2\), the largest atom of each positive residual is at most \(C'/B\); the chance that any currently unpeeled raw coordinate is at most \(U\) is at most \(C'|I|U/B\). If \(r=1\), its residual value exceeds \(U\), so the event is impossible. A good block cannot have \(r=0\) while \(m\le U\). These statements are conditional on past disclosures, never on the future event \(m_R\le U\).

A legal cut splitting a final packet touches a final peeled site that is still undisclosed at the time of the cut. If its block was inspected earlier, that site was also undisclosed at the first inspection, since peeled sets only grow. On \(m_R\le U\), this site was consequently a currently unpeeled coordinate of value at most \(U\) at that first inspection. Summing the preceding conditional bound over first inspections, and adding (7) and the bad-skeleton event separately, gives
\[
 \Pr(\text{an admitted query cuts a final packet})
                     \le \frac{C''QhU}{B}+2n^{-4}.              \tag{9}
\]
The hidden-tags-first coupling makes this the same first-hit event for the implementation. Since \(R<\sqrt n\), multiplying (9) by \(\sqrt n\operatorname{poly}(L)\) costs \(Q\operatorname{poly}(L)\). The other operations have the linear expected bound described above. This proves (6), provided the caller's choices depend only on its permitted outputs. The theorem supplies bounded interleaving up to the stated admission rule; it does not identify a factor-revealing cut at the required probability.

## Compatible interval queries after the delayed disclosure

The preceding experiment has a further exact continuation. Fix numerical caps \(R,Q_0,Q_1\). First allow at most \(Q_0\) adaptive original centered-prefix queries while the first \(R\) minimum layers are withheld, then disclose those layers. One may next make at most \(Q_1\) adaptive original interval queries, choosing their endpoints from the disclosed tags and all earlier answers, provided the graph of **all** old and new observations remains compatible in the sense below. The expected bit work is
\[
                 (1+R)\operatorname{poly}(L,Q_0+Q_1+1).       \tag{10}
\]
This is a polynomial composition bound, not a linear query bound. For \(R=0\) there are no tags. Exhaustion, \(R\ge\sqrt n\), and an earlier requested cut inside a final packet use the explicit factored continuation already specified above, retaining the same physical path. These branch decisions are functions of the caps, disclosed tags and old requested cuts. Incidental factor discoveries inside a sampling subroutine do not select a different continuation: cache those factors and use them to evaluate the same conditional component updates below.

Write \(P\) for the disclosed sites, \(K=|P|\), \(m\) for the last disclosed level, and \(s=n-K\). On the remaining branch let the survivor waits in their original order be \(m+G'_1,\ldots,m+G'_s\), and put
\[
 X'_v=\sum_{i\le v}(G'_i-B),\qquad
 s(j)=|[1,j]\setminus P|.
\]
For an interval \(e=(a,b]\), write \(u=s(a)\), \(v=s(b)\),
\[
 d_e=|(a,b]\cap P|,\qquad
 O_e=\sum_{i\in(a,b]\cap P}G_i+m(v-u).
\]
Its required answer, after subtracting the known offset \(O_e\), is
\[
                         X'_v-X'_u-d_e B.                    \tag{11}
\]
Enter every earlier prefix answer as an edge \(0\to s(j)\) with label \(|P\cap[1,j]|\). Enter the later intervals with labels \(d_e\). Compatibility means that the signed sum of these integer labels is zero around every cycle, including loops and parallel edges. It can be checked by a weighted spanning forest as requests arrive.

The continuation uses the conditional component refresh in [compatible interval observations after revealing the minimum layers](compatible-interval-observations-after-revealing-the-minimum-layers.md), exact dependency 12484 bytes, SHA-256 3710b320af001500bdee81a1e5d24d0414c3a72dea867435e3cc574098c03886. It must start from the retained path, rather than generating a fresh post-disclosure path. Here is an explicit initialization.

Let \(k_i\) be the number of disclosed sites assigned to the packet whose survivor has rank \(i\), using the earlier packet partition. Define the implicit default gauges
\[
             q_0=0,\qquad q_v=\sum_{i\le v}k_i,\qquad
             Y_v=X'_v-q_v B.                                 \tag{12}
\]
The whole default field is available lazily: at a nontrivial packet its stored shifted pivot is \(G'_i-(k_i+1)B\); at the other ranks use the existing ordinary centered survivor path. Thus a prefix of these coordinates gives \(Y_v\), using cached packet sums and rank queries. There is no array with \(n\) entries. On the branch with no explicit earlier repair, every old prefix cut was a final packet end, so \(q_{s(j)}=|P\cap[1,j]|\). Consequently the old prefix answers impose exactly the edge differences of (12). This remains true when their locations were selected from earlier values.

Append one independent extra geometric survivor \(G'_{s+1}\) solely as an internal sentinel. Obtain \(G'_{s+1}-B\) by the ordinary centered-geometric source, put \(q_{s+1}=K\), and set \(Y_{s+1}=Y_s+(G'_{s+1}-B)\). Keep rank zero and the sentinel fixed during component updates. The extra rank never appears in a visible interval. The physical endpoint \(X'_s\) is fixed only if visible constraints fix it; the sentinel permits the same conditional update when it is not fixed.

Use (12) as the default gauge at unmodified ranks and a sparse replacement table at updated ranks. Within each existing graph component the gauges satisfy all its edge labels. When a new edge joins two components, choose the stationary component by a fixed public graph-based rule, keeping the component containing zero stationary when present; the choice does not inspect unreported coordinates. Translate the gauges of the other component by one common integer to satisfy the new label. Retain all differences of the \(Y\)-coordinates within the moving component, and resample its one common offset uniformly over the feasible integer interval imposed by the adjacent positive physical gaps. Every earlier edge difference is unchanged. When a new edge lies within a component, compatibility makes its answer already determined by the retained differences. Gauge magnitudes are at most \(O((Q_0+Q_1+1)(K+1))\); their binary lengths and all required neighbor lookups are therefore charged by (10).

This update has the required conditional law also after the earlier adaptive prefix transcript. Conditional on the disclosed layers, the independent geometric residuals have equal probability on each positive-composition fiber with a fixed total. Given the outside coordinates and the retained internal differences, every old visible answer is fixed, including the pre-disclosure prefix answers. The feasible common offset has one physical configuration per integer site. Its conditional law is consequently uniform, exactly as in the cited component-refresh proof. Resampling it preserves the physical posterior given the entire visible history. By induction the full transcript has the law of observations on one untouched physical path. Internal latent coordinates may be refreshed; all previously reported values, the tags, and their joint law remain unchanged. Cached initial-path values are used only as the default outside field, with replacements overriding discarded component coordinates.

For the cost bound, retain the same partial-totient offset sampler. If its feasible interval has \(N\ge1\) integer sites and boundary slopes bounded by \(D=O((Q_0+Q_1+1)(K+1))\), its conditional expected search work is
\[
                         (1+Dn/N)\operatorname{poly}(L).      \tag{13}
\]
To average this bound, condition on the layer data and use the untouched-path representation, without conditioning the survivor law on the absence of an earlier repair. Run the ideal old-query rule stopped at that repair, extend its continuation charge by zero, and drop this reach indicator when applying the nonnegative fresh-block bound. Partition the independent survivor residuals, including the extra sentinel and harmless padding, into deterministic blocks of \(\Theta(L)\) gaps. Expose their totals only in the proof. Except on probability \(n^{-3}\), each total is at least half its mean; in a good block a coordinate satisfies \(\mathbb E(1/G'_i\mid\text{total})=O(L/B)\). Open the blocks adjacent to every endpoint in both the old prefix phase and the new interval phase. Their number is polynomial in \(Q_0+Q_1+1\). Before its first opening a block is chosen using only the fixed skeleton, already opened interiors, and the disclosed tags. In particular, an old prefix choice is still such a function after conditioning on the tags, although the caller did not know the tags at that time. The same inverse-gap estimate as in the dependency therefore bounds the average of (13) by \((K+1)\operatorname{poly}(L,Q_0+Q_1+1)\). On the bad-skeleton event use \(1/N\le1\). This proof does not assume an unconditioned new endpoint after seeing its value.

The prior factor branch is already paid by the delayed-tag theorem. All sparse-field operations and word-length tails are bounded as in the two component sources. Finally \(\mathbb E K\le R(L+2)\), so averaging the new cost proves (10). A numerical query or layer budget bounded by \(\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\) remains within that scale under this polynomial invoice.

### The first incompatible cycle

The compatibility restriction has an exact boundary. Suppose a proposed edge \(e:u\to v\) has its endpoints already connected, and an old signed path from \(u\) to \(v\) has label sum \(d_{\rm path}\) and reduced-answer sum \(Y_{\rm path}\). Its next answer is necessarily
\[
       O_e+Y_{\rm path}-(d_e-d_{\rm path})B.                  \tag{14}
\]
If \(\kappa=d_e-d_{\rm path}\ne0\), the conditional next-output law is a point mass at this affine function of \(B\). Supplying that value yields
\[
                  B=(O_e+Y_{\rm path}-\text{answer})/\kappa.
\]
There is no remaining component offset whose conditional uniform draw supplies this answer. For example, after one actual minimum index \(i\) is disclosed, requesting both prefixes \(i-1\) and \(i\) produces \(M-B\) by differencing; at latest the second of these requests closes an incompatible cycle. The occurrence is easy to arrange, but the cycle-closing response is not acquired by the present continuation. This is a source extension for compatible observations, not a factorization conclusion.
