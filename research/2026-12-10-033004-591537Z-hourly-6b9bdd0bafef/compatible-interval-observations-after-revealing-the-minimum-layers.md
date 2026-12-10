# Compatible interval observations after revealing the minimum layers

Let \(n\ge3\) be odd, \(B=\varphi(n)\), and \(L=\lceil\log_2(2n)\rceil\). Start with \(n\) independent positive geometric waits \(G_i\) of rate \(1/B\). Report successive distinct minimum levels with all original indices attaining each one. The caller can stop this phase using the reported history. Write \(h\) for the number of reported indices, \(s=n-h\) for the survivor count, and \(m\) for the last reported level, initially zero. Conditional on this history the survivors, in index order, have waits \(m+G'_i\) for independent positive geometric \(G'_i\) of rate \(1/B\). The layers and sparse index trees cost \((1+\mathbb E h)\operatorname{poly}(L)\) expected bit work. [Minimum layers and surviving waits](minimum-layers-and-the-surviving-centered-waiting-path.md)

The caller now requests the original centered sum \(\sum_{a<i\le b}(G_i-B)\) on successive intervals. Both endpoints may be chosen from the layer data, all previous answers and independent caller randomness. For a cut let its **rank** be the number of survivors at or before it. Draw an oriented edge \(u\to v\) between the ranks of \(a,b\), and label it by the number \(d_e\) of reported indices in \((a,b]\). Call the graph compatible if the signed sum of its labels around every cycle is zero, counting a reverse traversal with negative sign. This includes loops and parallel edges. Compatibility is publicly checkable as requests arrive.

**For every online sequence that maintains compatibility, all the interval answers have an exact joint sampler from \(n\) alone.** Through a declared cap of \(Q\) requests its expected bit work is \((1+\mathbb E h)\operatorname{poly}(Q+1,L)\), including answers and layer data. The ranks need not be listed in advance. The full centered endpoint may be requested as the first ordinary edge. On the other hand, if an incompatible cycle is answered, its known offsets and the signed sum of its observed answers give the full integer \(B\) by division. This is a consequence of those particular joint outputs. The distinct-rank prefix construction gives a sharper, linear dependence on the query cap for its interval menu. [Adaptive centered prefixes](adaptive-centered-prefixes-at-distinct-surviving-ranks.md)

## Keeping the previous interval answers fixed

Introduce one independent extra geometric gap after the last survivor. On ranks \(0,\ldots,s+1\) put \(X_0=0\) and \(X_v=\sum_{i=1}^v(G'_i-B)\). The extra rank \(s+1\) is internal and never appears in a real edge. After subtracting from the answer the publicly known raw sum of the reported waits in the interval and \(m(v-u)\), the required value is
\[
                         X_v-X_u-d_e B.                                      \tag{1}
\]
This proves the cycle readout. We handle \(h\ge\lfloor\sqrt n\rfloor\), including exhaustion, directly by factoring at cost \(O((1+h)\operatorname{poly}(L))\). With \(B\) known, one common centered prefix path on the compressed survivors supplies (1). Below assume \(h<\lfloor\sqrt n\rfloor\); bounded small inputs are direct.

Start a common, lazily evaluated centered prefix path on all \(s+1\) gaps. In each graph component keep integer values \(q_v\) with \(q_v-q_u=d_e\) on its edges, taking \(q=0\) at one designated representative. Initially every rank has \(q=0\). The written coordinates are \(Y_v=X_v-q_vB\), initially read from the centered path as needed. The sampler will store replacements at updated ranks. The coordinate at 0 and that at the extra rank remain fixed. For an edge inside a component, compatibility makes \(Y_v-Y_u\) the answer (1).

For an edge joining two components, keep the component containing 0 stationary if present, and otherwise use a fixed public rule, for example the smaller representative as stationary. Call the other component \(C\). Translate all its \(q_i\) by one common integer so that the new edge equation holds, and retain the stationary representative. Call the new values \(q'_i\), unchanged outside \(C\). The forest of joining edges shows \(|q_i|,|q'_i|\le (Q+1)h\), including the initially isolated ranks. Within \(C\), pick a vertex \(v_0\) and retain the differences \(e_i=Y_i-Y_{v_0}\). We now sample the new common offset \(z\), setting \(Y'_i=e_i+z\) on \(C\) and keeping every outside coordinate fixed. This update may change the latent waits. Every previous visible interval answer is preserved.

Each adjacent rank pair imposes \(Y'_i-Y'_{i-1}+(1+q'_i-q'_{i-1})B\ge1\). Pairs entirely inside or outside \(C\) require no test. For a trial totient \(x\) define
\[
\begin{split}
 l(x)&=\max_{i\in C,\,i-1\notin C}
       \left(1+Y_{i-1}-e_i-(1+q'_i-q_{i-1})x\right),\\
 b(x)&=\min_{i\in C,\,i+1\notin C}
       \left(Y_{i+1}-e_i-1+(1+q_{i+1}-q'_i)x\right).
\end{split}                                                               \tag{2}
\]
Every nonempty \(C\) has both boundary types, since 0 and \(s+1\) are outside. The offset \(z\) is uniform over the integers of \([l(B),b(B)]\). Indeed, conditional on the two endpoint coordinates, every feasible positive composition of the fixed total of the \(s+1\) geometric gaps has identical probability. Further conditioning on the coordinates outside \(C\) and all differences inside leaves precisely one configuration per integer offset in (2). This remains true for an interlaced component with several runs of consecutive ranks.

For correctness fix the caller's independent tape. Before the update the transcript depends on the latent path only through the previous edge values. Given the outside coordinates and the internal differences just retained, all those values are fixed. Drawing the conditional offset therefore preserves the physical law given that transcript. Now the new edge has output \(Y'_v-Y'_u\), as required. Induction gives the joint law of every visible reply. In particular, although hidden coordinates are refreshed, at any fixed step the joint law of the current physical path and its visible history is that of the untouched path with that adaptive history. After stopping take identity updates if needed. For implementation, (2) accesses only component vertices and their immediate rank neighbors. A sparse replacement table over the initial lazy path suffices, and discarded offsets are never used as physical constraints. The initial path itself receives only polynomially many adaptive address calls through the declared cap. [Arbitrary-order centered path sampler](arbitrary-order-queries-of-one-centered-native-waiting-path.md)

## Exact sampling of the offset

Write \(N=b(B)-l(B)+1\ge1\). Both endpoints in (2) are Lipschitz with constant \(D=1+2(Q+1)h\). At dyadic cutoffs \(A\le n\), ordinary trial division gives the partial totient \(x_A\ge B\) and \(x_A-B\le\delta_A=\lceil nL/A\rceil\) at bit cost \(O(A\operatorname{poly}(L))\). The integer interval
\[
                 [\,l(x_A)-D\delta_A,\ b(x_A)+D\delta_A\,]
\]
contains the true interval. Its number of sites \(N_+\) exceeds \(N\) by at most \(4D\delta_A\). At the first cutoff with \(N_+\ge8D\delta_A\), freeze the proposal interval. If factoring completes first, sample directly with known \(B\). The preliminary search ends by a cutoff of order \(1+DnL/N\), or upon complete factorization. Propose one uniform integer from the frozen interval. Membership in the true interval has probability \(N/N_+\ge1/2\).

For membership use finer partial-totient enclosures, holding the candidate fixed and including both true endpoints. An unresolved comparison at cutoff \(A'\) puts the candidate within \(2D\delta_{A'}\) of one of the two true endpoints. Its probability per proposal is \(O(\min(1,DnL/(A'N)))\), including integer rounding at \(A'\le n\). Each dyadic search cost is paid by its reach probability. If \(B\) becomes known during a membership test, finish that held test before using a fresh direct sample following rejection. This returns exactly the true uniform integer even for \(N=1\). Summing over \(O(L)\) cutoffs and the mean of at most two proposals bounds the conditional search work by
\[
                      (1+Dn/N)\operatorname{poly}(L).                     \tag{3}
\]
Outside the searches one evaluates \(O(Q+1)\) affine endpoints with integer arithmetic and draws uniform integers by binary rejection. This costs a polynomial in \(Q+1,L\) and the bit lengths of the physical totals and written gauges. There is no search indexed by the numerical offset \(z\).

## Paying for ranks chosen from earlier answers

At the physical path immediately preceding the update write \(F_i=G'_i-1\). Moving its old component as a whole down by an integer reduces the incoming crossing gaps by that integer, and moving it up reduces the outgoing crossing gaps. The change of gauge translates the offset's origin without changing its feasible length. Thus
\[
 N=1+\min_{\ i\in C,\,i-1\notin C} F_i
       +\min_{\ i\in C,\,i+1\notin C} F_{i+1}.                            \tag{4}
\]
In particular \(1/N\) is bounded by the sum of \(1/G'_i\) over gaps incident to vertices used in all requests so far: the minimum incoming gap is one of those gaps. Postselection of a narrow interval in (2) prevents treating such a gap as an unconditioned geometric draw.

For an expectation bound condition on the layer history. Use the untouched-path representation established above at each step. Pad the independent survivor and extra gaps with further independent ones to a multiple of \(a=\lceil C_0 L\rceil\). Partition them into consecutive blocks of length \(a\), and expose all their **raw totals for the proof only**. A block total \(W<aB/2\) requires at least \(a\) successes by time \(\lfloor aB/2\rfloor\), when the expected success count is at most \(a/2\). The binomial Chernoff bound gives probability \(e^{-c a}\). There are at most \(n+1\) blocks, so with a sufficiently large fixed \(C_0\) all totals are at least \(aB/2\) except with probability at most \(n^{-3}\).

Given these totals, distinct interiors are independent uniform positive compositions of their respective totals. In a good block the largest atom of any single gap is \((a-1)/(W-1)\le C/B\), by counting compositions with the first part fixed. Consequently
\[
             \mathbb E[1/G'_i\mid W]\le (C/B)\sum_{j=1}^B1/j+1/B
                         =O((1+L)/B).                                    \tag{5}
\]
Simulate the visible query rule on this ideal path for the expectation calculation. On encountering a new rank open the block or two blocks containing its adjacent gaps, ignoring nonexistent gaps at endpoints. Every queried cumulative value on the ideal path is computable from the known totals and opened interiors, as are the earlier answers (1). Therefore each newly selected block is chosen before seeing its interior; conditional on the skeleton and earlier openings it still has its original uniform composition. The sum of \(1/G'_i\) over *all* newly opened gaps has conditional expectation at most \(O(a(1+L)/B)\) per block on the good skeleton. Through \(Q\) requests there are \(O(Q+1)\) openings. On a bad skeleton use \(1/N\le1\). For a reached merge at any fixed step, extending its charge by zero if it does not occur, this proves
\[
       \mathbb E[{\bf1}_{\rm merge}\,n/N\mid\text{layer history}]
        \ \le\ O((Q+1)a(1+L)n/B)+n^{-2}
        \ =\ (Q+1)\operatorname{poly}(L).
\]
The delayed openings do not take place in the actual sampler. Using this bound separately at each step in (3) gives a factor linear in \(1+h\) and polynomial in \(Q+1,L\), uniformly in the layer history on the branch considered. This argument also works with an independently prescribed rank dictionary.

For the remaining word lengths, at each step the entire current physical raw total has conditional mean \((s+1)B\le(n+1)n\) given the layer history, by the path invariance argument. Its binary length has all fixed moments bounded by polynomials in \(L\). Each cutoff enlargement changes an endpoint by at most \(O(DnL)\); gauge contributions are at most \(O((Q+1)hn)\). Arithmetic with the reported levels and their sparse prefix sums obeys the maximum-wait tail \(\Pr(\max_i G_i>w)\le n e^{-w/n}\), with \(h\le n\). These bounds, the initial centered-path calls and the separate trial-division invoice give the claimed expected work after averaging over the layers. The component update and the deferred block estimate arose in discussion with the minimum-layer and centered-path reviewers.
