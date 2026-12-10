# Mixed exact and modular interval sums after minimum layers

Fix an odd \(n\ge3\), put \(B=\varphi(n)\) and \(L=\lceil\log_2(2n)\rceil\), and let \(G_1,\ldots,G_n\) be independent positive geometric waits of rate \(1/B\). Report successive raw minimum levels and all indices attaining each level, stopping according to the layer history. Let \(h\) be the number of reported sites, \(s=n-h\), and \(g\) the last reported level, zero initially. The surviving waits in their original order have the conditional law \(g+G'_i\), with fresh independent positive geometric \(G'_i\) of the same rate. [Minimum layers and the surviving path](minimum-layers-and-the-surviving-centered-waiting-path.md)

Supply a positive binary integer \(M\) and the correct residue \(b=[B]_M\). After the layers, a caller may interleave two types of interval requests on the same path. An exact request returns \(\sum_{a<i\le c}(G_i-B)\). A modular request returns that integer modulo any positive divisor of \(M\) chosen at the time of the request. Both cuts, the request type and the divisor may depend on all earlier answers and independent caller randomness.

**There is an exact joint sampler whenever the graph of exact requests is compatible.** The rank of a cut is the number of survivors through it. An exact interval defines a directed edge between its two cut ranks with label \(d\) equal to the number of reported sites inside. Compatibility requires signed label sum zero on each cycle, including loops and parallel edges. Modular requests can use any edges and may close cycles with arbitrary label sums. Through a declared cap of \(Q\) total requests the expected bit work, including the layer data and outputs, is
\[
                   (1+\mathbb E h)\operatorname{poly}(Q+1,L,\log(2M)).
\]
An incompatible cycle of exact answers would give \(B\) by integer division. The unmodulated adaptive sampler and the fixed-menu graph criterion are given in the preceding papers. [Adaptive interval observations](compatible-interval-observations-after-revealing-the-minimum-layers.md) · [Fixed interval menus and cycle recovery](interval-sums-after-minimum-layers-and-cycle-recovery.md)

## Preserving modular replies at a component merge

Use the preceding adaptive sampler's hidden centered prefix field \(X_v=\sum_{i\le v}(G'_i-B)\) for ranks \(0,\ldots,s+1\), with \(X_0=0\) and an independent extra geometric gap at the last rank. Neither endpoint changes under its hidden path updates. Subtract the known raw sum of the reported sites in the interval and \(g(v-u)\) from a request at ranks \(u,v\); the remaining integer is \(X_v-X_u-dB\). The algorithm stores exact-component potentials \(q_i\), initially zero, and numerical coordinates \(Y_i=X_i-q_i B\) on a sparse replacement table over one lazily evaluable initial path. A modular request of modulus \(m\mid M\) reads two coordinates and returns the known offset plus
\[
                  Y_v-Y_u+(q_v-q_u-d)b \pmod m.                         \tag{1}
\]
Only exact edges enter the graph.

Inside an exact component the potential differences already realize its compatible edge labels, so an exact request reduces to \(Y_v-Y_u\) after the known offset. When an exact edge joins components, leave the component containing 0 stationary if present, and otherwise use a public graph-based rule. Translate the potentials on the other component \(C\) by a common integer so the new edge relation \(q'_v-q'_u=d\) holds. Outside \(C\) keep all coordinates and potentials. Fix \(i_0\in C\), preserve the differences \(e_i=Y_i-Y_{i_0}\) inside \(C\), and set \(Y'_i=e_i+z\). The positive-gap inequalities say that \(z\) ranges over an integer interval \([\ell(B),u(B)]\). Its lower endpoint is the maximum of affine integer bounds, one for each adjacent incoming rank boundary. Its upper endpoint is the minimum of affine integer bounds from outgoing boundaries. Both boundary sets are nonempty because \(0,s+1\notin C\). Each slope has absolute value at most \(D=1+2(Q+1)h\), from the potential bound along a spanning forest. [Explicit bounds for the offset](compatible-interval-observations-after-revealing-the-minimum-layers.md#keeping-the-previous-interval-answers-fixed)

Impose one additional congruence on \(z\):
\[
           z\equiv r=Y_{i_0}-(q'_{i_0}-q_{i_0})b\pmod M.                \tag{2}
\]
It preserves each physical \(X_i\bmod M\) inside \(C\), since the potential shift is common there. Thus the entire physical prefix field modulo \(M\) remains fixed even when its values have never been requested. No array of these residues is initialized or reported.

Sample \(z\) uniformly among the members of \([\ell(B),u(B)]\) in this residue class. This set contains the old physical configuration expressed in the new coordinates, so it is nonempty. Conditional on the fixed raw endpoint at the extra rank, all positive compositions of the raw total have the same geometric probability. With the outside coordinates, the internal differences and the full modular field held fixed, these compositions are in bijection with the admissible values of \(z\) in (2). Every earlier exact answer is constant on that set, as is every modular answer by (1). The refresh therefore preserves the conditional physical law given all visible history. The new exact answer uses the refreshed coordinates. Induction with the caller's tape fixed gives the joint law on one original path. An updated rank keeps its replacement coordinate even if its potential later returns to zero.

## Searching in the residue class

Let \(N=u(B)-\ell(B)+1\) and let \(N_M\) be the number of admissible offsets after (2). Any \(N\) consecutive integers contain at least \(\lfloor N/M\rfloor\) representatives of each residue class. Together with nonemptiness this gives
\[
                       N_M\ge1,\qquad M N_M\ge N/2.                      \tag{3}
\]
Take \(0\le r<M\) in (2). Write \(B=b+Mt\) and \(z=r+Mk\). A lower constraint \(z\ge A+jB\) on an offset becomes
\[
                 k\ge jt+\left\lceil(A+jb-r)/M\right\rceil.
\]
For an upper constraint replace the ceiling by a floor and reverse the inequality. The rounded terms are fixed integers. Denote the resulting lower maximum and upper minimum by \(l_*(t),u_*(t)\). Each is \(D\)-Lipschitz as a function of the integer \(t\).

At a dyadic cutoff \(X\le n\), trial division gives \(x_X=n\prod_{p\mid n,\ p\le X}(1-1/p)\) and \(0\le x_X-B\le nL/X\), at cost \(O(X\operatorname{poly}(L))\). Intersect \([x_X-\lfloor nL/X\rfloor,x_X]\) with the integers congruent to \(b\bmod M\). On the \(t\) scale they form a nonempty integer interval \([t_-,t_+]\) with
\[
                   \Delta_X=t_+-t_-\le nL/(MX).                         \tag{4}
\]
If \(\Delta_X=0\), \(B\) is known exactly. At \(X=n\) the full totient is available in any case. Otherwise use the proposal interval
\[
           [\,l_*(t_+)-D\Delta_X,\ u_*(t_+)+D\Delta_X\,].
\]
It contains all \(N_M\) true integer sites and has at most \(4D\Delta_X\) extra sites. Start proposing at the first cutoff where the outer count is at least \(8D\Delta_X\), or draw directly if the parameter has already been determined. This search ends by a cutoff of order \(1+DnL/(M N_M)\), or earlier at the complete cutoff. Freeze the outer interval and propose a uniform integer \(k\); its true membership probability is at least \(1/2\).

Use finer enclosures to decide membership, holding this candidate throughout and including both endpoints. At cutoff \(Y\) with \(\Delta_Y>0\), indecision places it within \(2D\Delta_Y\) of one of the two true integer endpoints. Its probability per proposal is \(O(\min(1,DnL/(MYN_M)))\): the two rounding allowances are absorbed by the integer inequality \(\Delta_Y\ge1\). If \(B\) becomes known during a test, finish that test before using a fresh direct draw after rejection. On acceptance return \(r+Mk\). This gives the correct uniform site, including the singleton case. The dyadic reach probabilities pay each trial search; there are \(O(L)\) cutoffs and the expected number of proposals is at most two. The conditional search cost is bounded by
\[
        \left(1+\frac{Dn}{M N_M}\right)\operatorname{poly}(L)
              \le \left(1+\frac{2Dn}{N}\right)\operatorname{poly}(L).
\]
All other arithmetic uses integer comparisons, division and uniform integer sampling on binary inputs. The residue-class change of variables adds \(O(\log(2M))\) guard bits to the size bounds of the unmodulated construction.

For completeness the adaptive estimate here still uses the **unrestricted** length \(N\). At the current physical state it equals the smallest incoming gap plus the smallest outgoing gap minus one, where the two minima range over distinct boundary sets. Thus \(1/N\) is bounded by the sum of reciprocal gaps at the ranks visited so far, including the current request. At each step the conditional-law argument identifies the current physical state and its visible transcript in law with one untouched path and that path's adaptive history. This statement averages over the unreported modular field. For the cost proof expose coarse totals of \(O(L)\)-length gap blocks, then open interiors only when first needed by a requested endpoint or its neighbor. Modular replies on the ideal path are computable from those same openings as exact replies. Except with probability \(n^{-3}\) the totals of all blocks are at least half their means. In a good, newly opened block each coordinate has conditional maximum atom \(O(1/B)\) under uniform composition, giving expected reciprocal \(O((1+L)/B)\). At most \(O(Q+1)\) blocks are visited; on the exceptional event use \(1/N\le1\). Consequently the expected charge \({\bf1}_{\rm merge}n/N\) at each step, conditional on the layer history, is \((Q+1)\operatorname{poly}(L)\), since \(n/B\le L+1\). This is the deferred-opening estimate with the mixed transcript. Word lengths, the one initial path, and the direct factoring branch when \(h\ge\lfloor\sqrt n\rfloor\) have the same bounds as before. [Deferred openings and adaptive cost](compatible-interval-observations-after-revealing-the-minimum-layers.md#paying-for-ranks-chosen-from-earlier-answers)

**Modulus four needs no supplied residue on odd inputs.** Test the integer roots for exponents up to \(L\) and check candidate prime bases in polynomial bit work. For a prime power \(n=p^a\) this gives \(B=p^{a-1}(p-1)\). Every other odd \(n\ge3\) has at least two distinct odd prime divisors, and their two even factors \(p-1\) in \(\varphi(n)\) give \(b=0\bmod4\). Thus arbitrary modulo-two and modulo-four interval replies can be interleaved unconditionally with the compatible integer replies on the original modulus.
