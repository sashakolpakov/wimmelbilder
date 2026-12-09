# Prime-pair reach with a fixed menu of dyadic slopes

Let \(R=2^n\), and count unordered pairs of distinct odd primes \(p,q\in[R,2R)\), with \(N=pq\). Put \(L=\operatorname{bitlen}(N)\), \(M=2^{L-1}=2^m\), \(h=R\) and \(v=N\bmod h\). Since \(R^2\le N<4R^2\), one has \(m\in\{2n,2n+1\}\) and \(h\mid 2^{\lceil m/2\rceil}\). Consider proper ordered words \(2\le x<y<N,\ xy\ge N,\ xy\equiv N\bmod M\).

For each key \((v,L)\), allow at most \(J\) initial first-coordinate classes modulo \(h\) and a menu of \(k\ge1\) odd slope residues \(b_i\bmod h\). Both lists may be arbitrary functions of the key. A proposal starts at any previously admitted word, chooses an odd \(\beta\bmod M\) reducing to a menu entry, and inspects or resamples the entire fiber with the current value of \(x+\beta y\bmod M\). The choice of word, entry, high slope bits and successor may depend on the full history and \(N\). Restarts may use previously admitted classes or any of the charged initial classes. A database of physical starts is allowed provided its first-coordinate classes obey this restriction.

Define a hit to be the exposure of the residue of a balanced factor in either coordinate, including a true pair anywhere in a proposed fiber. In at most \(T\) proposals the fraction of prime pairs with a hit is
\[
             O\!\left(\min\!\left\{1,\,
                   \frac{J(2T+1)^{k-1}\log^2 R}{R}\right\}\right).       \tag{1}
\]
The bound includes testing every balanced representative of every exposed class by exact division. With randomized lists it bounds average success if the conditional law of the lists depends on \(N\) only through the key. The model counts geometric hits. Inferences from masses or a gcd exposing a divisor at a different physical multiple require separate analysis.

## The orbit modulo \(h\)

On the current fiber any first coordinate \(z\) obeys \(z+\beta N/z\equiv x+\beta N/x\bmod M\), since all addresses are units. Multiplication gives
\[
                  (z-x)(z-\beta N/x)\equiv0\bmod 2^m.
\]
At least one factor is divisible by \(2^{\lceil m/2\rceil}\). Thus each admitted point either keeps the first residue or applies the reflection \(x\mapsto vb_i/x\bmod h\). This argument includes singular fibers and requires no distribution on the chosen slopes. The earlier heat bath uses the same identity to price fresh conditionally uniform slopes. [Affine-feature fiber and its two residue classes](semiprime-recovery-2026-12-01/affine-feature-heat-bath-on-a-dyadic-product-guard.md)

From one initial class \(x_0\), set \(c=vb_1\) and \(g_i=b_i/b_1\bmod h\) for \(2\le i\le k\). Every first residue attainable within \(T\) proposals has the form
\[
       u\prod_{i=2}^k g_i^{e_i},\qquad
       u\in\{x_0,c/x_0\},\qquad \sum_{i=2}^k |e_i|\le T .
\]
Indeed a reflection toggles \(u\), negates all the exponents, and adds one in the selected coordinate if its index exceeds one. Keeping the current class does nothing. Predecessors in any branching exploration have path length at most the total number of proposals. Thus one initial class contributes at most \(2(2T+1)^{k-1}\) first residues. Inspecting the other coordinate also screens \(v/x\bmod h\). If swapping is allowed for free before a new proposal, include the corresponding reflection in the menu and label it \(b_1=1\). A free swap then only negates the exponent vector, preserving its bound.

For a fixed key and a possible first residue \(r\), there is exactly one integer in \([R,2R)\) congruent to \(r\bmod h\), and exactly one congruent to \(v/r\bmod h\). Any hit through either coordinate therefore identifies at most one unordered candidate pair, even if the physical representatives inspected are different. There are at most \(2R\) keys. Summing the orbit bound over keys and starts and dividing by \(\binom{|\mathcal P|}{2}\gg R^2/\log^2 R\), where \(\mathcal P\) is the set of band primes, proves (1). The same counting applies after fixing independent random lists for all keys and then averaging. [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

## Exhaustive test for a small orbit

Let \(G=\langle g_2,\ldots,g_k\rangle\) in the odd units modulo \(h\). Applying reflection one followed by reflection \(i\) multiplies by \(g_i\), and reversing them gives its inverse. Under unrestricted applications of the residue reflections the orbit is therefore exactly \(x_0G\cup(c/x_0)G\). Consequently \(|G|\) may replace \((2T+1)^{k-1}\) in (1) whenever it is smaller, using a uniform bound over keys. Given the actual menu, breadth-first enumeration from one under multiplication by the \(g_i\) and their inverses finds the subgroup and its size in \(O(k|G|\operatorname{poly}(\log R))\) bit work. For each initial class, screen the two cosets by checking their band representatives against \(N\), in a further \(O(J|G|\operatorname{poly}(\log R))\) bit operations. Every returned divisor is verified. If the screen finds no divisor, even unlimited proposals from those starts cannot produce a geometric hit. Physical restrictions can prevent realization of some residue paths.

With \(J(2T+1)^{k-1}=R^{o(1)}\), (1) gives a fraction at most \(R^{-1+o(1)}\). Large menus or many restarts can make the bound trivial. If slope residues or fresh starting classes are selected using information beyond the stated key, the count per key no longer bounds the union for that population.
