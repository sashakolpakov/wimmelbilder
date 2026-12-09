# Exact window observations of one Menon hitting time

Let \(n=pq\) for unknown distinct odd primes \(p<q\). Select one uniform divisor \(m\mid n\) and retain it. A word on its Menon grid is \((n/m)u\), where \(u\bmod m\) is uniform subject to \(\gcd((n/m)u-1,n)=1\). Let \(T_k\) be the position, starting at one, of the \(k\)-th zero in a sequence of independent words from this grid. For a supplied binary \(k\ge2\), an integer window \([a,b]\) returns \(T_k\) if it is in the window and a single symbol \(\bot\) otherwise. The expected cost of this exact observation is
\[
  \operatorname{poly}(\log(2n),\log(2+k+|a|+|b|))\,
          \left(1+\frac{w}{k-1}\right),\qquad
  w=\max(0,b-\max(a,k)+1).
\]
In particular a window of width at most \(k\) has polynomial expected bit cost at every location. Several windows may be queried adaptively on the same hidden time and grid, even in reverse time order or with overlaps. For at most \(d\) windows, the expected number of candidate grid sizes tested is at most \(d+W/(k-1)\), where \(W\) bounds the sum of the effective widths along the all-miss sequence. All other work is polynomial in \(d\) and the maximum written lengths. The common outside symbol matters for this adaptive bound. [Menon grids and central count windows](central-zero-count-windows-on-a-semiprime-menon-grid.md)

## A short list of candidate grid sizes

Choose the role \(1,p,q,n\) by two fair bits, identifying the two middle roles by their order. Their grid sizes \(B\) are \(1,p-1,q-1,\varphi(n)\), respectively. A zero has probability \(1/B\). At the first role \(T_k=k\) deterministically. For all other roles test the independent uniform points \(Z_1,Z_2,\ldots\) of \([0,1)\) against the common threshold \(1/B\). Only their implicitly generated counts and ranks will be needed.

Put \(a'=\max(a,k)\), and return \(\bot\) immediately if \(b<a'\). Write \(U\) for the \(k\)-th smallest point in the first \(b\) positions and \(V\) for the \(k\)-th smallest in the first \(a'-1\) positions. Use \(V=1\) when \(a'=k\). Then \(U\le V\), with equality possible even though individual point values have no ties. A hit means that the first prefix through \(a'-1\) has fewer than \(k\) successes and the prefix through \(b\) has at least \(k\). Thus on these roles it occurs exactly when \(U\le1/B<V\). Define \(K(z)=\min(n,\lfloor 1/z\rfloor)\), extending it at zero by \(K(0)=n\). The entire candidate interval of integer sizes is
\[
                         K(V)<B\le K(U).
\]
This is empty when the two ranks coincide or both reciprocals exceed the cap. At \(V=1\) the excluded size one has already been handled.

For the \(k\)-th order statistic from \(h\ge k\) points, the beta density gives \(\mathbb E(1/U_{(k)})=h/(k-1)\). The sentinel at \(a'=k\) satisfies the same prefix formula, since \((a'-1)/(k-1)=1\). Capping contracts the difference of the floors. Therefore
\[
  \mathbb E[K(U)-K(V)]
  \le 1+\mathbb E(1/U-1/V)
  = 1+\frac{b-a'+1}{k-1}.
\]
No independence between the ranks is used.

Test each candidate size \(B\) directly. For a singleton role test whether \(B+1\) is a proper divisor of \(n\). If it is, compare it to its complementary divisor to check its designated role. For the \(m=n\) role test whether \(S=n+1-B\) is the sum of the two prime divisors: require \(S^2-4n\) to be a nonnegative square and verify that the two integer roots of \(X^2-SX+n\) are proper divisors with product \(n\). These tests take polynomial bit work per candidate. If the role has no match, report \(\bot\). A match supplies the true threshold needed to recover the actual hitting time on the retained point configuration.

## Retaining the points at out-of-order windows

Keep a common dyadic partition of the value interval \([0,1)\). In the chronological index set split rows at every requested prefix end \(a'-1,b\). Store the number of points in each value leaf for each row. Initially a single value leaf contains the whole population of a row. When extending the largest horizon, add a fresh row and distribute its points down the existing dyadic tree by binomial half-splits. When a new time boundary instead cuts an existing row, select its left part as a uniform subset of its slots. Given the existing leaf counts, the new left-row counts have the multivariate hypergeometric law. Generate them in leaf order by drawing from the remaining population with the remaining left-row size at each step, and subtract them from the parent counts to obtain the right row.

For a queried prefix, sum its rows' counts to descend to its rank leaf. If \(K\) is constant there, the reciprocal floor is determined. Otherwise bisect that value leaf for every row, using independent binomial half-splits of the leaf populations. Continue for the two ranks, retaining all resulting cells and all row counts. Checking both endpoints of a closed value cell suffices for stopping. The rank equals a cutoff with probability zero. For a fixed prefix through \(h\) the rank density is bounded by \(h\), since it is \(h\) times a binomial point mass. Failure to determine \(K\) at dyadic depth \(l\) puts the rank within \(2^{-l}\) of one of at most \(n+1\) boundaries. This event has probability \(O(h(n+1)2^{-l})\). The binomial and hypergeometric draws on these binary-sized populations have polynomial expected bit cost. [Binary-sized binomial draws](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count) · [Hypergeometric time splits](factored-menon-grids-conditioned-on-a-binary-zero-quota.md#bounding-the-proposal-sum-by-grid-counts)

Conditional on the table, assignments of the stored leaf labels to the slots of each row are uniformly permuted, and values within their respective leaves are uniform. The splitting operations preserve those conditional laws. In particular the successive rank cuts, divisor tests and choices to stop use only exposed information. On a match, sum the counts below \(1/B\) in each row, splitting the one straddling leaf, if any, by binomials with its exact fractional length below threshold. Locate the row containing the \(k\)-th success by its cumulative success counts. Positions of the successes within that row are a uniform subset at the given count. Repeated hypergeometric bisection locates \(T_k\) using a logarithmic number of splits. Store this integer, so all future responses are direct membership tests.

Finally fix the caller's independent random tape. Until the first hit the requested windows follow one deterministic all-miss sequence. The cost of inspecting candidate sizes up to that hit is bounded by the sum of the candidate counts on this sequence evaluated on the same infinite configuration, whether or not a particular window was reached. This proves the stated search invoice without a conditional density assumption at a late query. If \(H\) bounds the queried horizons on that sequence, a union bound over its at most \(2d\) ranks gives a maximum-depth tail \(O(dH(n+1)2^{-l})\). The table has \(O(d)\) rows and at most one plus the sum of the rank path lengths in value leaves. Its construction, rank traversal and refinement thus have polynomial expected cost in \(d,\log(2H),\log(2n)\) and the other written lengths. Equivalently one can expose all these count refinements along the deterministic miss sequence to bound the work before discovery. After discovery only the stated time bisection and direct comparisons remain.

This source reports the exact time within a written window. The [fixed raw digit receiver](a-fixed-binary-digit-of-a-central-menon-hitting-time.md) asks for a digit across a potentially long union of separated windows. The search bound here charges the tested widths. The reciprocal-rank interval and shared-trajectory extension were developed in discussion.
