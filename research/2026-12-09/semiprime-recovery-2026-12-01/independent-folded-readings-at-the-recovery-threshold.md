# Short fractions of two independent folded readings

Let \(N=pq\) with distinct primes \(p,q=3\bmod 4\) in \([Y,\sqrt2Y]\). For a fresh uniform unit \(u\bmod N\), the public reading is \(D(u)=V_N(2+u^2)-1\bmod N\). The [one-reading law](independent-linear-folded-measurements.md) shows that its generic local subprobability at \(p\) has largest atom \(M\ll p^{-1/2}\). Here generic means \(V_q(2+u_p^2)\notin\{0,1,-1\}\). The omitted probability is at most \(e_p=\sum_{\sigma,\tau=\pm1}\gcd(p+\sigma,q+\tau)/(p-1)\), with balanced-pair mean \(O(\log^3 Y/Y)\).

## Four readings count multiplicative coincidences

In a finite multiplicative group let \(X,Y'\) be independently sampled from subprobabilities with atom bounds \(M\). Fix a subset \(S\) and write \(\delta\) for the mass of \(X/Y'\in S\). Define \(E(S)\) as the number of ordered quadruples of elements of \(S\) satisfying \(r_{11}r_{22}=r_{12}r_{21}\) in the abelian group. Then
\[
                         \delta^4\le M^3 E(S).
\]
Indeed, use two independent numerator samples and two independent denominator samples. Two applications of Cauchy–Schwarz show that the mass of all four ratios lying in \(S\) is at least \(\delta^4\). Explicitly, square the edge mass first over the denominator, introduce two numerator samples, and square their common-neighbor mass over those samples. The normalizing masses discarded in the two inequalities are at most one. For any compatible quadruple of ratio labels, fixing the first numerator fixes the other three vertices. Integrating its subprobability and bounding the other atoms by \(M\) gives the upper bound. The two laws may differ.

## The whole product-height range

Take \(S=\{a/b\bmod p:1\le |a|b\le T,\ b\ge1\}\) for \(1\le T<p\). Fix one admissible representative per residue. In any multiplicative-energy quadruple the positive integers
\[
                   A=|a_1a_2|b_3b_4,\qquad B=|a_3a_4|b_1b_2
\]
satisfy \(A\equiv\pm B\bmod p\) and \(AB\le T^4\). After possibly exchanging them, \(B\le T^2\). For each \(B\) the number of possible \(A\ge B\) is \(O(1+T^4/(pB))\) by counting two residue classes. For each pair the number of signed representations is at most \(16\tau_4(A)\tau_4(B)\), where \(\tau_4\) counts ordered positive four-factor decompositions. All eight positive factors occupy disjoint positions. The exchange adds at most a factor of two. The ordinary divisor bound \(\tau_4(n)=n^{o(1)}\) therefore yields, uniformly in this range,
\[
             E(S)\le p^{o(1)}(T^2+T^4/p),\qquad
             \delta\le p^{-3/8+o(1)}(T^{1/2}+T p^{-1/4}).
\]
In particular for \(T=O(\sqrt p)\) this gives \(\delta\le p^{-1/8+o(1)}\). It also gives a power saving for \(T\le p^{5/8-\epsilon}\) with any fixed \(\epsilon>0\).

For the actual readings, discard an exceptional numerator or denominator at probability cost at most \(2e_p\). A zero target is already among the discarded numerator values. Restricting to a unit denominator and to a fraction that separates \(p\) and \(q\) only decreases the unnormalized success mass. Sum over the two primes, and include direct proper gcds from the raw unit draws or the discarded levels. Since \(N^{1/4}=O(\sqrt p)\) for either prime on this dyad, the balanced average for the event just counted is \(Y^{-1/8+o(1)}=N^{-1/16+o(1)}\) as an upper bound. The same bound in exponent holds by union over all pairs among \(\exp(O(Q_N))\) fresh readings, even when a pair is chosen after inspection. Here \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The count covers unequal as well as equal numerator and denominator heights at the [one-prime recovery threshold](folded-resultants-and-short-local-ratios.md). Incidental factors from unrelated computations and seed-dependent changes of the sampling law remain outside this estimate.

## Two overlapping binary masks at equal height

Fix two linearly independent sign rows acting on independent readings. Two columns have an invertible \(2\)-by-\(2\) minor at either odd prime. Condition on every other seed. By translating the two pivot variables uniquely over the local field, absorb the contributions from the conditioned columns. The two pivot laws remain independent. Discard their exceptional masses and their translated zeros, at total cost \(2e_p+2M\) or less. Inverting the minor sends a projective direction \([a:b]\) to a pair with coordinates of the form \(\pm a\pm b\). A pole or zero requires one of the translated zeros already charged. Thus \(|a|,b\le H\) implies that the ratio of the translated pivots has a representation of product height at most \(4H^2\). The same four-reading bound at \(H=O(p^{1/4})\) applies. A zero masked denominator with nonzero numerator is a single projective direction and its mass obeys the same bound; simultaneous zeros force both translated pivots to vanish. Proportional rows give a fixed global ratio whenever the denominator is a unit. These assertions also apply to entries in \(\{0,\pm1\}\) when an invertible pivot minor exists and its entries have size at most one.

The argument permits postselection over a prespecified library of \(\exp(O(Q_N))\) mask pairs by union. It does not preserve product height for arbitrarily unbalanced fractions of overlapping rows: the inverse minor may send a numerator of size \(T\) and denominator one to two coordinates of size comparable to \(T\).

## Overlapping masks at every aspect ratio on the balanced average

For a finite set \(S\subset\mathbb Q^\times\) of reduced height at most \(H\), one has
\[
                        E_{\mathbb Q}(S)\le H^{o(1)}|S|^2 .
\]
This rational multiplicative-energy estimate is established in the literature. The following elementary coloring argument suffices for this application. [Shteinikov, *On the product sets of rational numbers*](https://doi.org/10.1134/S0371968517010198)

First take positive elements. Independently color each prime up to \(H\) red or blue with equal probability. A reduced fraction \(a/b\) survives if its numerator primes are red and its denominator primes blue. Its survival probability is \(2^{-\omega(ab)}\), since the two prime supports are disjoint. The reciprocal weight is bounded by \(H^{o(1)}\), uniformly, by the divisor bound. Independently introduce a uniform unit-circle variable per prime, extending the assignment multiplicatively to a character \(\chi\) of positive rationals of the indicated prime support. The expectation over colors of the weighted character sum over surviving fractions is exactly \(\sum_{x\in S}\chi(x)\). Jensen's inequality for the fourth power, followed by integration over the phases, bounds \(E_{\mathbb Q}(S)\) by the average weighted energy of the surviving fractions. For one coloring, every product of two surviving fractions has no cross-cancellation. For each of at most \(|S|^2\) ordered pairs of factors giving \(A/B\) in lowest terms, the number of alternative ordered pairs is at most \(\tau(A)\tau(B)=H^{o(1)}\). Including the four weights proves the estimate. Replacing signs by absolute values costs at most 16 in the energy.

Now let \(\mathcal P_Y\) be the Blum primes in \([Y,\sqrt2Y]\). For a set \(S\) fixed on this dyad, of height \(H=Y^{O(1)}\), discard any fractions that have numerator or denominator zero modulo the selected prime. For each quadruple with an unequal pair of rational products, reduction can equate them only at a prime dividing a nonzero integer of absolute value at most \(2H^4\). Only \(O(1)\) such primes lie on the dyad. Counting quadruples before merging equal residues gives
\[
 \frac1{|\mathcal P_Y|}\sum_{p\in\mathcal P_Y}E_{\mathbb F_p}(S\bmod p)
 \ll H^{o(1)}|S|^2+|S|^4\,\frac{\log Y}{Y}.
\]
For each possible inverse pivot minor of two sign or ternary masks, use the set of all its finite, nonzero images of directions \([a:b]\) with \(1\le |a|b\le C\sqrt Y\). Include the directions \([0:1]\) and \([1:0]\) whenever their images are finite and nonzero. This set is fixed on the dyad even when the masks were chosen as a function of the public input alone: there are only finitely many possible minors. Its size is \(O(\sqrt Y\log Y)\), since \(b\le C\sqrt Y/|a|\). Every representative has height \(O(\sqrt Y)\). The modular energy thus averages at most \(Y^{1+o(1)}\), including every numerator/denominator aspect ratio.

The conditional pivot translation depends on \(p,q\) and the remaining readings, but the inverse minor and the enlarged rational target set determine the energy bound independently of that translation. For the generic incidence, average the fourth-power inequality over prime pairs, then take the fourth root. This gives \(Y^{-1/8+o(1)}\). Add exceptions at either pivot and translated zeros at cost \(O(e_p+M)\) per prime. The marginal law of each prime in a uniform ordered pair of distinct primes from the dyad is uniform. The other prime obeys the same estimates.

Consequently, even for overlapping rows, the balanced average is at most \(N^{-1/16+o(1)}\) for a separating local fraction anywhere in the recoverable product-height range or a listed direct proper gcd. This includes the denominator gcd, since its vanishing is one projective direction or simultaneous pivot zeros. For rows chosen before seeing the readings, a union over an input-specific menu of \(Y^{o(1)}\) rows costs \(Y^{o(1)}\); the bound for every conditional row pair is dominated by the same finite set of dyad-fixed energies. Subsequent selection within that menu is allowed. A proportional pair only gives its fixed ratio, with a possible row-denominator factor charged by conditioning on one nonzero pivot. A zero row can be dropped. These estimates concern the independent-reading source and tests specified here. A new way of physically acquiring a correlated measurement has its own law.
