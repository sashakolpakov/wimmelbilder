# Localized prime collisions for listing divisors near the square root

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge2\) be an integer and \(1\le U\le V\le n\) integer endpoints with \(V/U\le3\). Put \(\eta=(V-U)/U\). One can deterministically list all divisors of \(n\) in \([U,V]\) in
\[
       O\!\left((1+V^{1/4}+n^{1/5}\eta^{3/5})
                     \operatorname{polylog}(2n)\right)                 \tag{1}
\]
bit operations, including a definitive empty list. A singleton takes one division. This localizes the tangent-lattice search of Harvey and Hittmeir. To list composite divisors, we remove small prime factors and run the localized search on arbitrary residual moduli. The modular collision test below explains how to preserve a genuine prime when an incidental collision occurs.

For the first off-diagonal term of the quadratic mean square this gives, on every odd nonsquare \(n\) and \(\sqrt n\le J<\sqrt{2n}\), the exact jump list through \(J\) in
\[
 O\!\left(\left[1+\min\{\sqrt\delta,\ n^{1/8}
                +n^{1/20}\delta^{3/10}\}\right]\operatorname{polylog}(2n)\right),
 \qquad \delta=J-\sqrt n.                                              \tag{2}
\]
For \(\delta=n^s,\ 1/4<s<1/2\), the exponent is \(1/20+3s/10\), strictly below both \(s/2\) and \(1/5\). The computation also answers the Boolean existence question on the same input.

## Searching a specified interval for primes dividing a residual

Given an integer \(R>1\), first clip the requested prime range to an integer interval \([l,u]\subseteq[2,R]\). Handle an empty interval, singleton or prime \(R\) directly by division and deterministic primality testing. For composite \(R\) and \(l<u\), write \(\theta=(u-l)/l\le2\). We give a procedure returning either a verified proper divisor of \(R\), possibly outside the range, or a certificate by exhaustive search that no prime divisor lies in it. Its deterministic bit cost is
\[
                  O((1+R^{1/5}\theta^{3/5})\operatorname{polylog}(2R)). \tag{3}
\]

For an integer \(m\ge1\), cover the range starting at \(\sigma=l\), with the next start \(\lceil(1+1/m)\sigma\rceil\). Each slice contains all integers from its start up to, but excluding, the next start. There are at most \(1+O(m\theta)\) slices, since each advance is at least \(l/m\). For each start one can compute a nonzero integer pair \((a,b)\) of polynomial bit length such that, for **every divisor** \(p\) of \(R\) in that slice, \(q=R/p\) satisfies
\[
       |a q+b p-(aR/\sigma+b\sigma)|\le4\sqrt R/m^{3/2}.              \tag{4}
\]
This is Proposition 3.3 of Harvey and Hittmeir with their congruence modulus set to one. The following derivation checks its use with composite \(q\). Reduce the two-dimensional integer lattice formed by
\[
          (Ra,\ m(\sigma^2 b-Ra)),\qquad a,b\in\mathbb Z .
\]
Its determinant is \(Rm\sigma^2\). Exact Gauss reduction gives a nonzero vector with norm at most \(2\sigma\sqrt{Rm}\). Hence \(|aR/\sigma|\le2\sqrt{Rm}\) and \(|b\sigma-aR/\sigma|\le2\sqrt{R/m}\). For \(t=p/\sigma-1\in[0,1/m)\), use \(q=(R/\sigma)(1-t+t^2/(1+t))\). The linear and quadratic errors each have magnitude at most \(2\sqrt R/m^{3/2}\), giving (4). Reduction and all resulting exponent arithmetic cost polynomially many bit operations in \(\log R\) for \(m=O(R)\). [Harvey and Hittmeir, Proposition 3.3 and Algorithm 4.3](https://arxiv.org/pdf/2105.11105#page=5)

Set \(\lambda=\lceil4\sqrt{R/m^3}\rceil\). Acquire a unit \(\beta\bmod R\) of order greater than \(2\lambda+1\), or a proper factor. The deterministic high-order theorem costs \(O(\sqrt{2\lambda+1}\operatorname{polylog}(2R))\) whenever \(2\lambda+1<R-1\). The choice of \(m\) below ensures this for all sufficiently large \(R\); bounded exceptions can be trial divided. Compute the baby residues \(\beta^i,\ 0\le i\le2\lambda\), and \(\gcd(\beta^i-1,R)\) for \(1\le i\le2\lambda\). Return any proper gcd. Otherwise the baby residues are distinct modulo **each** prime divisor of \(R\), because the global order excludes gcd \(R\). [Harvey and Hittmeir, deterministic high-order algorithm, Theorem 1.1](https://doi.org/10.1007/s40993-026-00824-0)

For each slice let \(k=\lfloor aR/\sigma+b\sigma\rfloor-\lambda\), and compute its giant residue \(v=\beta^{aR+b-k}\bmod R\). Signed exponents are legitimate since \(\beta\) is a unit. If a proper prime \(p\mid R\) is in the slice, \(i=a(R/p)+bp-k\) is an integer from zero through \(2\lambda\). Modulo \(p-1\), \(R=pq\equiv q\) and \(p\equiv1\), so Fermat's theorem gives \(v=\beta^i\bmod p\), including when \(p\mid q\).

Sort and match the giant and baby residues modulo \(R\). Each giant has at most one full match by the order condition. For every such match at \(i_0\), solve the integer equation
\[
               bX^2-(k+i_0)X+aR=0.                                    \tag{5}
\]
Check every integral root for a proper divisor. This includes linear, constant and zero-coefficient cases using \((a,b)\ne(0,0)\); (5) cannot be identically zero. A full match in a slice containing a genuine prime must give \(i_0=i\) by distinctness modulo \(p\), so (5) would include \(p\). Thus all giant residues with full matches can be discarded after this check.

Form \(F(T)=\prod_v(T-v)\bmod R\) over remaining giants and evaluate it at all babies. A proper \(\gcd(F(\beta^i),R)\) returns a factor. If the gcd is \(R\), scan the individual giants at this one baby. At least one difference has a prime factor in common with \(R\), and every difference is nonzero modulo \(R\), so a proper divisor is recovered. This proof also covers prime powers and moduli having several distinct prime bases. If every gcd is one, the required collision modulo a prime is impossible on every slice, proving emptiness. Monic product and remainder trees over \(\mathbb Z/R\mathbb Z\) evaluate all the products in \(O((1+m\theta+\lambda)\operatorname{polylog}(2R))\) bit work. The individual scan occurs only on a terminating factor branch. This is the collision extraction of Harvey and Hittmeir, with the final conclusion restricted to the proposed intervals. [Harvey and Hittmeir, Algorithms 4.1 and 4.3](https://arxiv.org/pdf/2105.11105#page=7)

Take \(m=\lceil(R/\theta^2)^{1/5}\rceil\); exact integer powers and comparisons suffice. Since \(1/R\le\theta\le2\), \(m=O(R)\). The two variable terms \(m\theta\) and \(\sqrt R/m^{3/2}\) are \(O(1+R^{1/5}\theta^{3/5})\). This proves (3). To list the range primes, recurse on **both** parts of any verified split, clipping the same range to each child, and take the union of the answers. Clipping can only decrease its relative width. The tree has \(O(\log R)\) nodes because each split increases the number of nonunit parts of the original integer by one. This polynomial overhead is included in (3). Verified incidental factors never count as range primes until the endpoint and primality checks succeed.

## From range primes to all divisors

Find and remove every prime power in \(n\) whose base is at most \(\lfloor\sqrt V\rfloor\). Write \(n=B R\), with \(B\) thereby factored and \(\gcd(B,R)=1\). This takes \(O((1+V^{1/4})\operatorname{polylog}(2n))\) bit work by bounded Pollard–Strassen search. One explicit implementation sets \(K=\lfloor\sqrt V\rfloor,\ M=\lceil\sqrt K\rceil\), builds \(\prod_{i=1}^M(T+i)\), and evaluates at multiples of \(M\) for the full blocks through \(K\). Treat the final short block directly. If any block product has a nonunit gcd with the current residual, scan that single block to locate the **first** nonunit integer in the earliest such block. It is a prime because any smaller prime dividing it would have occurred earlier. Strip its full power and repeat, at most \(\log_2 n\) times. If \(K<2\), the small part is one. Polynomial product and multipoint evaluation account for the square root of \(K\) work per pass. [Bounded small-prime search in Harvey, Proposition 2.5](https://arxiv.org/pdf/2010.05450)

A divisor of \(n\) at most \(V\) contains at most one prime factor of \(R\), counting multiplicity. For each \(g\mid B\), include \(g\) itself if eligible, then find every prime \(p\mid R\) in \([\lceil U/g\rceil,\lfloor V/g\rfloor]\) by (3) and include \(gp\). The coprimality and maximal small part give unique representations. When \(R=1\) only the first tests are required. The total work after stripping is bounded by
\[
 \tau(B)(1+R^{1/5}\eta^{3/5})\operatorname{polylog}(2n).
\]
For each fixed \(c>0\) there is an absolute constant depending on \(c\) with \(\tau(B)\le C_c B^c\), by the prime-power product for the divisor count. Using \(c=1/5\) absorbs the multiplicity on the second term. To absorb the first, a nonsingleton integer interval has \(\eta\ge1/V\), so \(V^{1/4}+n^{1/5}\eta^{3/5}\ge n^{1/17}\): if \(V<n^{4/17}\), the second term alone suffices. Use \(c=1/17\). This proves (1), including the work of enumerating the supplied-by-construction small part's divisors, union and sorting.

## Quadratic mean square and comparison

For odd nonsquare \(n\) in the stated range, the first-alias jumps correspond exactly to divisors in
\[
         [U,V]=[J-\lfloor\sqrt{J^2-n}\rfloor,\ \lfloor\sqrt n\rfloor].
\]
A divisor \(d\) contributes at \((d+n/d)/2\). For \(j\le J\) the exact mean is \(1+4j-8C_n(j)\), where \(C_n(j)\) counts the recorded jumps through \(j\). The interval has \(V/U<1+\sqrt2\) and relative width \(O(\sqrt{(J^2-n)/n})=O(n^{-1/4}\sqrt\delta)\). Apply (1) and take the cheaper of this and the prior near-square listing bound \(O((1+\sqrt\delta)\operatorname{polylog}(2n))\), giving (2). For an empty interval the answer is immediate. [First deviation and its divisor-window algorithm](https://github.com/sashakolpakov/wimmelbilder/blob/57af5633d7b52d0cca9587a434761b23ba68dbe5/research/2026-12-12-122247-126156Z-hourly-581e09adbf3a/first-deviation-of-a-quadratic-mean-square-and-factor-pairs.md)

When a factored divisor \(B\mid n\) is already supplied, write \(r=n/B\) and \(\rho=\sqrt{(J^2-n)/n}\). For each \(g\mid B\), pull back the smaller-operand interval by \(u=gx\), so \(x\mid r\). Split at \(\sqrt r\) and reflect the upper part by \(x\mapsto r/x\). The reflected interval has the same ratio of real endpoints, and integer clipping can only decrease this ratio. All these searches now have upper endpoint at most \(\sqrt r\) and relative width \(O(\rho)\). Transform back and retain \(\gcd(x,B/g)=1\), which gives each original operand just once, including when \(B\) and \(r\) share primes. Combining (1) with the supplied-factor small-root listing bound gives total cost
\[
 O\!\left(\tau(B)\left[1+\min\{\rho r^{1/4},\
                      r^{1/8}+\rho^{3/5}r^{1/5}\}\right]
                      \operatorname{polylog}(2n)\right).               \tag{6}
\]
Check \(r=1\) directly. For a supplied prime power \(B\asymp\sqrt n\), the second term at \(\rho=\exp(-c\sqrt{\log n})\) is \(O(n^{1/10}\exp(-(3c/5)\sqrt{\log n})\operatorname{polylog}(2n))\). This regime occurs in the ranked-pad calculation. [Ranked prime pad](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md)

The power \(3/5\) in (1) comes from the two terms \(\theta m\) and \(\sqrt R/m^{3/2}\) of the localized search. Dividing an interval into \(k\) comparable parts and rerunning it independently costs \(k^{2/5}\) more on that optimized term; sharing one baby table and the same slice width just restores the original count. For \(\sqrt{(J^2-n)/n}=\exp(-c\sqrt{\log n})\), (1) gives \(n^{1/5}\exp(-(3c/5)\sqrt{\log n})\operatorname{polylog}(2n)\). Its leading numerical exponent is still \(1/5\). A quarter-scale bound would require additional savings in acquiring or testing the collision families.

An earlier archive algorithm handles general composite moduli and global collisions for written prime-witness templates. For \(G\) integer exponent ranges with union of cardinality \(E\), it prices the shared exponent search at \(O((G+\sqrt E)\operatorname{polylog}(2n))\) via shorter baby blocks and derivative tests at full matches. Thus unusually overlapping ranges can lower the actual search cost. With only the envelope \(E=O(G(1+\lambda))\), \(G=O(1+\theta m)\), the optimized leading bound remains (3). Constructing localized templates and completing them to a full divisor list are the steps used here. [Shared exponent intervals for factor witnesses](https://github.com/sashakolpakov/wimmelbilder/blob/36870eab39d738d7896ddc854b207df0f7d289d4/research/2026-12-09/shared-exponent-intervals-for-factor-witnesses.md)

Known interval methods include the square-root-of-length search of Kim and Cheon and the Coppersmith-type search for arbitrary divisors and power divisors of Harvey and Hittmeir. Hyperbolic sieving also speeds the search over Fermat half-sums. Here the new bound is obtained by restricting Harvey and Hittmeir’s already local tangent construction to the requested slices and completing its prime search to a list of possibly composite operands. A supplied factored divisor can instead be removed before the earlier small-root window search. [Kim and Cheon](https://doi.org/10.1090/S0025-5718-2014-02840-8), [Harvey and Hittmeir on power divisors](https://doi.org/10.1007/s40993-022-00387-w), [Hittmeir on hyperbolic sieving](https://doi.org/10.1016/j.jnt.2023.02.010), and [the supplied-factor interval method](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md)

## Exact finite controls

The integer reference implements two-dimensional reduction, all full-match quadratic roots, local order gcds, saturated product recovery, recursive prime listing and full divisor reconstruction. It uses trial division, explicit high-order base search and direct finite products on the test inputs. The asymptotic bound uses the fast primitives cited above.

All 46,616 small divisor ranges matched direct division. On eight named inputs a further 90 ranges matched both full divisor and prime lists, including three- and four-prime residuals and repeated powers. The checker also verified 3,232 tangent inequalities and 920 complete first-alias jump lists. Across fixed-base sweeps it extracted 218 divisors from full matches, discarded 517 spurious full matches and resolved 60 saturated product gcds. Two separate saturated-product controls covered \(R=105\) and \(R=49\). No empirical timing enters (1) or (2).
