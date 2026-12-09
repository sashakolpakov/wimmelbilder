# Prime-pair coverage of weighted Fermat levels

Let \(R=2^n\), let \(\mathcal P\) be the primes in \([R,2R)\), and write \(P_R=|\mathcal P|\). We count the fraction of distinct balanced semiprimes \(N=pq\) for which a prescribed weighted factor sum occurs among the tested levels. The menu consists of all ordered coprime odd coefficients \(1\le a,b\le h\), with a common integer allowance \(E\ge1\). Both orientations of the factor pair are permitted. Fractions computed on ordered distinct pairs equal the corresponding semiprime fractions by symmetry and unique factorization.

Let \(h\ge8\) be an integer and let \(S\) be the least power of two at least \(\sqrt{4hR/E}\). Throughout assume \(2h^2<S\le R^{3/4}\) and \(R\) sufficiently large. All implicit constants below are absolute. In particular \(h<R^{3/8}\), and
\[
       2\sqrt{hR/E}\le S<4\sqrt{hR/E}.
\]
At a dyadic modulus \(s=2^j\), \(j\ge1\), write \(x=ap,\ y=bq,\ N'=abN\). For each odd root \(v^2=N'\bmod s\), take the first \(E\) integer levels \(k\ge\lceil2\sqrt{N'}\rceil\) satisfying \(k=v+N'/v\bmod s^2\), with the inverse taken modulo \(s^2\). The designated hit at this slope is that the actual \(x+y\) lies among those levels. Equivalently,
\[
      s\mid ap-bq,\qquad
      (\sqrt{ap}-\sqrt{bq})^2<E s^2.                         \tag{1}
\]
Indeed the true sum congruence requires \(s^2\mid(x-v)(y-v)\). At least one difference is divisible by \(s\), and \(xy=v^2\bmod s\) then gives the same for the other. Conversely a common odd class gives a root and the sum congruence. Having that congruence, the true sum belongs to the first \(E\) levels exactly when its distance from the real starting sum is strictly less than \(Es^2\). This equivalence and the underlying verification algorithm were proved for the weighted menu in the earlier note. [Weighted sum criterion and earlier coverage bounds](coverage-and-cost-of-dyadic-fermat-lifts.md#weighted-sums-and-the-cost-of-trying-slopes)

Write \(P_{\rm one}\) for coverage using \(s=S\) only, and \(P_{\rm all}\) for coverage allowing all dyadic levels through the bit length of \(2hR\). This includes every possible positive valuation of \(|ap-bq|\), since \(ap\ne bq\) under the hypotheses. Then
\[
  P_{\rm one}\asymp\frac{h^2}{S}\asymp h^{3/2}\sqrt{E/R},          \tag{2}
\]
and
\[
 \frac{h^2}{S}\big(1+\log(S/h^2)\big)\ll P_{\rm all}
 \ll \min\!\left\{1,\frac{h^2}{S}(1+\log S)\right\}.              \tag{3}
\]
For \(h^2\le S^{1-c}\) with fixed \(c>0\), the two bounds in (3) match up to constants depending at most on \(c\). At quarter-scale numerical budgets \(h,E\le\exp(O(Q_N))\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), one has \(\log S\sim\log(S/h^2)\sim\frac12\log R\). The full menu then covers a factor of order \(\log R\) more pairs than the single modulus. The lower bound realizes that gain with disjoint sets of pairs.

## Prime counts used in the proof

The prime number theorem gives \(P_R\asymp R/\log R\). For a reduced class modulo \(k\), the Brun–Titchmarsh inequality bounds the number of primes in an interval of length \(V>k\) with positive left endpoint by \(2V/(\varphi(k)\log(V/k))\), up to a single endpoint. We use powers of two, so \(\varphi(k)=k/2\) for \(k\ge2\). A clipped interval in the band may always be enclosed in a positive interval of the original length, or one of length \(R+O(1)\) if that is shorter. No lower estimate for primes in an individual progression or short interval is needed. [Prime number theorem](https://dlmf.nist.gov/27.2.E3) · [Montgomery and Vaughan, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

## One shared modulus

At \(S\), the second condition of (1) holds for every slope because the gap is less than \(2hR\le ES^2\). For fixed \(p,a,b\), the congruence puts \(q\) in one reduced class modulo \(S\). Brun–Titchmarsh and \(R/S\ge R^{1/4}\) give \(O(P_R/S)\) choices. Summing over \(p\) and \(O(h^2)\) slopes proves the upper bound in (2).

For the lower bound, let \(\mathcal U\) be all odd integers in \([h/2,h]\), so \(|\mathcal U|\asymp h\). Put each item \(up\), \(u\in\mathcal U,\ p\in\mathcal P\), in its residue bin modulo \(S\). Cauchy–Schwarz on bin occupancies gives at least a constant times \(h^2P_R^2/S\) ordered collisions \(up=bq\bmod S\), including self-collisions. For any fixed \(G\ge2\), at most \(O(h^2/G)\) multiplier pairs have \(\gcd(u,b)\ge G\), by summing \(\lfloor h/g\rfloor^2\) over \(g\ge G\). For each such multiplier pair and each \(p\), the same progression bound gives \(O(P_R/S)\) choices of \(q\). Choose an absolute \(G\) large enough to remove less than a quarter of the lower bound. If \(p=q\), the congruence gives \(u=b\) since \(h<S\). The \(O(hP_R)\) diagonal collisions are negligible because \(hP_R/S\longrightarrow\infty\).

For fixed \(p,q\), two remaining witnesses \((u,b),(u',b')\) satisfy \(S\mid ub'-u'b\) since \(p\) is odd. The determinant has absolute value at most \(h^2<S\), so their reduced ratios coincide. Each reduced ratio contributes fewer than \(G\) lifts because the retained gcd is less than \(G\). Dividing by an odd gcd preserves the congruence at \(S\), and the resulting coprime odd coefficients are in the designated menu. Thus \(\gg h^2P_R^2/S\) distinct ordered pairs qualify, proving (2).

## Upper bound over all dyadic levels

Any hit at a multiple of \(S\) already qualifies at \(S\) for the same slope. Consider a smaller dyadic \(s\). By exchanging the endpoints and coefficients at a cost of at most a factor of two in the count, put \(b=m=\max(a,b)\). From (1),
\[
 |ap-bq|<s(\sqrt{ap}+\sqrt{bq})\sqrt E\ll s\sqrt{mRE}.
\]
For fixed \(p,a,b\), the eligible \(q\)'s lie in one reduced class modulo \(s\) and in a real interval of length \(O(s\sqrt{RE/m})\). Apply the prime bound with a containing length comparable to \(\min(R,s\sqrt{RE/m})\), allowing an absolute constant. The length divided by \(s\) is at least a constant times \(\min(R/S,\sqrt{RE/h})\gg R^{1/4}\). The number of primes is therefore \(O(\sqrt{RE/m}/\log R)\). There are \(O(m)\) slopes of height \(m\). Sum over \(m\le h\), multiply by \(P_R\), and divide by \(P_R(P_R-1)\). The contribution for this \(s\) is \(O(h^{3/2}\sqrt{E/R})\). There are \(O(1+\log S)\) choices below \(S\), giving (3)'s upper bound.

## A lower bound with disjoint valuation bands

Choose a sufficiently large absolute power of two \(F\), to be fixed in the estimates below. Use the scales \(s=S/F^i>h^2\), for integers \(i\ge0\). Their number is \(\asymp 1+\log(S/h^2)\), with \(F\) fixed. For one such \(s\) put
\[
                D_s=\tfrac18s\sqrt{hRE}.
\]
Bin each \(up\) by its residue modulo \(s\) and its half-open real bin of width \(D_s\). Because \(D_s<hR/2\), there are \(O(shR/D_s)\) joint bins. The same Cauchy–Schwarz calculation gives
\[
              \gg \frac{hP_R^2D_s}{sR}
\]
ordered collisions, with both \(s\mid up-bq\) and \(|up-bq|<D_s\). The constants here are independent of \(F,s\). The diagonal has \(u=b\) and contributes \(O(hP_R)\), negligible since \(D_sP_R/(sR)\asymp\sqrt{hRE}/\log R\to\infty\).

Discard multiplier pairs with \(\gcd(u,b)\ge G\). At fixed \(p,u,b\), the permissible \(q\)'s are in a real interval of length \(2D_s/b\) and a single reduced class mod \(s\). The ratio of length to modulus is \(\asymp\sqrt{RE/h}\). For the full or clipped interval, the bounds \(R/s\ge R^{1/4}\) and \(h<R^{3/8}\) give a logarithmic denominator of order \(\log R\). Thus the number discarded is
\[
 O\!\left(\frac{h^2}{G} P_R\frac{D_s}{h s\log R}\right).
\]
With \(G\) sufficiently large this costs less than a quarter of the collision lower bound. Also discard collisions with \(Fs\mid up-bq\). For each \(p,u,b\) this puts \(q\) in one reduced class modulo \(Fs\) in the same interval. Since \(F\) is an absolute constant, the logarithmic denominator is still \(\gg\log R\) for sufficiently large \(R\), with an absolute implied constant independent of the chosen \(F\). The removed count is \(O(hP_RD_s/(Fs\log R))\), at most another quarter on choosing \(F\) large enough. Consequently each scale retains \(\gg hP_R^2D_s/(sR)\asymp P_R^2 h^2/S\) collisions.

Write \(g=\gcd(u,b)\), \(a=u/g\), and \(b_0=b/g\). Then \(s\mid ap-b_0q\), its dyadic valuation lies in \([\log_2s,\log_2(Fs))\), and
\[
 (\sqrt{ap}-\sqrt{b_0q})^2
 =\frac{(up-bq)^2}{g(\sqrt{up}+\sqrt{bq})^2}<Es^2.
\]
The last inequality uses \(u,b\ge h/2,\ p,q\ge R\) and the definition of \(D_s\). Hence every retained collision gives an actual sum hit. For any witnesses belonging to one ordered \(p,q\) at any two retained scales, their determinant is divisible by the smaller scale, which exceeds \(h^2\). Thus they have the same reduced ratio. Its nonzero weighted difference has only one dyadic valuation, and the half-open valuation bands are disjoint. Within its one possible scale the reduced ratio has fewer than \(G\) retained lifts. Dividing by this constant when counting distinct prime pairs and summing the scale lower bounds proves (3).

## Generating and checking the stated menu

For \(m=\max(a,b)\) enumerate \(j=1,\ldots,\operatorname{bitlen}(2mR)\) for the full search, or only the stated \(S\) for the common-modulus search. The common modulus is within that range for every slope. For \(s=2^j\) enumerate the at most four odd roots of \(abN\bmod s\) by successive lifts from modulus two. Test the candidate bits at each stage. For each surviving root compute the first sum \(k_0\) in its residue above the real starting value, including equality, by an integer square root and modular inversion. This gives the progression \(k_0+s^2 i,\ 0\le i<E\). All gcd, root-lifting, range and construction work per slope and modulus is polynomial in \(\log N+\log(2hE)\), even when the root set is empty.

Direct enumeration costs \(O(E)\) integer quadratic tests per nonempty progression. The earlier batched verification costs \(\widetilde O(\sqrt E)\) per such progression times polynomial bit work in \(\log N+\log(2hE)\), plus one shared expected base setup of the same order or a factor. The odd-order base retains its order after raising it to each dyadic stride \(s^2\). The batched modular checks can expose a proper divisor directly. They also locate any global equalities. At those levels solve \(aX^2-kX+bN=0\) over the integers and verify proper divisibility. This gives an expected upper bound, with the same polynomial bit factor, of \(\widetilde O((1+h^2)\sqrt E)\) for the one-modulus menu and \(\widetilde O((1+h^2\log(2hR))\sqrt E)\) for the full menu. These prices include trying both orientations and checking every slope, level and root when needed. [Odd-order base and batched progression verification](coverage-and-cost-of-dyadic-fermat-lifts.md#batching-complete-progressions)

Equations (2) and (3) concern geometric hits of the designated sums. Base acquisition and other modular collisions can return an incidental proper divisor on further inputs. The coverage estimates give no upper bound on those successes. In particular the logarithmic gain counts additional covered pairs. It supplies no change of running-time exponent and no all-input factoring guarantee.
