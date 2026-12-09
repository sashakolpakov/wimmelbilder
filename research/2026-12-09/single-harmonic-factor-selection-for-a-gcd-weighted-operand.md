# A single harmonic in a gcd-weighted operand law

Let \(b>1\) be odd and coprime to three. Put \(L=\lceil\log_2(2b)\rceil\), \(k=\lceil(\log_2 b)/2\rceil\), \(s=k+1/2\), and \(e_h(z)=\exp(2\pi i z/h)\). Give each positive ternary unit \(x\) weight
\[
 F_\nu(x)\,(x,b)^k x^{-s},\qquad F_\nu(x)=|1-e_h(\nu(x-1))|^2 .
\]
The unmarked operand is the marginal of \(k\) homogeneous numerator equations. A normalized draw after adding this one harmonic suffices to split every composite with constant probability. The choice of \(h\le3L\) uses only \(b\). Given the factors, the marked law has an exact sampler of expected polynomial bit work. The harmonic construction and the simplified divisor weights below arose in the companion discussion of [physical operand conditioning](factor-recovery-from-operand-intervals-in-a-gcd-weighted-law.md) and the [positive product-congruence sampler](sampling-product-congruences-by-prime-size.md).

## Choosing the harmonic

Strip factors two and three and test primality. The remaining composite has \(b\ge25\). Find an integer \(2\le h\le3L\) that does not divide \(b-1\). Every binomial coefficient \(\binom nj\) divides \(\operatorname{lcm}(1,\ldots,n)\), since each summand in the factorial valuation difference at a power of a prime is zero or one. For \(n=3L\) the largest coefficient is at least \(2^{3L}/(3L+1)>b-1\). This proves existence, and all candidate divisibilities can be tested directly. Here \(3L<b\) for \(b\ge25\), so \((h,b)>1\) already splits \(b\). Otherwise some \(p\mid b\) is a prime different from one modulo \(h\), because the prime powers multiply to \(b\not\equiv1\bmod h\).

Draw \(\nu\) uniformly from \(1,\ldots,h-1\). For this \(p\), orthogonality gives \(\mathbb E F_\nu(p)=2h/(h-1)\). Since \(0\le F_\nu\le4\), the event \(F_\nu(p)\ge1\) has probability at least \(1/3\). On that event the proper-gcd atom \(x=p\) weighs at least \(p^{-1/2}\ge b^{-1/2}\). The mark vanishes at one, so the combined weight of the two failure classes is at most
\[
 4\sum_{x\ge2}x^{-s}+4b^{-1/2}\zeta(s)
 \le4[2^{-s}(1+2/(s-1))+b^{-1/2}\zeta(s)]\le Cb^{-1/2}.
\]
The constant is absolute, since \(2^{-s}\le b^{-1/2}\). Including the choice of frequency, success probability is at least \(1/[3(1+C)]\), also for prime powers. Repeating with fresh choices and recursing on verified factors gives complete factorization from this normalized sampler. A uniform expected sampler cost of \(\exp(O((\log b)^{1/4}(\log\log b)^{3/4}))\) preserves the same bound for complete factorization, since the recursion has \(O(\log b)\) nodes. The unrestricted sampler prices the law before modulation.

## An exact draw with the factorization

Expand \(g^k=\sum_{d\mid g}J_k(d)\) and write \(x=dv\). On \(d\mid b\) and \(3\nmid v\) the joint weight is \(B(d)v^{-s}F_\nu(dv)\), where
\[
 B(d)=J_k(d)d^{-s}
     =d^{-1/2}\prod_{p\mid d}(1-p^{-k}),\qquad
 D_t=\sum_{\substack{d\mid b\\d\equiv t\bmod h}}B(d).
\]
Compute \(D_t\) by starting with mass one in residue one. For each \(p^a\parallel b\) push the table along multiplication by \(p^j\bmod h\), \(0\le j\le a\), and add the contributions. The multiplier is one for \(j=0\) and \((1-p^{-k})p^{-j/2}\) otherwise. Save the tables for backward sampling of the divisor conditional on its residue. There are \(h\) states and \(O(L)\) local exponents in total. Integer reachability flags decide empty bins exactly.

Set \(M=\operatorname{lcm}(3,h)\). For each \(t\bmod h\) and each residue mod \(M\) prime to three, let \(b_0\in[1,M]\) represent that latter residue. Choose \((t,b_0)\) with weight \(D_t F_\nu(tb_0)b_0^{-s}\), and draw \(d\) backward from bin \(t\). Write \(v=b_0+jM\), \(j\ge0\). On \(2^u\le j+1<2^{u+1}\) use per-site envelope \(b_0^{-s}2^{-2u}\) for \(v^{-s}\), since \(v\ge b_0(j+1)\) and \(s\ge2\). Draw \(u\) with probabilities \(2^{-u-1}\), then a uniform index among the \(2^u\) sites. Accept with probability \(2^{2u}(b_0/v)^s\). Restart the whole proposal upon rejection. The envelope total in every lift class is \(2b_0^{-s}\), and the \(j=0\) site alone gives acceptance probability \(1/2\). The accepted \(x=dv\) consequently has exactly the desired law.

The sampler costs expected \(\operatorname{poly}(L)\) bit operations. A harmonic factor is zero precisely when \(h\mid\nu(tb_0-1)\), and any positive value is at least \(16/h^2\). Each reachable table entry contains a path of weight at least \(2^{-L}b^{-1/2}\), each table total is at most \(\sum_{d\le b}d^{-1/2}\le2\sqrt b\), and \(b_0^{-s}\ge M^{-s}\). These give polynomial logarithmic guards for the positive sums and all nonempty categorical and backward probabilities. Outward-rounded table operations incur at most polynomially many relative-error factors. Square roots and harmonic values can be enclosed to the resulting precision. Each categorical or acceptance choice uses a fresh uniform bit stream and successive refinement. With \(D\) candidate boundaries, enclosures of width \(2^{-z}\) leave ambiguity with probability \(O(D2^{-z})\). The shell index has geometric tails, and the integer lengths and the cost of the acceptance comparisons have polynomial moments in \(L\).

## Removing the Jordan correction

Write \(D^*_t=\sum_{d\mid b,\,d\equiv t\bmod h}d^{-1/2}\). Because all prime factors of \(b\) are at least five,
\[
 (1-L5^{-k})d^{-1/2}\le B(d)\le d^{-1/2}.
\]
In particular \(\|D^*-D\|_1\le2L\sqrt b\,5^{-k}\). More strongly, for the exact joint atom at each \((d,v)\), the same lower and upper multiplicative factors hold relative to the atom with \(B(d)\) replaced by \(d^{-1/2}\). They remain valid after multiplying both measures by any identical nonnegative mask for which the resulting normalizers are finite and positive. The normalized laws therefore have total variation \(O(L5^{-k})\), including after projecting to the physical operand. For example the surrogate is the sum of the true measure and a positive remainder whose mass is at most \(L5^{-k}\) times the surrogate total. Thus a sampler for the normalized surrogate with the displayed harmonic also gives a constant-success factor receiver for sufficiently large \(b\).

Independently of this relative comparison, the \(x=2\) contribution gives a fixed-frequency absolute precision guard. Its weight \(2^{-s}F_\nu(2)\gg h^{-2}b^{-1/2}\) is positive for every \(1\le\nu<h\), since \(2^{-s}\ge2^{-3/2}b^{-1/2}\). On a good frequency the prime atom gives the larger guard \(b^{-1/2}\). The \(h\) class totals alone describe the residue marginal. Generating the physical divisor within a selected bin requires its conditional law, supplied by the backward tables on factored input. The comparison under further masks is a measure estimate; implementing an additional mask requires its own sampler.
