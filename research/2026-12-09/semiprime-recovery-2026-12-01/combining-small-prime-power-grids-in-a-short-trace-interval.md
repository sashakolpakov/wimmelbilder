# Combining small prime-power grids in a short trace interval

For \(N=pq\) with \(p,q\) odd primes, put \(S=p+q\) and \(D=q-p>0\). The identity \(S^2-4N=D^2\) gives two kinds of information. A divisor \(M\) of \(D\) restricts \(S\) modulo \(M^2\). A bound on \(D\) restricts \(S\) over the reals. Combining those restrictions can identify \(S\) when \(M\) is much smaller than \(N^{1/4}\).

Here is a deterministically generated family using \(k\) prime-power grids simultaneously. Write \(X=2^t\) and \(k=\lceil(t\lceil\log_2(t+2)\rceil^3)^{1/4}\rceil\). For all sufficiently large dyadic \(X\), the search covers a fraction
\[
                     \gg \frac{2^k}{\sqrt X}
\]
of prime pairs \(X\le p<q\le2X\) even after excluding the earlier large-modulus witness condition with any fixed quarter-budget constant. Its bit cost is \(4^k\operatorname{poly}(t)=L_N[1/4,O(1)]\). On the pairs counted below, removing any one of the \(k\) prime powers leaves more than \(\exp(Ck)\) earlier candidates for every fixed \(C\) in the same increasing trace scan. The statement about removing a grid concerns this scan.

The doubled modulus in the Fermat variables and the prime-pair count by residue classes have already been used for a prime power comparable to \(N^{1/4}\). The earlier general residue procedure can also combine arbitrary signs at a sufficiently large modulus with small radical. Here the *whole product* is \(N^{1/8+o(1)}\) in the counted family. Its distinct prime divisors have product larger than \(\exp(Ck)\) for every fixed \(C\); choosing two exponents per prescribed prime keeps the search affordable. [Earlier gap-modulus count](prime-power-gap-moduli-and-balanced-coverage.md) · [Factor-residue condition and decoder](when-prime-power-grids-give-factor-residues.md)

## Public schedule and verification

Try every integer \(t\) with \(X^2\le N\le4X^2\), \(X=2^t\). This takes at most two trials and includes the \(t\) used in each dyadic count. Choose the first \(k\) primes \(\ell_i\) in \([t^2,2t^2]\). The prime number theorem supplies enough for large \(t\), and a sieve costs \(\operatorname{poly}(t)\). Finite smaller inputs can be handled by trial division. Test each \(\ell_i\) against \(N\) by gcd. Put
\[
                v_i=\max\{v\ge0:\ell_i^{4kv}\le X\}.
\]
For each of the \(2^k\) choices \(e_i\in\{v_i,v_i+1\}\), form \(M=\prod_i\ell_i^{e_i}\). For large \(t\), all \(v_i\ge1\). Uniformly over the choices,
\[
             \log_2 M=t/4+O(k\log t),\qquad
             \log_2(\ell_i^{e_i})\ge t/(4k)-O(\log t).
\]
For each \(M\), find the roots of \(z^2\equiv4N\bmod M^2\) by testing residues at the small primes, Hensel lifting, and CRT. After the gcd checks each odd prime has at most two roots, both simple if present. There are at most \(2^k\) combined roots. For each root test its at most two lifts in the integer interval
\[
                [\,\lceil2\sqrt N\rceil,\ \lceil2\sqrt N\rceil+M^2\,].
\]
For a candidate \(z\), check by integer arithmetic whether \(z^2-4N\) is a square giving an integral proper factor of \(N\). This proves the stated cost on all attempted moduli, including unsuccessful ones.

If \(M\mid D\) and \(D\le M\sqrt X\), the true \(S\) is a root and
\[
                 S-2\sqrt N=\frac{D^2}{S+2\sqrt N}\le M^2/4
\]
on the stated dyadic block. This proves success on that event. Each constituent prime-power grid then has coincident factor cosines because \(p\equiv q\bmod\ell_i^{e_i}\). The two roots per constituent in the trace search retain both possible signs.

## Counting disjoint sets of balanced inputs

Fix \(M\), set \(H=M\sqrt X\), and partition the primes of \([X,2X]\) by their residue modulo \(M\) and their membership in consecutive half-open intervals of length \(H\) starting at \(X\). Endpoints can be included in a final cell. The number of cells is at most \(M(X/H+2)=\sqrt X+2M\). If \(J\sim X/\log X\) is the number of primes, Cauchy–Schwarz gives at least \((J^2/(\sqrt X+2M)-J)/2\) unordered distinct pairs sharing a cell. This is \(\gg J^2/\sqrt X\). Such pairs give \(M\mid D\) and \(D\le H\).

Remove pairs with \(D<H/(\log X)^2\); for each \(p\) there are at most \(1+\sqrt X/(\log X)^2\) such partners in the same residue. Next remove pairs for which any \(\ell_i\) divides \(D/M\). Their number per \(p\) is at most
\[
                        k+\sqrt X\sum_i1/\ell_i
                        \le k+\sqrt X\,k/t^2.
\]
Both removals together cost \(o(J^2/\sqrt X)\), uniformly in \(M\). Every retained pair has precisely the valuations \(v_{\ell_i}(D)=e_i\), so a pair can belong to only one of the \(2^k\) sets.

For completeness, exclude the previous sufficient condition. Let \(W\mid(q^2-p^2)\), \(\operatorname{rad}(W)\le\exp(Ck)\), \(W\ge\sqrt X/\exp(Ck)\), for fixed \(C\). These bounds include the previous condition throughout the dyadic block upon increasing \(C\) by a fixed factor. All possible \(W<N^2\le16X^4\) belong to an input-independent list of size \(\exp(O_C(k))\): each squarefree support is at most \(\exp(Ck)\), has \(O_C(k/\log t)\) primes by the factorial bound, and each exponent has \(O(t)\) choices. For fixed \(p\), a witness \(W\) is coprime to \(p\); the congruence \(q^2\equiv p^2\bmod W\) permits at most \(2^{\omega(W)+1}\) classes including at 2. Within \(0<q-p\le H\) each class contains at most \(1+H/W\) integers. Hence at most \((1+M)\exp(O_C(k))=X^{1/4+o(1)}\) partners per \(p\) can be lost for this reason. This again costs \(o(J^2/\sqrt X)\) for each \(M\). Summing the disjoint surviving sets and dividing by \(\binom J2\) proves the lower bound.

The gap on each surviving set satisfies \(D\ge M\sqrt X/(\log X)^2\). Suppose the trace scan keeps just a proper subset with product \(U\mid M\). Even if given the correct root \(S\bmod U^2\), the number of earlier lifts in that progression from \(\lceil2\sqrt N\rceil\) is at least
\[
            \frac{S-2\sqrt N}{U^2}-2
            \ \ge\ \frac{(M/U)^2}{8(\log X)^4}-2.
\]
Here \(S+2\sqrt N\le8X\), and \(M/U\) includes an entire prime power of bit length at least \(t/(4k)-O(\log t)\). Since \(t/k\gg k+\log t\), the stated comparison with \(\exp(Ck)\) follows. In particular the real interval alone also leaves too many increasing Fermat candidates on these pairs.

The leading coverage exponent remains limited. For each \(M\) a pair in the stated success event has at most \(1+\sqrt X\) possible \(q\)'s per \(p\). Even the full tested trace interval can give a proper split on an odd semiprime only when the recovered positive \(z\) is \(p+q\); then \(M^2\mid D^2\) forces \(M\mid D\) and \(D=O(M\sqrt X)\). These bounds and the \(2^k\) moduli give a covered fraction at most \(X^{-1/2+o(1)}\) on the block (also for its adjacent \(t\) schedules by the same bounds). The initial gcd checks have no exits for these large primes. The count is over inputs. It gives no success probability for a fixed balanced semiprime outside the stated events.
