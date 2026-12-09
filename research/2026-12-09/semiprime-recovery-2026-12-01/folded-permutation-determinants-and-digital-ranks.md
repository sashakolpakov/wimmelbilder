# Folded permutation determinants and digital ranks

The sign of the selected folded permutation has an exact one-value finite-field determinant readout. A different dyadic determinant specializes to the singleton-prefix count after a paid short-cycle screen. Low-rank updates and digit-separated representations of this permutation can already have rank of order the smaller prime. The results price the readouts and specific representations without assuming a compact determinant evaluator. [Folded permutation and prefix definitions](folded-residue-permutations-and-conic-parity.md)

For odd \(N>1\), use \(H=(N-1)/2\) and \(S_1=\{x\in[1,H]:N/\gcd(x,N)\text{ is prime}\}\). Let \(\pi\) act by folded doubling on \(S_1\) and fix the complement, and let \(P_\pi\) be its permutation matrix. The sign is the null-conic parity on squarefree inputs. The acting space for the full matrix is public, of dimension \(H\), even though \(|S_1|\) is unknown.

## A finite-field readout at one argument

For any \(n\)-point permutation with matrix \(P\), put \(C(Z)=\det(ZI-P)\). Then
\[
C(z^{-1})=(-1)^n\operatorname{sgn}(P)\,z^{-n}C(z).
\tag{1}
\]
Indeed, factoring \(-P\) out of \(I-zP\) leaves \(zI-P^{-1}\), whose cycle characteristic polynomial equals that of \(P\).

Take an odd prime power \(q>4n^2\). In \(\mathbb F_{q^2}\), sample \(z\) uniformly in the norm-one group by drawing a uniform nonzero \(w\) and setting \(z=w^{q-1}\). Since \(z^q=z^{-1}\) and \(C\) has coefficients in the base field, every nonzero value \(C(z)\) gives
\[
                 \operatorname{sgn}(P)=(-z)^n C(z)^{q-1}.
\tag{2}
\]
The two signs are distinct in the field. All roots of \(C\) have order at most \(n\), as \(C\) is a product of \(Z^\ell-1\) over cycle lengths \(\ell\). At most \(\sum_{j\le n}\varphi(j)\le n^2\) elements of the norm-one group have such order, so a draw gives a nonzero determinant with probability at least \(3/4\). It suffices to test the supplied value for nonzero, without determining the order of \(z\).

For a paid field, take \(q=3^b\) with the least \(b\) giving \(q>4n^2\). Construct \(\mathbb F_{q^2}\) by [the random irreducible-polynomial procedure](auxiliary-field-power-tests-for-null-conic-parity.md#point-counts-with-a-power-substitution), now with numerical degree \(2b=O(\log(n+1))\). All arithmetic in (2) and the expected constant number of samples use polynomial bit work in \(\log(n+1)\), apart from the determinant evaluations. This is a one-value readout with ordinary field precision. It does not pay for the value at a random argument. Explicit cycle traversal gives a baseline of \(O(H)\) address visits on \(\pi\), with polynomial bit work per visit including evaluation of the cycle factors.

## Dyadic specializations and a short-cycle screen

For any permutation the cycle factors give
\[
\det(I+tP)=\prod_{\text{cycles }J}(1-(-t)^{|J|}).\tag{3}
\]
If \(t=2\), cycles of length at least \(k\) contribute one modulo \(2^k\). For \(\pi\), the selected stratum associated with \(p\mid N\) acts as multiplication by two on \(\mathbb F_p^\times/\{\pm1\}\). All its cycles have the same length \(e_p=\min\{j\ge1:2^j\equiv\pm1\pmod p\}\). The other \(H-|S_1|\) cycles are fixed. In particular, when no \(p\le7\) divides \(N\), each \(e_p\ge4\) by testing \(2^j\pm1\) for \(j\le3\), and
\[
                \det(I+2P_\pi)\equiv 3^{H-|S_1|}\pmod{16}.\tag{4}
\]
As three has order four modulo sixteen, one determinant residue gives \(|S_1|\bmod4\). On distinct-prime semiprimes \(N\equiv5\pmod8\) this is the desired parity encoding. The determinant of the selected part alone would be one at this precision; the informative factor in (4) is from the fixed complement.

More generally, for each \(1\le j<k\) test \(\gcd(N,2^j-1)\) and \(\gcd(N,2^j+1)\). The screen uses \(O(k)\) modular updates and gcds. A proper result is a factor. If a result is \(N\), then \(2^{2j}\equiv1\pmod N\) and the [order-multiple readout](auxiliary-field-power-tests-for-null-conic-parity.md#exact-order-readout) gives the parity for squarefree \(N\). If all results are one, then all \(e_p\ge k\) and (4) holds modulo \(2^k\). For \(k\ge3\) the order of three modulo \(2^k\) is \(2^{k-2}\). Its exponent modulo \(2^{k-2}\) can be read in polynomial bit work: modulo four gives its parity, and powers of nine after removing that bit give the other bits successively from \(v_2(9^{2^j}-1)=j+3\). Taking \(k=2+\lceil\log_2(H+1)\rceil\) in the last screen branch determines the whole prefix count \(|S_1|\), given the determinant residue. On a distinct-prime semiprime, this count determines \(p+q\). This is a paid specialization and receiver. The global determinant residue in the last branch still has to be obtained.

For comparison, the ordinary integer characteristic polynomial detects the sign through two odd-argument valuations:
\[
 \#\{\text{even cycles}}=v_2(C(7))-v_2(C(3)).\tag{5}
\]
For odd \(\ell\), both valuations of \(z^\ell-1\) are one at \(z=3,7\). For even \(\ell\) they are \(v_2(\ell)+2\) and \(v_2(\ell)+3\), respectively, by factoring the successive squares. This exact difference uses valuations, rather than just a prescribed number of low dyadic digits. On balanced semiprimes, the full extension fixes \(H-|S_1|\) addresses. Both values are divisible by \(2^{H-|S_1|}\), so finding the individual valuations by successively refining residues pays a linear precision scale in this implementation.

## Ranks in two specific compact representations

Over every field, \(P-I\) for a permutation has nullity equal to the number of cycles: a vector in the kernel is constant on each cycle. For \(\pi\), the fixed complement cancels exactly, and
\[
\operatorname{rank}(P_\pi-I)
 =\sum_{p\mid N}\left(\frac{p-1}2-\frac{p-1}{2e_p}\right).
\tag{6}
\]
In particular the rank is at least \(|S_1|/2\) when all \(p\ge5\). On balanced semiprimes it is \(\Omega(\sqrt N)\). Thus a determinant-lemma implementation that first represents \(P_\pi-I\) as an explicit low-rank update must supply at least this many inner coordinates. Individual matrix entries and the action on one index remain cheap. Multiplication by the matrix on an explicitly written vector, even by permutation, has \(H\) vector positions.

There is a different obstruction for exact separation between low and high binary digits. Let \(N=pq\), \(p<q\) distinct odd primes at least five. Choose a power of two \(B\) with \(p/4<B\le p/2\). On the rectangle \(0\le a<p\), \(1\le b<B\), the integer \(x=aB+b\) is in \([1,H]\). In every column \(b\) there is exactly one row where \(p\mid x\), and those rows are distinct across columns. This follows because \(B\) is invertible modulo \(p\). For \(q\), there is at most one row per column, and the rows of those hits are distinct across columns, because \(q>p\) and \(B<q\). No hit from the two primes lies at the same position, since \(x<N\).

Restrict the mask matrix \(M_{a,b}=\mathbf1_{\{aB+b\in S_1\}}\) to the \(B-1\) rows carrying the \(p\)-hits and reorder them in column order. On this submatrix the mask equals \(I+Q\), where \(Q\) is a partial permutation matrix with zero diagonal. Its directed graph consists of paths and cycles of length at least two, with isolated vertices counted as paths. On each path, \(I+Q\) is invertible. On each cycle its nullity is at most one, over any coefficient field. Therefore
\[
\operatorname{rank} M\ge (B-1)/2.
\tag{7}
\]
Any exact representation by \(r\) separated terms \(\sum_{j=1}^r u_j(a)v_j(b)\) needs at least that many terms. Likewise consider an operator representation separating high input/output digits from low input/output digits in a sum of products at this cut. Taking the diagonal restricts each term to a product in \(a,b\). The diagonal of \(P_\pi\) is \(1-M_{a,b}\) here, since \(F_2(x)=x\) with \(x>0\) would imply \(N\mid 3x\) and \(3\nmid N\). Consequently the high/low-digit matrix of diagonal entries has rank at least \((B-1)/2-1\). A consecutive-bit linear transfer, whose cut representation has the form \(f(a,b)=\ell_a(v_b)\) with linear functionals \(\ell_a\), obeys the same rank bound. This concerns an exact separated representation, and does not bound other determinant, rank or parity methods.

Fixed finite checks passed 80 one-value finite-field sign readouts, ten valuation identities, seven modulo-sixteen prefix comparisons, 24 screened determinant residues and 40 mask/diagonal rank comparisons. These check the displayed formulas on supplied small permutations and prime pairs; they do not evaluate the implicit determinant at target size.
