# Coherent product profiles on an arbitrary affine lattice

Supply \(N>1\) and a full-rank affine lattice of integer operand pairs. In row Hermite form it is \(x=x_0+az,\ y=y_0+sz+Bw\) with \(a,B>0\). Restrict to \(2\le x<y<N,\ xy\ge N\). The lattice and its offset are supplied in binary. On this domain let
\[
 f_i=(y-x)^{-E}(r-t_i)^{-P},\qquad r=((x+y)/(y-x))^2,
\]
for distinct written rational poles \(t_i<((N+1)/(N-3))^2\) and common binary integers \(P\ge E\ge N\). If a complex combination has positive squared mass with fraction at least \(2^{-b}\) at true pairs, a deterministic algorithm finds a verified proper divisor of \(N\) in polynomial bit work in \(b\) and the written input. This holds for arbitrary index and shear. The algorithm takes neither the coefficients of the combination nor the factorization of the lattice periods.

The geometric comparison uses every original lattice row. The integer search imposes the additional quadratic congruence obeyed by a true divisor on each candidate interval. Their common physical scale is what permits polynomial work even for a large vertical period.

## What each search interval costs

If \(aB\ge N\), the large-index rectangle proof gives constantly many lines per length band, independently of visibility. Otherwise use the gcd checks and primitive polynomial reduction from the unfactored-period solver. It either resolves a gcd or impossibility, or supplies coprime components \(U,V\) of the reduced modulus. For a physical interval of length \(\ell\) in the exact-length band \(2^h\le x<2^{h+1}\), that solver tests every possible true divisor in
\[
       O\left(1+\frac{\ell}{S W_h}\right)\text{ blocks},\qquad
       S=aU\sqrt V\ge \max(a,\sqrt B),\quad
       W_h=2^{\lfloor h^2/L\rfloor},\quad L=\operatorname{bitlen}(N).
                                                               \tag{1}
\]
This follows from its known progression step \(aU\) and its mixed small-root radius of at least a constant times \(W_h\sqrt V\) in the progression index. A shorter final block is allowed. The algorithm can count the required blocks by integer endpoints and the explicit power-of-two radius. All polynomial factors and failed blocks are charged. [Divisor search with unfactored period, equations (2)–(5)](divisor-search-in-an-affine-lattice-with-unfactored-period.md)

## Applying the angular comparison before the arithmetic restriction

On each eligible original row the next allowed \(y>N/x\) lies within \(B\) of \(N/x\). Thus the periodic-row comparison applies with \(H=B\). It gives the following alternatives with absolute constants. Its logarithmic loss \(D=O(b+L+k^2K+k\log(k+1))\) uses the number \(k\) of distinct poles and a bit-height bound \(K\) for all rates and poles. Its determinant comparison is made in the actual supplied lattice. [Periodic-row comparison and endpoint cases](divisor-windows-from-periodic-rows.md) · [Distinct-pole determinant estimate](a-quantitative-bound-for-cauchy-power-determinants.md)

One alternative supplies a center \(X_i\) and a true word \((p,q)\) such that
\[
  |p-X_i|\ \le\ C\big(ka+kB p/q+\sqrt B\,p/\sqrt q+p\sqrt{D/E}\big).
                                                               \tag{2}
\]
The center depends only on the written pole, \(P,E,N\), and its integer part is found by rational comparisons. As before set \(X=2^h\) and substitute \(2X\) for \(p\) and \(2X/N\) for \(1/q\) when constructing public intervals. Intersect with the band. Since
\[
   \min(X,kB X^2/N)\le\sqrt{kB}\,X^{3/2}/\sqrt N,
   \qquad X^{3/2}/\sqrt N=O(W_h),\qquad
   X/(W_h\sqrt E)=O(N^{-1/4})
\]
for every allowed smaller-operand band, (1) bounds the number of mixed blocks per pole per band by
\[
        O\left(1+\frac{k}{W_h}+\sqrt{k}
                      +\frac{\sqrt D}{S N^{1/4}}\right).        \tag{3}
\]
In particular the rounded-row errors involving \(B\) are absorbed by the block radius on the physical axis. The comparisons in (2) and the congruence in (1) use the same true word, even though the comparison words can fail that extra congruence.

For the other alternatives use the public endpoint schedule of the periodic-row theorem with the block counts from (1). If \(N=O(D)\), direct division works. If \(p\) or \(q-p\) is \(O(ka)\), either \(p=O(ka)\) or \(\sqrt N-p=O(ka)\); the original progression gives only \(O(k+1)\) candidates in these two endpoint ranges. In the cases \(q=O(B)\) or \(q-p=O(kB),\,q\ge2p\), the full band in question has width \(O(\sqrt{kB}\,W_h)\), since \(p/\sqrt q=O(W_h)\). In the remaining case \(q-p=O(kB),\,q<2p\), intersect the band with the prescribed \(O(kB)\) interval below \(\sqrt N\). Its width is \(O(\min(p,kB))=O(\sqrt{kB}\,W_h)\) because \(\sqrt p=O(W_h)\) in that balanced band. For each length try the whole-band and near-square arms whenever the exact number of mixed blocks is within a sufficiently large absolute multiple of \(1+\sqrt k\). The constants in the periodic-row endpoint proof and the absolute window-size loss in (1) suffice. All affordability tests are made before searching the interval in question. These endpoints exhaust the cases in that proof. This establishes the polynomial bit bound.

## Complete derivative packets

The same construction works for a complete packet \(d^{-E}(r-t_i)^{-P-j}\), \(0\le j<m_i\), at each distinct pole, where \(d=y-x\) and \(k=\sum_i m_i\). The relative determinant-to-permanent bound for the full square matrix is \(\gamma\) with \(\log(1/\gamma)=O(k^2K+k^2\log(P+k)+k\log(k+1))\). At a maximum assignment of distinct rays the permanent dominates the assignment product, while upper cofactor estimates use only the triangle inequality. Cramer's rule then gives the same comparison to each column's \(k\)-th distinct-ray maximum, with \(D\) enlarged by \(O(k^2\log(P+k))\). Each column in (2) uses the actual exponent \(P+j\) to compute its own center; the derivative bound is uniform in \((P+j)/E\ge1\). The row law and the mixed lattice in (1) use no profile exponents. This proves the same polynomial invoice for these explicitly written complete packets. [Complete confluent packets, equations (1) and (8)–(10)](semiprime-recovery-2026-12-01/confluent-cauchy-power-determinants-and-factor-candidates.md)

The assumptions concern the original lattice cap and the squared mass of a direction on it. A union of many lattices, an arbitrary subset of the allowed rows, or a general nonlinear product guard requires a separate acquisition and comparison argument. Existence of a suitable lattice and pole list for every input at the target cost remains unresolved.
