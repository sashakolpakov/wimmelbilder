# Fourier coefficients of a nonlinear count on one dyadic square slice

Let \(N\) be odd, \(1\le H\le\lfloor\sqrt N\rfloor\), \(D=4^k\ge16\), and \(B\) a positive integer with \(\delta=DB/N\le1\). For \(0\le w<H\) place a point at the integer residue \(Y_w=D^{-1}w^2\bmod N\). All these points are distinct since \(0\le w^2<N\). At integer start \(x\), let \(C(x)\) count points in the circular half-open window \([x,x+B)\). Fix any complex function \(g\) of the count with \(|g|\le1\). This includes the occupied-window indicator.

Write \(\widehat f(h)=N^{-1}\sum_{x\bmod N} f(x)e(-hx/N)\), with \(e(z)=\exp(2\pi i z)\) and the integer representative \(|h|\le(N-1)/2\). If \(D\nmid h\), set \(v_h=v_2(h)\). An explicit bound is
\[
 |\widehat{g(C)}(h)|\le {\pi\over2}
 \left({16\over D}+4W L\,G+4W^2 L^2\,K\right),
 \quad
 \begin{aligned}
 W&=8\big[2+(1+\log_2D)H/D\big],& L&=2(2+\log D),\\
 G&=\sqrt{\gcd(2h,D)/D},&
 K&=\min\{1,8\,2^{v_h/4}D^{-1/8}\}.
 \end{aligned}                                                     \tag{1}
\]
For every nonzero centered \(h\), including multiples of \(D\), one also has \(|\widehat{g(C)}(h)|\le H/|h|\).

In particular, let \(N=pq\) with distinct odd primes \(p<q<2p\), \(H=\lfloor\sqrt N\rfloor\), \(B\asymp\sqrt N\), and take the largest power of four \(D\le N/B\). Then uniformly over **all** proper-factor frequencies,
\[
  \max_{1<\gcd(h,N)<N}|\widehat{g(C)}(h)|\ll D^{-1/10}(1+\log D)^4 .
                                                               \tag{2}
\]
The implied constant may depend on the fixed comparison constants for \(B\). The result concerns one fixed bounded function of this single count. Label-dependent weights or joint observations from several slices require separate analysis.

## Exact continuous representation

For a real start \(X\in[0,N)\) use the same half-open circular window. Except at integer endpoints its count equals \(C(\lceil X\rceil\bmod N)\), because the point positions and \(B\) are integers. Integrating each unit interval shows that the normalized continuous coefficient at \(h\) is the discrete coefficient times \(\int_0^1e(ht/N)\,dt\). This factor has modulus at least \(2/\pi\) at centered frequencies.

Let \(\ell_w\) be the representative in \([0,D)\) of \(-N^{-1}w^2\bmod D\). Then \(Y_w=(\ell_w N+w^2)/D\) as an integer in \([0,N)\). Write \(DX/N=\ell+u\) with \(0\le u<1\). The measure \(dX/N\) becomes \(D^{-1}\sum_{\ell=0}^{D-1}du\) and the Fourier phase becomes \(e(-h(\ell+u)/D)\). At fixed \(u\), the count is the sum of two ordinary interval counts in \(w\in[0,H)\):

- Cell \(\ell\) supplies the roots with \(u\le w^2/N<\min(1,u+\delta)\).
- Cell \(\ell+1\bmod D\) supplies those with \(0\le w^2/N<\max(0,u+\delta-1)\).

These conventions include the empty second interval and circular wrap. Monotonicity of \(w^2\) on the nonnegative integers makes both constraints single intervals. Replace the count from a cell by zero if \(D/4\mid\ell_w\). There are at most eight values of \(\ell\) for which either cell changes, including cell zero and all roots \(w=0\). The change in the normalized coefficient at each \(u\) is at most \(16/D\).

## Interval structure within a cell

For a remaining occupied cell there is a unique valuation \(v=v_2(w)\), since \(v_2(\ell_w)=2v\), with \(E=D/4^v\ge8\). Put \(T=E/2\). Its roots \(s\bmod D\) satisfy
\[
 s^2\equiv-N\ell_w\bmod D,\qquad
 s=2^v(\pm r+jT)
\]
for one canonical odd integer \(1\le r<E/4\). Indeed two odd residues have the same square modulo \(E\) precisely when they agree up to sign modulo \(E/2\): of their sum and difference one is twice an odd integer, and the other must be divisible by \(E/2\). The converse follows by squaring. There are exactly \(g_v=4\,2^v\) root representatives modulo \(D\), even if the physical interval contains fewer roots. Cells without any modular roots have count zero.

For any given ordinary \(w\)-interval inside \([0,H)\), its count as a function of the canonical \(r\) is constant on at most
\[
 J_v=32\big(1+(H/D)2^v\big)
\]
intervals of odd \(r\). For either sign in \(\pm r+jT\), it suffices to use \(-1\le j\le\lceil H/(2^vT)\rceil+1\). For fixed \(j\) and sign the admissible canonical integers form an interval, causing at most two changes. Thus the number of pieces is at most \(1+4(H/(2^vT)+4)\), which gives the displayed bound. Cutting at the first included and first excluded integer also handles exact endpoints.

On a finite cyclic group take normalized Fourier coefficients and their sum of absolute values as the Fourier norm. The predicate that \(s\) has valuation \(v\) and canonical \(r\) in one of these pieces has Fourier norm at most \(L\). On the subgroup \(2^v\mid s\), in the variable \(s/2^v\bmod T\), it is the odd-residue mask times the sum of two disjoint interval masks for \(r\) and \(-r\). Parity has Fourier norm one. An interval mod \(T\) has Fourier norm \(\le 2+\log T\) by summing \(\min(|I|,1/(2\|j/T\|))/T\), treating \(j=0\) separately. Periodic pullback leaves the Fourier norm unchanged. Zero extension from \(2^v\mid s\) also preserves it: the coefficients acquire a factor \(2^{-v}\) and repeat \(2^v\) times. Finally \(\sum_{v:E\ge8}J_v/g_v\le W\).

## Exponential sums for adjacent cells

Write \(a\equiv hN^{-1}\pmod D\). For a one-cell term completion uses
\[
 \left|D^{-1}\sum_{s\bmod D}e((as^2+bs)/D)\right|\le G.
\]
Squaring the sum leaves only differences \(u\) with \(D\mid2au\), by linear orthogonality. For two neighboring cells the needed bound, uniform in integers \(b,b'\) and odd \(c\), is
\[
 \left|D^{-1}\sum_{\substack{s,t\bmod D\\t^2-s^2=c\bmod D}}
       e((as^2+bs+b't)/D)\right|\le K.                         \tag{3}
\]
Here \(c=-N\) for the ordered cells above.

Put \(Q=4D\). For each of the four lifts \(c'\bmod Q\) of \(c\), take \(z\) odd modulo \(Q\) and \(w=c'/z\bmod Q\). Then \(s=(z-w)/2,\ t=(z+w)/2\) are unambiguous modulo \(D\). Every original pair has exactly eight preimages over the four lifts: lift \(s,t\) independently to residues mod \(4D\) in 16 ways and put \(z=t+s,w=t-s\). The kernel of this map consists of \((0,0),(2D,2D)\); conversely each pair of odd \(z,w\) in the sum admits such lifts. In particular there are \(D\) original pairs. Each lifted complete phase is
\[
 P(z)=a(z-c'/z)^2+2b(z-c'/z)+2b'(z+c'/z)\pmod Q.
\]
Set \(j=k+1\), so \(Q=2^{2j}\). On odd residues \(z=z_0+2^j u\) one has \(P(z)\equiv P(z_0)+2^j uP'(z_0)\bmod Q\), by the geometric inverse expansion. The inner sum over \(u\bmod2^j\) vanishes unless \(2^j\mid z_0^3P'(z_0)\). The latter expression is a quartic polynomial with leading coefficient \(2a\), of valuation exactly \(1+v_h\). If \(j>1+v_h\), factor this polynomial over the algebraic closure of \(\mathbb Q_2\). A solution is within valuation at least \((j-1-v_h)/4\) of some root, since the sum of the four root-distance valuations plus the leading valuation is at least \(j\). Two integers close to that same root at that valuation agree mod \(2^{\lceil(j-1-v_h)/4\rceil}\), by the ultrametric inequality. This covers all possible \(z_0\) by at most four classes at that modulus, with repeated roots allowed.

The complete odd-\(z\) sum divided by \(Q\) therefore has magnitude at most \(4\,2^{v_h/4}D^{-1/8}\); if \(j\le1+v_h\) the same bound is trivial. Restoring the four lifts, the eightfold multiplicity and the normalization \(1/D\) costs \(4Q/(8D)=2\). The direct bound from the number of pairs is one. This proves (3).

## Completing the bounded response

At fixed \(u\), let the two regularized counts be \(b_0,b_1\). Use the exact decomposition
\[
 g(b_0+b_1)=g(0)+[g(b_0)-g(0)]+[g(b_1)-g(0)]
          +[g(b_0+b_1)-g(b_0)-g(b_1)+g(0)] .
\]
The constant has zero \(\ell\)-sum because \(D\nmid h\). Each one-cell difference has modulus at most two and vanishes unless its cell has a root. Replace a cell by the sum over its modular roots with weight \(1/g_v\) per representative. Partition the canonical roots into the pieces above, expand the interval predicates in Fourier series and apply the one-cell estimate. The phase at a neighboring cell differs only by a constant of modulus one. Together the two one-cell differences cost at most \(4WLG\).

The last bracket vanishes if either count is zero, and has modulus at most four. Replace each candidate pair of cells by the sum over its root representatives with weight \(1/(g_v g_{v'})\). On each rectangle of the two canonical partitions the bracket is constant. Each interval predicate has Fourier norm at most \(L\); expansion introduces the linear terms in (3), and \(e(-h\ell/D)=e(as^2/D)\). Summing the rectangle bounds over all valuations gives \(4W^2 L^2 K\). The expressions agree with the original bracket also for rooted cells whose selected interval is empty. Averaging over \(u\), restoring the exceptional cells and converting to the discrete start proves (1).

Finally a single point enters and leaves a sliding window once per full turn. Since \(|g|\le1\), the total variation of the discrete response is at most \(4H\). Summation by parts gives \(|\widehat{g(C)}(h)|\le4H/(N|1-e(h/N)|)\le H/|h|\). In the balanced regime of (2), write a centered proper-factor frequency as \(h=bj\) for \(b=p\) or \(q\). Then \(H/b=O(1)\). For \(|j|\ge D^{1/10}\) use variation. For \(1\le|j|<D^{1/10}\), \(D\nmid h\) and \(2^{v_h}\le |j|\) since \(b\) is odd. Thus \(K\ll D^{-1/10}\) and \(G\ll D^{-9/20}\), while \(W,L=O(1+\log D)\). This proves the claimed uniform bound.
