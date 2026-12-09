# Generating pairs that satisfy the prime readings and the product constraint

On an exact labeled transcript for an odd semiprime \(N=pq\) with distinct primes, a public polynomial-time sampler can meet every observed sign for one factor, every inferred sign for the other, and their product congruence simultaneously. Its output consists of two integers in a large public range. The ordered factor pair is the unique output with both coordinates strictly between \(1\) and \(N\) on the correct parity branch of a separating transcript. Its probability in the uniform sampler is exactly \(2^k/\varphi(P)\), where \(P\) is the product of the \(k\) distinct prime addresses. Reducing both coordinates modulo \(N\) gives a joint law exponentially close to two independent uniform residues. These statements distinguish an affordable inverse of the sign data over a full period from the unresolved task of locating its short solution.

## Obtaining the transcript

Put \(H=N^4\). Condition on a good table giving exact labels \(y_i=(W_i/s)\) for a squarefree conductor \(s\mid N\), where parentheses denote the Jacobi symbol. This condition is the labeled-table guarantee. The signed mixture in the prime-address construction gives an average score and does not supply these exact labels on each draw. Use both table tags and check divisibility of every resulting candidate. On a semiprime at least one of the two distinct nonempty conductors is a prime \(p\). The symbol \(p\) below denotes that tag's conductor, without any requirement on the order of \(p,q\). [Prime-address data and the good-table guarantee](known-prime-addresses-that-separate-factor-conductors.md)

One can combine the linear-bit address bound with separation through \(H\). In the dyadic proposal retain the original public modulus \(N\) for lifting the uniform unit, set \(K=\lceil 2^{128}\log_2(2H)\rceil\), \(Y=N2^K\), and require \(W>H\). Each prime \(H<w<Y\) has accepted proposal mass \(N/(K\varphi(N)w)\). Apply the prime-interval estimates with analytic base \(H\). Since \(Y\ge H^{2^{128}}\), the unsigned harmonic sum exceeds 56. For two odd integers \(h,h'\le H\) in different squareclasses the primitive inducing character of \((\,\cdot\,/(hh'))\) has conductor at most \(H^2\). It agrees with this symbol at every retained prime. Its signed harmonic sum is at most 28. Thus the signs of the two candidates disagree with probability at least \(1/4\), including when \(h\) or \(h'\) has a square factor. The bit length and expected number of proposals per accepted row are each \(O(\log N)\). The explicit coefficient in this bit bound is large. [Uniform prime-interval estimates](linear-bit-prime-addresses-and-fixed-multipliers.md)

With \(m=\lceil64\log(2H^2/\delta)\rceil\) independent rows on the good table, a union bound gives separation of every pair of different odd squareclasses through \(H\) with probability at least \(1-\delta\). Fix such a transcript. Collapse repeated prime addresses and call the number of distinct addresses \(k\). Distinct classes still have distinct sign vectors. The count of odd squarefree integers through \(H\) is at least \(H/18\), so \(2^k\ge H/18\). In particular \(k=\Theta(\log N)\) at fixed \(\delta\), and \(\log P=O((\log N)^2)\). Counting all perfect matches in this short range, with known absolute precision, would recover their class by rounding. [Candidate count and separation proof](total-count-of-matching-squareclasses.md)

## Exact inversion over a full period

For either \(b\in\{1,3\}\), define
\[
 \eta_w=y_w(-1)^{((w-1)/2)((b-1)/2)},\qquad P=\prod_w w .
\]
Choose a unit \(a_b\bmod 4P\) whose residue modulo 4 is \(b\) and whose Legendre symbols at the \(w\)'s are \(\eta_w\). Use 1 for a positive symbol and generate a negative symbol by testing independent uniform nonzero residues. Their expected trial count is two. The Chinese remainder theorem combines these choices. For odd positive \(h\equiv b\bmod4\) coprime to \(P\), quadratic reciprocity gives the equivalence
\[
  (w/h)=y_w\ \text{ for every }w
  \quad\Longleftrightarrow\quad
  h=a_b z^2 \pmod{4P}\ \text{ for a unit }z .
\]
The local square condition at each known prime and the identity \(z^2=1\bmod4\) for odd \(z\) prove the converse membership statement. A uniform unit \(z\), sampled locally and combined by CRT, gives a uniform coset element. Each element has the same number of square roots after division by \(a_b\). The coset has size \(Z=\varphi(P)/2^k\). These operations have polynomial expected bit cost.

Take the least nonnegative representatives
\[
  U=[a_b z^2]_{4P},\qquad V=[N U^{-1}]_{4P}.
\]
They obey \(UV\equiv N\bmod 4P\). For \(s=p,\ b=p\bmod4\), \(U\) has the local signs of \(p\) and \(V\) has the local signs of \(q\), since \((V/w)=(N/w)(U/w)\) and \(V\equiv q\bmod4\). Thus the inverse graph of the coset contains \((p,q)\). If \(1<U,V<N\), the congruence and \(4P>N^2\) give the integer equality \(UV=N\). The swapped pair has a different sign vector by separation. There is exactly one such output on the correct branch, with probability \(1/Z\). Both branches can be tried without knowing \(p\bmod4\). Even the weaker test \(U\le H\) has probability exactly \(A_p/Z\) on that branch and zero on the other, where \(A_p\) counts the positive odd \(j\) with \(pj^2\le H\). All these matches have \(pj^2\equiv p\bmod4\). More generally the same one-coordinate count holds with \(s\) in place of \(p\). Since \(w>H\) and \(k\gg\log N\), both \(1/Z\) and \(A_p/Z\) are \(\exp(-\Omega((\log N)^2))\).

## The two reduced coordinates

For any fixed sign vector, either choice of \(b\), and distinct odd addresses \(w>N^4\), the sampler above satisfies
\[
 d_{\rm TV}\bigl({\cal L}(U\bmod N,V\bmod N),\ {\rm Unif}((\mathbb Z/N)^2)\bigr)
 \ \ll\ N^2\,32^k(1+\log(2P))^2/\sqrt P.                       \tag{1}
\]
Here \(N\) may be any odd integer coprime to the addresses. Separation enters only when estimating the size of the bound. The assertion concerns the pair of residues observed jointly.

Let \(b'\in\{1,3\}\) represent \(Nb^{-1}\bmod4\). Write \(U=b+4i,V=b'+4j\) with \(0\le i,j<P\). Define \(e_L(x)=\exp(2\pi i x/L)\). For \(h,l\bmod P\) let \(d\) be the product of the primes \(w\mid P\) at which at least one of \(h,l\) is nonzero. By CRT and independent uniform local coset elements,
\[
  |\mathbb E\,e_P(hi+lj)|\le16^{\omega(d)}/\sqrt d.               \tag{2}
\]
Indeed at each active \(w\) the local factor, up to a phase, is the average of \(e_w(Ax+B/x)\) over the units of one prescribed quadratic sign. The local additive coefficients absorb \(4^{-1}\), the CRT change of additive character, and the unit \(N\) on the inverse coordinate. Consequently \(A,B\) are not both zero. Expanding the sign restriction gives the sum of the untwisted complete sum and a signed quadratic twist, divided by \(w-1\). For \(AB\ne0\), the rational function \(AX+B/X\) has a simple pole, excluding Artin–Schreier type in characteristic \(w\). The mixed Weil bound with degrees \(1,2\) bounds each sum by \(6\sqrt w\). If one coefficient vanishes, the untwisted sum is \(-1\) and the quadratic sum has magnitude \(\sqrt w\), using inversion when \(A=0\). These estimates imply the local bound \(16/\sqrt w\) for the stated addresses. Inactive factors equal one. [Mérai, Shparlinski and Winterhof, Lemma 3.1](https://www.ricam.oeaw.ac.at/files/reports/22/rep22-33.pdf#page=9)

For a prescribed residue of \(U\bmod N\) the admissible \(i\)'s form an arithmetic progression of step \(N\) in \([0,P)\). Write \(F\) for its indicator and use Fourier coefficients normalized by \(1/P\). Then \(|\widehat F(0)-1/N|\le1/P\). For any divisor \(d\mid P\),
\[
 \sum_{\substack{h\in(P/d)\mathbb Z/P\\h\ne0}}|\widehat F(h)|
       \le(d/P)(1+\log(2d)).
\]
In fact at \(h=(P/d)v\) the geometric sum gives the bound \(d/(2P|vN|_d)\), where \(|\,\cdot\,|_d\) is the least absolute residue. Multiplication by \(N\) permutes these nonzero residues. The same bound holds for the indicator \(G\) of a prescribed residue of \(V\).

In \(\mathbb E[F(i)G(j)]\), the zero pair of Fourier indices differs from \(1/N^2\) by at most \(2/(NP)+1/P^2\). For each exact active support \(d>1\), both indices belong to \((P/d)\mathbb Z/P\). With \(L=1+\log(2P)\), the nonzero-pair contribution is bounded absolutely by
\[
 \frac{16^{\omega(d)}}{\sqrt d}
 \left[\frac{d^2L^2}{P^2}
       +2\left(\frac1N+\frac1P\right)\frac{dL}{P}\right].
\]
The second term accounts for the two choices of one zero index. Each bracketed contribution after division by \(\sqrt d\) is \(O(L^2/\sqrt P)\), since \(d\le P\). Summing over at most \(2^k\) divisors and then summing the pointwise errors over the \(N^2\) residue pairs proves (1).

For a fixed-confidence separating transcript obtained above, the right side of (1) is \(\exp(-\Omega((\log N)^2))\). A succession of \(T\) fresh truncated observations \((U\bmod N,V\bmod N)\), with \(b\) chosen using the transcript and past truncated observations, can therefore be replaced by independent uniform pairs with total-variation error at most \(T\) times this bound. This follows by coupling conditionally at each step. For comparable \(p,q\), the chance that one of these coordinates has a proper gcd with \(N\) in \(T\) calls is at most \(2T(1/p+1/q)\) plus the coupling error. This quantifies the cost of the direct uniform sampler and gcd tests. The full integers, the original labels and nonuniform searches for the planted short pair provide other information. Efficiently using that information to find the pair remains open.
