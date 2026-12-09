# Divisor heat sums from scored residue lists

Let \(n\ge2\) and prescribe an operand class \(x=r\bmod J\), with \(J\ge1\). Supply pairwise coprime integers \(V_i\ge2\) coprime to \(nJ\), and assume \((n,J)=1\). At position \(i\) give a list of distinct residues \(a\bmod V_i\) and positive rational scores \(w_{ia}\). Unlisted residues have score zero. The desired positive divisors \(x\mid n\) satisfy
\[
             \sum_i w_{i,x\bmod V_i}\ \ge T ,
\]
where \(T>0\) is rational. This permits errors at unknown positions. The scores and moduli may depend on the input. Write
\[
 \ell_i=\log_2 V_i,\qquad C=\sum_{i,a} w_{ia}^2/\ell_i,\qquad G=T^2/C .
\]
If every list is empty, or \(T>\sum_i\max_a w_{ia}\) with empty maxima taken as zero, return the empty list. Otherwise **all** qualifying divisors, including endpoints when eligible, can be listed in deterministic bit work
\[
              \left(1+\frac{n^{1/4}}{J\,2^G}\right)
                 \operatorname{poly}(\text{written input length}).
 \tag{1}
\]
The algorithm builds one polynomial lattice per interval of progression indices. It allows composite moduli, arbitrary rational score ratios and a variable number of positions. An additional physical cutoff on either operand can be checked by exact division for each listed divisor.

Weighted agreement and lattice decoding for the Chinese remainder code are due to Guruswami, Sahai and Sudan. We use their divisibility argument together with the unknown-divisor condition and the scale for an interval in one operand residue. Here different symbols at the same position can have different scores. [Guruswami, Sahai and Sudan, §3](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf#page=5) · [Mixed divisor and polynomial congruences](divisor-windows-for-polynomial-residue-rows.md) · [Exact-length divisor windows](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

## One lattice for all agreement patterns

Let \(L=\operatorname{bitlen}(n)\), and fix \(2^h\le x<2^{h+1}\), clipped to \(1\le x\le n\). Let \(s\) denote the number of written score entries. Take \(B=4+L+s+\sum_i\operatorname{bitlen}(V_i)\) and \(D\) the least multiple of \(L\) at least \(100B^2\). Write \(m=Dh/L\). For each entry put \(\lambda_{ia}=T w_{ia}/(C\ell_i)\). The identities
\[
 \sum_{i,a}\ell_i\lambda_{ia}^2=G,\qquad
 \sum_{i\text{ hit}}\ell_i\lambda_{i,a_i}\ge G
 \tag{2}
\]
hold in the second case at every qualifying divisor, where a hit means its residue \(a_i\) occurs in that list. By Cauchy–Schwarz applied to the largest score per position, \(G\le\sum_i\ell_i\le B\). Choose integers \(v_{ia}\) with \(D\lambda_{ia}-2\le v_{ia}\le D\lambda_{ia}\) and \(v_{ia}\ge0\). One can use a nonnegative lower enclosure to absolute error less than \(1/D\), then floor the scaled value. Since \(\lambda_{ia}\le\sqrt B\), all multiplicities are polynomial in \(B\). The scores can first be divided, together with \(T\), by the largest positive score. Thereafter \(C\ge1/\max_i\ell_i\) and \(T\le s\), so rational interval arithmetic and ordinary logarithm evaluation give these guards and an enclosure of \(G\) of width \(1/4\) in polynomial bit work.

Partition the progression into blocks of \(X\) consecutive indices, with \(X\) a power of two comparable to \(2^{h^2/L+G}\). Let \(G_-\le G\) be its lower enclosure. Use \(\max(0,\lfloor h^2/L+G_-\rfloor-5)\) as the binary exponent of \(X\). Thus for \(X>1\), \(\log_2 X\le h^2/L+G-5\), and in all cases \(X\ge 2^{h^2/L+G}/128\). For \(X=1\) test the single word directly. Otherwise write \(x=x_0+Ju\), \(0\le u<X\) on this block. The inverse of \(J\) exists modulo \(n\) and each \(V_i\).

Form a lattice of integer polynomials \(Q\) of degree less than \(D\). Write \(Q^{[k]}(z)\) for the coefficient of \(t^k\) in \(Q(z+t)\). At \(z=-x_0 J^{-1}\bmod n\), impose
\[
                Q^{[k]}(z)=0\bmod n^{m-k},\qquad 0\le k<m .
\]
At \(z=(a-x_0)J^{-1}\bmod V_i\), impose \(Q^{[k]}(z)=0\bmod V_i^{v_{ia}-k}\) for \(0\le k<\min(v_{ia},D)\). Each is a homogeneous linear congruence in the coefficients. The full-rank intersection has index at most
\[
               n^{m(m+1)/2}
                 \prod_{i,a} V_i^{v_{ia}(v_{ia}+1)/2}.
 \tag{3}
\]
Indeed the index is the size of the image of the joint residue map, bounded by the size of its codomain. Smith or Hermite form on the linear system with one slack variable per congruence gives a basis in polynomial bit work. This uses the written moduli and does not require differences of allowed residues to be units.

At an actual divisor \(x\) the first center \(z\) is congruent to \(u\bmod x\). Its Taylor expansion makes \(Q(u)\) divisible by \(x^m\). For every hit position, the local expansion similarly gives divisibility by \(V_i^{v_{ia_i}}\). This also holds if \(v_{ia_i}>D\), since higher Taylor coefficients vanish. All these divisors from different positions and \(x\) are pairwise coprime.

Scale coefficient \(k\) by \(X^k\) and apply LLL. Put \(I\) equal to the right side of (3). The resulting nonzero polynomial satisfies
\[
 |Q(u)|\le \sqrt D\,2^{(D-1)/4}\,X^{(D-1)/2} I^{1/D}\qquad(0\le u<X).
\]
To compare this bound with \(x^m\prod_{\rm hits}V_i^{v_{ia_i}}\), take binary logs. The terms contributed by \(n^{m(m+1)/2}\), the \(h^2/L\) part of \(\log_2 X\) and \(x^{-m}\) sum to at most \(h/2-h^2/(2L)\). For the other local terms use
\[
 \sum_{i,a}\frac{v_{ia}(v_{ia}+1)}{2D}\ell_i
       \le DG/2+\tfrac12\sum_{i,a}\lambda_{ia}\ell_i,\qquad
 \sum_{\rm hits} v_{ia_i}\ell_i \ge DG-2B.
\]
Together with the \(G\) part of \(\log_2 X\) this leaves at most \(\tfrac12 B^{3/2}+2B\), since (2) and \(\sum_{i,a}\ell_i\le B^2\) bound the linear sum by \(B^{3/2}\). The full log ratio is at most
\[
     \tfrac12\log_2 D+(D-1)/4-5(D-1)/2 + L/2+B^{3/2}/2+2B<0 .
\]
Consequently \(Q(u)=0\) as an integer. Extract its integer roots by factoring over the rationals and verify the block, divisor and rational score conditions exactly. The degree bounds the number of candidate roots per block. The number of blocks per length is \(O(1+2^{h-h^2/L}/(J2^G))\), and \(h-h^2/L\le L/4\), proving (1). Using a progression in consecutive indices works for even \(n\) as well.

For the criterion requiring membership at **all** positions, with \(d_i>0\) listed residues at \(i\), one can use \(\lambda_{ia}=1/d_i\) directly. At a successful divisor both sums in (2) are \(\sum_i\ell_i/d_i\). This gives the effective stride \(J\prod_i V_i^{1/d_i}\) and only requires checking the written memberships. For example, two choices at each of \(k\) moduli describe \(2^k\) joint assignments. The calculation charges the \(2k\) entries and the actual block count.

## Application to sharp divisor heat sums

Use \(N,M,E,b,P,A_0,J\) from the [sharp heat-sum proof](sharp-divisor-heat-sums-in-supplied-operand-residues.md), with \(J\mid M\). Include the scored test on \(x\) in that sum. The same truncation keeps \(1+O((N/M)\sqrt{P/E})\) neighbor products \(n=N+jM\). For example, if each \(V_i\mid M\) and \((V_i,J)=1\), these products are all units modulo \(V_i\). Apply (1) to each one (check \(n=1\) directly), sum the verified marks \(x\), then use the same precision for its heat weight. Additional filtering can only reduce the absolute tail bound. Thus the bit cost is
\[
 \left(1+\frac NM\sqrt{\frac{P}{E}}\right)
 \left(1+\frac{N^{1/4}}{J2^G}\right)\operatorname{poly}(\text{written input length},b+1).
\]
If an external \(V_i\) does not divide \(M\), the same price holds if all retained \(n\) are coprime to the external moduli. In general check gcds per retained \(n\); a failing product can use the unfiltered \(J\)-class divisor listing and then the exact score test, at \(O((1+N^{1/4}/J)\operatorname{poly})\) for that product. At isolating order only \(n=N\) is retained, so one may freely use external coprime moduli. A list on the other operand \(y\) converts for any unit \(n\) to a list on \(x\) by \(a\mapsto n/a\bmod V_i\) for unit entries; nonunit entries can be dropped. These are absolute-error computations.

## What follows from the product residues alone

Consider any choice of scores on unit residues for which the following guarantee has been proved. For every tuple of units \(a_i\bmod V_i\), at least one of the tuples \((a_i)_i\), \((N/a_i)_i\) has total score at least \(T\). Here \((N,\prod V_i)=1\). Even input-dependent tables satisfying this full Cartesian guarantee have
\[
       G\le S+\kappa,\qquad
       S=\sum_i\frac{\ell_i}{\varphi(V_i)},\qquad
       \kappa=\max_i\frac{\ell_i}{\varphi(V_i)}.
 \tag{4}
\]
Choose the \(a_i\) independently and uniformly among the units. Write \(A,B'\) for the two total scores. At position \(i\) both scores have mean \(\mu_i\) and variance \(\sigma_i^2\), since the partner map is a permutation. Decompose \(C=C_0+C_1\), where \(C_0=\sum_i\varphi(V_i)\mu_i^2/\ell_i\) and \(C_1=\sum_i\varphi(V_i)\sigma_i^2/\ell_i\), using zero for every unlisted unit. Cauchy–Schwarz gives \(\sum_i\mu_i\le\sqrt{S C_0}\). Independence across positions and the equal marginals give \(\mathbb E(A-B')^2\le4\sum_i\sigma_i^2\le4\kappa C_1\). Therefore \(T\le\mathbb E\max(A,B')\le\sqrt{SC_0}+\sqrt{\kappa C_1}\le\sqrt{(S+\kappa)C}\), as claimed.

In fact \(2^G=O(1+\log_2\prod_i V_i)\) for this guarantee. Let \(V=\prod_i V_i\). For \(p^e\parallel V_i\), one has \(\varphi(V_i)\ge p^{e-1}(p-1)\) and \(e\le p^{e-1}\). Hence \(S\le\sum_{p\mid V}\log_2 p/(p-1)\). Replacing \(p-1\) by \(p\) costs at most the finite absolute constant \(\sum_{k\ge2}\log_2 k/[k(k-1)]\). Take \(B_0=\lceil\log_2 V\rceil\). Then
\[
   B_0\sum_{p\mid V}\frac{\log_2 p}{p}
     \le \log_2(B_0!)+\log_2 V
     \le B_0\log_2 B_0+B_0 ,
\]
by counting the multiples of \(p\) up to \(B_0\). Also \(\kappa=O(1)\) since \(\varphi(v)\ge\sqrt{v/2}\), obtained prime power by prime power with only a possible loss at \(2\). This proves the estimate. The variance term matters: at a single modulus for which the partner map has no fixed points, score one on just one member of each orbit. Every pair has a member scoring one, and \(G=2\ell_1/\varphi(V_1)\).

The tested score of an actual divisor can exceed this minimax threshold. Equation (4) concerns the gain \(2^G\) justified by allowing every compatible pair of unit tuples. Extra arithmetic information about which tuples occur for the given \(N\) can change the guarantee. For a single ternary prime power the only internal ternary modulus in a pairwise coprime family is one power of three. At isolating order the external moduli offer further choices, whose arithmetic bias still needs to be established.
