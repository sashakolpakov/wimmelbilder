# The contribution of short fundamental Pell units to the original public match count

Fix a semiprime \(N=pq\) with distinct odd primes. Use the original public endpoint, Gaussian lift, and height-capped catalogue. For every fixed valid endpoint, the conditional probability of a nonempty catalogue with squarefree lift and fundamental negative Pell denominator \(b\le U\) is bounded by (7) below. In particular, at quarter-scale catalogue height, the contribution with \(b\le Y^{1-\eta}\) is polynomially small in \(N\) for each fixed \(0<\eta<1\), where \((Y,2Y]\) is the lift window. The bound covers matches made by any allowed odd power of the fundamental unit.

## Public branch data

Use \(Q=8N\), \(X=Q^{c_0}\), \(Y=X^2\), where the fixed \(c_0\ge32\) is already supplied by the Gaussian lift. Write \(k_0\) for the public residue of the lifted integer \(k\). On each fixed valid public endpoint the uncapped first-success sampler returns \(Y<k\le2Y\), \(k\equiv k_0\pmod N\), with pointwise atom bound
\[
                       \Pr(k)\le A_N=3072Q(\log X)^2/Y .                \tag{1}
\]
This uses the exact law and favorable-class premise of the [Gaussian atom bound](variable-gap-order-and-incidence-2026-12-04/evidence/gaussian-lift-atom-and-pell-height-reduction.md). That bound already prices the nonsquarefree branch by \(A_N X\). All probabilities below are conditional on the given pre-lift public endpoint. No subsequent survival conditioning is used.

For a squarefree \(k\), a catalogue match supplies a norm-minus-one element
\[
             (x+v\sqrt{k})/2=A+B'\sqrt{k}\in\mathbb Z[\sqrt{k}],
             \qquad A=x/2,  B'=v/2>0 .                                \tag{2}
\]
Here \(x\) is one of \(M,M+k,h\), with \(h=(M^2+kM+4)/k\) and \(M\equiv m\pmod N\). Thus \(A\) has one of three fixed residues
\[
       A_1^*=m/2,
       \qquad A_2^*=(m+k_0)/2,
       \qquad A_3^*=(m^2+k_0m+4)/(2k_0) .                            \tag{3}
\]
The residues \((A_i^*)^2+1\) are units. For the first two branches this follows from the valid endpoint conditions on \(m^2+4\) and \((m+k_0)^2+4\). For the third use the exact identity \((M^2+4)((M+k)^2+4)=k^2(h^2+4)\) and the same conditions. Since \((B')^2=((A_i^*)^2+1)/k_0\) modulo \(N\), \(B'\) is also a unit. These arguments use the [complete three-branch catalogue](variable-gap-positive-word-menu-2026-12-04/variable-gap-complete-pell-field-catalogue.md) and the [existing trace formulas](variable-gap-order-and-incidence-2026-12-04/evidence/variable-gap-pell-branch-character-and-collision.md).

Write \(\varepsilon=a+b\sqrt{k}>1\) for the positive fundamental generator of this quadratic field modulo sign. The presence of (2) implies that its norm is minus one and (2) is \(\varepsilon^j\) for some positive odd \(j\). Here \(a,b\) are positive integers since \(k\equiv2\pmod4\) and \(k\) is squarefree. For numerical bit-height cap \(B_{\rm cap}\), the catalogue guarantees \(x\le2^{2B_{\rm cap}+3}\). The unit in (2) is less than \(x+1\), and \(\varepsilon>\sqrt{Y}\). Consequently
\[
             1\le j\le L=\left\lfloor
                  \frac{2\log(2^{2B_{\rm cap}+3}+1)}{\log Y}\right\rfloor .    \tag{4}
\]
If \(L=0\) no match is possible in the squarefree branch. The coefficient of \(\sqrt{k}\) in \(\varepsilon^j\) is an integer multiple of \(b\), by binomial expansion, so \(B'\) being a unit implies \(\gcd(b,N)=1\).

## Counting fundamental residue pairs

Fix one branch and \(j\). The rational coordinate of \(\varepsilon^j\) is \(P_j(a)\), where \(P_0(T)=1\), \(P_1(T)=T\), and \(P_{j+2}(T)=2T P_{j+1}(T)+P_j(T)\). This follows by writing it as half the sum of the \(j\)-th powers of the two conjugates, whose sum is \(2a\) and product is \(-1\). For \(j\ge1\), the polynomial has degree \(j\) and leading coefficient \(2^{j-1}\). Its reduction modulo each prime dividing \(N\) therefore has at most \(j\) roots at the specified target. By CRT there are at most \(j^2\) possible \(a\bmod N\). For each such residue, \(b^2\equiv(a^2+1)/k_0\pmod N\) gives at most four residues for \(b\), with only units retained. In particular there are at most \(4j^2\) pairs.

The original endpoint also guarantees that \(k_0\) is a square modulo each prime. This permits a finer count using the split algebra \(\mathbb F_\ell[Z]/(Z^2-k_0)\) over either local field \(\mathbb F_\ell\). Its norm-one group is cyclic of order \(\ell-1\). For any specified norm-minus-one output, two norm-minus-one solutions of the \(j\)-th power equation have ratio in the \(j\)-torsion of that group. The output (2) has at most four residue pairs under (3), since it has fixed rational coordinate and its second coordinate solves one square equation modulo each prime. It follows that the number of input pairs for one branch and exponent is at most \(4\gcd(j,p-1)\gcd(j,q-1)\). This is a count for analysis. No modular roots or orders are acquired by the argument.

Count the union of eligible residue pairs \((a\bmod N,b\bmod N)\) over all branches and positive odd \(j\le L\), requiring \(b\) to be a unit modulo \(N\). If its size is \(D\), we have
\[
             D\le12\sum_{\substack{1\le j\le L\\j\ {\rm odd}}}
                         \gcd(j,p-1)\gcd(j,q-1)\le12 L^3 .               \tag{5}
\]
A pair arising in multiple branches or powers need only be counted once.

## Counting integers above each eligible pair

Fix a pair \((a_0,b_0)\bmod N\) from this union. For each positive \(b\le U\) in the second residue class, the requirements \(a^2-kb^2=-1\) and \(Y<k\le2Y\) leave an interval of length at most \(2b\sqrt Y\) for \(a>0\), and \(a^2\equiv-1\pmod{b^2}\). The latter congruence has at most \(2^{\omega(b)}\le\tau(b)\) roots. Indeed each odd prime power admits at most two by simple lifting, and an even \(b\) admits none modulo four. Include \(b=1\) with its single residue. Since \(b_0\) is a unit, each allowed root together with \(a\equiv a_0\pmod N\) gives one progression modulo \(Nb^2\). Thus the number of possible positive \(a\) above that \(b\) is at most \(\tau(b)(1+2\sqrt Y/(Nb))\), with \(k\) determined by \((a,b)\).

Apply the divisor hyperbola in the single denominator residue class. For \(b\equiv b_0\pmod N\) every divisor is a unit, and the complementary divisor of each choice of small divisor occupies one residue class. Counting through \(d\le\sqrt U\) and using the divisor pairing gives
\[
 \begin{split}
  \sum_{\substack{b\le U\\b\equiv b_0\ (N)}}\tau(b)
     &\le2\sum_{d\le\sqrt U}\left(\frac{U}{dN}+1\right)
       \ll \frac{U\log(2U)}{N}+\sqrt U,\\
  \sum_{b\le U}\frac{\tau(b)}{b}
     &\le\left(\sum_{d\le U}\frac1d\right)^2\ll\log^2(2U).
 \end{split}                                                            \tag{6}
\]
In the first inequality the count before relaxing the sum ranges over unit divisors only. The relaxed sum bounds it regardless of \(b_0\). Apply (6) for each pair before summing over the union (5). Every successful squarefree \(k\) with fundamental denominator at most \(U\) supplies a counted pair of positive integers. Counting all such solutions only increases the number of eligible integers \(k\).

Multiplying by the actual atom bound (1), we obtain, uniformly in the public history,
\[
 \Pr(\text{squarefree nonempty catalogue with } b\le U)
   \ll D(\log X)^2\left(
           \frac{\log^2(2U)}{\sqrt Y}
          +\frac{U\log(2U)}{Y}
          +\frac{N\sqrt U}{Y}\right) .                                 \tag{7}
\]
Here \(U\ge1\), and the absolute implied constant does not depend on \(j,U\), the residue pair, or the original label. The denominator residue restriction avoids multiplying the middle term by \(N\). The output atom bound already accounts for both prime-product branches and their rejected trials. It is valid to disregard squarefreeness and the prime-factor shape during the integer count, as (7) is an upper bound and the final transfer concerns the actual lift law.

## Consequences at quarter height

Let \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(B_{\rm cap}\le\exp(KQ_N)\) for fixed \(K>0\). Then \(D\le\exp(3KQ_N+O(1))\), and \(Y=(8N)^{2c_0}\). For \(U=Y^{1-\eta}\), \(0<\eta<1\) fixed, the three powers of \(Y\) in (7) are \(Y^{-1/2}\), \(Y^{-\eta}\), and \(Y^{-1/2-\eta/2+1/(2c_0)}\), apart from subpowers. Thus this part of the public match probability is at most \(N^{-\delta+o(1)}\) for a \(\delta>0\) depending only on \(c_0,\eta\). In particular it includes every squarefree lift with \(\log\varepsilon\le(3/2-\eta)\log Y\), since \(b=(\varepsilon+\varepsilon^{-1})/(2\sqrt{k})\le\varepsilon/\sqrt Y\). The repeated-prime lift contribution is also polynomially small by (1) and the separate \(A_N X\) bound.

More finely, take \(U=Y\exp(-A Q_N)\) with fixed \(A>3K\). The first and last terms in (7) remain polynomially small in \(N\), and the middle term is at most \(\exp(-(A-3K)Q_N+O(\log\log N))\). Since the public bound is pointwise, it also bounds the contribution of these short denominators after intersecting with any further condition on the original record. In particular, for a proposed joint catalogue lower bound \(\exp(-H Q_N)\) at the stated cap, choosing \(A>3K+H\) shows that it must get its main contribution from the remaining squarefree lifts with larger fundamental denominator. Earlier exits would be a separate route to an overall success bound.

The bound leaves those larger fundamental denominators open. It gives neither a positive public matching probability nor a bound on all earlier factor exits. The saved-root law was not used or changed. The all-input quarter-exponent goal remains open.
