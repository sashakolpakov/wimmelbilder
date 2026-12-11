# Factoring from fixed dyadic counts of square residues

A randomized polynomial-time oracle algorithm completely factors an odd integer \(N\) using exact counts of the residues \(x\bmod m\) for which \([x^2]_m/m\) lies in a specified interval with endpoints among \(0,1,1/16,3/16,\ldots,15/16\). Here \([\,]_m\) denotes the least nonnegative residue. Every query modulus has \(O(\log(2N))\) bits. The expected query count and the expected cost outside the oracle are polynomial in \(\log(2N)\), at arbitrary prime-factor balance and multiplicities. The algorithm verifies all factors. This preserves a uniform \(\exp(O((\log m)^{1/4}(\log\log m)^{3/4}))\) counting cost, if available.

Different roots of the same square residue are counted separately. The proof uses only the sum \(H(m)\) of the counts with prescribed Gaussian weights. Computing this sum remains an open input to the reduction.

## The observable and its twists

Choose the dyadic quartic character \(\nu\) of modulus 16 in the [Gaussian-coordinate formula](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md), for which \(\nu(a)(a/m)\) is odd and \(\nu^2=\chi_8\). The phase for \(d\equiv m\bmod4\) is fixed there. By the [finite Gauss-sum calculation](/tmp/rumor-quadratic-gauss-replacement-and-divisor-field-corrections-audit.json),
\[
 H(m)=\sum_{d\mid m,\, d\equiv m\bmod4}w_d
 =\frac{(-1/m)}{2\nu(m)}\sum_{x\bmod m}\sum_{b=1,3,\ldots,15}
       \overline{\nu(-b)}\big(1-2\{[x^2]_m/m+b/16\}\big).
\]
The inner sum has zero slope between its eight jumps since the character coefficients sum to zero. Odd \(m\) excludes equality at a jump. The interval weights are computable Gaussian rationals.

For any unit \(c\bmod W\), the [auxiliary-prime construction](/tmp/auxiliary-prime-twists-and-square-class-projections-of-quartic-divisor-sums-discussion.md) computes
\[
 F_W(c)=\sum_{d\mid W,\,d\equiv W\bmod4}(c/d)w_d.
\]
It uses at most nine exact \(H\) calls with \(O(\log(2W))\)-bit arguments and polynomial expected arithmetic cost. In brief, for a prime \(t\equiv1\bmod16,\ t\nmid W\), the difference \(tH(W)+H(Wt)-H(Wt^2)\) inserts \((t/d)\). Two distinct auxiliary primes insert their product. A prescribed unit class modulo \(W\) has a representative of one of these two forms obtainable by prime-tested slots in disjoint polynomial-size bands, with a random first progression in the pair arm. [Thorner and Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5)

Let \(M\) be the current odd input and \(L=\lceil\log_2(16M)\rceil\). Trial-divide up to a sufficiently large effective absolute constant times \(L^{40}\). Check primality and perfect powers directly. On the remaining input \(P=\min_{p\mid M}p\) exceeds this cutoff, \(7\nmid M\), and \(r=\omega(M)\le L\).

For \(j=1,2\) obtain two functions on the units modulo \(M\). The first is \(F_{M^{2j}}/M^j\), with squarefree indices 1 modulo four. For the second, evaluate \(F_{7M^{2j}}\) at two lifts of the same unit with opposite Legendre signs at 7, average, and divide by \(M^j\). Choose the lifts equal modulo \(M^{2j}\) by CRT. This deletes all divisors containing 7 and leaves the squarefree indices 3 modulo four. Denote these functions by \(G_{j,b}\), \(b=1,3\). They have expansions
\[
 G_{j,b}(x)=\sum_{n\mid M,\,n\ {\rm squarefree},\,n\equiv b\bmod4} a_{j,n}(x/n).
\]
All values have polynomial bit length and can be treated as exact Gaussian rationals.

## Estimates uniform in the multiplicities

At \(p^a\parallel M\) put \(A=\chi_8(p)p\). By the [Euler law for square divisors](/tmp/rumor-power-input-divisor-coordinates-and-two-prime-recovery-discussion.md), the coefficient \(M^j a_{j,n}\) is \(w_n\) times a product of local factors. For \(p\mid n\) the factor is \((A^{ja}-1)/(A-1)\). For \(p\nmid n\) write \(z=\overline{\nu(p)}(p/n)\); its factor is \(((A-z)A^{ja}+z-1)/(A-1)\). Dividing each by \(A^{ja}\), the absolute values in the two cases are \(p^{-1}(1+O(1/p))\) and \(1+O(1/p)\). The former is \(|1-A^{-ja}|/|A-1|\), the latter \(|1+(1-z)(1-A^{-ja})/(A-1)|\). Since \(\sum_{p\mid M}1/p\le L/P\), multiplication gives uniform absolute constants in \(|a_{j,n}|\asymp |w_n|/n\).

For squarefree \(n\), \(|w_n|=(4\sqrt n/\pi)|L(1,\kappa_n)|\), with \(\kappa_n\) the quartic character of conductor \(16n\) in the specified phase. Periodic partial summation gives \(|w_n|\ll L\sqrt n\). At each prime index we further have \(|w_p|\gg \sqrt p\,L^{-9}\) effectively. Indeed for \(\sigma>1\) the Euler products give \(\zeta(\sigma)^3|L(\sigma,\kappa_p)|^4|L(\sigma,\kappa_p^2)|\ge1\). Each unramified prime-power coefficient in the logarithm has sign given by \(3+4\cos\theta+\cos(2\theta)\ge0\); at deleted factors only the positive zeta contribution remains. The square character is induced by the fixed \(\chi_8\) with at most the extra Euler deletion at \(p\), so its \(L\)-value at \(1<\sigma\le2\) is bounded above by an absolute constant. Thus \(|L(1+\delta,\kappa_p)|\gg\delta^{3/4}\) for \(0<\delta<1\). The derivative of the unsquared \(L\)-function has magnitude \(O(L^2)\) on \([1,2]\), summing up to \(16p\) and using partial summation with partial character sums bounded by \(16p\) on the tail. Taking \(\delta=L^{-12}\) gives a derivative error \(O(L^{-10})\), proving the lower bound for sufficiently large \(L\). The initial trial cutoff can cover the finitely many smaller inputs.

## Recovering the individual prime characters

For a unit \(c\) define \(D_{j,b,c}(x)=(G_{j,b}(x)-G_{j,b}(cx))/2\). It retains exactly the terms with \((c/n)=-1\). When \(c\) has any negative prime sign, let \(p_*\) be the smallest such input prime. Every surviving non-singleton \(n\) contains at least one negative prime. Summing the coefficient upper bound over the choice of that prime and over a nonempty set of other primes bounds the entire absolute mass of surviving non-singletons across both parities by
\[
 \mathcal E\ \le\ \frac{C Lr}{\sqrt{p_*}}
       \big(\exp(r/\sqrt P)-1\big)
      \ <\ |a_{j,p_*}|/100 .
\]
Here \(r\le L\), and the lower bound for \(P\) makes the parenthesized factor \(O(L^{-19})\). This holds for either \(j\). If \(c\) has no negative sign, both differences vanish identically.

Choose \(s=O(\log L)\) independent uniform units \(z_i\bmod M\), with \(r(r-1)2^{-s}/2<1/100\) using the known upper bound \(L\). The fingerprint \(v(p)\in\mathbb F_2^s\) has \((-1)^{v_i(p)}=(z_i/p)\). With probability at least \(99/100\) all the prime fingerprints are distinct, by CRT. Fix that event. For any \(x,c\), take the Walsh transforms
\[
 B_{b,v}(x;c)=2^{-s}\sum_{T\subseteq[s]}(-1)^{\sum_{i\in T}v_i}
 D_{1,b,c}\left(x\prod_{i\in T}z_i\right).
\]
Reduce products modulo \(M\) before evaluation. Each sum collects exactly the terms with the given parity and fingerprint surviving the difference at \(c\). Each bucket contains at most one singleton, and its total error from all other terms is at most \(\mathcal E\) for every \(x\).

Maximize \(|B_{b,v}(1;c)|\) over both parities and all labels. A zero maximum means there is no negative prime sign. Otherwise the bucket of \(p_*\) has magnitude at least \(|a_{1,p_*}|-\mathcal E\), so the maximizing bucket contains a singleton \(p\) with \(|a_{1,p}|\ge |a_{1,p_*}|-2\mathcal E\). At any unit \(x\), comparing the distances from \(B_{b,v}(x;c)\) to \(+B_{b,v}(1;c)\) and \(-B_{b,v}(1;c)\) then recovers \((x/p)\) exactly. The correct distance is at most \(2\mathcal E\); the other is at least \(2|a_{1,p}|-2\mathcal E\). Squared rational distances give exact comparisons. Save \(c,b,v\) as the evaluation rule. Each subsequent use has polynomial cost independent of how the stored \(c\) was found.

To find a new character, sample \(c\) with positive signs at all characters already found. For \(k\) stored characters, evaluate them on independent uniform units and solve a binary linear system for products furnishing the \(k\) coordinate sign vectors. Multiply a fresh unrestricted unit by the correction product for its signs. When the characters are true and distinct, translation on each fiber proves exact uniformity in the positive fiber, so all remaining prime signs are independent fair bits. If a prime remains, a new negative sign occurs with probability at least \(1/2\). Then the maximizing bucket discovers a new character.

Cap a trial at \(L\) appended characters. For each sign matrix allow \(k+t\) random columns, where \(t=\lceil\log_2(1000(L+1)^2)\rceil\), and restart on rank failure. For true independent characters the failure probability is at most \(2^{-t}\), by a union bound on nonzero binary row combinations. At each stage allow \(t\) fresh corrected units before declaring completion. On the distinct-fingerprint event the sum of the probabilities of rank failures and premature declarations is less than \(1/100\). Even an incorrect trial is capped at polynomial cost and must verify every proposed factor.

## A nonzero multiple of a local group order

When the characters have been found, construct a unit \(c\) negative precisely at one of them, using the binary system. For both parities compute the Gaussian integer \(T_b=M^2D_{2,b,c}(1)\). The averaging at 7 and the difference at \(c\) delete entire divisor strata, which proves integrality. On a correct trial every retained term has squarefree index divisible by the selected \(p\). For \(b\equiv p\bmod4\), the singleton dominates the remainder by the preceding estimate with \(p_*=p\); hence \(T_b\ne0\). Every summand before normalization has the common integer factor
\[
       1+A+\cdots+A^{2a-1}
        =(1+A)(1+A^2+\cdots+A^{2a-2}),
       \qquad A=\chi_8(p)p,\quad p^a\parallel M .
\]
Use the absolute value of any nonzero Gaussian coordinate and try both parities. At least one resulting positive integer \(E\) is a multiple of \(p-1\) for \(\chi_8(p)=-1\), or of \(p+1\) for \(\chi_8(p)=1\). Its bit length is \(O(\log(2M))\) by summing \(CL/\sqrt n\) over the squarefree divisors and multiplying by \(M^2\).

Try both an ordinary unit and a quadratic norm-one group on each positive candidate. In the ordinary group sample a uniform unit \(y\bmod M\). For the other group sample a uniform unit \(\Delta\bmod M\), then a uniform unit \(z\) of \((\mathbb Z/M)[t]/(t^2-\Delta)\) and put \(y=z/\bar z\), where \(\bar t=-t\). Norm gcd testing implements unit sampling with acceptance probability at least \(\prod_{q\mid M}(1-1/q)^2\) for the quadratic algebra. At each odd \(q\mid M\), reduction gives an independent uniform \(y\) in a cyclic group of order \(q-(\Delta/q)\) conditional on the local types. This follows from surjectivity of \(z\mapsto z/\bar z\) in the split product or quadratic finite field. In the \(p+1\) case the desired \((\Delta/p)=-1\) has probability \(1/2\).

In the correct group and local type, \(y^E=1\) at \(p\). Test \(y^{E/2^i}\), \(0\le i\le v_2(E)\), for identity at some prime supports by gcd with \(M\), using both coordinates of the difference from 1 in the quadratic algebra. If some prime residue already fails identity at \(i=0\), the gcd gives a proper factor. Otherwise conditional on all prime residues being at identity, the residues are independent uniforms in the respective \(E\)-torsion subgroups. Each is cyclic of even order, since the true \(E\) and all local group orders are even. Each possible 2-adic order of a uniform element has probability at most \(1/2\). With at least two distinct primes the local 2-adic orders differ with probability at least \(1/2\), giving a proper factor along the list. The analysis concerns residue fields only. Every gcd with a proper nonempty subset of prime supports also gives a proper divisor at arbitrary multiplicity.

Use a bounded number of attempts and check every divisor. Restart the entire trial independently if it gives none. The probability of a verified split per trial is bounded below by an absolute constant, and each trial has polynomial expected cost. Recursive splitting, perfect-power and primality tests, and verification of the final product complete the factorization. There are \(O(\log N)\) splitting nodes, and the argument sizes on each descendant stay within the claimed bound.

This proof grew out of the [projection over all input square classes](/tmp/auxiliary-prime-twists-and-square-class-projections-of-quartic-divisor-sums-discussion.md) and the [low 2-adic digits identifying inert-prime characters](/tmp/individual-inert-prime-characters-from-genus-in-quartic-divisor-sums-discussion.md). The absolute-value bounds and the difference at \(c\) allow the individual-character calculation to handle both split and inert primes at every multiplicity.
