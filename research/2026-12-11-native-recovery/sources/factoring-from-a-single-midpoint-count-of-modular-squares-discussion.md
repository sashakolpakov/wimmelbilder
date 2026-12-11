# Factoring from a single midpoint count of modular squares

For odd \(m\), let \(A(m)=\#\{x\bmod m:[x^2]_m<m/2\}\), with \([\,]_m\) the least nonnegative residue. A randomized polynomial-time oracle algorithm using exact \(A\) completely factors any positive integer \(N\). All query moduli are odd and have \(O(\log(2N))\) bits. The same holds if the only oracle counts the \(x\bmod m\) with \([x^2]_m\) even. Both counts include every solution of \(x^2=0\bmod m\). They count each input \(x\) once. The only oracle parameter is the modulus.

This refines the [factoring reduction using fixed dyadic counts](/tmp/factoring-from-fixed-dyadic-counts-of-square-residues-discussion.md). A pair of real quadratic characters supplies the lower bound for its recovery of individual prime characters.

## The midpoint identity

Let \(Z_m=\#\{x\bmod m:x^2=0\bmod m\}\). The square wave with value zero at its jumps has Fourier series \(4\sum_{a\ge1,\ a\ {\rm odd}}\sin(2\pi a u)/(\pi a)\). The only jump attained modulo odd \(m\) is zero. With \(G_m(a)=\sum_{x\bmod m}e^{2\pi i a x^2/m}\), this gives
\[
 S(m)=2A(m)-m-Z_m
    =\frac4\pi\sum_{a\ge1,\ a\ {\rm odd}}\frac{\operatorname{Im}G_m(a)}a
    =\sum_{d\mid m,\, d\equiv3\bmod4}v_d,\qquad
 v_d=\frac{4\sqrt d}{\pi}\left(1-\frac{(2/d)}2\right)L(1,(\cdot/d)).
\]
Indeed for \(g=(a,m)\), \(d=m/g\), the odd-modulus Gauss evaluation is \(G_m(a)=g\epsilon_d\sqrt d\,(a/g\mid d)\), with \(\epsilon_d=1\) or \(i\) according as \(d=1\) or \(3\bmod4\). Substituting \(a=gk\) in the imaginary part leaves the sum over odd \(k\) of \((k/d)/k\), giving the factor at 2. One may start with symmetric Fourier partial sums. There are finitely many divisor strata and each surviving nonprincipal periodic character sum converges at one.

For \(d=n f^2\), \(n\) squarefree and \(n\equiv3\bmod4\), we have
\[
          v_{nf^2}=v_n f\prod_{q\mid f,\,q\nmid n}(1-(q/n)/q).
\]
Every \(v_d\) is a positive integer. At \(n>3\), \(v_n=(4-2(2/n))h(-n)\), and \(v_3=2\), by the imaginary quadratic class-number formula at fundamental discriminant \(-n\). Multiplication by \(f\) clears the displayed Euler denominators. [Dirichlet class-number formula, §4.5](https://dms.umontreal.ca/~andrew/Courses/Chapter4.pdf#page=10)

Only moduli \(m=sM^{2j}t^a u^b\) are queried, \(j=1,2\), with \(s\in\{1,3,5,7\}\) coprime to the remaining input \(M\) and zero, one or two distinct known auxiliary primes \(t,u\) coprime to \(2sM\), \(0\le a,b\le2\). Hence \(Z_m=M^j t^{\lfloor a/2\rfloor}u^{\lfloor b/2\rfloor}\), omitting unused primes. This covers every multiplicity in \(M\).

For \(W=sM^{2j}\), \(t\nmid W\), the law gives \(v_{dt^2}=(t-(t/d))v_d\). In \(S(Wt^2)-S(Wt)\) the divisors of \(t\)-valuation zero and one cancel, leaving exactly \(dt^2\) with \(d\mid W\), \(d\equiv3\bmod4\). Consequently \(tS(W)+S(Wt)-S(Wt^2)\) inserts \((t/d)\). Two distinct primes insert their product since \((t/(du^2))=(t/d)\). The [one- or two-prime progression algorithm](/tmp/rational-artin-symbols-from-prime-pairs-and-cyclotomic-jacobi-products-discussion.md) with disjoint bands above \(2W\) realizes any prescribed unit \(c\bmod W\) as the product of its selected prime residues, with polynomial expected bit work and prime bit lengths \(O(\log(2W))\). We therefore obtain
\[
                      F_W(c)=\sum_{d\mid W,\,d\equiv3\bmod4}(c/d)v_d
\]
with at most nine midpoint counts.

## Two real twists for each residue class

Put \(L=\lceil\log_2(16M)\rceil\). As in the dyadic reduction, trial-divide to a sufficiently large absolute constant times \(L^{40}\), and use primality and perfect-power tests. At \(s>1\) take half the difference of the values of \(F_{sM^{2j}}\) at lifts of \(x\) with signs \(+1\) and \(-1\) at \(s\) and the same residue modulo \(M^{2j}\). This keeps precisely the terms containing \(s\). At \(s=1\) use the untampered value. Divide by \(M^j\) to obtain a function with frequency \((x/n)\) for squarefree \(n\mid M\), \(sn\equiv3\bmod4\). Its normalized coefficient is \(v_{sn}\) times a product over primes \(p^a\parallel M\) divided by \(M^j\). The factor before normalization is
\[
 \frac{p^{ja}-1}{p-1}\quad(p\mid n),\qquad
 \frac{(p-z)p^{ja}+z-1}{p-1}\quad(p\nmid n),\qquad z=(p/(sn)).
\]
In the second expression \(z=\pm1\). Hence each coefficient is positive and comparable to \(v_{sn}/n\) uniformly in the multiplicities, since the local relative errors are \(1+O(1/p)\) and \(\sum_{p\mid M}1/p\le L/\min_{p\mid M}p\).

Add the functions for \(s=1,5\) to treat \(n\equiv3\bmod4\); add those for \(s=3,7\) to treat \(n\equiv1\bmod4\). Every resulting coefficient is \(O(L/\sqrt n)\) by elementary periodic partial summation in the character formula. For each prime \(p\mid M\), the corresponding singleton coefficient is \(\gg L^{-4}/\sqrt p\). To prove this, take the two characters \(\chi_1,\chi_2\) of the pair \(sp,s'p\) appropriate to \(p\bmod4\). Their product is induced by the fixed nonprincipal character \((\cdot/5)\) or \((\cdot/21)\) with the Euler factor at \(p\) removed. For \(\sigma>1\),
\[
       \zeta(\sigma)L(\sigma,\chi_1)L(\sigma,\chi_2)L(\sigma,\chi_1\chi_2)\ge1 .
\]
The logarithmic prime-power coefficients have sign given by \((1+\chi_1(q)^k)(1+\chi_2(q)^k)\ge0\), including the deleted primes. The last \(L\)-function is bounded above by an effective absolute constant for \(1<\sigma\le2\). Thus at \(1+\delta\) the larger of the two single-character \(L\)-values is \(\gg\sqrt{\delta}\). Both derivatives are \(O(L^2)\) down to one, by summing through the period and partial summation thereafter. With \(\delta=L^{-8}\) the change is \(O(L^{-6})\). This proves the effective lower bound after absorption of finitely many small cases into the trial cutoff. Positivity allows addition of the two functions without identifying which twist gives the lower bound.

## Recovering a divisor

These two functions at \(j=1\) meet precisely the hypotheses of the [fingerprint and character-recovery argument](/tmp/factoring-from-fixed-dyadic-counts-of-square-residues-discussion.md). In detail, subtract values at \(x,cx\) and divide by two. If \(p_*\) is the smallest prime with \((c/p_*)=-1\), the total mass of all surviving terms with at least two prime factors is
\[
 \ll \frac{Lr}{\sqrt{p_*}}\left(e^{r/\sqrt P}-1\right),
 \qquad r=\omega(M)\le L,\qquad P=\min_{p\mid M}p .
\]
This is smaller than one hundredth of the singleton coefficient at \(p_*\). On \(O(\log L)\) independent uniform unit tests, the fingerprints of the \(r\) prime characters are all distinct with high constant probability. The Walsh transform gathers terms of each fingerprint using only polynomially many evaluations. Choose the largest absolute bucket at \(x=1\) across both parity functions. It contains one singleton that dominates the entire surviving remainder. At arbitrary \(x\), the nearer of the two signed values at 1 gives that prime's Legendre symbol exactly. To discover the next prime character, correct a fresh unit to positive signs on all previous characters by binary linear algebra. On the good event the remaining signs are independent fair bits. The polynomial caps and restart on an unverified factor are as in the linked proof.

After obtaining the separate sign rules, form \(c\) negative at one selected \(p\) and positive at every other input prime. At \(j=2\) take the same differences at \(1,c\), dividing by two and undoing the normalization \(M^2\). All terms that remain contain \(p\). In its matching parity the answer is a positive integer, since it contains the positive singleton. Its terms share the factor
\[
                1+p+\cdots+p^{2a-1},\qquad p^a\parallel M ,
\]
which is divisible by \(p+1\). Try the positive candidates from both parities. For a multiple of \(p+1\), a random quadratic norm-one group and its ordinary power and 2-adic gcd tests give a verified split with positive absolute probability, as proved in the dyadic reduction. This works at repeated prime factors. Independent restarts and recursion yield complete factorization. All auxiliary moduli maintain the constant-factor bound on input bit length.

## Counting even least residues

For \(E(m)=\#\{x\bmod m:[x^2]_m\ {\rm even}\}\), put \(y=[2^{-1}x^2]_m\). Then \([x^2]_m=2y\) if \(y<m/2\), and \(2y-m\) otherwise. Thus \(2E(m)-m-Z_m\) has the same square-wave expansion with the Gauss sum evaluated at \(2^{-1}a\) in place of \(a\). Its weight at \(d\) is \((2/d)v_d\). Since \(t^2\) leaves this sign unchanged, the same two prime differences compute its twisted table. Evaluating the table at the residue \(2c\bmod W\) multiplies its weights by \((2c/d)\), hence gives exactly the original \(F_W(c)\). The rest of the proof applies without change to its arithmetic inputs. Computing either single count at the quarter-exponent cost remains open.

### Historical attribution

Lerch treated sums of the fractional parts of quadratic residues in 1898. His arbitrary-numerator sawtooth formula and its half-shift evaluation already give the midpoint identity, including the correction at integral arguments. Schinzel gives an all-modulus form of the corresponding first-moment identity. The algorithm above uses auxiliary twists and divisor recovery. [Lerch, printed pp. 4–7](https://www.dml.cz/manakin/bitstream/handle/10338.dmlcz/501510/Lerch_01-0000-139_1.pdf#page=5) [Schinzel, Corollary 1](https://dml.cz/bitstream/handle/10338.dmlcz/120576/ActaOstrav_10-2002-1_12.pdf#page=2)
