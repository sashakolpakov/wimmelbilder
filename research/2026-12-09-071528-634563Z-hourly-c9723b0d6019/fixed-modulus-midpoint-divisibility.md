# Factorization from a midpoint binomial decision at fixed modulus

For an odd integer \(n>1\), put \(C_u=\binom{2u}{u}\) and \(F_n(u)=[n\mid C_u]\). A verified proper divisor of every composite \(n\) can be found in expected polynomial bit work with \(O(\log n)\) expected calls to this exact bit, all at the same \(n\) and at \(0\le u<n\). The bit is also the following equality for an ordinary inclusive binomial prefix. For \(u\ge1\), symmetry gives
\[
  \sum_{k=0}^{u}\binom{2u}{k}=\frac{2^{2u}+C_u}{2},
  \qquad
  F_n(u)=
  \left[\sum_{k=0}^{u}\binom{2u}{k}\equiv 2^{2u-1}\pmod n\right].
\]
The comparison residue is obtained by modular powering. The value \(F_n(0)=0\) is known directly. Conversely, the prime factorization of \(n\) evaluates this bit deterministically in polynomial time. The earlier boundary reduction uses the residue of an alternating prefix at a list of cutoffs for distinct semiprimes. [Boundary-binomial reduction](https://github.com/sashakolpakov/wimmelbilder/blob/66179bc78a9792d21144bc576ed11d811b952f2f/notes/binomial-boundary-factor-reduction.md)

## A change between two adjacent indices gives a factor

Write \(I_-=\{0,\ldots,(n-1)/2\}\) and \(I_+=\{(n+1)/2,\ldots,n-1\}\). The left endpoint \(0\) has bit zero. The right endpoint \(n-1\) has bit one, since \(C_{n-1}/n\) is the integer \(\binom{2n-2}{n-1}-\binom{2n-2}{n}\). A one in \(I_-\) or a zero in \(I_+\) therefore supplies opposite bits within one half. Bisect the interval, retaining opposite endpoint bits, until they are adjacent. For the resulting \(v,v+1\),
\[
 (v+1) C_{v+1}=2(2v+1)C_v .
\]
If \(v+1\) and \(2v+1\) were both units modulo \(n\), the bits would agree. Within either half \(1\le v+1<n\) and \(2v+1\) skips the only possible positive multiple \(n\) in its range. At least one of the two gcds is a proper divisor.

Trial divide through \(\max(101,L^2)\), where \(L\) is the input bit length. Primality testing and exact integer-root tests handle primes and perfect powers, with recursive factorization of a composite root. It suffices to prove the density claim below for residual \(n\) with at least two distinct prime factors, all exceeding both \(101\) and the square of its current bit length \(L\).

## Carry probabilities in the two halves

For every \(p^a\parallel n\) put \(d_p=\log_p n\), so \(\sum_{p\mid n}a/d_p=1\). Write \(\Pr_-\) and \(\Pr_+\) for the uniform laws on the two halves. The local failure event \(E_p\) is \(v_p(C_u)<a\). Counting multiples in factorials gives
\[
 v_p(C_u)=\sum_{j\ge1}
 \left(\left\lfloor\frac{2u}{p^j}\right\rfloor
             -2\left\lfloor\frac{u}{p^j}\right\rfloor\right).
\]
Each summand is the outgoing carry after the lowest \(j\) digits when adding \(u+u\) in base \(p\). Call a digit strictly high if it exceeds \((p-1)/2\), and weakly high if it is at least \((p-1)/2\). A strictly high digit forces an outgoing carry. Every outgoing carry requires a weakly high digit. The formula also gives the claimed reverse algorithm by evaluating the floor sums for the supplied primes. [Granville, elementary derivation of Kummer's theorem](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)

Choose one of the eleven scales \(D_j=512\cdot2^j\), \(0\le j\le10\), for which
\[
 A(D)=\sum_{d_p\le D}a\le D/5 .
\]
Such a scale exists because \(\sum_j A(D_j)/D_j\le\sum_{p\mid n}2a/d_p=2\), by summing each geometric tail. This is a choice in the proof. Sampling uses neither the scale nor the factors. Mark the primes with \(d_p\le D\).

**The marked prime powers.** Under \(\Pr_-\), the probability that every marked \(p\) has all its first \(a\) digits strictly high is at least
\[
 \tau_D=\frac{(.49)^{D/5}}{128}. \tag{1}
\]
Under uniform residues modulo the product \(P\) of the marked prime powers, the CRT and uniform digits give probability at least \((.49)^{A(D)}\). If \(P<n\), the lower half contains complete periods modulo \(P\) covering at least \((n-P)/(n+1)>.98\) of its sites, since \(n/P>101\). This includes the empty set of marks.

If \(P=n\), use two distinct primes \(p,q\mid n\). Sample \(u\) first from all residues modulo \(n\). Expose all CRT digits except the highest digit of each of these two prime-power residues. The probability that the exposed digits satisfy their strict inequalities is at least \((.49)^{A(D)-2}\). Conditional on their values, the two free digits are independent and uniform. On the circle \(\mathbb R/\mathbb Z\), the address \(u/n\) is a fixed translate of \(x+y\), where \(x\) and \(y\) range over the grids of orders \(p,q\). Indeed, changing the highest base-\(p\) digit by one in the residue modulo \(p^a\), holding all other factors fixed, changes \(u/n\) by \((n/p^a)^{-1}/p\) modulo one, with the inverse taken modulo \(p^a\). Thus the strict inequalities select subsets \(A,B\) of densities at least \(.49\) in the respective grids.

For any fixed translated half-circle, let \(g(x)\) be the number of \(y\in B\) with \(x+y\) in it, divided by \(q\). If \(g(x),g(x')\le1/16\), the two translated half-circles for \(y\) have union of length \(1/2+\operatorname{dist}(x,x')\). Its complement has at most \(q(1/2-\operatorname{dist}(x,x'))+2\) grid sites. Therefore
\[
 \operatorname{dist}(x,x')\le 1/2-|B|/q+1/8+2/q<.16 .
\]
All such bad \(x\) lie within \(.16\) of any one of them. At least \(.49p-(.32p+2)\ge.15p\) sites of \(A\) are good. Hence the joint probability of both digit constraints and of \(u/n\in[0,1/2)\) is at least \(.15/16>1/128\) conditional on the exposed satisfying digits. Dividing the resulting joint lower bound by \(\Pr(u\in I_-)\le1\) proves (1) also when \(P=n\).

**The unmarked prime powers.** Fix one such \(p\), write \(d=d_p>D\) and \(k=\lfloor d\rfloor-2\). In either half each residue modulo \(p^k\) has probability between \(.9/p^k\) and \(1.1/p^k\), by counting sites in an interval of length at least \((n-1)/2\) and using \(p^k\le n/p^2\). Under uniform residues modulo \(p^k\), the \(k\) digits are independent. The counts of strictly and weakly high digits have binomial laws \(X_-,X_+\) with parameters \(k\) and \((p-1)/(2p),(p+1)/(2p)\), respectively. There are at most three further digit positions, including the position that can send a carry past the leading digit, since \(u<n<p^{k+3}\).

If \(a\le d/20\), failure requires fewer than \(a\le .051k\) strictly high digits. For a binomial variable with success probability at least \(.49\), Markov's inequality applied to \(e^{-2X}\) bounds this lower-tail probability by
\[
 [e^{.102}(.51+.49 e^{-2})]^k\le e^{-.4k}.
\]
Thus \(\Pr_-(E_p)\le4e^{-.4d}\). Since \(d e^{-.4d}\) decreases for \(d\ge D\) and \(\sum_{p\mid n}1/d_p\le1\), the sum of these failure probabilities is at most \(4D e^{-.4D}<\tau_D/4\) for \(D\ge512\).

If \(a>d/20\), the half-interval comparison applies uniformly in the multiplicity, including values close to the typical carry count.
\[
 \Pr_-(E_p)\le K\Pr_+(E_p),\qquad K=200000. \tag{2}
\]
Indeed \(\Pr_-(E_p)\le1.1\Pr(X_-\le a-1)\). In the upper half, at most \(a-4\) weakly high digits in the first \(k\) places guarantee at most \(a-1\) carries in total, so \(\Pr_+(E_p)\ge .9\Pr(X_+\le a-4)\). At every outcome the likelihood ratio between the two binomial laws is bounded by \(((p+1)/(p-1))^k<3\), using \(k\le L\) and \(p>\max(101,L^2)\). For \(s=a-3,a-2,a-1\) with \(s\le k\), we have \(s\ge .04k>0\) and
\[
 \frac{\Pr(X_+=s)}{\Pr(X_+=s-1)}
  =\frac{k-s+1}{s}\frac{p+1}{p-1}<30 .
\]
Consequently each unit increase of the threshold from \(a-4\) to \(a-1\) multiplies the lower-tail probability by at most \(31\), including thresholds beyond \(k\), where the cumulative probability stays one. The product \(1.1\cdot3\cdot31^3/.9\) is smaller than \(K\). This proves (2).

## Uniform success and bit cost

Put \(D_*=512\cdot2^{10}\) and \(\tau_*=(.49)^{D_*/5}/128\). If \(\Pr_+(F_n=0)\ge\tau_* /(80K)\), the upper half already supplies a witness at this rate. Otherwise every unmarked prime with \(a>d_p/20\) has lower-half failure probability at most \(\tau_*/80\) by (2). There are at most twenty of them by \(\sum a/d_p=1\). Subtracting these failures and the small-exponent failures from (1) yields
\[
 \Pr_-(F_n=1)\ge \tau_D-\tau_*/4-\tau_D/4\ge\tau_D/2 .
\]
Choosing a half by a fair bit and drawing a uniform index in it succeeds with probability at least \(\tau_*/(160K)\). This absolute constant establishes an asymptotic complexity bound. Uniform interval sampling takes expected \(O(L)\) random bits. Each trial needs one oracle answer, and the successful bisection costs \(O(L)\) further queries and polynomial gcd work. Verification and recursion give complete factorization in expected polynomial time relative to the midpoint bit, with query modulus fixed during each split and rows of size less than \(2n\). The factorized-input floor sums give the converse even for indices specified in binary beyond this range.
