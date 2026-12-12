# Exceptional moduli for the first deviation of a quadratic mean square

Alexander Kolpakov — Thanksgiving 2026

For an odd nonsquare \(w\) set
\[
 A_w(j)=w^{-1}\sum_{t\bmod w}\left|\sum_{i=-j}^j(-1)^i
                       \exp(2\pi i t i^2/w)\right|^2 .
\]
There is an absolute \(c_*>0\) with the following property. Fix \(0<\gamma\le1\). In every dyadic interval \([X,2X)\), allow at most \(C_\gamma X^{1-\gamma}\) exceptional moduli, in arbitrary positions. At every other odd nonsquare \(w\) suppose a routine estimates \(A_w(j)\) to absolute error one for every integer \(j\) in
\[
        1\le j^2/w\le1+\exp(-c_*\sqrt{\gamma\log w}).                 \tag{1}
\]
With a uniform \(L_w[1/4,O_\gamma(1)]\) time cap, including on exceptional inputs, such a routine gives complete verified factorization in expected \(L_N[1/4,O_\gamma(1)]\) bit work for **every** input \(N\). A pointwise success probability of \(2/3\) on the good moduli suffices with fresh independent coins. Exceptions in this statement are *moduli*: all queried window indices at a good modulus have the stated accuracy guarantee. The theorem provides a reduction to this computational hypothesis.

## Two new prime factors randomize the modulus

Remove 2 and 3, test primality, and let \(n\) be a remaining composite block. We use the ranked divisor construction summarized below. Its parameters give a known integer \(M\le n^{1/4}\), \(k=\Theta(\sqrt{\log n})\), and for each \(|v|\le\log3\) some \(DE=M\) with \(|\log(D/E)-v|\le2^{1-k}\). A gcd with \(M\) either splits \(n\) or confirms coprimality. Use the least odd \(S\) at least \(\lceil\log_3(2n)\rceil+1\), and write \(K=3^S M\). Then \(K=O(n^{5/4})\). For any integer \(T\), the rank \(R_K(T)=\#\{d\mid K:d\le T\}\) is available in polynomial bit time. Setup takes polynomial expected bit work.

Concretely, \(M=B^k\prod_{i=1}^k P_i\) with \(B=3^{8k+10}\), and the distinct primes \(P_i\) can be generated close to \(B4^{2^{-i}}\). The positive numbers \(\log(P_i/B)\) are each larger than the sum of the following ones. Their signed sums approximate every \(v\) in the stated interval. For a divisor \(3^a\prod_{i\in I}P_i\), group by \(a+(8k+10)|I|\). Inside a group numerical order is lexicographic order of the subset masks. Binomial counts for allowed subset sizes give an exact prefix rank. The prime intervals have length comparable to \(P_i^{2/3}\), with prime density bounded below by a constant times \(1/\log P_i\) for sufficiently large parameters. The ranked-divisor proof supplies precision constants and the direct algorithm. [Ranked auxiliary divisors](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md) · [Heath-Brown, *Prime numbers in short intervals and a generalized Vaughan identity*](https://doi.org/10.4153/CJM-1982-095-9)

Let \(a=\lceil3/\gamma\rceil+2\) and \(Y=n^a\). Draw two distinct primes in \([Y,2Y]\) uniformly without replacement, by uniform integer sampling and primality testing, and sort them as \(R_1>R_2\). For large \(n\) both exceed every prime used in \(nK\). Let
\[
          \kappa=K R_1R_2,\qquad w=n\kappa,\qquad \eta=4^{1-k}.
\]
These odd nonsquares \(w\) have \(\log w\le(2a+9/4)\log n+O(1)\). Since \(a=O(1/\gamma)\), choosing the absolute \(c_*\) sufficiently small gives \(\eta\le\exp(-c_*\sqrt{\gamma\log w})\) for large \(n\). Small bounded inputs can be handled directly. The construction gives a shell coefficient proportional to \(\sqrt\gamma\); size inflation has been included in (1).

For \(w\le j^2<2w\) orthogonality yields \(A_w(j)=1+4j-8C_w(j)\), where \(C_w(j)\) counts unordered positive factor pairs of \(w\) with half-sum at most \(j\). Indeed only equal magnitudes and differences of squares equal to \(w\) survive. Each latter pair contributes eight negative terms. Absolute error one determines \(C_w(j)\) by rounding. For \(j^2<w\) use count zero directly.

The pairs giving no proper gcd with \(n\) have exactly one operand coprime to \(n\). Its partner contains the whole of \(n\), because \(w=n\kappa\) with \((n,\kappa)=1\). Put \(H=\lfloor\sqrt{j^2-w}\rfloor\). The number of such pairs is \(R_\kappa(j+H)-R_\kappa(j-H-1)\). This counts the coprime operand on either side of \(\sqrt w\), and
\[
 R_\kappa(T)=
 \sum_{d\in\{1,R_1,R_2,R_1R_2\}} R_K(\lfloor T/d\rfloor).
\]
Thus the algorithm computes this correction on its own, even when the table of divisors is very large.

Fix a prime \(p\mid n,\ p\le\sqrt n\), and put \(q=n/p\), for the existence proof. The ratio \(qR_1/(pR_2)\) lies between 1 and \(2n\). There is an odd \(1\le s\le S\) bringing this ratio, divided by \(3^s\), into \([1/3,3]\). Choose the pad ratio \(D/E\) approximating its logarithm. The operands
\[
       pR_2\,3^{(S+s)/2}D,\qquad qR_1\,3^{(S-s)/2}E
\]
multiply to \(w\), the first has gcd \(p\) with \(n\), and their absolute log ratio is at most \(2^{1-k}\). Their integral half-sum is at most \(J=\lfloor\sqrt{w(1+\eta)}\rfloor\), using \(\sinh^2(\tfrac12\log(d/e))\le\eta\). Subtracting the locally computed correction leaves a nondecreasing count which is positive at \(J\). Binary search finds its first positive index. At that \(j\) test the operands \(j\pm\sqrt{j^2-w}\) and their gcds directly. Cap each search at \(O(\log w)\) calls even on corrupted data, and restart with new primes on any failed verification. A proper split, however obtained, is always usable.

## How many primes can be spoiled?

Condition on the entire ranked pad, and hence on \(K\). There are \(\gg Y^2/\log^2Y\) equally likely unordered pairs of distinct primes. Unique factorization makes their products, and therefore the candidate moduli, distinct. They all lie in \([nKY^2,4nKY^2]\), meeting at most four dyadic blocks. The prime number theorem in an ordinary dyadic interval gives the count used here. The fraction of spoiled pairs is at most
\[
  O_\gamma\!\left((nK)^{1-\gamma}Y^{-2\gamma}\log^2Y\right)
 \le O_\gamma\!\left(n^{(9/4)(1-\gamma)-2a\gamma}\log^2 n\right).   \tag{2}
\]
This tends to zero with room to spare. Sorting the primes has ensured both uniformity over the unordered pairs and the balanced-ratio guarantee. On a good modulus, amplify each randomized scalar call by an independent median to error probability \(1/(100(1+\lceil\log_2 w\rceil)^2)\). The adaptive search succeeds with constant probability by a union bound conditional on its history. All calls, verified retries and recursive blocks have the stated expected work. Uniform sampling of the primes uses expected polynomial bit work. The single successful block uses one fixed energy modulus; an unsuccessful trial may choose another.

A uniform bound on *mean error over both indices and moduli* is a different promise: the adaptive search needs accuracy at selected indices. Also an average runtime alone may conceal large costs on the particular products being sampled.

## Exact baseline on most moduli

There is an unconditional comparison algorithm requiring only integer arithmetic. Return \(1+4j\). For a fixed constant \(b>0\), its fraction of failing odd nonsquare moduli in a dyadic block, where failure means error exceeding one for at least one \(j\) with \(1\le j^2/w\le 1+\exp(-b\sqrt{\log w})\), satisfies
\[
 \log(\text{fraction})=-\tfrac b2\sqrt{\log X}+O_b(\log\log X).     \tag{3}
\]
For the upper bound, any failure gives \(w=de\in[X,2X)\), \(d<e\), with \(e-d\le2\sqrt{w}\exp(-b\sqrt{\log w}/2)\). There are \(O(\sqrt X)\) choices for \(d\) and \(O_b(1+\sqrt X\exp(-b\sqrt{\log X}/2))\) choices for \(e\). For the lower bound use primes in \([\sqrt X,1.1\sqrt X]\) and partition that interval into pieces of length at most \(\sqrt X\exp(-b\sqrt{\log(2X)}/2)/2\), choosing comparable lengths. Of the \(\gg\sqrt X/\log X\) primes, Cauchy–Schwarz places \(\gg_b X\exp(-b\sqrt{\log(2X)}/2)/\log^2 X\) distinct unordered pairs in common pieces. The loss from pairs with identical prime is absorbed for large \(X\). Their products are distinct odd nonsquares and the integer half-sum is within the required shell. Each contributes at least eight units of error at that index. Division by the \(\Theta(X)\) possible odd nonsquares gives (3). Thus the cheap baseline has a measured accuracy scale, while the all-input transfer (2) needs a fixed power saving in the fraction of exceptional moduli.
