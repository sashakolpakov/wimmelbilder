# Ranked divisors of a prime pad for one-modulus factor recovery

Alexander Kolpakov — Thanksgiving 2026

Let \(e_w(z)=\exp(2\pi i z/w)\). Consider the reading
\[
 A_w(j)=\frac1w\sum_{t\bmod w}
          \left|\sum_{u=-j}^{j}(-1)^u e_w(tu^2)\right|^2 .
\]
For some absolute \(c>0\), complete integer factorization reduces to readings of absolute error at most one on
\[
             1\le j^2/w\le 1+\exp(-c\sqrt{\log w}).                 \tag{1}
\]
**Only one fixed odd nonsquare modulus \(w\) is queried per recursive input.** The number of readings is logarithmic per block, the modulus has linear bit length, and the extra work is polynomial in expectation. The positive algorithm that removes the other reading is an exact rank algorithm: it counts divisors up to any supplied cutoff on a family of known auxiliary integers with exponentially many divisors in the padding parameter. An evaluator for the main averaged energy in (1) remains the hypothesis. The earlier reduction queried a second, auxiliary modulus. [Two-modulus reduction](https://github.com/sashakolpakov/wimmelbilder/blob/e5940509cca0dba182193a67aacf1dca33bcac05/research/2026-12-12-122704-435788Z-hourly-451631bbb1bf/factor-recovery-from-exponentially-thin-quadratic-mean-square-windows.md)

## Producing the pad and its net of divisor ratios

Remove 2 and 3 and test primality. Write \(L=\lfloor\log_2 n\rfloor\) for the remaining composite \(n\). Choose the largest \(k\ge3\) with \(4k(32k+50)\le L\); the finite initial range can be treated directly. Then \(k=\Theta(\sqrt{\log n})\). Put \(m=8k+10\) and \(B=3^m\). Choose distinct primes \(P_i\), \(1\le i\le k\), such that, with \(\delta_i=\log(P_i/B)\), \(u_i=2^{-i}\log4\),
\[
                        |\delta_i-u_i|\le \frac{2^{-k}}{64k}.       \tag{2}
\]
This step has a uniform Las Vegas implementation. Starting from \(x_0=4B\), take \(x_i=\lfloor\sqrt{Bx_{i-1}}\rfloor\). The exact real targets \(B4^{2^{-i}}\) exceed or equal these integers by less than two: before taking the floor the derivative of \(x\mapsto\sqrt{Bx}\) is at most \(1/2\) on \([B,\infty)\). Sample integers uniformly in the last \(\lfloor x_i^{2/3}\rfloor\) places up to \(x_i\), using exact integer roots, and accept a certified prime. Since \(B^{1/3}/(k2^k)\) grows exponentially, this choice implies (2) for all sufficiently large \(k\). These disjoint windows lie above \(B\).

For fixed \(\theta=2/3>7/12\), Heath-Brown proves the asymptotic \(\sum_{x-x^\theta<h\le x}\Lambda(h)\sim x^\theta\). The total contribution of proper prime powers up to \(x\) is \(O(\sqrt{x}\log^2 x)\); hence a uniform candidate from our window is prime with probability \(\gg1/\log B\). Each candidate has \(O(k)\) bits. Deterministic polynomial-time primality testing and uniform integer rejection from random bits give polynomial expected construction cost. For a fully uniform implementation one may interleave trial division of \(n\) with setup, and verify the simple pad inequalities below, or treat a fixed finite initial range directly. The source of the prime-count bound is the theorem on printed page 1365. [Heath-Brown, *Prime numbers in short intervals and a generalized Vaughan identity*](https://doi.org/10.4153/CJM-1982-095-9) · [Agrawal, Kayal and Saxena, *PRIMES is in P*](https://doi.org/10.4007/annals.2004.160.781)

Set \(M=B^k\prod_iP_i\). In particular \(P_i\le2B\), and \(\log_2 M\le k(1+2m\log_2 3)<k(32k+50)\), so \(M^4\le n\). A nontrivial \(\gcd(n,M)\) is already a proper factor. Otherwise \(M\) and 3 are both coprime to \(n\).

For any subset \(I\) take \(D=B^{k-|I|}\prod_{i\in I}P_i\), \(E=M/D\). Then \(\log(D/E)=\sum_i\pm\delta_i\), with plus signs exactly on \(I\). For the ideal \(u_i\) these sums fill an equally spaced grid from \(-(1-2^{-k})\log4\) to \((1-2^{-k})\log4\) with step \(2^{1-k}\log4\). For \(k\ge3\) the endpoints contain \([-\log3,\log3]\). The rounding error of the grid plus the perturbation from (2) is at most \(2^{-k}(\log4+1/64)<2^{1-k}\). Thus every \(v\) in that interval has a divisor ratio with
\[
                           |\log(D/E)-v|\le2^{1-k}.                \tag{3}
\]
The proof uses the subsets only to certify coverage.

## An exact divisor rank on every integer cutoff

For every \(i\) the excess \(u_i-\sum_{j>i}u_j\) is \(2^{-k}\log4\). Inequality (2) implies the strict analogue \(\delta_i>\sum_{j>i}\delta_j\), as well as \(0<\delta_i\) and \(\sum_i\delta_i<\log4\). Thus the rational products \(r_I=\prod_{i\in I}(P_i/B)\) are ordered by the binary strings of \(I\), most significant digit first; the first differing digit decides the order. All products lie in \([1,4)\). These facts can also be certified by integer multiplication of the \(P_i\) and \(B\).

Fix any nonnegative integer \(E_0\), and write \(v=3^{E_0}\prod_iP_i\). In the application \(E_0=O(\log n)\). Every divisor of \(v\) is represented exactly once as \(3^a\prod_{i\in I}P_i\), \(0\le a\le E_0\). Group by its integer exponent \(\ell=a+m|I|\); the divisor is \(3^\ell r_I\). Given \(\ell\), a mask of weight \(z\) is permitted exactly when \(0\le \ell-mz\le E_0\). This gives an exact rank \(R_v(X)=\#\{d:d\mid v,\ d\le X\}\), including equality at the cutoff. It is zero for \(X<1\). For \(X\ge1\) compute \(b=\lfloor\log_3 X\rfloor\) by integer comparisons.

- Every layer \(\ell\le b-2\) lies fully below \(X\) because \(r_I<4<9\); layers \(\ell>b\) are empty below \(X\). The full layers contribute
\[
         \sum_{z=0}^k {k\choose z}
           \max\{0,\min\{E_0+1,b-1-mz\}\}.
\]
- For each of the at most two remaining nonnegative layers \(\ell=b-1,b\), find the last binary mask satisfying \(3^\ell r_I\le X\) by binary search on its integer mask value, ignoring the allowed weight during the search. Products and comparisons are exact with denominators dividing \(B^k\). Count permitted masks up to that last mask by scanning its digits. On a one digit count the prefixes that first take zero there: if the existing prefix has \(z\) ones and \(a'\) places remain, sum \({a'\choose u}\) over valid final weights \(z+u\). Continue along the one branch. Count the last mask itself if its weight is permitted.

The binomial-prefix step is the classical enumerative coding of a lexicographically ordered family. Here the prime pad is what makes that order agree with the numerical order of divisors in a layer. [Cover, *Enumerative source encoding*, pp. 73–74](https://isl.stanford.edu/~cover/papers/transIT/0073cove.pdf)

The two binary searches use \(O(k)\) product comparisons, and binomial entries have \(O(k)\) bits. All other arithmetic has polynomial bit cost in the input lengths and \(\log v\). This is an exact counting algorithm at every cutoff, even though \(v\) has \((E_0+1)2^k\) divisors. It includes the full prime-power multiplicity at 3. It uses the prime sizes and their proven order; providing the factorization of an arbitrary smooth integer would not establish this rank algorithm.

## The single remaining energy modulus

Choose the least odd \(S\ge\lceil\log_3 n\rceil+1\); put \(\kappa=3^S M\), \(w=n\kappa\), \(\eta=4^{1-k}\), and \(J=\lfloor\sqrt{w(1+\eta)}\rfloor\). Both moduli are odd nonsquares: each \(P_i\) has exponent one in \(\kappa\) and is coprime to \(n\). Here \(\kappa<27n^{5/4}\), \(w<27n^{9/4}\). For \(j\le J\), \(\eta\le\exp(-c\sqrt{\log w})\) eventually for some fixed \(c>0\).

Write \(C_v(j)=\#\{d<e:de=v,\ d+e\le 2j\}\) using positive operands. When \(w\le j^2<2w\) orthogonality gives \(A_w(j)=1+4j-8C_w(j)\): the equal-magnitude pairs contribute \(1+4j\), and each pair from \(i^2-u^2=w\) contributes eight ordered opposite-parity terms. A reading with absolute error at most one determines \(C_w(j)\) by rounding. Below threshold the count is zero.

Suppose \(j^2\ge w\) and let \(H=\lfloor\sqrt{j^2-w}\rfloor\). A factor pair of \(w=n\kappa\) that reveals no proper divisor of \(n\) has exactly one operand coprime to \(n\). Indeed its two gcds are in \(\{1,n\}\); the first possibility for both would make \(w\) coprime to \(n\) and the second would make \(n^2\mid w\). Hence the coprime operand is a divisor \(d\mid\kappa\), with partner \(n\kappa/d\). Conversely every such \(d\) is the unique coprime operand of its pair, since \((\kappa,n)=1\). The half-sum cutoff is precisely \(j-H\le d\le j+H\), on either side of \(\sqrt w\). Therefore the count of pairs revealing a proper factor is
\[
     C_w(j)-\left\{R_\kappa(j+H)-R_\kappa(j-H-1)\right\}.          \tag{4}
\]
The auxiliary term uses the rank above with \(E_0=S+mk\). This subtraction holds for every positive coprime \(\kappa\) with \(w\) nonsquare, of any size, including inputs \(n\) with repeated primes. The chosen size just keeps the scalar modulus short.

Finally pick in the proof a prime \(p\mid n\), \(p\le\sqrt n\), put \(q=n/p\), and choose an odd \(1\le s\le S\) so that \(q/(p3^s)\in[1/3,3]\). Such an \(s\) exists since \(q/p\in[1,n]\) and successive odd powers of 3 differ by a factor of nine. Apply (3) at \(\log(q/(p3^s))\). The two operands
\[
                 p\,3^{(S+s)/2}D,\qquad q\,3^{(S-s)/2}E
\]
have product \(w\), the first gcd with \(n\) is \(p\), and the absolute log of their ratio is at most \(2^{1-k}\). Their integral half-sum \(i\) obeys \(i^2/w=1+\sinh^2(\tfrac12\log(d/e))\le1+\eta\). Hence (4) is positive at \(J\). Binary search for its first positive index, computing the auxiliary count locally at each step. The entering pair is uniquely \(j\pm\sqrt{j^2-w}\); its gcds give a verified factor. No below-threshold index needs an energy reading.

Restart the construction on each composite cofactor. The recursion has \(O(\log N)\) blocks on initial input \(N\); each uses \(O(\log N)\) reads on its one modulus of \(O(\log N)\) bits and polynomial expected additional work. Consequently a uniform \(L_w[1/4,O(1)]\) main-energy evaluator would give that same expected bound for complete factorization. The pad construction and its exact ranks are unconditional.

## Finite checks

The implementation used integer square and cube roots, uniformly sampled integer candidates with fixed replay seeds, and FLINT primality checks. On six small pads its ranks at 6,156 cutoffs agreed with a complete divisor list. A 31,231-bit pad with 249,242,320,896 divisors passed the central cutoff and 128 reciprocal cutoff-pair identities without constructing the list. A separate implementation enumerated 82,080 divisor entries over nine pads, checked 163,278 layer and prefix cases, and reproduced 525 full cutoff comparisons. That independent suite generated primes on the upper side of the target to check the ordering condition; the first implementation used the paper's lower windows.

The end-to-end fixtures used known factorizations to simulate the single main reading. On two distinct-prime products, a prime cube, and a product of two prime squares, the \(w=n\kappa\) search made 10,095 above-threshold calls on four main moduli, with alternating errors \(+1,-1\). Of 36 admissible factor pairs, 23 split the respective input; all 80 endpoint comparisons passed and all four searches produced a verified proper factor. A fifth input split in the initial pad gcd. The largest main modulus had 7,502 bits. A preceding registered run using \(w=n^2\kappa\) is retained separately. The tests exercise the rank algorithm, rounding and recovery; the simulated energy readings use the known factors.
