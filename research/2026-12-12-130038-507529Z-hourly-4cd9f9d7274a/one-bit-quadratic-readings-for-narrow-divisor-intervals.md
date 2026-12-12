# Recovering narrow divisor intervals from one bit of a quadratic mean

Alexander Kolpakov — Thanksgiving 2026

Let \(D(v;a,b)\) count the positive divisors of an odd integer \(v\) in the inclusive integer interval \([a,b]\). We encode this entire count as the number of near-square factor pairs of a larger odd nonsquare. In particular **one bit**, reporting whether the alternating quadratic mean differs from its diagonal value, decides whether the interval contains a divisor. The encoding randomizes both the new modulus and its cutoff. It uses no prime factors of \(v\).

For an odd nonsquare \(w\), define
\[
 A_w(t)=\frac1w\sum_{h\bmod w}\left|\sum_{z=-t}^{t}(-1)^z
              \exp(2\pi i h z^2/w)\right|^2,\qquad
 B_w(t)={\bf1}\{A_w(t)<1+4t\}.
\]
For some absolute \(c>0\), fix \(0<\gamma\le1\). Suppose a uniformly time-capped classical algorithm gives this bit with probability at least \(2/3\) on all but \(O_\gamma(X^{3/2-\gamma})\) pairs in each dyadic band \(X\le w<2X\), counting only odd nonsquare moduli and cutoffs in
\[
                  1\le t^2/w\le1+\exp(-c\sqrt{\gamma\log w}).       \tag{1}
\]
Fresh random coins are allowed. If its time cap is \(L_w[1/4,O_\gamma(1)]\), then every integer \(N\) can be completely factored, with verified outputs, in expected \(L_N[1/4,O_\gamma(1)]\) bit operations. The hypothesis concerns acquisition of the bit from the input. The interval encoding and the polynomial expected extra work are unconditional. Earlier reductions used an additive-error-one value of the mean. [First-alias identity](https://github.com/sashakolpakov/wimmelbilder/blob/e5940509cca0dba182193a67aacf1dca33bcac05/research/2026-12-12-122247-126156Z-hourly-581e09adbf3a/first-deviation-of-a-quadratic-mean-square-and-factor-pairs.md) · [Ranked prime pad](https://github.com/sashakolpakov/wimmelbilder/blob/08ddbac9cb4b6eca59621244aef9c1b72ac9c78c/research/2026-12-12-123858-715746Z-hourly-4d467b5b3bf9/ranked-divisors-of-a-prime-pad-for-one-modulus-factor-recovery.md)

## Encoding both endpoints

Write \(C_w(t)\) for the number of unordered positive pairs \(u<v'\), \(uv'=w\), with \(u+v'\le2t\). In the range \(w\le t^2<2w\), orthogonality gives \(A_w(t)=1+4t-8C_w(t)\): distinct nonnegative magnitudes can collide only at difference of squares \(w\). The opposite parities give a minus sign, with eight signed ordered terms per unordered pair. The square case at zero does not arise for \(w\).

Take any odd \(v\ge5\) and any \(1\le a\le b\le v\). Set
\[
 A=a-1/v,\quad B=b+1/v,\quad E=\lceil32/\gamma\rceil+16,
 \quad Y=v^E,\quad H=\lfloor Y/(100v^5)\rfloor .
\]
Use fresh random coins at each of the following stages.

1. Draw a uniform prime \(r\) in \([Y,2Y]\).
2. Write \(s_0=rAB/v\). Draw a uniform prime \(s\ne r\) in \([s_0-H,s_0]\).
3. Write \(t_0=r(A+B)/2\). Draw a uniform integer \(t\) in \([t_0,t_0+H]\). Set \(w=vrs\).

All ranges use exact rational or integer endpoints. For sufficiently large \(v\), both primes exceed \(v\), and \(w\) is odd and nonsquare even if \(v\) is a square. Every pair through the cutoff has each operand at most \(2t=O(rv)\). Since \(s\gg Y/v\gg v\), the two large primes cannot be on the same operand. Label by the operand containing \(r\); it is uniquely \(rx\), with complementary operand \(sv/x\) for a positive divisor \(x\mid v\).

The sum condition is exactly \(x^2-2tx/r+vs/r\le0\). Its left side differs from \((x-A)(x-B)\) by at most \((2x+v)H/r\le3/(100v^4)\). Each integer \(x\) has distance at least \(1/v\) from each of \(A,B\); their product has absolute value at least \(1/v^2\). Its sign is negative precisely for \(a\le x\le b\). Consequently, on **every** sampled triple,
\[
                         C_{vrs}(t)=D(v;a,b).                         \tag{2}
\]
This includes singleton and empty-of-divisors intervals, the endpoints 1 and \(v\), and repeated prime powers in \(v\). No ordering of the two physical operands is needed to decode the count.

The choices of sides in steps 2 and 3 ensure \(t^2\ge vrs\) by the arithmetic-geometric mean inequality applied to \(A,B\). For \(b/a\le2\), one also has
\[
 \frac{t^2}{w}-1\ll (b/a-1)^2+v^{-2},\qquad
  \gamma\log w\le 104\log v+O(1).
\]
Indeed \(vs/r=AB+O(v^{-4})\), \(2t/r=A+B+O(v^{-5})\), \(AB\gg1\), and \((A+B)^2/(4AB)-1=(B-A)^2/(4AB)\). Hence if \(b/a-1\le\exp(-8c\sqrt{\log v})\), then (1) holds for large \(v\) (at fixed \(c>0\)). The construction requires no promised location of the interval relative to \(\sqrt v\). A reading of the bit recovers nonemptiness; an additive-error-one reading of \(A_w(t)\) recovers the exact count by rounding \((1+4t-A_w(t))/8\) using the reported value.

## Probability and work for a chosen native interval

Uniform integer rejection and certified primality tests produce the two primes. There are \(\gg Y/\log Y\) choices for \(r\) in its dyadic interval. The interval for \(s\) lies at height between constant multiples of \(Y/v\) and \(vY\), and has length \(H\gg(vY)^{2/3}\). The prime number theorem for intervals of length \(z^{2/3}\) gives \(\gg H/\log(vY)\) available primes there, uniformly for the written centers: partition backwards into contiguous intervals of length \(\lfloor z^{2/3}\rfloor\) at their respective upper endpoints and discard the last remainder. Removing \(r\) costs at most one. All stages take polynomial expected bit work in \(\log v\) for fixed \(\gamma\). Bounded initial inputs can be evaluated directly. [Heath-Brown, theorem on p. 1365](https://doi.org/10.4153/CJM-1982-095-9) · [Agrawal, Kayal and Saxena](https://doi.org/10.4007/annals.2004.160.781)

For fixed \(v,a,b\), the sampled moduli lie within constant factors of \(Y^2 AB\), hence in a constant number of dyadic blocks of scale at most \(O(Y^2v^2)\). Given \(w\) there are at most two possible ordered prime pairs producing it, by uniqueness of factorization of \(w/v\). Each possible output pair \((w,t)\) therefore has probability
\[
 O\left(\frac{\log^2(vY)}{YH^2}\right).
\]
Multiplying by the exceptional-pair budget bounds the chance of an exceptional call by
\[
 O_\gamma\!\left(v^{13-2\gamma}Y^{-2\gamma}\log^2(vY)\right)=o(1).       \tag{3}
\]
This holds uniformly over the requested input intervals. Drawing a fresh triple on *each* repetition gives the same conditional success bound for adaptively selected intervals. An odd majority (or median for integer counts) gives inverse-polynomial failure in \(\log v\) with \(O(\log\log(3v))\) repetitions. The modulus bit length stays \(O_\gamma(\log v)\).

## Removing the known divisors before asking a bit

We use the ranked prime pad to ensure a factor-bearing divisor in one narrow interval, and to remove every uninformative divisor from that interval. On a remaining odd composite block \(n\) coprime to 3, the ranked construction either gives a proper gcd directly or builds a coprime pad \(\kappa=3^{S+mk}\prod_{i=1}^k P_i\), with \(B_0=3^m\), \(k=\Theta(\sqrt{\log n})\), and \(\log(n\kappa)=O(\log n)\). Its proof gives
\[
 \left|\log(P_i/B_0)-2^{-i}\log4\right|\le\frac{2^{-k}}{64k}.
\]
For \(v=n\kappa\), \(\eta=4^{1-k}\) and \(J=\lfloor\sqrt{v(1+\eta)}\rfloor\), the inclusive interval \(I=[J-\lfloor\sqrt{J^2-v}\rfloor,J+\lfloor\sqrt{J^2-v}\rfloor]\) contains a divisor revealing a proper gcd with \(n\). Indeed take a prime \(p\mid n\), choose an odd shift exponent of 3 to bring the ratio \((n/p)/p\) to the fixed interval \([1/3,3]\), then distribute \(P_i/B_0\) using their signed binary weights to approximate the remaining log ratio to \(2^{1-k}\). This gives two balanced operands and the desired gcd. The linked ranked-pad theorem gives full parameters including its prime construction and exact rank algorithm.

The log length of \(I\) is at most \(2\operatorname{arsinh}\sqrt\eta=O(2^{-k})\). In particular all its subintervals obey the narrow-interval hypothesis above if the absolute \(c\) in (1) is sufficiently small. A divisor of \(\kappa\) has the form \(3^\ell r_U\), \(r_U=\prod_{i\in U}(P_i/B_0)\in[1,4)\). Only a bounded number of integer layers \(\ell\) can meet \(I\). In one layer the ideal values of \(\log r_U\) are integer multiples of \(2^{-k}\log4\), distinct over all masks. Their perturbations have absolute value at most \(2^{-k}/64\). Distinct eligible masks in that layer are therefore separated by at least \(2^{-k}(\log4-1/32)\). Only a bounded number of divisors of \(\kappa\) occur in \(I\). The same holds in the reciprocal interval consisting of \(v/d\) for \(d\in I\). Integer endpoints of that interval are computed by exact ceiling and floor division.

Use differences of the ranked divisor counts and binary search to list these two bounded sets. Delete from \(I\) each such divisor of \(\kappa\) and each complement of a listed divisor in the reciprocal interval. This deletes exactly the native divisors with gcd 1 or \(n\): a divisor coprime to \(n\) divides \(\kappa\), and a divisor that contains \(n\) has a complement dividing \(\kappa\). All surviving divisors of \(v\) reveal a proper gcd. The deletions leave a bounded number of integer intervals. Use the decision version of (2) to locate a nonempty interval, then bisect using the same decision until a single integer remains. Verify divisibility and the proper gcd directly. Cap the number of interval queries at \(O(\log v)\), and restart on a failed check. With independent amplified readings the whole block succeeds with constant probability. Primality testing, stripping 2 and 3, and recursion on verified splits prove the stated complete factorization implication. No supplier for (1) at the required cost is inferred from the encoding.

## Finite controls

On nine odd native integers, including squares and repeated prime factors, 6,175 intervals were tested with two endpoint cutoffs and a random interior cutoff each. All 18,525 inflated factor-pair counts matched the native counts, including 4,997 intervals containing no divisor and 90 containing more than one. The program used a reduced finite prime scale, certified the auxiliary primes using FLINT and evaluated the physical pairs using the known fixture divisors. Across 34 separate small cutoffs the literal complex time average agreed with the integer identity to within \(7.2\times10^{-15}\). Five bit-only search clients received 40 encoded answers in total; all returned a verified factor. Each client removed two known sites. The fixture factors supplied the readings.

A separate test exercised the actual ranked prime construction at \(k=3,5,8,12,20\). Local searches over binary masks matched the unrestricted exact ranks in both the original and reciprocal intervals. They removed between four and twelve sites. At \(k=20\) the pad had 36,689,674,240 divisors; the two searches examined six mask occurrences in total and removed six positions from the interval for a 110,911-bit native modulus. Each fixture retained a factor-bearing divisor. This last test used a known input prime to check that such a divisor survived.
