# Exponent parity of the unitary closest-divisor height

For an odd integer \(n>1\), define
\[
 H(n)=\min_{\substack{ab=n\\\gcd(a,b)=1}}\frac{a+b}{2},
 \qquad E(n)=\lfloor\log_2 H(n)\rfloor\bmod 2.
\]
Exact values of the single bit \(E\) suffice to recover the integer \(H(n)\) by an expected-polynomial-time reduction. With \(L=\operatorname{bitlength}(n)\), the reduction makes \(O(L)\) adaptive bit queries at odd integers of \(O(L)\) bits. It uses two known primes of comparable size per comparison. This gives a reduction of complete integer factorization to the same bit. The comparisons require the prescribed rounding at a binary boundary.

## Scaling the height by two primes

Given a rational scale \(n^8\le S<2n^8\), take two distinct primes
\[
 S\le P,Q\le S(1+\epsilon),\qquad \epsilon=1/(64n).
\]
Both primes exceed \(n\). A unitary split of \(m=nPQ\) that puts the primes on the same side has height at least \(S^2/2\). Placing them on opposite sides of a minimizing split of \(n\) costs at most \(S(1+\epsilon)(n+1)/2<S^2/2\). Therefore the minimizing split puts the pads on opposite sides, and
\[
        S H(n)\le H(m)\le S(1+\epsilon)H(n).                 \tag{1}
\]
The lower bound holds for every separated split since it has sides \(aP,bQ\) with \(ab=n\) and \(\gcd(a,b)=1\), allowing the pads to be interchanged.

## Recovering the mantissa with one-bit comparisons

Write \(H(n)=2^e\lambda\) with \(1\le\lambda<2\). Since \(H(n)\) is an integer at most \((n+1)/2\), the number \(\lambda\) lies on the grid \(2^{-L}\mathbb Z\), and \(0\le e\le L\). The bit \(E(n)\) supplies the parity of \(e\).

Let \(s=(a+1/2)2^{-L}\) be a midpoint between two consecutive candidates for \(\lambda\) in \([1,2)\). Choose \(j\) by rational comparisons so that \(S=2^j/s\) lies in \([n^8,2n^8)\), and obtain the two primes above. Put \(\lambda'=H(nPQ)/(2^eS)\). By (1),
\[
       0\le\lambda'-\lambda<2\epsilon<2^{-L-1}.
\]
In particular \(\lambda'<2\), even for the largest grid candidate. Also \(\lambda'\) and \(\lambda\) are on the same side of \(s\). Since \(1/2<\lambda'/s<2\), the integer \(\lfloor\log_2(\lambda'/s)\rfloor\) is either \(-1\) or \(0\). The identity \(H(nPQ)=2^{e+j}\lambda'/s\) now gives the **exact comparison**
\[
       \lambda>s \quad\Longleftrightarrow\quad
       E(nPQ)\equiv E(n)+j\pmod 2 .
\]
Binary search recovers \(\lambda\) after at most \(L\) such comparisons. If the bit is supplied only on padded inputs, taking \(s=1\) gives \(1\le\lambda'<2\) and recovers \(E(n)\) from one more padded call.

Try \(h=2^i\lambda\) for \(0\le i\le L\). Keep positive integers \(h\) such that \(h^2-n=z^2\) for a nonnegative integer \(z\) and \(\gcd(h,n)=1\). Every passing value yields the coprime split \((h-z)(h+z)=n\), and the actual minimizing split supplies a passing value. The smallest one is \(H(n)\). For an odd integer with at least two distinct prime divisors, a nontrivial unitary split has height strictly below \((n+1)/2\), so the recovered minimum gives a proper factor. Strip powers of two, test primes and perfect powers, and recurse on verified factors. The number of subproblems is polynomial in the original bit length. [Least denominators on the scaled rational sphere](least-denominators-on-the-scaled-rational-sphere.md)

## Finding and paying for both pads

Divide \([S,S(1+\epsilon)]\) into two disjoint halves, rounding their endpoints to integers. Each contains \(\gg S^{7/8}\) consecutive integers for all sufficiently large \(n\), since \(n\le S^{1/8}\). The short-interval prime number theorem gives prime density \(\gg1/\log S\) in each half, uniformly in the chosen midpoint. For example Huxley's estimate applies to intervals of length at least \(x^{3/4}\) near \(x\asymp S\). In its von Mangoldt formulation the total contribution of higher prime powers up to \(3S\) is \(O(\sqrt S\log^2 S)\), negligible at these lengths. [Huxley, *On the Difference between Consecutive Primes*](https://doi.org/10.1007/BF01418933) · [Short-interval statement, Bazzanella, p. 83](https://doi.org/10.1017/S1446788709000020)

Draw independent uniform integers with replacement in each half, testing primality deterministically. Cap each search at \(L^3\) candidates. If either search fails, or a half is empty, compute \(H(n)\) directly by scanning the divisors of \(n\) up to \(\sqrt n\), checking coprimality for each split, and terminate this reconstruction. For sufficiently large \(n\), each conditional failure probability is at most \(\exp(-\Omega(L^2))\) because \(\log S=O(L)\). Summing over \(O(L)\) searches, even the exhaustive fallback contributes polynomial expected work. The fallback also terminates on every small input without a specified threshold in the prime number theorem. All other sampling and arithmetic have expected polynomial bit cost. Each oracle input satisfies \(nPQ=O(n^{17})\), so the reduction preserves a bound of \(\exp(O(L^{1/4}(\log L)^{3/4}))\) if the exact bit itself can be acquired within that bound.
