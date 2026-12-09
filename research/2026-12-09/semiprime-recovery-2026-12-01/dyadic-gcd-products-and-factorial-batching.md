# Dyadic gcd products and factorial batching

Let \(N>1\) be odd, \(H=(N-1)/2\), and
\[
G_N=\prod_{j=1}^{H}\gcd(j,N).
\]
For the denominator in the [dyadic resultant identity](truncated-resultants-and-the-implicit-square-input.md), conjugate Gauss pairing gives \(D_0(N)=N^{(N+1)/2}G_N\). Indeed, the squared modulus of the Gauss sum at the \(j\)-th frequency is \(\sum_{x,y\bmod N}e^{2\pi i j(x^2-y^2)/N}\). Change coordinates to \(x-y,x+y\), possible since \(N\) is odd. Orthogonality in the second coordinate gives \(N\gcd(j,N)\). The zero frequency contributes \(N\), and each remaining pair \(j,-j\) contributes that squared modulus. The public power costs polynomial bit work at precision \(2^k\) for \(k=O(\log N)\). The issue is evaluating \(G_N\). Ordinary odd factorials do admit a polynomial-bit dyadic evaluator. A period argument below shows the limitation of copying that evaluator by fitting each gcd row to a short dyadic polynomial. The argument does not cover arbitrary aggregate algorithms.

## Exact exponents and the factorial-gcd operation

For each prime power \(p^a\Vert N\), summing the indicator of \(p^i\mid j\) gives
\[
E_p=v_p(G_N)=\sum_{i=1}^{a}\left\lfloor\frac{H}{p^i}\right\rfloor
             =\frac12\sum_{i=1}^{a}(N/p^i-1).
\tag{1}
\]
The last equality uses the odd integer \(N/p^i\). Once the prime powers are supplied, the modular powers \(p^{E_p}\bmod 2^k\) and their product cost polynomial bit work in \(k+\log N\). Pairing full-range indices \(j,N-j\) gives the related identity \(N G_N^2=\prod_{d\mid N}d^{\varphi(N/d)}\). This identity follows by counting the residues of each gcd and requires the same hidden divisors when used as an enumeration.

Ordinary factorial valuations sum over all \(i\ge1\), with no cutoff at \(a\). For every \(e\ge1\),
\[
v_p(\gcd(H!,N^e))=\min\left(ae,\;\sum_{i\ge1}\lfloor H/p^i\rfloor\right).
\tag{2}
\]
For example, \(e=H\) retains all the higher-power terms because \(v_p(H!)\le H/(p-1)<aH\). It gives \(G_N\) exactly if and only if \(p^{a+1}>H\) for every \(p^a\Vert N\). A common smaller \(e\) caps the **aggregate** exponent and does not generally effect the separate row caps in (1). Already for \(N=pq\), \(p<q\) distinct odd primes, any \(e\) for which (2) gives the exact integer \(G_N\) needs \(e\ge(q-1)/2\). The literal modulus \(N^e\) then takes \(\Omega(\sqrt N\log N)\) bits. An exponent-sized description of that modulus is not a short standard modular-factorial computation. This comparison concerns extraction of the exact integer via (2), without excluding another identity for its dyadic residue.

## Paid dyadic factorials

Write \(U(X)=\prod_{1\le j\le X,\ j\text{ odd}}j\) for a nonnegative binary endpoint \(X\). It can be computed modulo \(2^k\) in \(\operatorname{poly}(k+\log(X+2))\) bit work, as follows.

* The two odd residue classes are \(1+4t\) and \(3+4t=-(1+4(-t-1))\) with explicit consecutive ranges of \(t\). Retain the sign from the second class. Each remaining factor belongs to \(1+4\mathbb Z_2\).
* For \(z\in\mathbb Z\), expand \(\log(1+4z)=\sum_{r\ge1}(-1)^{r+1}4^rz^r/r\). A term has valuation at least \(2r-v_2(r)\ge r\), so terms after \(r=k\) vanish modulo \(2^k\). The exact sum of the \(z^r\) over a range is accessible at binary endpoints. In fact \(S_r(b)=\sum_{t=0}^{b-1}t^r\) satisfies \(S_r(2b)=S_r(b)+\sum_{j=0}^r\binom rj b^{r-j}S_j(b)\), with one additional term for odd endpoints. Shifts and sign changes use the binomial formula. The recursion needs \(O(\log(X+2))\) levels and polynomially many operations on integers of \(O(k\log(X+2))\) bits. Divide out the power of two from \(r\) before inverting the odd part. Here \(4^r/r\) itself is 2-adically integral.
* Exponentiate the resulting sum \(L\in4\mathbb Z_2\), using \(\exp L=\sum_{r\ge0}L^r/r!\). For \(r\ge1\), \(v_2(L^r/r!)\ge2r-v_2(r!)\ge r+1\). Terms after \(r=k\) vanish. Numerators can be evaluated modulo \(2^{k+v_2(r!)}\), of at most \(2k\) bits. Any integer representative of \(L\bmod 2^k\) in \(4\mathbb Z_2\) gives the same residue of the exponential. For \(k\le2\) only the sign is needed. Restore the recorded sign.

Grouping each factor of \(X!\) by its valuation at two shows that its odd part equals \(\prod_{j\ge0}U(\lfloor X/2^j\rfloor)\), with only \(O(\log(X+2))\) nontrivial calls. This gives a paid evaluation of the unfiltered odd factorial. Equation (2) uses support at the odd prime divisors of \(N\), which this dyadic computation does not supply.

## Scope of a dyadic power-sum replacement

Suppose a proposed pointwise evaluator for the gcd rows modulo \(2^\tau\) partitions indices by their residues modulo \(2^b\). On each class it models a row by an integer-valued polynomial of degree at most \(D\) in the quotient index. Let \(D_* =\max(1,D)\). Every such row model has period
\[
B=2^{b+\tau+\lfloor\log_2D_*\rfloor}\qquad(\tau\ge1).
\tag{3}
\]
Here period means equality modulo \(2^\tau\) whenever both indices lie in the applicable range. To see this, use the integer Newton coefficients in the basis \(\binom{x}{i}\). The shift by \(2^c\), \(c=\tau+\lfloor\log_2D_*\rfloor\), changes each basis term by a multiple of \(2^\tau\) by Vandermonde's identity. Indeed, for \(1\le i\le D<2^c\), \(\binom{2^c}{i}=(2^c/i)\binom{2^c-1}{i-1}\) is divisible by \(2^{c-\lfloor\log_2D_*\rfloor}\). The same argument applies to polynomials with 2-adically integral Newton coefficients.

For \(N=pq\) with distinct odd primes and \(p\not\equiv1\pmod{2^\tau}\), the row at \(j=p\) is \(p\). If \(p+2B\le H\), neither \(p+B\) nor \(p+2B\) is divisible by \(p\), and at most one is divisible by \(q\) since their difference is a power of two. One of their gcd rows is one. This contradicts (3), so an exact model over the entire half range requires
\[
2^b D_* > (H-p)/2^{\tau+1}.
\tag{4}
\]
Thus for a fixed informative low precision, either the degree or the number of explicitly populated residue classes is large. A higher-precision pointwise model remains subject to (4) after reduction. The proof also works for principal logarithms of the rows when \(\log_2 p\not\equiv0\pmod{2^\tau}\), where the odd-unit logarithm removes the sign modulo four before taking the series. For example, \(p\equiv3\) or \(5\pmod8\) has \(v_2(\log_2 p)=2\), so \(\tau=3\) suffices. The result is about using short pointwise polynomial models to invoke power-sum fast evaluation. It does not apply to a formula that evaluates the product without modeling its individual rows.

## Cost of explicit gcd batching

In a consecutive test range of length \(A<N\) lying in \([1,N-1]\), form \(F(T)=\prod_{j=1}^B(T+j)\bmod N\) and evaluate it at the start offsets of the full blocks of length \(B\); handle the final partial block directly. By monic remainder trees, the bit work is \(\widetilde O((B+A/B)\operatorname{poly}(\log N))\). A nonunit block gcd guarantees a nonunit row and scanning its at most \(B\) entries returns a proper factor, including when the block gcd is \(N\). Product-tree construction from all \(A\) explicit leaves is a separate \(\Theta(A)\)-leaf implementation. [Existing interval batching proof](interval-gauss-readings-and-the-first-divisor.md)

Applying the consecutive-range method to \(A=H\) has \(\widetilde O(\sqrt N\operatorname{poly}(\log N))\) work in the displayed dense block construction. With the purpose of finding one factor first, \(A=\lfloor\sqrt N\rfloor\) suffices for composite \(N\), giving \(\widetilde O(N^{1/4}\operatorname{poly}(\log N))\) work. Recursive verified factors then determine (1). The numerical exponent \(1/4\) in that cost has scale \(\exp(\tfrac14\log N)\), larger than the required \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\). Choosing a target-sized block and addressing only target-sized numbers of starting points leaves a coverage problem. For one independent uniform circular start modulo \(N\), the probability of meeting a multiple of a prime \(p\mid N\) in a length-\(B\) block is \(\min(1,B/p)\), since the start is uniform modulo \(p\). On balanced semiprimes, target-sized \(B\) and target-sized trials have union upper bound \(N^{-1/2+o(1)}\) for reaching either prime. This bound concerns those uniform starts.

The resulting formula and paid odd-factorial evaluator leave open the needed dyadic aggregate from the implicit gcd range. In particular, no way to replace the range scan or the hidden-prime support test at quarter-exponential cost has been established here.
