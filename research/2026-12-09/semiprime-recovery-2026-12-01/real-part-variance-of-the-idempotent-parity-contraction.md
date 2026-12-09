# Real-part variance of the idempotent parity contraction

Let \(N=pq\) with distinct odd primes \(p<q\), and use \(Q(x)=x(x-1)\), \(g_N(x)=(-1)^{[x]_N}\), and \(\mathrm e_N(z)=\exp(2\pi i z/N)\). The [whole-parity contraction](parity-contractions-of-untagged-idempotent-sums.md) uses
\[
 Z_t=\sum_{x\bmod N}g_N(x)\mathrm e_N(tQ(x)),
 \qquad t\text{ uniform modulo }N.
\]
Its real mean is \(C(N)=\sum_{Q(x)=0\bmod N}g_N(x)\). For the real-part reading the variance is
\[
 \operatorname{Var}(\Re Z_t)=\tfrac12\mathbb E|Z_t|^2-C(N)^2
                         +O(\sqrt N\log^2(2N)).
\]
The constants are absolute. Together with the whole-parity second moment \(\mathbb E|Z_t|^2\asymp N\), this gives \(\Omega(N)\) draws for an exact-arithmetic iid real-part sample mean at fixed mean-square error, uniformly as \(N\) grows over distinct odd semiprimes.

## The local conic transform

Orthogonality gives
\[
 \mathbb E Z_t^2=\sum_{Q(x)+Q(y)=0\bmod N} g_N(x)g_N(y).
\]
Over any odd prime \(\ell\), the changes \(u=2x-1,\ v=2y-1\) turn the constraint into \(u^2+v^2=2\). For local frequencies \(a,b\in\mathbb F_\ell\), put
\[
 T_\ell(a,b)=\sum_{u^2+v^2=2}\mathrm e_\ell(au+bv).
\]
Impose the constraint with a uniform additive variable \(s\). The \(s=0\) term contributes \(\ell\mathbf1_{a=b=0}\). For \(s\ne0\), completing the square in each coordinate gives the product of the two Gauss factors \(\chi_\ell(-1)\ell\), since the square of the Gauss factor at coefficient \(s\) equals \(\chi_\ell(-1)\ell\). This proves
\[
 T_\ell(a,b)=\ell\mathbf1_{a=b=0}
   +\chi_\ell(-1)\sum_{s\ne0}
       \mathrm e_\ell\!\left(-2s-\frac{a^2+b^2}{4s}\right).
\]
Here \(\chi_\ell\) is the Legendre character. The zero vector gives \(\ell-\chi_\ell(-1)\). A nonzero vector with \(a^2+b^2=0\) gives an additive sum of magnitude 1. Every other nonzero vector gives a Kloosterman sum with both coefficients nonzero and magnitude at most \(2\sqrt\ell\). [Weil, *On Some Exponential Sums*, 1948, p. 207](https://www.pnas.org/doi/pdf/10.1073/pnas.34.5.204#page=4)

## The four frequency classes

Let \(\widehat g_N(k)=N^{-1}\sum_x g_N(x)\mathrm e_N(-kx)\). The geometric sum gives \(\widehat g_N(k)=2/(N(1+\mathrm e_N(-k)))\), and \(|\widehat g_N(k)|\le |N-2k|^{-1}\) for \(0\le k<N\). Hence \(\|\widehat g_N\|_1=O(\log(2N))\). For \(d\mid N\), one has \(\widehat g_N(dj)=d^{-1}\widehat g_{N/d}(j)\), including the zero coefficient.

Expand both parity factors in \(\mathbb E Z_t^2\). For each pair \(k,j\bmod N\), CRT factors its conic transform into the product of one transform at \(p\) and one at \(q\), with a scalar phase from centering. The local frequencies at \(\ell\mid N\) are \(k,j\) multiplied by the unit \((2N/\ell)^{-1}\bmod\ell\). The local frequency vector is zero exactly when \(\ell\mid k,j\).

| Zero local frequency vectors | Bound on the total contribution |
|---|---|
| Neither | \(4\sqrt N\,\|\widehat g_N\|_1^2\) |
| Only at \(p\) | \(2(p+1)\sqrt q\,p^{-2}\|\widehat g_q\|_1^2\) |
| Only at \(q\) | \(2(q+1)\sqrt p\,q^{-2}\|\widehat g_p\|_1^2\) |
| At both | \((p+1)(q+1)N^{-2}\) |

The middle two lines use the coefficient masses on pairs of multiples of the relevant prime. The last line consists of the single pair \(k=j=0\). These bounds sum to \(O(\sqrt N\log^2(2N))\), which is \(o(N)\) uniformly over these semiprimes. Applying \((\Re z)^2=(|z|^2+\Re z^2)/2\) proves the variance formula.

The analytical Fourier expansion is used only in the proof. The sampler still uses a uniform \(t\) and one quadratic partial sum with rational arguments of \(O(\log N)\) bits. Taking a real part preserves the absolute precision and the polynomial bit cost per reading in the whole-parity note. This gives a cost statement for that real-part sample mean. The tagged idempotent bit and other aggregation methods remain separate acquisition questions.
