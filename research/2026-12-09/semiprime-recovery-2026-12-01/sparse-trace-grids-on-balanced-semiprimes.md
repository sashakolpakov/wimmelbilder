# Sparse trace grids on balanced semiprimes

Let \(N=pq\) for distinct odd primes with \(p<q<2p\). For an integer \(R\ge1\), define a signal on integer grid widths \(B\) by
\[
 w_R(B)=\#\{s\in\mathbb Z:0\le s\le\sqrt N/2,\quad B^2\mid s^2+N\},
 \qquad \sqrt N/R\le B\le2\sqrt N.
\]
Set it to zero elsewhere. All range comparisons below can use integer squares. Write \(A=(p+q)/2\) and \(s_0=(q-p)/2\). On any grid \(B\mid A\) we have \(q\equiv-p\bmod B\). The factor cosines agree at every numerator on such a grid. The variable in \(w_R\) is the grid width itself. The existing signed spatial sampler produces samples of a different signal. [Balanced period and signed spatial access](balanced-period-fourier-reduction.md)

Three facts separate input coverage, verification and access to the readings.

* For every such input and every \(R\), the total mass of \(w_R\) is between 1 and \(5R^2\). A single value \(w_R(B)\) and every factor it certifies can be computed deterministically in \(O(R^2\operatorname{poly}(\log N))\) bit operations, given just the integer \(B\).
* At \(R=1\), the signal is the single unit atom at \(A\). Its normalized Fourier readings have magnitude one. Polynomially many labeled readings with constant absolute error suffice to recover \(p,q\). An explicit algorithm below also handles \(R>1\), extra atoms and inverse-polynomial error.
* On a dyadic prime block \(X=2^t\le p<q\le 2X\), a fraction \(1-o(1)\) of the pairs have a useful grid at \(R=t\) that is **odd, squarefree, and has all prime divisors greater than \(\lceil\log(t+2)\rceil\)**. It has at most \(\lceil6\log_2(t+2)\rceil\) distinct prime divisors. The signal has at most \(5t^2\) units of mass even when every spurious grid passes on to the decoder. This density statement averages over uniformly counted distinct prime pairs.

## Counting and checking the marked locations

For a pair \((B,s)\) counted by the signal put \(h=(s^2+N)/B^2\). This is a positive integer at most \(5R^2/4\). For a given \(B\), try every such \(h\) and test whether \(hB^2-N\) is an integer square in the allowed interval. This works without factoring \(B\) or extracting a modular square root.

If \(h=d^2\), then \((dB-s)(dB+s)=N\). Both factors are positive, and the larger is at most \((1+\sqrt5)\sqrt N/2\), ruling out the trivial factor \(N\) for the inputs in question. Thus \(s=s_0\) and \(dB=A\). Each square \(h\) contributes at most one pair. Conversely \(A^2-s_0^2=N\), and \(A/\sqrt N\le3/(2\sqrt2)\), \(s_0/\sqrt N\le1/(2\sqrt2)\). Hence the choice \(B=A,h=1\) always works.

A nonsquare \(h\) contributes at most four pairs. Every \(B\) in such a pair is coprime to \(N\), since any common prime would divide \(s\) and its square would divide \(N\). The residue \(z=sB^{-1}\bmod N\) satisfies \(z^2=h\bmod N\), which has at most four solutions by CRT. Fix \(z\). Each candidate gives \(\alpha=s+B\sqrt h\), of norm \(-N\), in \([\sqrt N,(1+\sqrt5)\sqrt N/2]\). If two candidates share \(z\), the coefficients of
\[
 \alpha_1/\alpha_2=
 \bigl(hB_1B_2-s_1s_2+(s_1B_2-s_2B_1)\sqrt h\bigr)/N
\]
are integers by the two congruences. The quotient has norm one and positive conjugate. If the two candidates differ, order them to make the quotient \(u>1\). Then \(u\le(1+\sqrt5)/2\), so the integer trace \(u+1/u\) lies strictly between 2 and 3. This contradiction proves uniqueness for each \(z\). This is a counting argument and needs no computation in a quadratic field. Summing over \(h\) gives the mass bound. At \(R=1\) only \(h=1\) is possible, proving the singleton assertion.

## The precision required of a labeled reading

Let \(W=\sum_B w_R(B)\) and \(K=5R^2\). At a public rational label \(j/m\) consider the normalized complex reading
\[
             Y(j/m)=W^{-1}\sum_B w_R(B)\exp(2\pi i jB/m).
\]
Suppose the readings requested below can be estimated simultaneously to complex absolute error \(1/(8K)\). For a given modulus \(m\), invert the \(m\) Fourier coefficients by the inverse DFT with factor \(1/m\). Each residue mass is either zero or at least \(1/K\), and the average of the coefficient errors contributes at most \(1/(8K)\). Computing the inverse DFT to additional absolute error \(1/(8K)\) leaves the occupied residues distinguished by threshold \(1/(2K)\). Neither \(W\) nor the support is needed as a decoder input.

Here is one decoder with \(\operatorname{poly}(K,\log N)\) labels, arithmetic operations and bits of precision at most polynomial in those parameters. Put \(n=\lceil\log_2(2N)\rceil\). Take the first \(K^2 n+n+2\) primes. Some prime \(m_0\) in this set separates all support locations modulo \(m_0\). Indeed each nonzero difference is smaller than \(2\sqrt N\) and has fewer than \(n\) distinct prime factors, and there are at most \(\binom K2\) differences. Read every prime grid and choose one with the largest number of occupied residues. It separates the support. For each of \(n+1\) other primes \(\ell\), read the grid of modulus \(m_0\ell\). Each occupied residue modulo \(m_0\) has exactly one occupied residue above it modulo \(m_0\ell\). These identify the same integer across all the grids. CRT recovers it uniquely since the product exceeds \(2\sqrt N\). Try the integer square tests above on the recovered locations. The moduli have polynomial size by the prime number theorem. Standard finite-precision sums suffice since \(|Y|\le1\). One can query every potentially needed pair grid in advance for a simultaneous guarantee.

For \(R=1\), one may instead read just the individual prime grids. Each independently reveals \(A\bmod m\), with constant error tolerance, and CRT recovers \(A\). This is an arithmetic version of locating one coastline boundary by its mask phases. A spatial query at a nominated \(B\) computes \(w_R(B)\). A Fourier reading aggregates over the whole range of \(B\)'s. Simply evaluating all the spatial queries takes order \(\sqrt N\) queries at \(R=1\). Pooling the squared magnitudes of the singleton readings yields the same result at every label for every \(A\).

## How often the useful grid splits into rough prime components

Let \(J\asymp X/\log X\) count the primes in the block. With probability over the \(\binom J2\) pairs, for each \(u\le\sqrt X/2\),
\[
                 \Pr(u\mid A)\ll 1/\varphi(u).
\]
For each \(p\), the partner must be \(-p\bmod 2u\), a reduced class. The interval Brun–Titchmarsh inequality bounds its count by \(O(X/(\varphi(2u)\log X))\). Sum over \(p\), divide by the number of pairs and use \(\varphi(2u)\ge\varphi(u)\). [Brun–Titchmarsh for arbitrary intervals, Theorem 2](https://arxiv.org/pdf/2312.16090#page=3)

Set \(y=\lceil\log(t+2)\rceil\). Let \(m\) be the entire \(y\)-smooth part of \(A\), including multiplicities. If \(m>t\), multiplying its prime factors successively gives a divisor \(u\) with \(t<u\le ty\). All these moduli qualify for the preceding estimate for large \(t\). With \(\delta=1/\log y\), the union bound and an Euler product give
\[
 \Pr(m>t)\ll t^{-\delta}
 \prod_{\ell\le y,\ \ell\ {\rm prime}}\left(1+
   \frac{\ell}{\ell-1}\frac{\ell^{\delta-1}}{1-\ell^{\delta-1}}\right)=o(1).
\]
For large \(y\) the finitely many factors below 7 are bounded. For larger primes use \(\ell^\delta\le e\) to bound the log of the product by \(O(\sum_{7\le j\le y}1/j)=O(\log y)\). The negative exponent \(-\log t/\log y\) dominates this.

The probability of any square \(\ell^2\mid A\) with \(y<\ell\le X^{1/4}/2\) is \(O(1/y)\) by summing \(O(1/\varphi(\ell^2))\). For larger \(\ell\), the number of *integers* \(A\le2X\) divisible by such a square is \(O(X^{3/4})\) by summing \(2X/j^2\). Each \(p,A\) gives at most one \(q\), so these cost a fraction \(O(tX^{-1/4})\). Finally \(\sum_{a\le2X}2^{\omega(a)}\le\sum_{a\le2X}\tau(a)=O(X\log X)\). The same integer-to-pair comparison bounds the fraction with \(\omega(A)>6\log_2(t+2)\) by \(O(t^{-4})\).

For every remaining pair put \(B=A/m\). It is odd and squarefree, has the claimed prime factors, and satisfies \(\sqrt N/t\le B\le2\sqrt N\). The desired pair at this location is \((B,s_0)\) with \(h=m^2\). Thus even on rough grids with few components the desired feature occurs for almost all pairs. The construction of \(B\) in this proof uses the unknown \(A\).

The preceding small-grid algorithm enumerates its full schedule within the quarter budget on a much smaller fraction of inputs. Here the sparse global signal has good coverage and cheap verification. A classical method for obtaining its labeled aggregate readings from \(N\) within the quarter budget remains open. The singleton case makes the requirement exact: producing those readings suffices to factor every balanced semiprime, and given its factors one can produce the readings directly. [Deterministic small-grid algorithm and coverage](combining-small-prime-power-grids-in-a-short-trace-interval.md)
