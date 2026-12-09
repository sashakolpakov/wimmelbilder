# Factoring from the logarithm of a parity probability

Let \(b\ge9\) be odd and composite, \(L=\lfloor\log_2 b\rfloor+1\), and let \(t\ge1\) be a binary integer. Among the primitive pairs \(0\le u,v<b\), \(\gcd(u,v,b)=1\), assign weight \(\gcd(v,b)^{t+1}\). Write \(H_t(b)\) for the expectation of \(4\mathbf1_{\{v\ {\rm odd}\}}\) in this law. The coordinate \(v\) is its canonical integer representative. One number \(\ell\) satisfying \(|\ell-\log_2 H_t(b)|\le1\) suffices to find a verified proper divisor in
\[
       (1+b^{1/4}/t)\operatorname{poly}(L,\log(2t))
\]
additional bit operations. At \(t=\lceil b^{1/4}\rceil\) the decoding cost is polynomial in the input length. At \(t=64\lceil\sqrt b\rceil+3\), rounding recovers the least prime itself. These conclusions apply to odd prime powers as well. Primality testing and division by two handle the other inputs in recursive factorization. Each invocation uses the parameters of its own composite input.

The coordinate law, the depth-reflection sampler at exponent two and the parity involution were developed in the companion discussion. This note gives the bounds for a logarithmic scalar reading and a deterministic algorithm for ordinary absolute accuracy. The scalar here is an additional input to the factor decoder. [Cyclic ideal coordinates and prescribed depths](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md)

## Exact expectation

Write \(D=\gcd(v,b)\) and \(C_b(D)\) for the number of primitive pairs of depth \(D\), divided by \(\varphi(b)\). The unit action on primitive pairs is free. For \(e=b/D\), the second coordinate has the form \(v=Dj\) with \(j\) a canonical unit modulo \(e\). Each such \(v\) has \(b\varphi(D)/D\) admissible first coordinates. At \(e>1\), the map \(j\mapsto e-j\) reverses parity. At \(e=1\), \(v=0\). Therefore
\[
  H_t=2U/(1+U),\qquad U=\sum_{e\mid b,\ e>1}C_b(b/e)e^{-(t+1)} .
\]
Here \(e\) in the sum denotes an integer divisor. The counts multiply over prime powers. At \(p^a\Vert b\), the count at depth \(p^{a-j}\) is \(1\) for \(j=0\), \((1-1/p)p^j\) for \(0<j<a\), and \(p^a\) for \(j=a\). With \(x_p=p^{-t}\), this gives
\[
  1+U=\prod_{p^a\Vert b}(1+u_p),\qquad
  u_p=(1-1/p)\sum_{j=1}^{a-1}x_p^j+x_p^a .
\]
All local weights are positive and \( (1-1/p)x_p\le u_p\le a x_p\). For the least prime \(p\mid b\), \(x_p\le1/3\), so \(2u_p/(1+u_p)\ge x_p\). Also \(1-\prod_i(1+u_i)^{-1}\le\sum_i u_i\). Consequently, when \(2^h\le p<2^{h+1}\),
\[
                   p^{-t}\le H_t\le 2(L/h)p^{-t}.
                   \tag{1}
\]
The upper bound uses \(\sum_{r\mid b,\ r\ {\rm prime}}v_r(b)\le L/h\). At \(t=1\) the local sum telescopes to \(u_p=1/p\) for every valuation.

## Decoding a log reading

For each integer \(1\le h\le L/2\), intersect \([h,h+1]\) with
\[
 \left[(-\ell-1)/t,\;(-\ell+1+\log_2(2L/h))/t\right] .
\]
On the least prime's band the intersection contains \(\log_2p\) by (1). In an implementation one can replace \(\log_2(2L/h)\) by its integer ceiling, computed by shifts and comparisons. Exponentiate the clipped interval to base two, allowing an outward error below one at either endpoint. \(O(L+\log(2t))\) working bits suffice for constant-precision physical endpoints on these bands with a binary integer or bounded-precision dyadic log reading. A floor of the logarithm qualifies. The decoder can reject malformed or excessive-length data. The number of integers covered in the band is
\[
 O\big(1+2^h(1+\log(L/h))/t\big),
\]
by the derivative bound for the exponential on that clipped band.

Use the divisor-listing algorithm on consecutive blocks of \(2^{\lfloor h^2/L\rfloor}\) integers, shortened at the endpoints, retaining only the integers of the band. Each block costs polynomial bit work and lists every divisor in it. Specifically, with stride one the cited construction splits a block into at most eight short intervals and produces integer polynomials vanishing at every divisor offset there. It extracts their integer roots and checks divisibility. It also tests small blocks directly. [Divisor listing on a length band](sharp-divisor-heat-sums-in-supplied-operand-residues.md#listing-the-marked-divisors-of-a-retained-product)

The number of blocks per band is \(O(1+2^{h-h^2/L}(1+\log(L/h))/t)\). For \(h\ge L/4\), the logarithmic factor is bounded and \(h-h^2/L\le L/4\). For \(h<L/4\), it is enough that \(h-h^2/L\le3L/16\) and \(1+\log L=O(2^{L/16})\). Finally \(2^{L/4}\le2^{1/4}b^{1/4}\). Test the resulting candidates and return any verified proper divisor. The least prime is covered since \(p\le\sqrt b\). The factor \(O(L)\) for the number of bands is included in the displayed polynomial.

There is also a direct rounding regime. Set \(t=64\lceil\sqrt b\rceil+3\). We have \(C_b(b/e)\le e\) and \(C_b(b/p)\ge p-1\), so an integral tail gives
\[
 (1-1/p)p^{-t}\le U\le \sum_{n\ge p}n^{-t}
             \le p^{-t}(1+p/(t-1)).
\]
In particular \(p^{-t}\le H_t<3p^{-t}\). Any log reading as above changes \(-\ell/t\) from \(\log_2 p\) by at most \(3/t\). Hence \(2^{-\ell/t}\) differs from \(p\) by at most \(p(2^{3/t}-1)<1/8\). Evaluating it to absolute error \(1/8\) and rounding gives \(p\). Conversely, with \(p\) known, \(1-t\log_2p\) approximates \(\log_2H_t\) to within one. For an explicit numerical guard, \(U\le(1+1/64)p^{-t}<1/8\) and \(U\ge(2/3)p^{-t}\), so \(32/27\le H_t/p^{-t}\le 2(1+1/64)\). Approximating \(1-t\log_2 p\) to another \(1/16\) still meets the unit error budget. This converse supplies an approximate logarithm; deciding the exact floor can require a closer comparison. The signed logarithm at these temperatures has \(O(\log(2t)+\log L)\) integer bits. An ordinary absolute enclosure small enough to resolve \(H_t\) on this scale generally takes order \(t\log p\) fractional bits.

## Computing the scalar to ordinary absolute accuracy

For requested absolute error \(2^{-T}\), \(T\ge1\), set \(j=\max(1,\lceil(T+\lceil\log_2(16L)\rceil)/t\rceil)\). Find and strip the prime factors of \(b\) through \(Y=2^j\). Cap this search at \(\lfloor\sqrt b\rfloor\), retaining the remaining prime as well if the cap is reached. Compare \(j\) before constructing \(Y\) to avoid allocating an oversized cutoff. The factorial block product and multipoint evaluation algorithm, with restarts after stripping full prime powers, costs \(O((1+\min(2^{j/2},b^{1/4}))\operatorname{poly}(L))\). [Small-prime search and its bit cost](sampling-product-congruences-by-prime-size.md)

Compute \(P_Y=\prod_{p\ {\rm found}}(1+u_p)\) and return \(2(1-1/P_Y)\) with rounding error at most \(2^{-T-1}\). Omitting the other factors changes the answer by at most
\[
    2\sum_{p>Y,\ p\mid b} u_p\le 2L Y^{-t}\le2^{-T-3}.
\]
For a full search the truncation error is zero. For the numerical computation one can multiply the inverse factors, all at most one, using outward-rounded fixed point arithmetic. To evaluate \(p^{-t}\), start from \(1/p\) and use binary powering clipped to \([0,1]\). Allocating \(O(\log(2t))\) guard bits absorbs the amplification at squarings. Successive local powers and sums use at most \(L\) exponents per factor, and \(1+u_p\ge1\) in every division. An additional \(O(\log(2L))\) guard bits with a sufficiently large absolute constant absorb the resulting polynomial number of errors. Thus the total bit cost is
\[
 (1+\min(2^{j/2},b^{1/4}))\operatorname{poly}(L,T,\log(2t)).
\]
This algorithm can certify an accurate absolute answer even when the whole signal is smaller than the requested error. Acquiring its logarithm to unit error for all inputs at the quarter target remains open.
