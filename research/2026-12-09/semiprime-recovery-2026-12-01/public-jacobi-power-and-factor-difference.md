# A publicly samplable Fourier reading of the factor difference

Let \(N=pq\) for distinct odd primes and use the two disjoint masks \(A,B\) of the [constant-contrast experiment](constant-contrast-factor-bit-masks.md). Now illuminate both masks with the entire Jacobi spectrum. The spatial Jacobi character is primitive modulo \(N\), so its squared Fourier magnitude is constant on the units and zero elsewhere. This follows by multiplying the two prime Gauss sums. All Fourier transforms below use the integer grid \(k/N\) and unnormalized sums. [Gauss sum calculation](four-hidden-modulations-power-sampling.md)

For a full-grid draw the weight of \((k,z)\), \(z=\pm1\), is
\[
                 V(k,z)=|\widehat A(k)+z\widehat B(k)|^2.
\]
For a Jacobi draw condition this law on \(\gcd(k,N)=1\). In both laws sum the weights before dividing by the total. Write \(m=2H\mid D\), \(H\ge4\), and \(13D\le N\). On a width good for both primes, \(5D\le p,q\le12D\). The public residue hypothesis \(r\equiv1\bmod4\) may be any candidate.

## The exact joint contribution from the two primes

For \(\ell\in\{p,q\}\), set \(u_\ell=(4/D)\sum_{a} A(a)B(a+\ell)\), summing over \(a=0,4,\ldots,D-4\). Thus \(|u_\ell|\le1\). The \(\ell\) harmonics at \(j/\ell\), including zero, have total weight \((17/2)D\ell\), and their signed mean is \(2u_\ell/17\). The proof folds the two spatial masks modulo \(\ell\). Only \(b-a=\ell\) contributes a cross pair, and only diagonal terms occur within each mask. This works for either prime and arbitrary \(r\).

The full-grid weight is \((17/2)DN\) and its signed mean is zero by disjointness. The harmonic sets for the two primes intersect only at zero, where both masks have zero transform. Removing their weights therefore gives
\[
 \Pr_{\rm full}(\gcd(k,N)>1)=\frac{p+q}{N},\qquad
 \mathbb E_{\rm Jacobi}z=-\frac{2}{17}\frac{pu_p+qu_q}{N-p-q}.
\]
At the first lift \(u_\ell=(2/\ell)\). When \(N=3,5\bmod8\), name \(p\) by \((2/p)=1\), regardless of size order. The signed mean is exactly \(-2(p-q)/(17(N-p-q))\).

There is a short exact sampler for the marginal sign on this good width. Draw one independent uniform occupied address from each mask and compute \(g=\gcd(b-a,N)\). On \(g=1\) return a fair sign. On \(g=\ell>1\), compute both factors and return a sign with rational mean
\[
                  -\frac{8D\,\ell A(a)B(b)}{17(N-p-q)} .
\]
Here \(g=N\) is impossible, \(p,q\ge5D\), and the absolute mean is at most one for sufficiently large \(D\). Indeed \(\ell/(N-p-q)\le1/(5D-1-12/5)\) since \(p,q\in[5D,12D]\). The event \(g=\ell\) has probability \(1/(4D)\) and the conditional product of the mask signs averages to \(u_\ell\). This proves the formula, including paths that disclose a factor. It takes expected polynomial bit work. The frequency can also be supplied, as follows.

## Sampling the address together with its label

Both masks repeat an \(m\)-block over whole blocks with zero weights outside their windows. Within a block, each occupied class modulo 4 consists of at most three constant-sign segments. Thus each transform is a sum of geometric products with the same window structure. Write \(T_b(\theta)=\sum_{j=0}^{b-1}\exp(2\pi i j\theta)\). Each term, apart from a sign and a unit phase, is
\[
              T_R(4k/N)\,T_L(mk/N),\quad R\le m/4,\quad L\le8D/m .
\]
There are at most nine terms in the sum for either combination \(A\pm B\). The formula for \(B\) uses \(\sigma(b)\) constant on a class modulo 4.

Let \(s\in\mathbb Z/m\) be the nearest integer to \(mk/N\) on the circle, \(h\) its distance from the nearest multiple of \(m/4\), and \(v\) the centered representative of \(k-\lfloor sN/m\rfloor\bmod N\) using \(0\le s<m\). Set \(L_0=\lceil N/D\rceil\) and
\[
 u=2^{\lfloor\log_2(1+h)\rfloor},\qquad
 w=2^{\lfloor\log_2(1+\lfloor |v|/L_0\rfloor)\rfloor}.
\]
Nearest-\(s\) ties cannot occur because \(N\) is odd. From \(|T_b(\theta)|\le\min(b,1/(2\|\theta\|))\), the first geometric factor is at most \(m/(1+h)\). For the second, use its length when \(|v|<L_0\). Otherwise the distance of \(k\) from the circular center \(sN/m\) is at least \(|v|-1\ge |v|/2\), and nearest-\(s\) ensures there is no wrap in \(m\) times this distance divided by \(N\). Hence the second factor is at most \(8D/[m(1+\lfloor |v|/L_0\rfloor)]\). In particular
\[
                       V(k,z)\le (72D)^2/(u^2w^2).
\]

Propose \(s\) on the full \(m\)-circle with weights \(u^{-2}\), \(v\) on the centered \(N\)-interval with weights \(w^{-2}\), and a fair \(z\). For the \(2^i\) shell there are at most \(8\cdot2^i\) choices of \(s\), and at most \(2L_0\,2^i\) choices of \(v\). Shells are unions of constantly many integer intervals. Count them exactly, including the last partial shell, choose a shell by its rational mass, and draw an entry uniformly. There are \(O(\log N)\) shells. The two weight totals are at most \(16\) and \(4L_0\).

Form \(k=\lfloor sN/m\rfloor+v\bmod N\). Reject unless the nearest index of \(k\) is \(s\). Each address has one surviving representation. Accept it with probability \(V(k,z)u^2w^2/(72D)^2\). The output law is exactly proportional to \(V\). Expected proposals are bounded by an absolute constant since the full envelope is at most \(2(72D)^2\cdot16\cdot4L_0=O(ND)\). The total true weight is \((17/2)DN\).

Each Bernoulli comparison can be exact in expected polynomial bit work. For \(k=0\) the weight vanishes. At other addresses the two geometric denominators have magnitude at least \(2/N\), using \(\gcd(4m,N)=1\). Evaluate the endpoints of certified trigonometric intervals at precision \(b+O(\log N)\) to enclose the acceptance probability in an interval of length \(2^{-b}\). All prefactors and inverse denominator bounds are polynomial in \(N\). A uniform random binary fraction decides the comparison after expected polynomial work by refinement, including if the target is exactly zero or one. The probability that \(b\) bits fail to resolve a comparison is \(O(2^{-b})\).

Discard nonunit outputs to obtain the Jacobi address and sign. At a good width the acceptance probability is exactly \(1-(p+q)/N\). At any allowed width a uniform lower bound also holds. For the \(D/4\) addresses in the first progression, the maximum multiplicity of one residue modulo \(\ell\) is \(\lceil D/(4\ell)\rceil\). By Cauchy–Schwarz and Parseval the nonunit share of its power is at most \(D/(2N)+1/p+1/q\le1/26+8/15\). This mask supplies \(1/17\) of the pooled power across signs, so the Jacobi acceptance is greater than \(1/40\). The one-geometric-factor dyadic proposal used in earlier work is a precursor of this two-scale construction. [Earlier proposal](paired-frequency-readings-and-cyclic-masks.md)

## What the accessible readings can distinguish

On the good balanced width, the total variation distance between the address-and-label laws above is exactly \((p+q)/N\), since the Jacobi law is a conditioning of the full grid. For \(T\) adaptive draws at such widths, a stepwise coupling on matching histories gives distance at most \(T(p+q)/N\). For labels alone one can compare with independent fair signs. With absolute conditional mean bounded by \(b_0=2(p+q)/(17(N-p-q))\), the per-call relative entropy to a fair sign is at most \(b_0^2\) by \(\log(1+x)\le x\). The chain rule and Pinsker's inequality give distance at most \(b_0\sqrt{T/2}\). This bound concerns the additional information supplied by the labels on a fixed input; the rest of the algorithm can still use \(N\).

A width bound persists for broader filters. If \(C\) has complex weights on an interval of \(W\le N\) addresses, folding at \(\ell=p,q\) and applying Cauchy–Schwarz bounds the nonunit share of its full-grid Fourier power by
\[
       \frac{p\lceil W/p\rceil+q\lceil W/q\rceil}{N}
       \le\frac{2W+p+q}{N}.
\]
The same bound holds for any positive sum of such powers or a common invertible dilation of the addresses. A product of \(t\) Fourier amplitudes on windows of length \(13D\) has spatial support in an interval of length at most \(1+t(13D-1)\). For \(D=O(\sqrt N)\) and \(t=L_N[1/4,O(1)]\), the share is at most \(N^{-1/2+o(1)}\) on balanced inputs. This includes small-norm differences whenever their combined support satisfies the same condition. Distinct large dilations can violate that support condition.

The public sampler realizes an actual numerical address and signed reading. The single-prime experiment has order-one bit contrast. The public Jacobi experiment has order-\(N^{-1/2}\) contrast or less, even with both primes present. A quarter-cost acquisition of the former still needs an arithmetic source.

As a finite check, direct FFTs on 23 mask banks verified both the nonunit mass and the Jacobi sign formula to absolute error below \(2.1\cdot10^{-16}\). All 1,254,886 address-and-label envelope inequalities in those banks held. The tests used small semiprimes with known factors for the reference distributions.
