# Fine Fourier band Grams for translated Jacobi panels

Fix an odd composite \(N\) coprime to six and put \(L=\lceil\log_2(2N)\rceil\), \(T=\lfloor\sqrt N/8\rfloor\). For a realized panel of \(t=O(L)\) pairwise coprime Jacobi rows we give a deterministic evaluation of the Fourier power in any rational arc. The same algorithm gives the complex cross term for two sign choices and a relative physical translation \(h\). At \(b=O(L)\) fractional bits relative to full-period energy, and \(|h|\le N^{O(1)}\), the bit cost is polynomial in \(L\) and the written endpoint lengths. The construction of a suitable random panel takes expected polynomial work. The least-prime experiment asks for a linear signed Fourier inversion. At the end we give an exact example of the information lost by the power statistic.

## The row source and its screening cost

Use the public row source with one held unit \(u\bmod N\). A raw trial starts with a uniform factored integer \(R\in[T,2T]\) and a uniform native unit. On success it returns \(H_i=R_i p_i q_i\); the two primes \(p_i,q_i\in(T,2T]\) and \(R_i\) are mutually coprime and coprime to every component of every preceding row. Also \(H_i\equiv1\bmod8\) and \(H_i\equiv u s_i^2\bmod N\) for a known unit \(s_i\). Uniformly in the previous accepted rows and the held unit, a raw trial has probability at least \(L^{-C_0}\) of success for a fixed \(C_0\) at sufficiently large \(N\). The soft weight at the least prime \(p\) equals one for the all-negative sign choice if \((u/p)=-1\); with enough rows the total soft weight at odd integers below \(p\) is less than \(1/4\) with high probability. These are results of the [pairwise-coprime row construction, §§1–3](https://github.com/sashakolpakov/wimmelbilder/blob/35d88d69ba6a2a7cd0059e91a6d73362dbcba67c/research/2026-12-12-072121-420278Z-hourly-f9ad4ba21541/pairwise-coprime-jacobi-probes-and-common-center-windows.md).

Add the test \(\omega(R)\le C_1\log_2(2L)\) to each trial. The supplied factorization prices the test. For uniform raw \(R\), the mean of \(2^{\omega(R)}\) is \(O(L)\): it counts squarefree divisors, and even counting all divisors gives a total at most \(2T\sum_{d\le2T}1/d\) on \([1,2T]\). By Markov's inequality a raw trial fails the new test with probability \(O(L^{1-C_1})\). Dividing by the uniform lower bound on original acceptance shows that, after the original success tests, the probability of this rejection can be made \(O(L^{-A})\) for any fixed \(A\). The argument requires no distribution claim about \(R\) for a specified pair of primes. In the accepted law at each history this costs at most \(O(L^{-A})\) in total variation. In particular the external-candidate conditional mean stays at most \(3/4+o(1)\); the native congruence is exact. All preceding least-prime conclusions thus hold after screening. Finite small sizes may be treated directly.

## The band and the two-panel statistic

Write \(m_i=\operatorname{rad}(H_i)\), \(P=2\prod_i m_i\), \(e(z)=\exp(2\pi i z)\). This period keeps exactly the parity mask and all odd prime coordinates needed to evaluate the rows. For signs \(\eta_i=\pm1\), define
\[
 w_\eta(x)={\bf1}_{x\ {\rm odd}}2^{-t}\prod_i(1+\eta_i(x/H_i)),
 \qquad \widehat w_\eta(k)=P^{-1}\sum_{x\bmod P} w_\eta(x)e(-kx/P).
\]
For a half-open arc \(B\subset\mathbb R/\mathbb Z\), written with rational endpoints (length \(\delta\)), any other sign vector \(\nu\), and integer \(h\), compute
\[
 G(B,h;\eta,\nu)=E^{-1}\sum_{k/P\in B}
  \widehat w_\eta(k)\overline{\widehat w_\nu(k)}\,e(hk/P),
 \qquad E=\sum_k|\widehat w_\eta(k)|^2 .
 \tag{1}
\]
We may replace \(h\) by its least signed residue modulo \(P\). The positive case \(h=0,\eta=\nu\) gives the normalized band energy. The sign of \(h\) in (1) corresponds to evaluating \(w_\eta(x+h)\) in the full-period correlation.

Expand the product over subsets \(S\) of rows. A private prime \(p_i\) has a zero local frequency for an absent row and requires a nonzero frequency for a present row. The resulting Fourier supports are disjoint, so the two-panel product in (1) keeps only identical subsets. At an odd prime \(\ell\mid H_i\) in a present row, its spatial factor is the Legendre symbol for an odd input exponent and the unit indicator for an even input exponent. In both cases its mean square is \(1-1/\ell\). Independence of all CRT coordinates and Parseval give
\[
 \rho_i=\prod_{\ell\mid m_i}(1-1/\ell),\qquad
 E=\tfrac12\,4^{-t}\prod_i(1+\rho_i),\qquad
 \lambda_S=\frac{\prod_{i\in S}\rho_i}{\prod_i(1+\rho_i)}.
 \tag{2}
\]
The normalized subset contribution is \(\lambda_S\chi_S\) times the conditional expectation of \({\bf1}_B(\theta)e(h\theta)\) under its power distribution, where \(\chi_S=\prod_{i\in S}\eta_i\nu_i\). In particular \(\sum_S\lambda_S=1\). The transform of the parity mask gives a fair choice of the angle shifts 0 and \(1/2\) in each subset.

## Uniform approximation on subsets with many rows

For \(s=|S|\ge1\), put \(D=\prod_{i\in S}p_iq_i\). At each of these private primes the conditional local power is uniform on nonzero frequencies. Given every other coordinate, the angle is \(\beta+j/D\bmod1\) with \(j\) uniform in \((\mathbb Z/D)^\times\). CRT multipliers permute the local units. In any interval of real length \(\delta D\), counting multiples of each divisor of \(D\) differs from the real length divided by that divisor by at most one. Inclusion–exclusion therefore gives the absolute discrepancy in arc probability
\[
 \left|\Pr(\theta\in B\mid\text{other coordinates},S)-\delta\right|
 \le \frac{2^{2s}}{\varphi(D)}
 \le \left(\frac4{(T-1)^2}\right)^s=:\kappa^s.
 \tag{3}
\]
One may count on a single lifted interval even for wrapped endpoints. This bound applies to all subarcs of \(B\). Integrating by parts along the arc, using \(d e(h\theta)/d\theta=2\pi i h e(h\theta)\), shows that the conditional modulated expectation differs from \(I_B(h)=\int_B e(h\theta)\,d\theta\) by at most \((1+2\pi |h|\delta)\kappa^s\). The same bound holds after averaging the other coordinates.

Choose the smallest nonnegative cutoff \(s_0\le t\) for which \((1+8|h|)\kappa^{s_0+1}\le 2^{-b-2}\), or take \(s_0=t\) if none exists. For large \(N\),
\[
 s_0=O\big(1+(b+\log_2(2+|h|))/L\big).
 \tag{4}
\]
Use \(I_B(h)\) for the expectation of every subset of size \(>s_0\). Their **total** error in (1) is at most \(2^{-b-2}\) by (2)–(3). Their weights need no enumeration. The signed sum over all subsets is exactly
\[
 \sum_S\lambda_S\chi_S=\prod_i\frac{1+\eta_i\nu_i\rho_i}{1+\rho_i}.
 \tag{5}
\]
Subtract the explicitly computed low-order weights from (5). Formula (5) may have small magnitude, and only absolute error is claimed.

## Exact divisibility counts on the other subsets

For \(s\le s_0\), let \(m=\prod_{i\in S}m_i\). The conditional angle is \(\theta=\beta+j/m\bmod1\), with \(\beta=0,1/2\) equally likely, and \(0\le j<m\). Its probability at \(j\) is the product, over \(\ell\mid m\), of the following per-residue weights:

| exponent of \(\ell\) in its row | \(\ell\mid j\) | \(\ell\nmid j\) |
| --- | ---: | ---: |
| odd | \(0\) | \(1/(\ell-1)\) |
| positive and even | \((\ell-1)/\ell\) | \(1/[\ell(\ell-1)]\) |

The first line follows by squaring the Gauss transform; the second by squaring the transform of the unit indicator and dividing by its mean square. The empty subset has \(m=1\) and \(j=0\). Thus the weight is \(\sum_{d\mid m} c_d{\bf1}_{d\mid j}\) by expanding a product of affine functions of the local divisibility indicators. Intersect \(B-\beta\) with the canonical \(j\)-range, splitting a wrap into two intervals. In each, count \(j\equiv0\bmod d\) by floors. With \(h\ne0\), sum their phases \(e(h(\beta+j/m))\) by geometric doubling on this arithmetic progression. This takes polynomial bit cost in the written parameters per divisor, even when the ratio is one. These evaluations are exact rationals at \(h=0\); at nonzero \(h\) we approximate the phases with an absolute bit guard.

There are \(L^{O(1+s_0)}\) subset–divisor pairs, since \(\omega(m_i)=O(\log(2L))\) after screening. Every coefficient has modulus at most one. A common denominator for the odd local probabilities divides \(\prod_{\ell\mid\prod m_i}\ell(\ell-1)\), and the denominators in (2) and (5) also have polynomial bit length. Intermediate geometric sums have modulus at most \(m\le P\); endpoint phases use rational arguments reduced modulo one. Binary doubling or direct root-of-unity evaluation with \(b+O(\log P+(1+s_0)\log(2L))\) guard bits, enlarged by a polynomial overhead, suffices by the triangle inequality. \(I_B(h)\) follows from endpoint exponentials divided by \(2\pi i h\) for \(h\ne0\) and equals \(\delta\) otherwise. This proves the deterministic absolute error \(2^{-b}\) with bit cost \(L^{O(1+s_0)}\operatorname{poly}(b,\text{written data})\). In particular all positive arcs, including near zero frequency, admit inverse-polynomial-in-\(N\) absolute error at polynomial cost. A positive arc of known mass at least \(N^{-C}\) also admits relative accuracy \(N^{-C'}\) by increasing \(b\) by \(O(L)\).

The Gram of any explicitly supplied finite collection of translations and sign choices on this same panel follows entry by entry with the requested absolute guard. Self-power alone is identical for all row signs by (2), at every frequency, whereas \(w_{(+,\ldots,+)}(1)=1\) and \(w_{(-,\ldots,-)}(1)=0\) for \(t>0\). This identity illustrates why the power result does not give the required signed sharp interval sum. The cross terms in (1) distinguish some choices of signs. Extracting the actual linear near-zero Fourier contribution that separates the least prime from the preceding integers at \(L_N[1/4,O(1)]\) cost remains an open step.

## Common translation and the absolute position of a signal

For a general family of periodic functions, translating every member by the same displacement preserves every band Gram in (1), since the two Fourier phase multipliers cancel. This holds even if every arc, every relative shift and an entire matrix of channels are supplied exactly. An elementary query bound explains the significance for interval detection.

Take \(W\) a large multiple of eight, \(P=8W\), \(I=[0,W)\), and a single nonnegative channel \(w_r(x)={\bf1}_{x=r}\). With equal prior probabilities, choose \(r\) uniformly in \([W/4,W/2)\) or in \([2W,9W/4)\). All translated band Grams and the zero Fourier coefficient are identical across these inputs. The sharp interval sum is respectively one or zero. An algorithm with \(n\) named evaluations gains at most \(O(n/W)\) in success probability over \(1/2\): fix its randomness and list the addresses on its all-zero transcript. A hit in those addresses has probability \(O(n/W)\). The same argument allows queries to named translations at known shifts. Hence constant distinguishing advantage requires \(\Omega(W)\) named evaluations in this model.

This distinction persists in the central arc itself. Write \(D_I(k)=\sum_{x\in I}e(kx/P)\), \(K=\lfloor P\Delta\rfloor\), \(1/W\ll\Delta\le1/4\). On \(K<k<P-K\) the sum of the absolute Abel difference weights of \(b_k=(1-e(k/P))^{-1}\), including its terminal weight, is \(O(1/\Delta)\), since \(\cot(\pi k/P)\) is decreasing. For either endpoint \(a=0,W\), all normalized partial geometric sums \(P^{-1}\sum_{k=K+1}^{j}e(k(a-r)/P)\) have magnitude \(O(1/W)\), by the distance from \(r\) to that endpoint modulo \(P\). Summation by parts at the two endpoints therefore bounds the complementary signed inversion by \(O(1/(\Delta W))\). The central signed contribution differs from the true zero or one by that same amount. This example concerns arbitrary translated channels and value queries. The Jacobi construction gives the actual row parameters and a fixed arithmetic origin, additional information an arithmetic inversion can use.

## Finite verification

For the synthetic rows \(3^2\cdot5\cdot13\) and \(7\cdot23\), the parity period is \(62\,790\). We formed the spatial functions for all four row-sign choices, transformed each by FFT, and independently expanded the divisible-frequency indicators for each subset. Seven arcs (including empty, wrapped, full, and singleton arcs), four signed shifts, and all sixteen ordered pairs of sign vectors gave 448 comparisons. The maximum discrepancy in the normalized Gram was \(4.10\cdot10^{-16}\). In 84 additional subset comparisons the largest error divided by the modulation bound from (3), using the actual private totients, was \(0.0600\) rounded upward. The examples exercise the positive-even-exponent line of the table and both parity atoms. The deterministic precision guarantee follows from (3)–(5); these finite comparisons check the implementation.
