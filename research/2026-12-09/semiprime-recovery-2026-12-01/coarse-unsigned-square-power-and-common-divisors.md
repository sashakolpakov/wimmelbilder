# Recovering a divisor from very coarsely rounded, unnamed Fourier addresses

Ordinary square residues provide the spatial source: draw \(r\) uniformly modulo an odd composite \(N\) and output \(r^2\bmod N\). Let \(\mu_N\) be its normalized Fourier-power law on **all** \(k\bmod N\), including zero. A proposed classical reading returns only the bin \(\lfloor k/B\rfloor\), at a public dyadic width \(B\). In this note the simulated bin law can have a fixed \(1/100\) error in total variation per independent reading.

On every sufficiently large odd semiprime, including prime squares, one public width \(B=N^{1/2-o(1)}\) suffices for verified quarter-exponent factoring from these readings, provided each reading costs at most that scale. This is coarser than the \(N^{1/4}\)-scale single-block verification. The decoder uses multiple independent readings and pays for the event that a batch contains multiples of the same prime. For general odd composites the same proof gives a width in terms of any one prime divisor, with an exact-address fallback at small widths. The spatial square source is available; sampling its coarse normalized power at this price remains open.

The simultaneous-approximation decoder has precedent in Seifert's period work and in the project's earlier proof for a named prime and nearly pure nearby harmonics. Here the power comes from the unsigned source, different divisors coexist, zero and unit addresses occur, and the approximation may remove an arbitrary constant fraction of the useful records. [Seifert](https://eccc.weizmann.ac.il/eccc-reports/2000/TR00-078/index.html) · [Earlier named-period decoder](short-window-frequencies-and-common-denominators.md) · [Earlier complete-gcd power and priced rejection](../round43_fourier_counts.md)

## How much usable data survives contamination?

Let \(n=\lceil\log_2 N\rceil\), use \(e_N(t)=\exp(2\pi i t/N)\), and write \(T(N)=\sum_{k=0}^{N-1}\gcd(k,N)\). The square source has Fourier amplitude \(N^{-1}\sum_r e_N(kr^2)\), up to conjugation from the transform convention. Its squared magnitude is \(\gcd(k,N)/N\). Indeed the change \((r,s)\mapsto(r-s,r+s)\) is invertible and summing over \(v\) gives \(N\) exactly for the \(\gcd(k,N)\) choices of \(u\) with \(ku=0\bmod N\). Hence \(\mu_N(k)=\gcd(k,N)/T(N)\). Its local laws on coprime prime-power components are independent by CRT and multiplicativity.

For **every** prime \(P\mid N\),
\[
                 \Pr_{\mu_N}(k\ne0,\ P\mid k)\ \ge\ 1/5 .
\]
To verify this let \(P^e\Vert N\), and put \(a=1-1/P\). On the \(P^e\) component the total gcd weight divided by \(P^e\) is \(1+ea\), by summing over valuations. The local zero probability is \(1/(1+ea)\), and the local unit probability is \(a/(1+ea)\). If \(e\ge2\), requiring a nonzero nonunit on that component alone has probability \((e-1)a/(1+ea)\ge2/7\). If \(e=1\), there is another prime-power component. The probability of a zero on the \(P\) component is at least \(1/2\), independently of the other components, one of which is nonzero with probability at least \(1-3/5\). These events imply the claim. If all addresses are observed exactly, a single draw already gives a proper divisor with probability at least \(1/5\).

For a reported bin law within \(1/100\) of the exact bin marginal, couple the true bin and the reported bin with disagreement probability at most \(1/100\), then include \(k\) by its conditional law given the true bin. Call a record good if its bins agree, \(k\ne0\), and \(P\mid k\). Its mass \(\lambda\) is at least \(1/5-1/100>1/20\). The subprobability on the latent \(k\) from the good records is dominated pointwise by \(\mu_N\). This permits arbitrary bias in the numerators after conditioning on a good record. No test for good records is needed.

## Recovery from a mixed batch

Take a public integer \(d\ge1\), the number of independent records, and set
\[
  K=2^{\lceil d/2\rceil}\lceil\sqrt{d+1}\rceil,\qquad
  L=320(n+1)K\,2^{\lceil2n/d\rceil}.
\]
Suppose \(1\le B\le P/L\) for some prime divisor \(P\). For bin starts \(x_i=Bj_i\), compute a first \(3/4\)-LLL-reduced vector of the rank-\((d+1)\) integer lattice
\[
       (Bc,\ c x_1-Nz_1,\ldots,c x_d-Nz_d),\qquad c,z_i\in\mathbb Z .
\]
On the all-good branch put \(c_0=N/P\). The true \(c_0 k_i\) are multiples of \(N\), and \(0\le k_i-x_i<B\). The lattice therefore has a nonzero vector of norm at most \(B c_0\sqrt{d+1}\). The LLL guarantee gives a returned vector of norm at most \(K B c_0<N\). This forces \(c\ne0\) since every nonzero vector with first coordinate zero has norm at least \(N\). Also \(|c|\le Kc_0<N\). A verified nonunit \(c\) therefore yields a proper divisor regardless of which prime it shares.

For a false candidate with \(\gcd(c,N)=1\), shortness and the rounding error imply
\[
        \|ck_i/N\|_{\mathbb R/\mathbb Z}\le 2K B/P=\epsilon
              \quad(1\le i\le d).
\]
On any nonzero gcd class write \(k/N=j/m\) in lowest terms. Under the original \(\mu_N\), \(j\) is uniform among the nonzero primitive residues modulo \(m>1\). A unit \(c\) permutes these, giving probability at most \(2\lfloor m\epsilon\rfloor/\varphi(m)\le2(n+1)\epsilon\). For the latter inequality, ordering the distinct prime factors of \(m\) yields \(m/\varphi(m)\le \prod_{j=1}^{\omega(m)}(j+1)/j\le n+1\). Apply the bound to the original **nonzero** mass and divide by \(\lambda\) for a good record. This step excludes the zero atom, which could otherwise violate the bound. Independent resets give conditional probability at most
\[
          2N\big(80(n+1)KB/P\big)^d
             \le 2N\,4^{-d}2^{-2n}
\]
that any of the fewer than \(2N\) unit candidates can qualify. Thus one batch succeeds with probability at least \(\lambda^d(1-2N\,4^{-d}2^{-2n})\). There is no need to identify the prime \(P\) or the contributing batches. Every gcd is verified and batches are repeated with fresh coins. Lattice work is polynomial in \(n,d\).

Set \(d=\lceil n^{1/4}(\log_2(n+1))^{3/4}\rceil\) or round it up within one unit using integer arithmetic. Then \(20^d=\exp(O(Q_N))\). For every odd semiprime \(N=pq\) with \(p\le q\), take the largest dyadic \(B\le\lfloor\sqrt{N}\rfloor/L\) when this is positive. The proof can use \(P=q\ge\sqrt N\), while the decoder uses only \(N\) and \(B\). This includes unbalanced products and prime squares. Bounded small inputs can be factored directly. At large \(N\) this gives
\[
     B=\sqrt N\,2^{-O(n/d+d+\log n)}
       =N^{1/2-o(1)} .
\]
The output needs only \(n/2+O(n/d+d+\log n)\) bits. The sampler may even choose different approximate distributions for different calls, provided the calls are independent with the same uniform TV bound. Its expected work must be charged on every call, including the unsuccessful batches.

For the general-input reduction, use the same bound with the largest prime divisor in place of the semiprime bound. A schedule can try all \(O(n)\) dyadic widths without knowing that prime. It suffices that for every odd composite there be one width with the specified approximation and work, either \(B\le P/L\) for a prime \(P\), or \(B=\exp(O(Q_N))\) where direct enumeration in the bin costs quarter work. A width in the latter range succeeds from the same \(1/5-1/100\) probability since the nonzero multiple of \(P\) yields a proper gcd. Outside the favorable width no accuracy is needed if time is capped. With a known uniform expected-work upper bound on a favorable call, cap at 100 times that bound and return a default bin on timeout. Markov changes TV by at most \(1/100\), still leaving good mass above \(1/20\). Check the bin range before using the output. Cap direct enumeration at the stated uniform quarter-work budget, and repeat fresh rounds, verifying each factor. Detect primes, remove even factors, and recurse on verified proper divisors. There are \(O(n)\) splits. This yields an all-input implication from the stated width-dependent classical acquisition; no promise of a coarse \(B>1\) is inferred when \(P/L<1\).

In the converse direction a factorization of \(N\) permits exact sampling at every width in polynomial work. For each \(P^e\Vert N\) choose the zero residue with integer weight \(P\), or choose one of the \(e\) nonzero valuations \(j=0,\ldots,e-1\) with weight \(P-1\) each. At valuation \(j\) multiply \(P^j\) by a uniform unit modulo \(P^{e-j}\), then combine the local residues by CRT and round once. The weights follow from the local computation above. Thus at the stated resolution on semiprimes there are reductions in both directions, with the explicit batch cost in the decoding direction.

## Two classical sources and their costs

The positive spatial sample \(r^2\bmod N\) is available in polynomial work. Its address has at most four preimages per residue on a squarefree semiprime with two distinct odd prime factors. The union of width-\(B\) bins containing nonzero multiples of a fixed \(P\mid N\) has at most \((N/P)B\) addresses. An ordinary spatial draw lands there with probability at most \(4B/P\). This applies also after a fixed bijective relabeling, by the same maximum-atom bound. Good bins would have constant mass under the desired coarse law.

A different polynomial-cost experiment samples the joint quadratic-graph power. For
\[
     G_N(k,t)=\sum_{r\bmod N}e_N(kr^2+tr),\qquad g=\gcd(k,N),
\]
the squared magnitude is \(Ng\,{\bf1}_{g\mid t}\). Translation by \(N/g\) gives cancellation when \(g\nmid t\); otherwise descend to \(N/g\) and complete the square there, treating the modulus-one case directly. The normalized joint law chooses uniform \(k\), then \(t\) uniformly among multiples of \(g\). It is cheap to generate classically. Conditional on \(t=0\) its \(k\) law is exactly \(\mu_N\); retaining that event costs \(N^2/T(N)=\Theta(N)\) trials for products of two distinct balanced primes. For the wider slice \(0\le t<H\le p\) the unnormalized \(k\) weights are \(H,p,q,N\) respectively on units, gcd-\(p\) sites, gcd-\(q\) sites, and zero. On balanced inputs accepting a wider slice increases retention to order \((H+3)/N\) and dilutes each nonzero prime class to order \(1/(H+3)\).

Finally, an empirical spatial source gives an actual sampler with its own normalization. Draw \(m\) square residues \(y_j\), put \(F(k)=\sum_j e_N(ky_j)\), and sample the fixed empirical power by uniform-address rejection with envelope \(m^2\). Its total power is at least \(Nm\) by Parseval and multiplicities, so at most \(m\) trials are needed in expectation; evaluating a trial costs polynomial work in \(m,n\), using certified phase evaluation and random-bit comparisons. Even allowing any fixed \(m\)-point multiset, every normalized atom is at most \(m/N\). Thus the union of bins containing at least one nonzero \(P\)-multiple has probability at most \(mB/P\). At the displayed balanced width and \(m=\exp(O(Q_N))\), this upper bound tends to zero as \(\exp(-\Omega(n/d))\). Averaging empirical powers before normalization gives \(\mathbb E|F(k)|^2=m+m(m-1)\gcd(k,N)/N\) for independent square residues; the white background accounts for most of this averaged power at quarter-sized \(m\). The classical lattice step is paid. Neither the spatial draws, the joint-graph sampler, nor the small empirical spectra furnish the requisite coarse address law.
