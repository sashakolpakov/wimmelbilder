# Repeated spatial readings at a certified common angular mode

Let \(N=pq\) with odd primes \(p<q<2p\), let \(H\le p<2H\) be the matched dyadic height, and take any integer \(X\ge N\). Initially choose \(D\) uniformly from the integers in \([X,2X)\) and draw two independent original Fourier pairs. Condition their joint law on both angular labels being nonzero multiples of \(D\). For all sufficiently large \(N\), this two-reading law has a publicly testable event of probability
\[
       \gg \frac{1}{\log^3(2H)\log(2+X/N)}.                         \tag{1}
\]
On this event the two signed quotients are both \(+1\), the common angular mode is \(k=D\), and the record gives the complete factorization of \(m=k-N>0\). Its conditional seed law can also be generated directly in expected bit work polynomial in \(\log(2NX)\). Each retained seed supports any number of independent exact spatial readings at that same \(k\). Each additional reading costs a bounded expected number of proposals and polynomial expected bit work in \(\log(2NX)\), uniformly over the retained seeds.

For each seed, the probability of a proper spatial gcd in one fresh reading is \(O(H^{-2})\). Averaged over the certified seed law it is \(\Theta(H^{-2})\), including at \(X=N\) when the cofactor below is fixed to \(1\).

## The event in the two-reading experiment

Put \(T=\lceil\sqrt N\rceil\). Let \(\mathcal A\) be the primes \(h\in[T/2,9T/16]\) with \((h,N)=1\) and \(\|N/h\|\ge1/32\), where \(\|\cdot\|\) is distance to the nearest integer. Then \(|\mathcal A|\asymp H/\log(2H)\). In fact the fixed-ratio prime number theorem puts a fraction tending to \(1/4\) of the unit primes of \([T/2,3T/4]\) in the smaller interval. On that full interval the fixed-input prime reciprocal discrepancy bounds the fraction with \(\|N/h\|<1/32\) by \(1/16+O(T^{-1/32})\). This is a count of eligible actual prime rows. Sampling them uniformly requires only rejection of uniform integers with certified primality, gcd, and integer remainder tests. [Prime reciprocal discrepancy, equation (1)](prime-reciprocal-discrepancy-for-nearby-factored-products.md)

Set \(x=X/N\). Define \(\mathcal J\) to consist of the positive integers satisfying
\[
  4(x-1)\le j<6x-3,\qquad (j,N)=1,\qquad
  j=1\quad\text{or}\quad j=d r\ \text{for some }1\le d\le8
       \text{ and prime }r ,
\]
where the interval and gcd apply in both cases. Membership and a complete factorization are decidable by testing up to eight divisions and primality of the resulting quotients. Each integer is counted once, including those with several representations.

We have \(|\mathcal J|\gg x/\log(2+x)\). To see this, take primes \(r\in[\lceil x/2\rceil,2\lceil x/2\rceil]\) coprime to \(N\). Their count is \(\gg x/\log(2+x)\) for large \(x\) by the prime number theorem, even after removing two primes. For bounded \(x\) and sufficiently large \(N\), none of these primes divides \(N\), and Bertrand's postulate supplies a prime (use \(2\) at the endpoint \(\lceil x/2\rceil=1\)). Choose \(d=\max(1,\lceil4(x-1)/r\rceil)\le8\). The interval length is \(2x+1\) and \(r\le2\lceil x/2\rceil<2x+1\), so \(dr\) belongs to the interval. Since \(p,q>8\), it is a unit. Any resulting \(j\) has at most eight such representations. The whole candidate interval contains \(O(x)\) positive integers.

In the two-reading experiment require \(t_1=t_2=1,\ h_1,h_2\in\mathcal A\), and require \((D-N)/(h_1h_2)\) to be an integer \(j\in\mathcal J\). These are tests on the observed record. Conversely, each ordered pair \(h_1,h_2\in\mathcal A\) and \(j\in\mathcal J\) gives exactly one such record with \(D=N+jh_1h_2\). Indeed \(N/4\le h_1h_2\le N/3\) for sufficiently large \(N\), and the interval for \(j\) gives \(X\le D<2X\). The integers \(D\) and \(m=jh_1h_2\) are coprime to \(N\). Merging the factors works also for \(h_1=h_2\) or repeated primes in \(j\), with \(\tau(m)\le 2^2\cdot 8=32\). At \(X=N\) one may impose \(j=1\) throughout, preserving (1) up to a constant.

Write \(W(y)=(y^{-1/2}+y^{1/2})e^{-\pi(y+1/y)}\) and \(A(y)=yW(y)\). At nonzero \(k\) the original unnormalized mass of \((h,k)\) is
\[
 w_{h,k}=\frac{A(h/H)^2 c_h(N-k)^2}{\pi^2 k^2}\sin^2(\pi k/h),
                                                               \tag{2}
\]
where \(c_h\) is the Ramanujan sum. For either selected row, \(h\mid m,\ c_h(N-k)=\varphi(h)=h-1\), and \(k/h\equiv N/h\bmod1\). Also \(h/H\) lies in a fixed compact subinterval of \((0,2)\). Hence \(w_{h,k}\asymp H^2/X^2\) with absolute constants. [Original spatial and angular weights](joint-angular-and-spatial-fourier-power-sampling.md)

The certified records have total unnormalized two-reading mass
\[
  Z_C=\sum_{h_1,h_2\in\mathcal A,\ j\in\mathcal J}
         w_{h_1,D}w_{h_2,D}
  \gg \frac{H^4}{X^3\log^2(2H)\log(2+x)} .
\]
Here \(H^2\asymp N\). The full pool counts one copy of each product weight for its shared \(D\). Its total mass is at most the two-row rejection envelope \(O(\log(2H)H^4/X^3)\), since \(X\ge N\ge H^2\). Division proves (1) under the original generated-modulus law. [Two-reading target and full envelope](independent-fourier-readings-at-one-generated-modulus.md)

For direct exact generation, draw two independent uniform members of \(\mathcal A\), and independently draw a uniform member of \(\mathcal J\) by rejection on integers in its interval. The expected candidate counts are \(O(\log(2H))\) per prime and \(O(\log(2+x))\) for \(j\). Set \(D=N+jh_1h_2\) and accept proportionally to \(w_{h_1,D}w_{h_2,D}\), using common envelope \(256H^4/X^4\) by \(A(y)^2\le4\) and \(h_i<2H\). The lower weight bound gives constant expected restarts. This produces the exact event-conditioned tuple, including its modulus distribution. The comparison to the unconditioned pool in (1) uses its own normalization.

## Fresh spatial draws at the retained integer

After certification fix the entire seed. The fresh target is the original single-pair law of \(h'\mid k\) at its exact signed \(k=D\). Set \(Z_k=\sum_{h'\ge1}w_{h',k}\). Draw a uniform divisor \(a\mid m\) from the known prime exponents. With \(B=\lceil H/a\rceil\), choose \(b\ge0\) with probability \(2^{-b-1}\) and a uniform factored \(v\) in \(bB<v\le(b+1)B\). Set \(h'=av\) and restart unless \((h',m)=a\). Every positive row has a unique surviving representation, of proposal mass \(Q=2^{-b-1}/(B\tau(m))\). Its Ramanujan sum is computed from the factors of \(h'\), for example by \(c_{h'}(m)=\mu(e)\varphi(h')/\varphi(e)\) with \(e=h'/(h',m)\). [Factored geometric blocks and the spatial conditional](spatial-frequency-updates-beyond-the-central-angular-band.md)

For each surviving proposal use \(|c_{h'}(m)|\le a\). With \(y=h'/H\) we have \(A(y)^2\le4e^{-2y}\), by bounding \(y(1+y)^2\) by \(4\) on \(y\le1\) and by \(4e^{3y}\) on \(y\ge1\). Also \(b\le y\). For \(a\le H\), \(Ba^2\le2H^2\). For \(a>H\), \(B=1\) and \(a^2e^{-y}\le H^2 y^2 e^{-y}\le H^2\). Equation (2) consequently gives \(w_{h',k}/Q\le 32\tau(m)H^2/k^2=:E_0\) on every block. Keep \(h'\) with probability \(w_{h',k}/(QE_0)\). Because the certified \(h_1\) contributes \(\gg H^2/k^2\) to \(Z_k\), the mean proposal count \(E_0/Z_k\) is bounded absolutely. The same inequalities give \(Z_k\asymp H^2/k^2\) uniformly on these seeds.

Each block takes \(b+1\) uniform factored-integer draws in expectation by prefix rejection. In the real comparisons above, the sine phase is reduced by integer division, the rational prefactors have polynomial bit lengths in the inputs and block index, and an exponential below the absolute work tolerance can be bounded by its tail. Certified enclosures and an independent uniform binary real decide the comparison with chance \(O(2^{-v_0})\) of needing more than \(v_0\) bits of absolute precision. The geometric block index pays for the full infinite spatial tail and the output length. Fresh randomness gives conditional independence even given the entire retained seed. Any prescribed \(J\) fresh readings have expected work \(O(J\,\operatorname{poly}(\log(2NX)))\) after the seed acquisition. This price permits \(|k|/H\) to grow arbitrarily on the certified records.

## Proper gcd probability

For either \(u=p\) or \(q\), put \(h'=u v\). Since \(u\nmid m\), \(|c_{uv}(m)|\le(uv,m)\le v\). In (2), \(u/H\in[1,4)\), so the sum of weights over \(u\mid h'\) is at most \(C k^{-2}\sum_{v\ge1} v^2e^{-2v}\). Dividing by \(Z_k\gg H^2/k^2\) proves the pointwise \(O(H^{-2})\) proper-gcd upper bound. A union bound costs a factor \(J\) over \(J\) fresh draws.

For the average lower bound, \(c_p(m)=-1\) and \(A(p/H)^2\gg1\), so the \(p\)-row alone contributes conditional probability \(\gg H^{-2}\sin^2(\pi jh_1h_2/p)\). The certified seed density relative to independent uniform \(h_1,h_2,j\) is bounded above and below by positive absolute constants, by (2). The members of \(\mathcal A\) are distinct modulo \(p\) because their interval has length less than \(p\). For each fixed unit \(j\), additive orthogonality and Cauchy–Schwarz therefore give
\[
 \left|\sum_{a,b\in\mathcal A}e^{2\pi i j ab/p}\right|
 \le |\mathcal A|^{1/2}
      \left(\sum_{a\bmod p}\left|\sum_{b\in\mathcal A}e^{2\pi i j ab/p}\right|^2\right)^{1/2}
 =\sqrt p\,|\mathcal A|.
\]
As \(|\mathcal A|\gg H/\log(2H)\), the independent uniform pair has mean squared sine \(1/2+O(\sqrt p/|\mathcal A|)\), uniformly in \(j\). The certified seed law thus has mean squared sine bounded below. This proves the matching average \(\Omega(H^{-2})\) at every \(X\ge N\). At matched height the spatial gcd yield per fresh reading remains of order \(N^{-1}\) on average.
