# Sampling the Fourier power of a known neighboring integer

Fix an integer \(N\) and let \(H=\lceil\sqrt N\rceil\). Use either of the two Baker–Harman samplers in the [asymmetric-neighbor construction](asymmetric-prime-quotients-for-fully-factored-neighbors.md). For every sufficiently large \(N\) these give a nonzero offset \(k\) and a fully factored \(m=N-k=d\ell\), where \(d\asymp N^{17/37}\), \(\ell\asymp N^{20/37}\) is prime, and \(|k|\ll d\). The expected cost includes generating and rejecting candidate factored integers. The prime-count input applies separately to every \(N\). [Bordellès, Luca, Moree and Shparlinski, Lemma 3.1, citing Baker and Harman](https://archive.mpim-bonn.mpg.de/id/eprint/1213/1/preprint_2017_45.pdf#page=15)

For every returned factored record, we can draw exactly from the normalized spatial Fourier power of the angular reading at this \(k\) in expected bit time polynomial in \(\log N\). Generating the initial record also has polynomial expected cost. On every balanced semiprime \(N=pq\), \(p<q<2p\), and for every returned record, the probability that the draw reveals a proper factor by gcd is
\[
                     N^{-71/74+o(1)} .
\]
At the zero angular mode the ideal draw succeeds with probability \(1-O(N^{-1/2})\). The supplied factorization in the nonzero-mode sampler plays an explicit role in its proposal distribution.

## Energy at the balanced height

Write \(W(x)=(x^{-1/2}+x^{1/2})\exp[-\pi(x+1/x)]\) and \(b_k(h)=e^{-\pi i k/h}\operatorname{sinc}(k/h)\), using \(\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)\) and \(b_0(h)=1\). The angular-cell calculation gives the following power at integer spatial frequency \(h\ge1\), with total energy \(Z\).
\[
    w_h=\frac{W(h/H)^2}{H^2}|b_k(h)c_h(m)|^2,\qquad
    Z=\sum_{h\ge1}w_h .
\]
Here \(c_h(m)\) is the Ramanujan sum. Its prime-power formula gives \(|c_h(m)|\le(h,m)\). [Angular coefficient formula](nearby-factored-products-for-the-primitive-angular-spectrum.md)

Group \(h\) by \(a=(h,m)\), then enlarge the inner sum to all multiples of \(a\). For \(0<v\le1\), \(\sum_{j\ge1}W(vj)^2\ll1/v\), and for \(v\ge1\) the sum is \(O(e^{-cv})\), with absolute \(c>0\). Both follow from \(W(x)^2\le4e^{-x}\). Every divisor \(a\mid m\) either divides \(d\) or equals \(\ell a'\) for \(a'\mid d\). For the latter sum one can include every \(a'\ge1\) and absorb the polynomial prefactor into the exponential. Hence
\[
     Z\ll \sigma_1(d)/H+e^{-c'\ell/H}
       \ll (d/H)(1+\log d).
\tag{1}
\]

There is matching energy up to logarithmic factors. Put \(J=H/d\asymp N^{3/74}\). Take \(h=dj\) with \(J\le j\le2J\), \(j\) squarefree, and \((j,d)=1\). For large \(N\) we have \(j<\ell\). Multiplicativity gives \(c_{dj}(m)=\varphi(d)\mu(j)\). Also \(1\le h/H\le2\) and \(|k|/h\ll d/H=o(1)\), so \(W\) and \(|b_k|\) are bounded below. The number of eligible \(j\) is
\[
   J\frac{\varphi(d)}d\prod_{r\ {\rm prime},\,r\nmid d}(1-r^{-2})
                +O\big(\sqrt J\,\tau(d)\big).
\]
Indeed, expand the squarefree indicator as \(\sum_{u^2\mid j}\mu(u)\). For \(u\) coprime to \(d\), count integers coprime to \(d\) in the remaining interval with error \(O(\tau(d))\) by inclusion–exclusion. Sum to \(u\le\sqrt{2J}\) and extend the absolutely convergent main term. The Euler product is at least \(1/\zeta(2)\), and \(\varphi(d)/d\ge1/(1+\log_2 d)\), since the \(i\)-th distinct prime divisor is at least \(i+1\). For each fixed \(\eta>0\), \(\tau(d)=O_\eta(d^\eta)\). This follows by bounding \(e+1\le r^{\eta e}\) for primes \(r\ge 2^{1/\eta}\) and absorbing constants for the finitely many smaller primes. Thus the main term dominates uniformly here. In particular,
\[
   \sum_{H\le h\le 2H} w_h\gg
                 \frac dH\left(\frac{\varphi(d)}d\right)^3 .
\tag{2}
\]
Equations (1) and (2) give \(Z=N^{-3/74+o(1)}\) for each accepted record. At the larger height \(H'=3v\) used with the prime band \(2v<\ell<3v\), the individual coefficient at \(\ell\) has constant magnitude. This follows from \(c_\ell(m)=\ell-1\), \(|k|/\ell=o(1)\), and \(2/3<\ell/H'<1\).

## An exact sampler for the infinite power distribution

The factorization of \(d\) suffices to draw the admissible divisor branches without listing them. For \(a\mid m\) put \(v_a=a/H\), \(B_a=\lceil 1/v_a\rceil\), and \(C_a=32\min(1,v_a^{-4})\). Use the following rational proposal weights \(L_a\), with total \(L\).
\[
 L_a=
 \begin{cases}
 64a/H,&a\mid d,\\
 32(H/(\ell u))^2,&a=\ell u,\quad u\mid d ,
 \end{cases}
 \qquad
 L=64\sigma_1(d)/H+32(H/\ell)^2\sigma_{-2}(d).
\]
Here \(\sigma_s(d)=\sum_{u\mid d}u^s\). Choose between the two branches with these total weights. Within a branch choose the exponent of each prime \(r^e\parallel d\) independently, with weights \(1,r,\ldots,r^e\) in the first branch and \(1,r^{-2},\ldots,r^{-2e}\) in the second. These finite geometric sums and the branch probabilities are rational with polynomial bit lengths. In particular \(d^2\) clears the denominator in \(\sigma_{-2}(d)\).

After choosing \(a\), keep the proposal with probability \(B_a v_a^2 C_a/L_a\). This ratio is at most one. For \(a\mid d\) we have \(v_a<1\) and \(B_a v_a<2\). In the large branch \(B_a=1\) and the ratio is one. Draw \(t=0,1,\ldots\) with probabilities \(2^{-t-1}\). Draw \(j\) uniformly with its factorization from
\[
                   tB_a+1\le j\le(t+1)B_a .
\]
Kalai's uniform factored-integer sampler up to \((t+1)B_a\), rejecting candidates below the interval, needs \(t+1\) attempts on average. Set \(h=aj\) and require \((h,m)=a\). For this unique surviving representation of \(h\), accept with probability
\[
   \frac{W(h/H)^2 |b_k(h)c_h(m)|^2}{C_a 2^{-t} a^2}.
\tag{3}
\]
Any rejection starts a fresh proposal. To check the envelope, note that \(h/H\ge v_a+t\) because \(B_a v_a\ge1\). We have \(W(x)^2\le4e^{-x}\) and \(4v^4 e^{-v}\le 4\cdot4^4 e^{-4}<32\). Therefore \(W(h/H)^2\le C_a 2^{-t}\). The gcd test gives \(|c_h(m)|\le a\), proving (3) lies in \([0,1]\). Multiplying the probabilities of choosing \(a\), keeping it, choosing its block and integer, and passing (3) gives exactly \(w_h/(2L)\). Thus the entire infinite law \(w_h/Z\) is sampled on acceptance. [Kalai's factored-integer sampler](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

The expected number of proposals is \(2L/Z=O((1+\log N)^4)\) uniformly in the factored record. Indeed \(\sigma_1(d)\le d(1+\log d)\), \(\sigma_{-2}(d)\le\zeta(2)\), and \(H/\ell\asymp d/H\). Use (2) in the denominator. The factorizations of \(a,j\) give \(c_h(m)\) exactly. For (3), compare an independent uniform binary real with certified approximations of the right-hand side. With \(b\) bits after the binary point the unresolved comparison has probability \(O(2^{-b})\), conditional on all proposal data. Approximating the ratio to this absolute tolerance costs polynomial bit work in \(\log N,t,b\), including the \(2^t/C_a\) scaling and rational reduction of the sinc argument. For example the real exponential has exponent of magnitude polynomial in \(N,t\) and can be truncated once a rigorous upper bound falls below the working tolerance. This comparison also terminates almost surely for probabilities zero and one. The geometric distribution of \(t\) pays for the interval rejection and all precision costs in expectation. The success test may correlate with a proposal's cost. Independent restarts give total expected work equal to expected work per proposal divided by its acceptance probability. These estimates hold for every supplied factored record from either sampler.

## Probability of seeing a factor

Take \(N=pq\) with \(p<q<2p\). On this sampler \(0<|k|\ll d<p\) for large \(N\), so both \(p\) and \(q\) are coprime to \(m=N-k\). For \(r=p\) or \(q\), \((rj,m)\le j\). Since \(r/H\) is bounded above and below by positive constants,
\[
      \sum_{r\mid h}w_h\le H^{-2}
                \sum_{j\ge1}j^2 W(rj/H)^2=O(H^{-2}).
\]
Conversely \(c_p(m)=-1\) and \(|k|/p=o(1)\), so \(w_p\gg H^{-2}\). This proper-factor witness lies below \(2H\). The total unnormalized mass at proper gcds is consequently \(\asymp H^{-2}\) under the full law before normalization. Dividing by (1) and (2) puts the probability between \(c/[Hd(1+\log d)]\) and \(C(1+\log d)^3/(Hd)\). As \(Hd\asymp N^{71/74}\), this proves the stated exponent for each record.

For comparison, use \(m=N\) and \(k=0\) in the exact power formula. The single term at \(p\) has \(w_p\gg1\). All \(h\) coprime to \(N\) contribute \(O(1/H)\) in total since \(|c_h(N)|\le1\). Multiples of \(N\) contribute \(O(e^{-cN/H})\) by the same large-divisor bound as in (1). This proves the zero-mode success bound. At \(k=0\), forming the divisor weights and drawing prime exponents by the method above would use a factorization of \(m=N\). Producing that successful draw from the public readings alone remains open. The probability calculation concerns direct gcd readout of the sampled frequencies.
