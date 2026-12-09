# Opposite angular readings at complementary spatial heights

Let \(N=pq\) for distinct odd primes \(p<q\), and put \(n=\lceil\log_2(2N)\rceil\). Choose a public dyadic height \(P\le\sqrt N\), let \(Q=\lceil N/P\rceil\), and set \(X=3N\). Use height \(P\) for the first Fourier pair and \(Q\) for the second. Initially \(D\) is uniform over the integers in \([X,2X)\), independently of the two independent pairs. Condition jointly on both angular labels being nonzero multiples of \(D\).

At the matched height \(P\le p<2P\), for \(P\ge n^2\) and sufficiently large \(N\), this joint law has a publicly testable event of probability \(\gg n^{-7}\) on which the angular labels are \(+D,-D\). There is an exact polynomial-expected-bit-time sampler for the entire joint law and a direct sampler for the event-conditioned records that also returns **both complete factorizations** of \(D-N\) and \(D+N\). At either retained angular label one can draw fresh independent spatial rows at its corresponding height, in polynomial expected bit work per draw averaged over the certified seeds. The constants and polynomial exponents are independent of \(q/p\).

All construction parameters are public once \(P\) is chosen. The dyadic list up to \(\sqrt N\) contains the matched choice. Trial division up to \(2n^2\) handles the smaller-factor case excluded by \(P\ge n^2\). More generally trial division up to a public bound \(Y\) costs \(O(Y\operatorname{poly}(n))\). The construction below concerns availability of opposite readings at larger scales.

## Prime rows at either height

For \(S=P,Q\) let \(\mathcal A_S\) consist of the unit primes \(\ell\in[S/2,3S/5]\) satisfying \(\|N/\ell\|\ge1/(1000n)\), with \(\|\cdot\|\) the distance to the nearest integer. Uniformly for both heights,
\[
                      |\mathcal A_S|\gg S/\log(2S).
\]
Indeed a prime failing the distance test divides an integer in \([N-S/(1000n),N+S/(1000n)]\). These integers are positive and at most \(2N\), since \(S\le N\). Each has at most \(\log(2N)/\log(S/2)\) distinct prime divisors of this size. The number removed is at most
\[
      \left(2S/(1000n)+1\right)\frac{\log(2N)}{\log(S/2)}.
\]
For \(S\ge n^2\) and large \(n\), this is less than \(S/(100\log S)\). The fixed-ratio prime number theorem supplies at least \(S/(20\log S)\) primes before the test, and at most two divide \(N\). Primality, gcd, and the distance test are decidable with integer arithmetic in polynomial bit time. [Earlier prime-divisor count away from zeros](high-angular-spatial-refresh-from-factored-offsets.md) · [Prime number theorem](https://dlmf.nist.gov/27.11)

Let \(A(y)=(y^{1/2}+y^{3/2})e^{-\pi(y+1/y)}\). For nonzero \(k\), the unnormalized weight at height \(S\) is
\[
 w^{(S)}_{h,k}=\frac{A(h/S)^2c_h(N-k)^2}{\pi^2 k^2}\sin^2(\pi k/h).
 \tag{1}
\]
Here \(c_h\) is the Ramanujan sum. The row mass is \(S_h^{(S)}=A(h/S)^2\varphi(h)/h\), and the total \(\mathcal T_S\asymp S\). [Joint weight and spatial normalization](joint-angular-and-spatial-fourier-power-sampling.md)

Choose distinct \(\ell_+\in\mathcal A_P,\ell_-\in\mathcal A_Q\). For sufficiently large \(N\) there are \(\gg |\mathcal A_P||\mathcal A_Q|\) ordered choices even if the intervals overlap. Keep
\[
 D\equiv N\bmod\ell_+,\qquad D\equiv-N\bmod\ell_-,\qquad (D,N)=1 .
\]
Since \(N\le PQ<N+P\), the CRT stride is between \(N/4\) and \(N/2\). There are between 6 and 13 lifts in \([3N,6N)\) before the unit test. The stride is a unit, and either prime factor of \(N\) excludes at most one lift for \(p>13\). This leaves a positive absolute number of lifts per pair. At the record \((h_+,k_+)=(\ell_+,D),\ (h_-,k_-)=(\ell_-,-D)\), each Ramanujan sum is \(\ell_\pm-1\), and the corresponding squared sine equals \(\sin^2(\pi N/\ell_\pm)\). Thus its weight at its own height \(S\) is between \(c S^2/(n^2X^2)\) and \(C S^2/X^2\). The certified event consists of all these records. Its total product weight satisfies
\[
 Z_C\gg \frac{(PQ)^3}{X^4 n^4\log(2P)\log(2Q)}
     \gg \frac{(PQ)^2}{X^3 n^4\log(2P)\log(2Q)} .                 \tag{2}
\]

## Normalization of the original joint experiment

Write \(u_{D,S}=\Pr_S(k\ne0,\ D\mid k)\). The full weight counting one copy for each compatible common modulus is
\[
 M=X\mathcal T_P\mathcal T_Q\,\mathbb E_D[u_{D,P}u_{D,Q}]\ge Z_C .
\]
Conditional on \(D\), the two pairs in this full law are independently normalized at their respective heights. We give a rejection envelope for \(M\), keeping the dependence of the two masses on their common \(D\). The construction specializes the common-divisor proposal for two readings. [Equal-height proposal and its CRT normalization](independent-fourier-readings-at-one-generated-modulus.md)

Put \(L=1+\lfloor\log_2P\rfloor\). Propose a factored \(d\) by a fair mixture of a uniform choice among the \(L\) dyadic intervals starting at \(1,2,\ldots,2^{L-1}\) (powers of two), uniform within the chosen interval, and geometric blocks of length \(P\). A geometric block of length \(B\) chooses \((bB,(b+1)B]\) with probability \(2^{-b-1}\) and draws a uniform factored integer there. The point mass of \(d\) is at least \((4Ld)^{-1}\exp[-(d/P)\mathbf1_{d>P}]\). For \(S=P,Q\) independently draw \(j_S\) in geometric blocks of length \(\lceil S/d\rceil\), put \(h_S=dj_S,\ y_S=h_S/S\), and require \((j_P,j_Q)=1\), labeling the two draws separately even at equal heights. Each singleton proposal is at least \((d/(4S))e^{-2y_S}\). When \(d\le S\) use block length \(\le2S/d\) and index \(\le y_S\). When \(d>S\) the length is one and \(d/S,j_S\le y_S\). Each row pair survives through precisely \(d=(h_P,h_Q)\), so its known rational proposal subprobability satisfies
\[
       q(\mathbf h)\ge\frac{d}{64L\,PQ}e^{-3(y_P+y_Q)} .
\]

At each row \(h\), let \(\Theta_h=\sum_{a\mid h}\varphi(a)/a^2\). Draw a divisor with weights \(\varphi(a)/a^2\) by its independent prime exponents, multiply it by an independent integer \(v\ge1\) of probabilities \(1/(\zeta(2)v^2)\), and choose a fair sign. The signed \(t\) has probability \(g/(2\zeta(2)\Theta_h t^2)\) where \(g=(h,t)\). Independently draw \(r\bmod h\) with probability \(c_h(N-r)^2/(h\varphi(h))\): modulo each \(u^e\parallel h\), choose \(N-r=0\) with probability \(1-1/u\), otherwise take \(N-r=u^{e-1}v'\) for uniform \(1\le v'<u\). Use CRT on \(t_S D\equiv r_S\bmod h_S\) and restart if there is no compatible lift. Otherwise take \(D\) uniformly among its \(B_0\) lifts in \([X,2X)\). For \(g_S=(h_S,t_S)\) the stride is the least common multiple of the two \(h_S/g_S\). Their gcd is at most \(d\), so
\[
       B_0\le 1+Xd\,\frac{g_P g_Q}{h_P h_Q}.
\]
Multiplication of these proposal probabilities shows that the ratio of the two true weights to the proposal mass is
\[
 V=\frac{B_0}{9q(\mathbf h)D^4}
       \prod_{S=P,Q}\frac{\Theta_{h_S} S_{h_S}^{(S)}h_S^2
                                 \sin^2(\pi r_S/h_S)}{g_S},
\]
where products take one factor per row. Here \(2\zeta(2)/\pi^2=1/3\) and \(\Theta_h\varphi(h)/h\le1\) by its prime-power factors. For \(a=1,2\), the explicit profile gives \(y^a e^{3y}A(y)^2\le4\): on \(y\le1\) the exponential dominates \(e^{3y}\), and on \(y\ge1\) use \(4y^5e^{-3y}\le4\). Inserting the bounds for \(q,B_0\) yields the rational envelope
\[
        V\le E_0=256L\,\frac{(PQ)^2}{X^3}(1+PQ/X).
 \tag{3}
\]
In the term from \(1\) in \(B_0\) drop \(1/d\le1\). In the other term the \(d\)'s cancel. Accept with probability \(V/E_0\). This proves \(M\le E_0\), gives the full joint sampler, and by (2) bounds its mean proposal count \(E_0/M\) by \(O(n^7)\). The certified event therefore has probability \(Z_C/M\gg n^{-7}\).

All rational masses and CRT lifts have polynomial written length in \(n\) and the drawn block and shell indices. A dyadic-shell proposal with probabilities \(2^{-b-1}\), uniform on \([2^b,2^{b+1})\), dominates a constant multiple of \(v^{-2}\), giving the inverse-square draw by rejection. A geometric block costs \(b+1\) uniform factored-integer calls in expectation by prefix rejection. The block and shell indices have bounded moments of every fixed order. Real acceptance comparisons use absolute enclosures and independent uniform binary digits, reducing sine phases by integer arithmetic. Rational prefactor guards have polynomial bit length, and an exponential below the working tolerance can be bounded by its tail. After \(a\) precision bits the chance of an unresolved comparison is \(O(2^{-a})\). Independent restarts include the work of all rejected proposals. [Uniform factored-integer sampling](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

## Recovering both complete factorizations in the conditional sampler

Write \(b_+=(D-N)/\ell_+\) and \(b_-=(D+N)/\ell_-\). All certified records satisfy \(1\le b_+\le16Q\) and \(2P\le b_-\le16P\), directly from the modulus and prime intervals. Draw \(b_+,b_-\) independently as uniform factored integers in \([1,16Q]\) and \([1,16P]\) respectively. Impose \(b_-\ge2P\) and \(g=(b_+,b_-)\le2\). Every certified record passes since \(g\mid 2N\) and both cofactors are units modulo \(N\).

Solve
\[
                 b_-\ell_- - b_+\ell_+ = 2N.
\]
For \(g\mid2N\), the possible \(\ell_+\) form one class modulo \(b_-/g\ge P\). Thus the entire interval \([P/2,3P/5]\) contains at most one candidate. Recover \(\ell_-\) by division, then check both bank memberships, distinctness, and \(D=N+\ell_+ b_+\in[X,2X)\) with \((D,N)=1\). Restart on failure. Every observed certified tuple has exactly one cofactor pair and every surviving cofactor pair gives exactly one tuple. The cofactor boxes have volume \(256PQ\asymp N\), including at arbitrarily large \(q/p\).

Finally accept in proportion to \(w^{(P)}_{\ell_+,D}w^{(Q)}_{\ell_-,-D}\), using rational envelope \(16(PQ)^2/X^4\) from (1). Multiplication by the two uniform proposal probabilities gives precisely the certified law on acceptance. Counting the eligible prime pairs and their lifts above, the probability per trial is \(\gg 1/(n^4\log(2P)\log(2Q))\). Its expected bit work is polynomial in \(n\). The initially sampled cofactor factorizations give both full offset factorizations, even when \(\ell_+\mid b_+\) or \(\ell_-\mid b_-\). Given only a previously observed certified tuple, the CRT identities by themselves reveal the integers \(b_\pm\). The reverse sampler acquires their factorizations at the correct conditional law.

For either sign and any fixed integer \(a\ge1\), the conditional moment of \(\tau(b_\pm)^a\) is polynomial in \(n\). Indeed the unconditional uniform-box mean is \(O_a((1+\log(2N))^{2^a-1})\), by \(\tau^a\le\tau_{2^a}\) and summing ordered factorizations. Conditioning increases it by at most the inverse trial acceptance probability just proved. The same holds for \(\tau(|N\mp D|)\le2\tau(b_\pm)\). For any prescribed sequence of signs, use the proved all-frequency spatial sampler with the supplied factorization at that sign and fresh randomness. Its cost per draw is polynomial in \(n,\tau(|N\mp D|)\). The conditional moments pay its expected work over certified seeds. Given the seed, the new rows are independent. [High-frequency spatial refresh at a fully factored offset](high-angular-spatial-refresh-from-factored-offsets.md)

## Proper spatial gcds at the two heights

These bounds hold pointwise on certified seeds. Write \(S\) for the height at the chosen sign, \(k=\pm D\), and \(m=|N-k|\). Its heavy prime row gives total one-mode weight \(Z_{S,k}=\sum_h w^{(S)}_{h,k}\gg S^2/(n^2 k^2)\). For \(u=p\) or \(q\) we have \(u\nmid m\). Thus at \(h=uv\), \(|c_h(m)|\le(h,m)\le v\). At height \(P\), both \(u/P\ge1\). The bound \(A(y)^2\le4e^{-2y}\) in (1) shows \(\sum_v w^{(P)}_{uv,k}\ll e^{-u/P}/k^2\). Consequently the positive-mode proper spatial gcd probability is \(O(n^2/p^2)\). At height \(Q\), \(q/Q\) is bounded below by an absolute positive constant, giving \(O(n^2/Q^2)\) for the rows divisible by \(q\).

For the smaller prime at height \(Q\), use \(m=D+N=\ell_- b_-\) with \(\ell_-\asymp Q,\ b_-\asymp P\). Group rows by \(a=(h,m)\) and extend to all \(h=av\) with \(p\mid v\). For \(a\mid b_-\), summing the exponential profile in (1) gives
\[
  \sum_{a\mid b_-}a^2\sum_{j\ge1} A(apj/Q)^2
      \ \ll\ (Q/p)\sum_{a\mid b_-}a
      \ \le\ (Q/p)b_-(1+\log b_-).
\]
Every remaining divisor \(a\) is \(\ell_-d\) for some \(d\mid b_-\). Since \(\ell_-/Q\ge1/2\), its contribution summed over these \(d\), in the same units of \(k^2\) times row weight, is \(\ll Q^2\sum_{d\ge1} d^2 e^{-dp}\ll Q^2e^{-p}\). Division by \(k^2 Z_{Q,k}\) bounds the spatial probability of \(p\mid h\) by \(O(n^2[P(1+\log(2P))/(pQ)+e^{-p}])\). Independently, the direct \(h=pv\) bound and \(\sum_{v\ge1}v^2e^{-2pv/Q}\ll(Q/p)^3\) give \(O(n^2 Q/p^3)\). One can take the smaller of these two bounds. With \(P\ge n^2\), the exponential term is negligible even relative to \(1/Q\). These estimates apply to the gcds of individual fresh rows at the specified signs. The acquired records and the nonzero-mode refresh do not supply a spatial draw at angular mode zero.
