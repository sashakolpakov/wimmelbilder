# One native quadratic character in a prescribed integer progression

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be an odd composite, \(p\) its least prime divisor, and \(J\) uniform on \(\{0,\ldots,m-1\}\). Given \(n,a,d,m\), with \(m\ge1\) and \(\gcd(d,n)=1\), we sample
\[
                         \chi_p(a+dJ).
\]
The caller may request the actual ternary value or an independent fair sign in place of zero. A shift in the character argument is absorbed into \(a\). A proposed step is checked by one public gcd, which also returns a verified factor whenever its value lies strictly between 1 and \(n\). All following claims on progressions use the unit-step hypothesis. The returned observation leaves the index \(J\) hidden.

Write \(R=\lceil n^{1/4}\rceil\), \(L=\lceil\log_2(2n)\rceil\), and let \(F(n)=L_n[1/2,1+o(1)]\) be a rigorous expected bit bound for complete factorization. Up to polynomial factors in the written bit length, the expected cost for either output is at most
\[
           1+\frac{R}{m}+\min(1,2RL/m)\,F(n).                         \tag{1}
\]
In particular, for every fixed \(\varepsilon>0\), the expected cost is polynomial whenever \(m\ge n^{1/4+\varepsilon}\). More precisely the quarter-scale budget \(e^{O(Q_n)}\), \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\), suffices when \(RL F(n)/m\le e^{O(Q_n)}\), for polynomially bounded descriptor lengths in \(\log n\). The factorization routine is called only on a specified random branch. [Lenstra and Pomerance, Theorem 10.5](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf).

The complete-period method also supplies joint character patterns at many shifts. The hard-interval improvement here uses the explicit Fourier transform of one linear character. [Exact quadratic-character observations at the least prime divisor](https://github.com/sashakolpakov/wimmelbilder/blob/97e0d20f151089f7c52767c0c8852fb162382791/research/2026-12-12-190536-558699Z-hourly-e51adf20e32e/exact-character-observations-at-the-least-prime-divisor.md).

## A signed Fourier term as an exact coin

Put \(e_p(x)=\exp(2\pi i x/p)\) and let \(\tau_p=\sqrt p\) for \(p\equiv1\bmod4\), \(i\sqrt p\) for \(p\equiv3\bmod4\). The quadratic Gauss identity is \(\sum_h\chi_p(h)e_p(hx)=\tau_p\chi_p(x)\), also at \(x=0\). For \(b=a/d\bmod p\) and \(u=m\bmod p\), complete field cycles contribute zero. Pairing \(h\) with \(-h\) gives the mean \(\mu\) of the filled sign:
\[
 \mu=\sum_{h=1}^{(p-1)/2}c_h,\qquad
 c_h=\frac{2\chi_p(d)\chi_p(h)}{m}
       \Re\!\left(\frac{e_p(hb)}{\tau_p}\sum_{j=0}^{u-1}e_p(hj)\right).
                                                                        \tag{2}
\]
The conjugation in this pairing uses \(\chi_p(-1)=\overline{\tau_p}/\tau_p\). The finite geometric sum is bounded by \(1/\sin(\pi h/p)\le p/(2h)\). In particular \(|c_h|\le \sqrt p/(mh)\). These are the terms of the usual completion proof of the Pólya–Vinogradov bound. We use one term with its sign and normalization included. [Montgomery and Vaughan, *Multiplicative Number Theory I*, §9.4](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/13.0_pp_282_325_Primitive_characters_and_Gauss_sums.pdf#page=25).

Draw a public gate with probability \(G=\min(1,2RL/m)\). On its complement output a fair sign. On the gate obtain \(p\) by complete factorization and verification. If \(G=1\), draw the original progression index and calculate the sign directly, including the requested zero convention. For \(G<1\), put \(K=(p-1)/2\), \(H=\lfloor\log_2 K\rfloor+1\), choose \(e\) uniformly in \(\{0,\ldots,H-1\}\) and \(h\) uniformly in \([2^e,2^{e+1})\cap\mathbb Z\). Its proposal probability is \(\pi_h=1/(H2^e)\). Define \(c_h=0\) at overshoots \(h>K\). Since \(H\le L\) and \(\sqrt p\le R\), every term obeys \(|c_h|/\pi_h\le H\sqrt p/m\le G/2\). Output a sign with conditional mean \(c_h/(G\pi_h)\), that is, with plus probability \((1+c_h/(G\pi_h))/2\). Averaging first over \(h\), then over the gate, gives exactly \(\mu\). For a binary sign, its mean determines its law.

These real coins are effective. The phase in (2) can be evaluated as \(e^{\pi i h(2b+u-1)/p}\sin(\pi hu/p)/\sin(\pi h/p)\), with zero for \(u=0\). Rational argument reduction and certified enclosures for sine, cosine and square root yield an interval of width \(2^{-s}\) in time polynomial in \(s\) and the input length. The only potentially small trigonometric denominator is at least \(2/p\). Other factors have polynomial bit length. Compare the enclosed probability to a single uniform binary tape, extending the same tape and the arithmetic precision until they are separated. At precision \(s\), an undecided ticket lies within \(O(2^{-s})\) of the true probability. Equality is a null event even for the extreme probabilities zero and one. This gives polynomial expected bit work per accessed Fourier term.

## Actual zeros

For \(m=1\) the public gate is certain, and direct sampling at the known prime applies. For \(m\ge2\), write \(v=[-a/d]_p\) for the least nonnegative residue. The exact zero probability is
\[
       z=\frac{\lfloor(m+p-1-v)/p\rfloor}{m}\le1/p+1/m,\qquad z\le1/2 .
\]
The second bound follows because consecutive zeros are \(p\ge3\) indices apart. Use a separate uniform ticket to open the initial segment of bands \([2^j,2^{j+1})\) with probabilities \(g_j=\min(1,2^{-j}+1/m)\); stop at \(\lfloor\sqrt n\rfloor\). All gates are rational with a common denominator dividing \(m\,2^{\lfloor\log_2\lfloor\sqrt n\rfloor\rfloor}\). In each open band test its upper cutoff \(M\) by \(\gcd(M!\bmod n,n)>1\). After the first success, binary search gives \(p\), including when the gcd equals \(n\). A degree-\(\lceil\sqrt M\rceil\) consecutive-factor product, multipoint evaluation at block starts, and the final short block evaluate the factorial modulo \(n\) in \(\sqrt M\,\operatorname{poly}(L)\) bit operations. Only monic polynomial divisions are needed. [Bostan, Gaudry and Schost, fast factorials and factorization](https://doi.org/10.1137/S0097539704443793).

If \(p\) is found in band \(j\), report zero with probability \(z/g_j\); otherwise this zero test returns false. The search reaches the true band with probability \(g_j\), and its expected cost is bounded by \(\operatorname{poly}(L)\sum_j(2^{-j}+1/m)2^{j/2}=O((1+R/m)\operatorname{poly}(L))\). On a false result, use fresh randomness and sample a binary sign of mean \(\mu/(1-z)\). The same gate \(G\) covers the extra factor since \(1-z\ge1/2\). On the \(G<1\) arithmetic branch replace the denominator \(G\pi_h\) by \(G(1-z)\pi_h\); on \(G=1\) reject indices at which the character vanishes, at most two attempts on average. The comparison with a fair sign when the new gate closes requires no knowledge of \(z\). Combining the zero and nonzero branches gives masses \(z,(1-z+\mu)/2,(1-z-\mu)/2\), and proves (1).

## One additional public periodic measurement

A conditional public measurement can modify the index law. Suppose an explicitly given real nonnegative likelihood has the form \(w(j)=\sum_t c_t e(\alpha_t j)\), where \(e(x)=\exp(2\pi i x)\). Take rational frequencies, exactly computable coefficients with polynomial-precision enclosures, and a positive mean \(\bar w=m^{-1}\sum_{j<m}w(j)\) available with such enclosures. It suffices to have a sampler for an index \(t\) of probability \(\pi_t\) and a supplied bound \(A\ge1\) with
\[
                     |c_t|\le A\bar w\,\pi_t .                        \tag{3}
\]
Zero-coefficient dummy indices are allowed. We assume the displayed ratios, the direct likelihood acceptance probabilities and their enclosures cost polynomial work in the written lengths, requested precision and \(A\). For example, for a written rational coefficient list one may use rational magnitude majorants and the sum of those majorants as a direct rejection envelope. The target is a single filled native sign with \(J\) sampled proportionally to \(w(j)\). At a known prime the direct method draws \(J\) by likelihood rejection with envelope at most \(A\bar w\), or by a supplied exact index sampler of comparable cost.

In Gauss completion now include all \(h\bmod p\), giving a zero term at \(h=0\). The signed contribution for \((t,h)\) is
\[
 \frac{\chi_p(d)\chi_p(h)}{m\bar w}
 \Re\!\left(\frac{c_t e_p(hb)}{\tau_p}
               \sum_{j=0}^{m-1} e((h/p+\alpha_t)j)\right).            \tag{4}
\]
For each \(t\) let \(h_*\) be a nearest integer to \(-p\alpha_t\) modulo \(p\), with a public rule at ties. Its contribution after division by \(\pi_t\) has magnitude at most \(A/\sqrt p\). At circular distance \(s\ge1\) from \(h_*\), the geometric sum has magnitude at most \(p/(2(s-1/2))\le p/s\). On either side of \(h_*\) sample the shell index \(s\) by the previous dyadic rule and choose the side fairly, using zero on overshoots. After division by the joint proposal probability, every far contribution has magnitude at most \(2A L\sqrt p/m\). These statements use the complete written length \(m\) even at arbitrarily close nonzero frequency differences. For rational \(\alpha_t\), exact resonance is tested by integer comparison, and a nonzero denominator has reciprocal of polynomial bit length.

First search for \(p\) up to \(\min(\lfloor\sqrt n\rfloor,\lceil16A^2\rceil)\). On discovery use the direct weighted-index sampler. Also use full factorization and the direct sampler if \(G_f=\min(1,8ARL/m)\ge1/2\), charging at most \(2G_f F(n)\) for it. In the remaining case select near or far with equal probabilities. For near terms use the nested least-prime gates \(\min(1,2A\,2^{-\lfloor j/2\rfloor})\); a rational upper bound for \(A\) may be used. On the discovered-prime branch sample \(t\) and generate the signed term in (4) multiplied by two and divided by the gate and \(\pi_t\). Its magnitude is at most one, also for saturated gates since the initial search gave \(p>16A^2\). For far terms use \(G_f\) as one public gate, factor on this gate and use (4) multiplied by two and divided by the gate and the full proposal probability. Closed gates give fair signs. These estimators sum to the normalized conditional mean. The expected time is polynomial in \(A\) and written lengths plus \(O(G_f F(n))\) for complete factorization. This is a second public marking of the same index; the proof computes one native linear character.

For an explicit instance let \(w(j)\) indicate \([\beta j+\gamma]_P\in[l,u)\), \(0\le l<u\le P\), with indices \(0\le j<m\). Its positive density \(\delta\) is known using two integer floor sums; their Euclidean recursion handles arbitrary signed \(\beta,\gamma\). Each cyclic mask frequency \(t\) gives \(\alpha_t=t\beta/P\), with coefficient \(c_t=e_P(t\gamma)P^{-1}\sum_{v=l}^{u-1}e_P(-tv)\). The constant coefficient has modulus at most one, and all nonzero coefficients have modulus at most \(1/(2|t|_P)\). Give the zero frequency one proposal bucket and each signed dyadic band another. Sample one bucket uniformly and then one index in it; use zero terms for padded indices and the redundant negative Nyquist index. Condition (3) holds with \(A=(1+2\lceil\log_2(P+1)\rceil)/\delta\). Direct proposals only test the public mask. Thus the parameter \(P\) may be binary: no list of \(P\) coefficients is needed. A public bin can be generated first from its own exact marginal and used as this conditional measurement; the cost then averages with respect to those margins.

On balanced semiprimes these weighted observations also admit a uniform comparison to a fair sign. For \(m\ge n^{1/4-o(1)}\), partition the index interval into blocks of comparable length \(H\asymp\min(m,\sqrt p)\). On each block the linear-phase mixed Burgess estimate with exponent parameter \(3\) gives an absolute bound \(O_\varepsilon(H^{2/3}p^{1/8+\varepsilon})\) for each unnormalized twisted character sum. Its hypothesis \(H<p^{5/8}\) holds for sufficiently large \(p\). Translating the argument by \(b\) changes only a constant phase. Summing over blocks and coefficients using (3) gives conditional bias at most \(A n^{-1/48+o(1)}\), uniformly over the prescribed starts and carriers. Thus even an adaptive choice among such measurements on \(e^{O(Q_n)}\) fresh indices has vanishing transcript distance from fair native replies if \(A=e^{O(Q_n)}\); the public markings retain their specified marginal laws. [Heath-Brown and Pierce, *Burgess bounds for short mixed character sums*, Theorem 1.4](https://arxiv.org/pdf/1404.1677#page=5).

## Checks and scope

The supplied implementation uses certified Arb real balls and a verified FLINT factorization backend. Its runtime tests exercise that practical backend on small inputs; the asymptotic factorization bound in (1) uses the algorithm cited above. The registered checks cover 408 progressions on eleven odd composites, 6,540 genuine Fourier terms, 588 padded terms and 816 exact raw sign masses. A separate seeded run made 512 draws and checked all nine spectral tickets at higher precision. On a 239-bit composite, all 32 filled draws at length \(2^{100}+3\) finished through the fair branch with a forbidden factorization callback. The separate masked control tests (4) on 720 cases, including 630 positive-density windows, 6,920 near terms, 69,200 far terms, 461 half-integer ties and 1,233 exact resonances. It verifies the signed conditional means against direct counting. Its role is to check the masked identities and envelopes; the executable sampling API covers the ordinary progression. Neither the unconditional record nor its expected-time analysis supplies a verified factor with adequate probability on every input.
