# Matrix traces and coarse sampling of a square-modulus Kloosterman spectrum

For odd \(n>1\), set \(M=n^2\), \(e_m(x)=\exp(2\pi i x/m)\), and take a unit \(a\bmod M\). Write \(b=a/2\bmod M\), \(D=b^2\bmod M\), and
\[
                 K_M(a)=\sum_{x\in(\mathbb Z/M)^\times} e_M(x+D/x).
\]
The uniform special linear group gives a pointwise Fourier reading of this sum, but an ordinary sample mean has substantial noise at the additive scale \(n\). The squared magnitude has a different arithmetic property. At a fixed low digit of \(a\), every supplied Fourier coefficient in the high digit is exactly computable for a semiprime. This gives exact probabilities as Bernoulli draws on arbitrary intervals, and an exact sampler of the high-digit intensity binned into many intervals, including after a public unit stride. [Square-modulus stationarity and the magnitude reduction](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

## The determinant-one torsor

Use the ring \(R=\mathbb Z/M\) and \(G=\mathrm{SL}_2(R)\). Its primitive first columns \((u,v)^{\mathsf T}\) number \(J_2(M)=M^2\prod_{p\mid M}(1-p^{-2})\). For each, a Bézout solution gives a second column \((c_0,d_0)^{\mathsf T}\), and the other solutions are \((c_0,d_0)^{\mathsf T}+t(u,v)^{\mathsf T}\), \(t\bmod M\). Thus \(|G|=M J_2(M)\) and a uniform group draw costs polynomial expected bit work by rejection on the primitive first column. The split Hurwitz chart takes reduced trace to matrix trace and reduced norm to determinant. The graph anti-isometries in that construction are the determinant-minus-one torsor, which becomes \(G\) after multiplication by \(\operatorname{diag}(-1,1)\). For a diagonal frame Gram \(M I_2\) this is the graph stratum of quotient modulus \(M\). [The quaternion chart and its torsor law, Sections 1 and 3](full-two-row-hurwitz-frames-with-odd-determinant.md)

With \(g=\left(\begin{smallmatrix}u&c\\v&d\end{smallmatrix}\right)\), sum \(e_M(u+Dd)\) over the second column. Since \(D\) is a unit the sum vanishes unless \(v=0\). In that case \(u\) is a unit and \(d=1/u\), giving
\[
 \sum_{g\in G}e_M(\operatorname{tr}(\operatorname{diag}(1,D)g))=M K_M(a),
 \qquad \mathbb E_G e_M(u+Dd)=K_M(a)/J_2(M).                         \tag{1}
\]
Any invertible matrix frequency of determinant \(D\) gives the same sum by a translation in \(G\). Uniform invertible matrices with unrestricted determinant instead have zero mean for this primitive frequency, since every lift \(g+nU\) of an invertible reduction modulo \(n\) stays invertible and \(U\bmod n\) ranges freely.

The expectation in (1) has an unknown Euler normalization. A raw ticket removes it. Propose the first column uniformly from \(R^2\), output zero if it is nonprimitive, and otherwise use the uniform second column. Each matrix then occurs with mass \(M^{-3}\), so the raw expectation is \(K_M(a)/M^2\). Equivalently, one original equal-label attempt for the diagonal Hurwitz frame, restricted to the \(g=1\) divisor stratum in the notation of that source, gives expectation \(K_M(a)/(\operatorname{bitlen}(M)^3 M^2)\) by its formula (8).

The group cosine has exact variance
\[
 \frac12+\frac{K_M(2a)}{2J_2(M)}-\left(\frac{K_M(a)}{J_2(M)}\right)^2,
\]
since the frequency doubled entrywise has determinant \(4D\). The square-modulus formula gives \(|K_M(a)|\le n2^{\omega(n)}\), and \(J_2(M)\asymp M^2\). For distinct semiprimes the variance is \(1/2+O(n^{-3})\) uniformly in \(a\). Thus even with the normalization supplied, the direct average of \(s\) independent cosines, rescaled to estimate \(K_M(a)/n\), has mean-square error \(\asymp n^6/s\). The raw primitive-column ticket has the same order after its known rescaling. Conditioning on \(v=0\) gives the ordinary unit exponential, whose mean is \(K_M(a)/\varphi(M)\). The direct complex sample mean there has mean-square error \(\asymp n^2/s\) after that rescaling for semiprimes.

Averaging the torus phase over its high digit first improves the invoice. Draw \(x_0\bmod n\) uniformly. Output zero unless \(x_0^2=D\bmod n\). On a hit output \(n e_M(x_0+D/x_0)\), with any integral lift of \(x_0\), now necessarily a unit. Indeed the phase on \(x_0+nt\) is linear in \(t\bmod n\) with coefficient \(1-D/x_0^2\). It is constant precisely on the retained fibers. The estimator has expectation \(K_M(a)/n\) and complex variance \(n\,2^{\omega(n)}-|K_M(a)/n|^2\). For a distinct semiprime this direct average costs order \(n\) samples for constant mean-square error. On a hit other than \(x_0=\pm b\bmod n\), a gcd with \(x_0-b\) already splits \(n\). These variance calculations concern the specified estimators.

## All supplied Fourier coordinates of the high-digit square

Fix a unit \(a_0\bmod n\), represented in \([0,n)\), and set \(R(a)=K_M(a)/n\) on units. The stationary formula gives \(R(a)=\sum_{z^2=1\bmod M}e_M(az)\). For \(k\bmod n\) the negative-sign Fourier coefficient is
\[
 C_k=\frac1n\sum_{j\bmod n}|R(a_0+nj)|^2e_n(-kj)
    =\sum_{\substack{z^2=w^2=1\bmod M\\z-w=k\bmod n}} e_M(a_0(z-w)).
                                                                    \tag{2}
\]
For \(d=\gcd(k,n)\), \(q=n/d\), the coefficient is zero unless \(\gcd(d,q)=1\) and \(k^2=4\bmod q\). Otherwise
\[
       C_k=2^{\omega(d)}e_M(a_0\Delta),\qquad
       \Delta=0\bmod d^2,\quad \Delta=k\bmod q,\quad \Delta^2=4\bmod q^2 .
                                                                    \tag{3}
\]
To see this, at every prime power \(p^e\parallel n\) each sign root modulo \(p^{2e}\) is \(+1\) or \(-1\). Their difference reduces modulo \(p^e\) to one of the distinct residues \(0,\pm2\). Zero permits two equal-sign pairs and difference zero modulo \(p^{2e}\). The other two signs have a unique ordered pair and a unique lift of their difference to a square root of 4 modulo \(p^{2e}\). This proves (3). On \(q>1\) the lift is found without its factorization by writing \(\Delta=k+qt\bmod q^2\) and solving \(2kt=(4-k^2)/q\bmod q\), then combining modulo \(d^2\). Modulus-one conditions are void.

For \(n=pq'\) with distinct odd primes, a proper \(d\) already factors \(n\), and for \(d=1,n\) the multiplicity in (3) is known. Thus each supplied \(C_k\) costs polynomial bit work in exact root-of-unity representation. The nine support addresses consist locally of the three differences at each prime. The public entries are \(C_0=4\) and \(C_{\pm2}=e_M(\pm 2a_0)\). Any other nonzero address gives a proper factor, either from its gcd with \(n\) or from \(\gcd(k-2,n)\) at mixed unit signs. In particular the total high-digit intensity is exactly \(4n\).

## Interval probabilities and bins at a binary stride

For this section assume \(n=pq'\), \(p<q'\le R_0 p\) at fixed \(R_0\). On \(j=0,\ldots,n-1\) give the probability
\[
               P(j)=|R(a_0+nj)|^2/(4n).
\]
Supply integers \(j_0,s\) with \(s\) a unit modulo \(n\), and consider the permuted distribution \(P_s(h)=P(j_0+sh\bmod n)\) on \(h=0,\ldots,n-1\). Its frequencies are \(k'=s k\bmod n\), with coefficients in the unnormalized intensity multiplied by \(e_n(k j_0)\). Handle arbitrary \(s\) in binary by the following pretest, writing \(c=[4s^2]_n\) in \([0,n)\). If \(c=v^2\) as an integer and \(v\not\equiv\pm2s\bmod n\), then \(\gcd(v-2s,n)\) is a proper factor. This follows from \(n\mid(v-2s)(v+2s)\) and the two distinct local signs. Use the factors for the exact calculation in this case.

After a miss, every nonpublic unit frequency has least signed absolute value at least \(\sqrt n\). Otherwise its square is the integer \(c\), and the pretest has either found the split or identified one of the two public addresses. Every nonzero nonunit frequency is a multiple of at least \(p\ge\sqrt{n/R_0}\). For any ordinary interval \(I\) of consecutive indices this gives
\[
 \left| P_s(I)-P_s^0(I)\right|\le C_{R_0}/\sqrt n,\qquad
 P_s^0(I)=\frac1{4n}\sum_{h\in I}
          \left[4+2\Re\{e_M(2a_0)e_n(2j_0+2sh)\}\right].             \tag{4}
\]
Indeed Fourier inversion of (2) leaves six terms after the three public coefficients. Each has magnitude at most two and its geometric sum over \(I\) has magnitude at most \(n/(2\lVert k'\rVert_n)\), with \(\lVert k'\rVert_n\) the least signed absolute value. This proves (4) with an effective constant. The public expression is positive and uses just one geometric sum. Every required sum, including when the factors are available, uses \(O(\log n)\)-bit arguments and polynomially many guard bits in \(\log n\) and the output precision. For example a nontrivial geometric denominator has magnitude at least \(4/n\).

There is an exact Bernoulli coin of probability \(P_s(I)\). Compare a uniform binary real to the explicit value \(P_s^0(I)\) with an outward error band of width \(O_{R_0}(n^{-1/2})\) from (4), including the numerical guard. Outside the band decide immediately. Inside, factor the input and sum its nine geometric series to lazy comparison precision. On a pretest split the factors are already available. This costs \((1+F(n)/\sqrt n)\operatorname{poly}_{R_0}(\log n+\text{parameter bits})\) in expectation for an available verified factoring cost \(F(n)\). A strided progression with a proper \(\gcd(s,n)\) gives a split directly. At \(s=0\bmod n\) the same physical high digit is repeated, so there is no permutation average.

For \(1\le B\le\lfloor\sqrt n\rfloor\), split \([0,n)\) into \(B\) canonical bins \(I_i=[\lfloor ni/B\rfloor,\lfloor n(i+1)/B\rfloor)\), \(0\le i<B\). Propose \(i\) uniformly and accept with probability \(B P_s(I_i)/8\). This is at most one since \(P_s(h)\le4/n\) and bin length is at most \(n/B+1\). Its mean over proposals is \(1/8\). Compare using \(B P_s^0(I_i)/8\) with outward error \(O_{R_0}(B/\sqrt n)\). Only this ambiguity band needs a factorization on a pretest miss. Direct fixed-precision comparisons through \(O(\log n)\) bits suffice for the band, and subsequent lazy comparison precision has a geometric tail after that guard. Thus one draw of the exact normalized intensity bin costs
\[
              (1+O_{R_0}(B F(n)/\sqrt n))\operatorname{poly}(\log n+\text{parameter bits})
\]
in expectation with no enumeration of the \(B\) bins. In particular the deterministic fourth-root factoring routine gives polynomial expected work up to \(B=\lfloor n^{1/4}\rfloor\). The interval coin gives an exact expectation for the integrated intensity. The comparison with \(|K_M(a)|=n\) at a prescribed high digit is a separate operation. [Pointwise threshold and tolerated errors](one-bit-square-modulus-kloosterman-comparisons-and-factorization.md)
