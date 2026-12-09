# Linear-bit prime addresses and fixed multipliers

Let \(N\ge3\) be odd, \(n=\lceil\log_2(2N)\rceil\), and \(s>1\) a squarefree divisor of \(N\). A spatial source on a good table gives a uniform unit \(x\bmod N\) and its sign \(\chi_s(x)=(x/s)\). The accepted addresses below are primes of \(O(n)\) bits. Every odd \(1<h<N\) with \(sh\) nonsquare disagrees with \(\chi_s\) on at least one quarter of their harmonic mass. One can also attach specified public products to the prime cofactor while retaining exact labels. The analytic step is a one-sided estimate on an interval of primes. [Previous prime-address source and its two setup guarantees](known-prime-addresses-that-separate-factor-conductors.md)

## The law and a uniform finite bound

For an explicit bound take \(A=2^{128}\), \(K=(A-1)n\), and \(Y=2^K N\), so \(Y\ge N^A\). This large absolute coefficient makes the proof uniform down to \(N=3\). The asymptotic size assertion is in the bit length of \(N\). In each independent proposal choose \(k\) uniformly in \(0,\ldots,K-1\) and \(j\) uniformly in \(2^k,\ldots,2^{k+1}-1\). Form \(W=[x]_N+Nj\). Keep it if it passes a deterministic primality test and a rational coin of bias \(N2^k/W\). The coin can be drawn by sampling a uniform integer below \(W\). Every prime \(N<\ell<Y\) has a unique proposal representation. Its raw accepted mass is exactly \(N/(K\varphi(N)\ell)\). Write \(\mathcal H=\sum_{N<\ell<Y}1/\ell\), with sums over primes. Conditional on acceptance the law is
\[
       \nu(\ell)=\frac1{\mathcal H\ell},\qquad
       \chi_s(x)=\chi_s(\ell).
\]
The reference acceptance probability is \(Z_U=N\mathcal H/(K\varphi(N))\). Below we prove \(\mathcal H>56\), giving fewer than \(K/56\) expected proposals. Every proposal, including primality testing, has polynomial expected bit cost. [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12)

Use natural logarithms in the estimates that follow. For \(X\ge3\) put \(\sigma_X=1+1/\log X\). If \(\xi\) is a real Dirichlet character, the Euler product gives
\[
 \left|\sum_{\ell\le X}\frac{\xi(\ell)}{\ell}
                   -\log L(\sigma_X,\xi)\right|\le13 .                 \tag{1}
\]
This includes the modulus-one character with \(L=\zeta\). Here are explicit error bounds. The elementary estimates \(\vartheta(t)=\sum_{\ell\le t}\log\ell\le3t\) and \(\pi(t)\le7t/\log t\) suffice for \(t\ge2\). Indeed the primes in \((m,2m]\) divide \(\binom{2m}{m}\le4^m\) in product. Summing at powers of two and rounding \(t\) upwards gives \(\vartheta(t)<4t\log2<3t\). Splitting the count at \(\sqrt t\) gives \(\pi(t)\le\sqrt t+2\vartheta(t)/\log t\le7t/\log t\). Replacing \(1/\ell\) below \(X\) by \(\ell^{-\sigma_X}\) costs at most \((\log X)^{-1}\sum_{\ell\le X}\log(\ell)/\ell\le6\) by partial summation. Above \(X\), the absolute prime tail is at most
\[
  7\sigma_X \int_X^\infty \frac{t^{-\sigma_X}}{\log t}\,dt
   =7\sigma_X\int_1^\infty \frac{e^{-u}}{u}\,du<6 .
\]
All higher prime powers in the logarithm cost at most \(\sum_{m=2}^\infty1/[m(m-1)]=1\). This proves (1).

For \(sh\) nonsquare let \(\xi\) be the primitive inducer of the nonprincipal real character \((\,\cdot\,/(sh))\). Its conductor \(q\le N^2\). The two characters agree at every prime in \((N,Y)\) since every prime dividing \(sh\) is at most \(N\). At real \(1<\sigma\le2\), the completed logarithmic derivative satisfies
\[
 -\frac{L'}{L}(\sigma,\xi)
 =\frac12\log(q/\pi)+\frac12\psi((\sigma+a)/2)
    -\sum_\rho\Re\frac1{\sigma-\rho}
 \le \frac12\log q+\frac12 .
\]
Here \(a\in\{0,1\}\) is the parity, \(\psi\) is the digamma function, and the sum runs over nontrivial zeros with multiplicity. Each displayed real part is positive. Monotonicity of \(\psi\) on the positive axis gives \(\psi((\sigma+a)/2)\le\psi(2)<1\). This identity and the sign apply also in the presence of a real exceptional zero. [Kadiri, §2.2, equation (6) and Remark 1, with Davenport's formula](https://www.birs.ca/workshops/2023/23ss001/files/Habiba%20Kadiri%20-%20Zero-free%20regions%20close%20to%20the%20real%20axis.pdf#page=6)

Integrating **from \(\sigma_Y\) to \(\sigma_N\)** bounds \(\log L(\sigma_Y,\xi)-\log L(\sigma_N,\xi)\) above by \((\tfrac12\log q+\tfrac12)/\log N<2\). Since \(Y\) is composite, equation (1) at both ends now gives \(\sum_{N<\ell<Y}\xi(\ell)/\ell\le28\). For the unsigned sum use (1) for \(\zeta\) and the integral comparison \(\log X\le\zeta(\sigma_X)\le1+\log X\). This gives
\[
 \mathcal H\ge\log\frac{\log Y}{1+\log N}-26
        \ge\log A-\log2-26>56 .
\]
The probability under \(\nu\) that \((\ell/h)\ne\chi_s(\ell)\) is therefore \(\tfrac12(1-\mathbb E_\nu\xi(\ell))\ge1/4\). The exact labels on a good table, the simultaneous finite-sample separation for all candidates, and the earlier time caps on unknown table modes carry over. The search that must locate a candidate remains open.

## Attaching blocks to a prime cofactor

Fix any positive integers \(T_1,\ldots,T_d\) coprime to \(N\). Draw independent fair bits \(b_i\), put \(C=\prod_iT_i^{b_i}\), and use \(x'=[C^{-1}x]_N\) in the prime proposal, retaining the original sign. Given the bits, \(x'\) is a uniform unit. Thus on a good table the joint law after acceptance consists of independent fair bits and \(\ell\sim\nu\), with the **exact** label \(\chi_s(C\ell)\). The argument also holds with \(C\) fixed deterministically. The extra arithmetic uses time polynomial in the written block lengths and \(\log N\) by multiplying residues modulo \(N\). On the candidate side modular reduction modulo \(h\) suffices to evaluate \((C\ell/h)\).

For random bits and \(h\) coprime to every block, the disagreement rate is exactly \(1/2\) if some \((T_i/h)\ne\chi_s(T_i)\), by averaging its fair bit. Otherwise it is the original prime-cofactor rate. If \(h\) shares a prime with a block, the candidate symbol vanishes with probability at least \(1/2\), and a zero is scored as a disagreement. The true candidate \(h=s<N\) still has zero loss. These statements control all false squareclasses simultaneously with \(O(\log(N/\delta))\) fresh rows by Hoeffding's inequality and a union bound.

The unconditional semiprime channel has a different observed label. For \(N=pq\) with distinct odd primes, choose a Jacobi-negative unit naming \(p\) as its positive local prime. As in the preceding source, choose with equal probabilities a uniform unit in \(H=\ker\chi_p\) or in the full unit group \(U\), recording weights \(V=+2,-2\), respectively. Apply the \(C^{-1}\) transformation in the chosen channel. In the unrestricted accepted reference law of the bits and prime, the \(H\) proposal has relative density \(1+\chi_p(C\ell)\) **before channel normalization**. Consequently the mixed acceptance \(Z_M\) lies between \(Z_U/2\) and \(3Z_U/2\). For any bounded public \(f(C,\ell)\),
\[
   \mathbb E_M[Vf\mid{\rm accepted}]
        = \frac{Z_U}{Z_M}\,\mathbb E_{\rm ref}[\chi_p(C\ell)f(C,\ell)].
\]
The average of \(2\,1_{\{U\}}-V(C\ell/h)\) on accepted mixed rows is zero at \(h=p\). With independent fair block bits and \(ph\) nonsquare, the reference correlation is at most \(1/2\) by the preceding block calculation, also when some candidate symbols vanish. The mean loss is therefore at least \(1/3\). The channel provides this signed statistic on every setup. Individual exact signs are a property of the full-rank labeled table. [Semiprime signed-loss derivation](known-prime-addresses-that-separate-factor-conductors.md#an-unconditional-semiprime-source-without-a-hidden-table-event)

A public feature with measurable bias suffices to read the separate block sign. Let \(g\) be a fixed publicly evaluable real function on these primes, \(|g|\le1\), and suppose \(|\mu|=|\mathbb E_\nu[g(\ell)\chi_s(\ell)]|\ge\gamma>0\). Use separate streams with \(C=1\) and \(C=T\). The good-table signed \(g\)-means are \(\mu\) and \(\chi_s(T)\mu\). Their observed signs give \(\chi_s(T)\). In the semiprime channel each mean is multiplied by a positive scale between \(2/3\) and \(2\), using \(s=p\) and the score \(Vg\). Independent \(O(\gamma^{-2}\log((d+1)/\delta))\) records per stream therefore suffice for \(d\) specified blocks, with total error probability at most \(\delta\). The price includes evaluating \(g\), and the bound needs the stated correlation on fresh rows.

Simply waiting for two independent prime streams from the uniform-unit reference to produce the same cofactor has probability at most \(m^2\sum_\ell \nu(\ell)^2\) over \(m\) rows in each stream. The prime-count bound above implies \(\sum_{\ell>N}\ell^{-2}\le14/(N\log N)\), so this matching probability is \(O(m^2/(N\log N))\). The block-cofactor labels are acquired. Obtaining a feature with sufficient correlation, or otherwise extracting the separate signs at quarter cost, remains unresolved.
