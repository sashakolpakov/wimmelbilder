# Two factor windows and computable Fourier orbits

Two real windows on a modular hyperbola can isolate the actual integer divisors of \(N\). For balanced semiprimes the resulting labeled signal contains just the two factor cosines, both with constant amplitude. For arbitrary composites an asymmetric choice puts the least prime factor in a list of at most \(\log_2 N\) positive frequencies. An entire orbit of frequencies contributing to any chosen reading can be summed in polynomial bit time. A bound on the cost of acquiring the complete reading on each input remains open.

Write \(e_m(t)=\exp(2\pi i t/m)\). The square-root multiplicity formula and binary lifting below are the ones used in the earlier dyadic reading. Modular hyperbola completion by Kloosterman sums is classical. [Earlier one-window measurement](factor-gap-and-labeled-readings-on-shifted-windows.md) · [Shparlinski, *Modular Hyperbolas*, §§1.2 and 2](https://arxiv.org/pdf/1103.2879)

## The integer signal

Screen primes, powers and factors 2 and 3. Take \(1<H_1,H_2<N\), and let \(U\) be the least power of four strictly exceeding \(N+H_1H_2\). In the schedules below the two windows are shorter than \(U/2\). At a centered representative \(x\bmod U\) set \(f_H(x)=(1-|x|/H)_+\). For a label \(a\bmod U\) define
\[
 T(a)=\sum_{x\bmod U,\ x\ {\rm odd}} f_{H_1}(x) f_{H_2}(N/x)\cos(2\pi ax/U).
\]
On the support, the centered coordinates \(x,y\) satisfy \(xy=N\bmod U\) and \(|xy-N|<U\), hence \(xy=N\) as integers. Since \(H_i<N\), the trivial pairs are absent. Thus
\[
 T(a)=2\!\sum_{\substack{d\mid N,\ 1<d<H_1\\N/d<H_2}}
 c_d \cos(2\pi ad/U),\qquad c_d=(1-d/H_1)(1-(N/d)/H_2).
\]

For \(N=pq,\ p<q<2p\), take \(H_1=H_2=H=2\lceil\sqrt N\rceil\). Both divisors occur with the same \(c\ge(1-1/\sqrt2)/2\). Consequently \(T(a)=2c(\cos(2\pi ap/U)+\cos(2\pi aq/U))\). There is no factor-gap divisibility condition. Each labeled value is a signed aggregate; sampling uniform odd \(x\) hits its four supporting positions with probability \(8/U\).

For an arbitrary remaining composite let \(p\ge5\) be its least prime factor. Try dyadic \(H_1<N,\ H_1\ge 8\), with \(H_2=\lceil8N/H_1\rceil<N\), omitting invalid widths. For sufficiently large \(N\) the list contains \(2p\le H_1<4p\), as \(p\le\sqrt N\); small \(N\) can be handled directly. On that choice \(2N/p\le H_2\le 4N/p+1\), so \(c_p\ge1/4\). Every positive divisor seen is less than \(4p<p^2\) and hence is prime. There are at most \(n=\lceil\log_2 N\rceil\) such divisors. At every attempted pair \(U=O(N)\).

Here is the precision needed of a proposed reader. On the good window \(F=T/(2n)\) is bounded by one and its cyclic Fourier coefficient at \(p\) is \(c_p/(2n)\ge1/(8n)\). For a balanced semiprime one may instead take \(F=T/4\), giving a constant lower bound. Suppose that a single-label routine with fresh independent coins returns a response of absolute value at most one, with conditional mean \(G(a)\), with average absolute error \(\mathbb E_a|G(a)-F(a)|\le1/(16n)\) for uniform \(a\) on a good window. Then \(|\widehat G(p)|\ge1/(16n)\); in the balanced version a sufficiently small constant error suffices. Here Fourier coefficients use the average over the cyclic group.

In fact any response bounded by one with a coefficient of magnitude at least \(\eta\) at a proper divisor works. For a low-bit prefix \(r\bmod 2^j\) its Fourier energy equals
\[
 \sum_{d=r\bmod 2^j}|\widehat G(d)|^2
  =\mathbb E_{a,h} G(a+hU/2^j)\overline{G(a)}e_{2^j}(-hr),
\]
with independent uniform \(a\bmod U,\ h\bmod 2^j\). Two independent calls estimate the product. The two input labels are individually uniform even after conditioning on all history before the query pair. Estimate each real energy to \(\eta^2/4\), retaining children above \(\eta^2/2\). Hoeffding's inequality costs \(O(\eta^{-4}\log(2n/(\delta\eta)))\) calls per test. With the stated precision a heavy prefix survives and every retained prefix has energy at least \(\eta^2/4\). Cap lists at \(4/\eta^2\); Parseval and a union bound give failure probability at most \(\delta\) through \(O(n)\) levels. Verify proposed factors directly. Uniform-label expected running time on the promised window suffices by the expected-cost sum and Markov truncation; apply a common public cap separately to every window so bad widths cannot spoil the cost. Independent sweeps and recursion after verified splits give the conditional all-input bound when the reading cost and \(1/\eta\) are in the quarter budget. This argument does not assume access to the values of \(F\).

## What can be summed at a specified slope

Use \(g_a(u)=f_{H_1}(u)\cos(2\pi au/U)\), \(f(v)=f_{H_2}(v)\), and Fourier expansions with normalized coefficients. Then
\[
 T(a)=\sum_{t,b\bmod U}\widehat g_a(t)\widehat f(b) K_U(t,Nb),
 \quad K_U(t,Nb)=\sum_{x\ {\rm odd}}e_U(tx+Nb/x).
\]
Group frequencies by their common power of two. At conductor \(V=2^j\mid U,\ V>1\), the primitive pairs with first coordinate odd divide into slopes \((t,b)=(U/V)(h,hd)\), \(h\bmod V\) odd. Each fixed \(d\bmod V\) accounts for \(V/2\) terms. The remaining primitive pairs have second coordinate odd and first even; interchange the coordinates and use only even slopes in that case. Include the zero mode separately.

Let \(P_{V,d}(z)=\#\{x\bmod V\ {\rm odd}:x+dN/x=z\bmod V\}\). For \(V\ge4\) the entire contribution of one slope is
\[
 \frac1U\sum_{u,v}g_a(u)f(v)
       [P_{V,d}(u+dv)-P_{V/2,d}(u+dv)] .
\]
Indeed \(\sum_{h\ {\rm odd}}e_V(hz)=V\mathbf1_{V\mid z}-(V/2)\mathbf1_{V/2\mid z}\). The complete sum over \(x\bmod U\) lifts each odd \(x\bmod V\) exactly \(U/V\) times, and the two window coefficients supply \(U^{-2}\). After swapping the roles the projected coordinate becomes \(du+v\). A bounded number of small-conductor frequencies, including \(V=2\), can alternatively be evaluated directly from the window coefficients and counts of lifts at that conductor.

For even \(d\) the map \(x\mapsto x+dN/x\) permutes the odd classes modulo every \(2^j\): its two lifts from one odd class have distinct images because \(1-dN/x^2\) is odd. The contrast is zero for \(V\ge4\). For odd \(d\) only even \(z=2w\) occur and \(P_{V,d}(z)=\rho_V(w^2-dN)\), the number of square roots modulo \(V\). Completing the square gives this formula, and every corresponding \(x\) is odd. For \(j\ge7\) the two counts in the contrast agree unless \(w^2=dN\bmod 2^{j-3}\). Indeed at a smaller valuation both moduli see the same valuation and the same three unit bits. There are at most 16 exceptional \(z\bmod V\), found by binary lifting. For smaller \(j\) enumerate the bounded residue set.

Each remaining window sum uses one constraint \(u+dv=z\bmod V\). Solve it for \(v=z'-d'u+Vk\), using the inverse of the odd \(d\); for the swapped projection solve directly for \(v\). Split the rectangle at the two tent apices. On each piece the weight is a polynomial of degree at most two in \(u,k\), multiplied by a linear cosine in \(u\), and the domain is a written rational polygon. The classical Euclidean floor-sum recurrence with derivatives evaluates this to additive \(2^{-b}\) in \(\operatorname{poly}(\log U,b)\) bit work, including exact phase resonances. Polynomial-bit root counts and scaling cost only \(O(\log U)\) guard bits. Thus arbitrarily specified full slopes are genuinely computable, with exact rational values for unmodulated tents. [Linear-character polygon evaluation, §§2–6](frequency-profile-capping-2026-12-05/linear-character-floor-moments.md)

There is a specific limitation to reading the true point off one randomly chosen slope. At \((u,v)=(p,q)\) a nonzero contrast at \(V\ge128\), odd \(d\), requires \((p+dq)^2=4dN\bmod 2^{j-1}\). Since \(N=pq\), this says \(p=dq\bmod 2^{\lceil(j-1)/2\rceil}\). At \(V=U\) a uniform slope encounters this class with probability \(O(U^{-1/2})\); the swapped point gives the reciprocal class. Other integer points in the windows can contribute on other slopes. This observation places no bound on an adaptive selection or a calculation combining slopes.

## A different grouping and its cancellation cost

Consider the balanced choice \(H_1=H_2=H\), write \(U=D^2\), \(D=2^m\), and set \(P=\widehat f_H\). The triangular window has
\[
 P(t)=\frac1{HU}\left|\sum_{h=0}^{H-1}e_U(ht)\right|^2,\quad
 P(t)\ge0,\quad \sum_tP(t)=1.
\]
Thus \(\widehat g_a(t)=(P(t-a)+P(t+a))/2\) also gives probability weights. Grouping the full-conductor odd pairs by \(v=Ntb\bmod U\) gives coefficients of a common real number \(K_U(1,v)\) with the same nonnegative sign. Uniformly in the requested label, the sum of absolute contributions of these odd groups alone is \(\gg D/\log U\).

Here are details of the lower bound. For \(v=r^2\bmod U\) odd and \(m\ge3\), write \(x=z+Dh\) in \(K_U(1,v)\). Only \(z^2=v\bmod D\) survive. For \(m\ge3\) the classes are \(\pm r,\ \pm r+D/2\bmod D\), and the phases at \(r,r+D/2\) differ by \(r^{-1}/4\bmod1\), by expanding the inverse through its quadratic term. Therefore
\[
 K_U(1,v)=2\sqrt2D\cos(4\pi r/U+\sigma_r\pi/4),
 \qquad \sigma_r=(-1)^{(r-1)/2}.
\]
Among the square classes \(v\), at most \(O(\epsilon U+1)\) give \(|K_U(1,v)|<\epsilon D\), by counting the roots \(r\) in the short arcs around the cosine zeros.

Fix a small absolute \(\theta>0\) and \(L=\lfloor\theta D\rfloor\). For \(t=a+i,\ 1\le i\le L,\ 1\le b\le L\), both window weights are \(\gg1/D\), by the geometric sum and \(H\asymp D\). Retain \(t\equiv1\pmod8\) and \(b\equiv N\pmod8\), so \(v=1\bmod8\) is a square and \(\gg U\) pairs remain. The multiplicative collision count of the entire two intervals modulo \(U\) is \(O(U\log U)\), uniformly in \(a\). For fixed \(b,b'\), the equation \(bi-b'i'=a(b'-b)\bmod U\) permits \(O(1)\) lifts of its right side in the real range of the left. For each lift there are at most \(1+L\gcd(b,b')/\max(b,b')\) pairs. Summing the gcd term uses \(\sum_{b\le h}\gcd(b,h)\le h\tau(h)\) and \(\sum_{h\le L}\tau(h)=O(L\log(2L))\). Multiplication by odd \(N\) preserves the collision count. Cauchy–Schwarz now bounds pairs landing in the bad classes by \(O(\sqrt{(\epsilon U+1)U\log U})\). Take \(\epsilon=c_1/\log U\) with \(c_1\) sufficiently small; \(\gg U\) pairs each contribute absolute mass \(\gg1/(D\log U)\), proving the bound.

For a real single-group importance draw whose output is the group's complete signed contribution divided by its sampling probability, the second moment is at least the square of the total absolute mass. With product classes for the odd full-conductor pairs kept separate, its variance is therefore \(\Omega(U/\log^2 U)\), since the actual \(T(a)\) is bounded by four. This is specific to the stated expansion and estimator. The computable odd-dilation slope sum above uses a different grouping, across several products. The missing step is an affordable combination retaining inverse-quarter correlation, or another way to generate the useful labeled response.
