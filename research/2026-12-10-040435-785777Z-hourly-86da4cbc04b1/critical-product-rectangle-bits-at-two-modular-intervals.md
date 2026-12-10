# Sampling rectangle memberships for two modular interval sums

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\beta=n/(L+1)\le B\). The last bound follows by putting the distinct prime divisors in increasing order. Take arbitrary written coprime integers \(a,b\ge2\) and put \(N=ab\). In a fresh first-minimum record pick a minimum adjacent to a survivor, using only the reported layer. After subtracting the known minimum shifts, the centered survivor modulo \(a\) is \(X\) and the centered pair modulo \(b\) is \(X-B\), where \(X=G-B\) for one fresh positive geometric wait \(G\) of mean \(B\). A record with no survivor returns a null symbol. The first layer itself can be generated and reported in expected polynomial bit work. [Two modular intervals beside a minimum](two-modulus-minimum-intervals-and-totient-recovery.md#what-the-two-readings-measure)

Put \(h_q(x)={\bf1}_{\{[x]_q<\lfloor q/2\rfloor\}}\). Use unit slopes \(d\bmod a,\ e\bmod b\) and arbitrary offsets \(s,t\) on their respective grids. The output is the pair of actual membership bits
\[
                       \big(h_a(dX+s),\,h_b(e(X-B)+t)\big).                 \tag{1}
\]
Their AND, XOR, or any other Boolean function is then available. **With independently uniform public unit slopes, (1) has an exact sampler in expected polynomial bit work for all binary \(a,b\), including \(ab\asymp n\).** A second bound for prescribed slopes gives the same polynomial guarantee on an explicit family with \(d=e=1\) and \(ab\asymp n\). The offsets may depend on the slopes, the reported layer and previous independent records. Each call concerns a fresh survivor and can return both bits together. Slopes can be drawn by ordinary gcd rejection.

## Fourier coefficients and a public gate

Write \(e_q(y)=\exp(2\pi i y/q)\). For state \(i\in\{0,1\}\), put \(f_{q,1}=h_q,\ f_{q,0}=1-h_q\), and \(H_{q,i}(h)=q^{-1}\sum_x f_{q,i}(x)e_q(-hx)\). Use centered integer frequency representatives, taking only the positive Nyquist endpoint when \(q\) is even. At \(h\ne0\), geometric summation gives \(|H_{q,i}(h)|\le1/(2|h|_q)\), where \(|h|_q\) is the least absolute magnitude, and \(H_{q,0}(h)=-H_{q,1}(h)\). Use the weights \(w_q(0)=1,\ w_q(h)=2^{-\lfloor\log_2 |h|_q\rfloor}\) elsewhere. Their sum \(D_q\le3+2\log_2 q\) is computed by counting dyadic bands. Write \(P_q(h)=w_q(h)/D_q\). Then \(|H_{q,i}(h)|\le w_q(h)\) and \(P_q(h)\le 2/\max(1,|h|_q)\).

For \(i,j\in\{0,1\}\) write
\[
 c_{ij}(h,\ell)=H_{a,i}(h)H_{b,j}(\ell)e_a(hs)e_b(\ell t),\qquad
 r=[bhd+a\ell e]_N,\quad
 \Psi_B(h,\ell)=e_b(-\ell eB)\,\mathbb E e_N(rX).
\]
The signed residue \(r\) below always uses the same centered convention. CRT and the unit slopes imply that the index pair runs bijectively over the residues \(r\). The zero term gives the probability \(p^0_{ij}=H_{a,i}(0)H_{b,j}(0)\) of independent uniform-grid memberships, at least \(1/9\) for each of the four states. Fourier inversion gives the actual probability
\[
 p_{ij}=p^0_{ij}+\sum_{r\ne0}\Re\big(c_{ij}(h,\ell)\Psi_B(h,\ell)\big).
\]
At each nonzero pair \(\sum_{ij} c_{ij}(h,\ell)=0\). Only these nonzero pairs are included in the gate. The geometric series gives
\[
 |\Psi_B(h,\ell)|=
 \big[1+4B(B-1)\sin^2(\pi r/N)\big]^{-1/2}
 \le\gamma_r=\min\!\left(1,\frac{N}{\beta |r|_N}\right).
\]
Use the dyadic-band upper bound \(\widehat\gamma_r=\min(1,N/(\beta\,2^{\lfloor\log_2|r|_N\rfloor}))\), between \(\gamma_r\) and \(2\gamma_r\). Define \(A=D_aD_b\), the public rational mass
\[
 \Gamma=\sum_{r\ne0}P_a(h)P_b(\ell)\widehat\gamma_r ,
 \qquad \theta=\min(1,16A\Gamma).
\]
In particular \(|c_{ij}|\le A P_a(h)P_b(\ell)\).

## Exact counting and one conditional frequency

Partition each of the three centered representatives \(h,\ell,r\) into signed dyadic bands, keeping zero as its own band and omitting it in the \(r\) coordinate. Truncate bands at the stated representative endpoints. For a box of ordinary inclusive intervals \(I,J,K\), count the integer triples \((h,\ell,k)\) satisfying
\[
                 h\in I,\quad \ell\in J,\quad
                 bhd+a\ell e-Nk\in K .
\]
Because \(K\) lies in one complete representative range, each admitted \((h,\ell)\) determines exactly one integer \(k\). These inequalities define a bounded rational polytope in dimension three with coefficients of polynomial bit length after reducing the slopes. Fixed-dimensional lattice point counting therefore gives its size in polynomial bit work. Multiplying by the constant \(P_a P_b\widehat\gamma_r\) on each box and summing over \(O((1+\log N)^3)\) boxes gives \(\Gamma\) exactly. The resulting rational has polynomial bit length, even using a product of all written denominators. When \(\Gamma>0\), choose a box with probability proportional to its weighted count and draw a uniform integer rank in it. Bisect first on \(h\) and then on \(\ell\), using the same counts with clipped intervals, to unrank. This samples a pair with probability \(P_a(h)P_b(\ell)\widehat\gamma_r/\Gamma\). Neither search enumerates frequency sites. [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22) · [Affine interval counts and rank inversion](fixed-depth-joint-interval-decisions-of-a-squared-replica-lag.md)

Open an independent gate with probability \(\theta\). If it stays closed, return the public baseline outcome with probabilities \(p^0_{ij}\). For \(\theta=0\) this already gives the physical law. On an open gate factor \(n\). For \(\theta=1\), draw the known-parameter wait directly and apply (1). For \(0<\theta<1\), draw one conditional pair as above and then one outcome with probabilities
\[
 p^0_{ij}+\frac{\Gamma}{\theta}\,
  \frac{\Re(c_{ij}(h,\ell)\Psi_B(h,\ell))}
       {P_a(h)P_b(\ell)\widehat\gamma_r}.
\]
These four corrections sum to zero and each has magnitude at most \(A\Gamma/\theta=1/16\). Thus the four entries are probabilities. Averaging first over the pair and then over the gate gives the four desired \(p_{ij}\). With \(B\) known the geometric factor \(\mathbb E e_N(rX)\) is \(e_N(r(1-B))/[B(1-(1-1/B)e_N(r))]\). Nonzero geometric denominators used here and for the two finite interval sums have magnitude at least \(1/B\) or a constant times \(1/N\). All nonzero rational scaling factors have polynomial bit length. Hence guarded evaluations to \(k\) bits cost polynomial work in \(k,L,\log(2N)\); a held uniform tape against the four cumulative probabilities gives a geometric excess-precision tail. A known-parameter geometric wait is drawn in expected polynomial bit work by comparing powers to one uniform tape. No prior residue of the totient is needed.

For any verified complete-factorization routine of expected cost \(F(n)\), the expected work at prescribed slopes is bounded by
\[
   \operatorname{poly}(L,\log(2N))\,[1+\theta F(n)],\qquad
   \theta\le \min\!\left(1,32A\,\mathbb E_{h,\ell}
                      [\,{\bf1}_{r\ne0}\gamma_r\,]\right),                \tag{2}
\]
where \((h,\ell)\) here have independent laws \(P_a,P_b\). The gate itself is computed without factoring. It does not depend on the offsets.

## Averaging over independently sampled unit slopes

Fix a nonzero index pair and put \(g=\gcd(h,a)\gcd(\ell,b)\), \(T=N/g>1\). Under independent uniform unit slopes, \(r/g\) is a uniform unit modulo \(T\). Indeed multiplication by \(b\) modulo \(a\) and by \(a\) modulo \(b\) preserves uniform units. After division by each local gcd the remaining unit maps surject onto the units of the reduced modulus with equal fibers. CRT combines these two independent reduced classes. It follows that
\[
   \mathbb E_{d,e}\gamma_r
      \le\frac{T}{\beta\varphi(T)}
              \sum_{u\in(\mathbb Z/T)^\times}\frac1{|u|_T}
      \le\frac{2(1+\log T)(1+\log_2 T)}{\beta}.
\]
This also covers indices on either coordinate axis. Averaging (2) and using the elementary \(O(\sqrt n\operatorname{poly}(L))\) trial-factor bound proves polynomial expected work in the written lengths. The assertion concerns the joint draw of the slopes and the two membership bits. A prescribed exceptional pair of slopes retains its own cost in (2). With independently redrawn slopes at each reached record the bound is conditional on earlier records, before drawing the new slopes.

## A test for prescribed slopes and an unscaled family

For fixed \(d,e\) let \(\Delta\) be the shortest nonzero max-norm of an integer triple \((h,\ell,r')\) satisfying \(bhd+a\ell e\equiv r'\pmod N\). The triples form an integer lattice of rank three with basis \((1,0,bd),(0,1,ae),(0,0,N)\). Basis reduction in dimension three gives a polynomial-time lower certificate within an absolute factor of \(\Delta\), using equivalence of Euclidean and max norms. The sampler itself need not compute it. For \(|r|_N\ge\Delta/2\) the bound \(\gamma_r\) is at most \(2N/(\beta\Delta)\). When \(0<|r|_N<\Delta/2\), one of the centered index magnitudes is at least \(\Delta\). This index pair has proposal probability at most \(2/\Delta\). There is exactly one index pair per signed residue \(r\), by CRT and unit slopes. Summing over those small nonzero residues gives
\[
         \mathbb E_{h,\ell}{\bf1}_{r\ne0}\gamma_r
            \le \min\!\left(1,\frac{C_1 N(1+\log N)}{\beta\Delta}\right)       \tag{3}
\]
for an absolute \(C_1\).

For example take \(D=\lfloor n^{1/4}\rfloor\), \(a=D^2+1\), \(b=a+D\), and \(d=e=1\). These moduli are coprime, \(ab\asymp n\), and \(\Delta\ge D/8\). Indeed if \(|h|,|\ell|<D/8\), then \(hb+\ell a=(h+\ell)a+hD\) has magnitude below \(N/2\) for large \(D\). If \(h+\ell\ne0\) it has magnitude at least \(a-D^2/8\); if \(h=-\ell\ne0\) it has magnitude at least \(D\). If both indices are zero, a nonzero third coordinate has magnitude at least \(N\). Bounded small inputs can be treated directly. Complete small-prime searches through \(\lceil\sqrt n\rceil\) by polynomial block products take \(F(n)=O(n^{1/4}\operatorname{poly}(L))\), allowing recursion on at most \(O(L)\) factors. Bounds (2) and (3), with the polylogarithmic envelope factor in (2), therefore give an exact polynomial-expected-work source on this fixed family for every odd \(n\) and all written offsets. [Block product search and verified completion](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)

The aligned slopes \(d=b^{-1}\bmod a\), \(e=a^{-1}\bmod b\) give \(r=1\) already at \((h,\ell)=(1,1)\). Averaging the AND probability against \(e_a(-s)e_b(-t)\) over independent uniform public shifts yields exactly \(H_{a,1}(1)H_{b,1}(1)e_b(-eB)\,\mathbb E e_N(X)\). The half-interval coefficient has magnitude \(\sin(\pi\lfloor q/2\rfloor/q)/(q\sin(\pi/q))\ge1/\pi\). Multiplying the single observed AND bit by this public complex phase gives a bounded score of the displayed mean. Division by the known half-interval coefficients costs only an absolute factor in sample size, so the first-harmonic receiver keeps its stated record count for these prescribed slopes. [First-harmonic receiver](two-modulus-minimum-intervals-and-totient-recovery.md#smaller-moduli-from-a-centered-geometric-reference)

For comparison, independently drawn exact marginal bits have mixed shift coefficient of magnitude at most \(O(ab/B^2)\), by the geometric bound on each primitive marginal frequency. At \(ab\le C B\) the true coefficient has magnitude at least \(c_C ab/B\). For sufficiently large \(B\), the average absolute correction from this product of marginals is consequently \(\Omega_C(ab/B)\), since it dominates the magnitude of the difference of these coefficients. This lower bound concerns corrections to that particular baseline.
