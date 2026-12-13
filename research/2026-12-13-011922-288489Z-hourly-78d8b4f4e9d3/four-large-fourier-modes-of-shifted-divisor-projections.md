# Four large Fourier modes of shifted divisor projections

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) for distinct odd primes. Two copies of a projected alternating sign pattern, shifted by one site and multiplied at the same residue, give four individual Fourier labels of constant probability. Their signed representatives are \((\pm p\pm q)/2\). Interval probabilities at constant absolute accuracy suffice to find one. A single prescribed Fourier moment also recovers \(p+q\) if measured to \(O(1/n)\) absolute accuracy. We give an exact classical sampler of the physical site in expected polynomial bit time. The Fourier interval and fine-moment algorithms below are reductions requiring those measurements.

## A lattice of principal divisors

For \(r\mid n\) prime let \(A_r\) average an array over all entries with the same residue modulo \(r\), and let \(J\) take the global average. Put \(\Pi=I-A_p-A_q+J\). Its range is the real span of the integer matrices with zero row and column sums under the Chinese remainder identification. To obtain these relations geometrically, give the translate \((X-a)(X-a-1)\) integer multiplicity \(m_a\) and sum its principal divisors on each \(\mathbb P^1_{\mathbb F_r}\). The order at \(i\) is the sum of the margins at \(i\) and \(i-1\). Going around an odd cycle forces every margin to vanish when all orders vanish. Thus the integer lattice is \(A_{p-1}\otimes A_{q-1}\), where \(A_{r-1}=\{v\in\mathbb Z^r:\sum v_i=0\}\). Alternating signs on a rectangle generate this lattice. For the graph interpretation see Bacher, de la Harpe and Nagnibeda, *The lattice of integral flows and the lattice of integral cuts on a finite graph*, [Bull. Soc. Math. France 125 (1997), 167–198](https://doi.org/10.24033/bsmf.2303).

For canonical residues write \(h_r(x)=(-1)^{[x]_r}\). Start with the public column \(a=h_n\). Its total is one. The alternating sum on a fiber \(x=i+rj\) has an odd number of terms, hence equals \((-1)^i\). It follows that
\[
 M=n(I-\Pi)a+1=p h_p+q h_q.
\]
The projection specifies an operator on the modulus. Evaluating its complement coherently at arbitrary precision is already a substantive requirement: \(M(0)=p+q\).

Form the product of \(M(x)\) and its translate \(M(x+1)\), then apply \(\Pi\). Define \(g_r=h_r-1/r\). In units of \(n\) the result is
\[
 F(x)=g_p(x)g_q(x+1)+g_p(x+1)g_q(x).
\]
Indeed the one-coordinate terms disappear, and projecting a product of two single-coordinate functions centers each one. We use Fourier power normalized to a probability over labels \(t\bmod n\). A constant scaling of the physical column has no effect on that probability.

## Four addresses with constant mass

Write \(e_m(u)=\exp(2\pi i u/m)\), \(k=tq^{-1}\bmod p\), and \(l=tp^{-1}\bmod q\). Thus \(t=qk+pl\bmod n\). We use the Fourier transform with averaging and the negative exponent. For \(k\ne0\),
\[
 \widehat g_r(k)=\frac{2}{r(1+e_r(-k))},\qquad
 |\widehat g_r(k)|^2=\frac{1}{r^2\cos^2(\pi k/r)},\qquad \widehat g_r(0)=0 .
\]
This is the finite geometric sum of the alternating signs. Consequently
\[
 \widehat F(t)=\widehat g_p(k)\widehat g_q(l)(e_p(k)+e_q(l)).
\]
At \(k=(p\pm1)/2\), \(l=(q\pm1)/2\), each local squared coefficient is at least \(4/\pi^2\), since \(\sin s\le s\). The two phases are within angles \(\pi/p,\pi/q\) of minus one, giving \(|e_p(k)+e_q(l)|\ge2\cos((\pi/p+\pi/q)/2)\ge1\). By the triangle inequality and independence of the coordinates, \(Z=\mathbb E_x |F(x)|^2\le4\). Parseval gives each of these four labels probability at least \(4/\pi^4>1/25\). The four labels are distinct, and their signed representatives are exactly
\[
                  t_*=(\pm p\pm q)/2 .
\]
At any of them either \(t_*^2-n\) or \(t_*^2+n\) is an integer square. Testing both signs and then the proposed positive factors by multiplication recovers \(p,q\).

A normalized interval mass oracle on canonical \(t\) accurate to \(1/200\) thus suffices. Bisect the full interval, retaining every child with estimate at least \(1/40\). Each retained interval has true probability at least \(1/50\), and each true heavy label survives. There are at most 50 disjoint retained intervals per depth. After \(O(\log n)\) interval queries with an absolute constant multiplier, test all surviving singleton labels. An oracle with a fixed success gap can amplify each call using independent repetitions. This readout needs no search across the full frequency grid.

## One prescribed moment

There is an alternative when a fine absolute reading is available. Under the normalized Fourier energy of \(g_r\), the moments of \(e_r(k)\) to orders one and two are real and equal to
\[
 m_r(1)=-\frac{r-1}{r+1},\qquad m_r(2)=1-\frac{4r}{r^2-1}.
\]
To see this, the circular autocorrelation of \(h_r\) at a shift \(d=1,2\) is \((-1)^d(1-2d/r)\). Centering subtracts \(1/r^2\), and the local energy is \(1-1/r^2\). With \(C=\mathbb E_{|\widehat F|^2/Z}\cos(2\pi t/n)\), expansion of \(|e_p(k)+e_q(l)|^2\) gives
\[
 C=\frac{2m_p(1)m_q(1)+m_p(2)+m_q(2)}{2+2m_p(1)m_q(1)},\qquad
 1-C=\frac{(n-1)(p+q)}{(n+1)(n+1-p-q)}.
\]
The inverse is \(p+q=(1-C)(n+1)^2/[(n-1)+(1-C)(n+1)]\). Its derivative in \(1-C\ge0\) has magnitude at most \((n+1)^2/(n-1)<2n\) for the moduli considered here. Clip the input reading to \([-1,1]\); an absolute error of \(1/(8n)\) allows rounding to the exact sum, followed by the ordinary quadratic equation.

## Exact sampling of the physical site

The physical law on canonical \(x\) weights each site by \(|F(x)|^2/(nZ)\). If \(\gcd(x+1,n)=1\), neither prime coordinate wraps at the shift and \(F(x)=-2h_p(x)h_q(x)+2/n\). Since \(Z\le4\), the uniform subprobability with mass \((1-1/n)^2/n\) on each such site lies below the true law.

Draw a uniform site. On the stated gcd test, return it with independent probability \((1-1/n)^2\). On the remaining branch factor \(n\) by trial division. Its probability is
\[
 \rho=1-(1-1/n)^2(1-1/p)(1-1/q)\le 1/p+1/q+2/n .
\]
For \(p<q\) the expected number of trial divisions, including the branch probability, is bounded by an absolute constant. Once the factors are known the exact normalization is \(Z=2(V_p V_q+D_pD_q)\) with \(V_r=1-1/r^2\), \(D_r=-(1-1/r)^2\), by expanding the square. Generate the residual law by uniform rejection with the known subprobability subtracted at each site. The true density relative to uniform is bounded by an absolute constant: \(|g_r|\le4/3\), while \(Z\ge2V_pV_q\). A fixed constant proposal envelope therefore costs \(O(1/\rho)\) draws conditional on this branch. The overall expected bit work is polynomial in \(\log n\). This algorithm samples the squared physical amplitude. Producing the required Fourier observations from that sampling operation remains open.

## More prime bases

For odd general \(n\) let \(\Pi=I-J-\sum_{r\mid n,\ r\ {\rm prime}}(A_r-J)\). Use the same written input and projected product. Now \(M=n(I-\Pi)a+1\) differs from \(\sum_r r h_r\) by a constant, which disappears from \(\Pi[M(x)M(x+1)]\). The surviving terms are indexed by unordered pairs \(r,s\), each with coefficient \(rs\) multiplying the two centered products above. Their nonzero Fourier supports are disjoint. Each occurs only at \(t=(n/(rs))t'\) with \(t'\) a unit modulo \(rs\); conditional on that pair its normalized law is the two-prime law just proved. This holds on repeated prime powers because the array factors through the field coordinates. For every modulus with at least two distinct prime bases other than a squarefree semiprime, every sample gives the proper divisor \(\gcd(t,n)=n/(rs)\). Primes and prime powers can be recognized at the outset by primality and integer root tests.

At least one pair has mass at least the reciprocal of the number of pairs. Thus with \(L=\lceil\log_2(2n)\rceil\), one of its four labels has mass greater than \(1/(25L^2)\). The same interval tree with all thresholds and tolerances divided by \(L^2\) finds a verified factor using polynomially many interval readings on all remaining odd composites. If these explicitly defined frequency intervals can be measured in \(L_n[1/4,O(1)]\) time, recursive verified splits give a classical all-input factorization in that time. The exact physical-site sampler proved above concerns the distinct-prime semiprime.

## Numerical protocol

The finite check constructs the alternating column and its projections by exact integer fiber sums on every native residue. It contrasts the resulting discrete Fourier transform with the local formula, measures the four peak probabilities, and tests interval decoding after adding either sign of the maximum permitted error. It also checks the global normalization, the first moment and its rounded inversion. Three nonsemiprime moduli test the disjoint pair supports and the nonunit gcd readout. These exhaustive calculations use the known fixture factors and ordinary finite Fourier sums.

Across seven semiprimes from 15 to 505, the smallest of the four individual masses ranged from 0.1465 to 0.1915. All fourteen interval decodes recovered a verified proper divisor with 24 to 90 readings. The first-moment reconstruction also succeeded in both error directions on each fixture. At 175, 385 and 525 all six interval decodes found proper divisors. A separate operational exercise ran 256 physical-site draws at each of 35 and 1,022,117, taking respectively 90 and zero residual branches. These draws test the sampling procedure; the interval and first-moment values in the finite study were computed exhaustively.
