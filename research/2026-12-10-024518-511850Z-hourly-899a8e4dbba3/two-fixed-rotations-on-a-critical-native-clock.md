# Two fixed rotations recover the full mixed-clock law at one level

Fix one level \(m=2^j,\ 1\le j\le L=\lceil\log_2(2n)\rceil\), for an odd \(n\ge3\). Use \(B=\varphi(n)\), the original native quota \(K\), and the period \(A=dq_j\). Here \(d\) is the least power of two at least \(L^2\), \(q_j\equiv1\bmod d\), and \(W\) is the time of the \(K\)-th success with trial probability \(1/B\). The original parameters are effective and satisfy
\[
 32n\sqrt K\le A\le128n\sqrt K,\qquad K\gg n^4,\qquad \log K=O(L),
 \qquad K/A=t+1/m+\xi,\qquad t\in\mathbb Z,\quad |\xi|\le C d^2/n^2
\]
for all large \(n\). A fixed finite initial range allows direct factorization and exact rational convolution. [Original mixed-clock menu](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#a-pair-of-clock-periods-for-each-dyadic-frequency)

The caller may request either of two agreement coins, indexed by \(\rho=0,1/4\). On a fresh waiting path and a fresh independent common rotation \(H\) uniform on the grid of denominator \(4A\), the signed output is
\[
 f(W/d+H-\rho)\, f(((q_j-1)/d)W/q_j+H).
\]
Here \(f\) is \(+1\) on \([0,1/2)\bmod1\) and \(-1\) elsewhere. The output may consist solely of the agreement bit. From these two coins alone, at the single chosen level, one can sample exactly \([W]_A\) in expected \(\operatorname{poly}(L)\) bit work and oracle calls. Conversely one fresh full residue supplies either of the two coins. The proof first recovers two signed first-harmonic observations at a fixed attenuation, in the orientation of the original phase \(B/m\). [Full-clock sampler from two first-harmonic coins](sampling-a-mixed-clock-from-two-first-harmonic-coins.md)

## Straightening the physical agreement probabilities

Let \(T(u)=1-4\|u\|_{\mathbb T}\) and \(e(u)=\exp(2\pi i u)\). At fixed \(W\), averaging over \(H\) gives signed mean \(T(W/A-\rho)\) exactly by the two-clock identity and the grid autocorrelation. Write \(\beta=B/m+\xi B\), \(z=B/n\) and
\[
 s_z^2=K(nz)(nz-1)/A^2,\qquad F_s(v)=\mathbb E T(v+sZ),\qquad Z\sim N(0,1).
\]
We first simulate a coin of head probability \(a_\rho=(1+F_{s_z}(\beta-\rho))/2\) from its corresponding physical agreement coin of head probability \(p_\rho\). Write \(g_s\) for the wrapped density of \(sZ\). On \(1/(L+1)\le z\le1\) and all large inputs, \(c/(L+1)\le s_z\le1/32\). The true \(z\) lies in this interval by the elementary totient bound. [Conditional dither identity](factor-recovery-from-two-mixed-residues-of-one-waiting-time.md#reading-the-two-half-intervals)

At the true \(z\), the normalized physical masses \(A\Pr([W]_A=y)\) differ from \(g_{s_z}(\beta-y/A)\) by \(O(L/\sqrt K)\), uniformly in the site, as follows from the centered geometric-character expansion. The Riemann sum of \(T(y/A-\rho)g_{s_z}(\beta-y/A)\) differs from its circle integral by \(O(\operatorname{poly}(L)/A)\). Indeed \(T\) is 4-Lipschitz and the Fourier bounds on \(g_s,g_s'\) are \(O(1+1/s)\) and \(O(1+1/s^2)\). Thus \(|p_\rho-a_\rho|\le \operatorname{poly}(L)n^{-2}\). The derivative estimate in the next section shows that \(F_s\) takes values between \(-F_s(0)\) and \(F_s(0)\). Moreover \(1-F_s(0)=4\mathbb E\|sZ\|_{\mathbb T}\ge c s\), by restricting to \(1\le|Z|\le2\). Both Gaussian outcomes therefore have probability at least \(c'/(L+1)\). [Pointwise native comparison](sampling-a-critical-clock-from-one-blurred-totient-phase.md#correction-to-the-physical-waiting-time)

Open a gate of probability \(\gamma=2^{-\lfloor L/2\rfloor}\). On closure use the physical agreement coin. On opening obtain \(B\) by verified trial factorization and use the bias \(p_\rho+(a_\rho-p_\rho)/\gamma\). For all sufficiently large \(n\) it lies in \([0,1]\) by the preceding bounds. Its mixture gives \(a_\rho\), with \(\gamma\sqrt n=O(1)\) paying the factor search.

The two probabilities on the open branch admit polynomial-time evaluation in \(L+b\) for \(b\) absolute bits. For \(a_\rho\) use the Gaussian series below. For \(p_\rho\), the discrete Fourier coefficients of \(T\) on the \(A\)-grid are zero at even frequencies and \(4/[A^2\sin^2(\pi h/A)]\) at odd ones, by taking the squared modulus of the discrete half-sign coefficient. Here \(4\mid A\), so both rotations are grid points. Multiply by \(e(-h\rho)[1+B(e(-h/A)-1)]^{-K}\) and sum to get the signed physical mean. These coefficients are at most one. The geometric factor is bounded by \(\exp[-c\min(K,h^2/(L+1)^2)]\) on signed representatives. An \(O((L+1)\sqrt{b+\log(2A)+1})\) cutoff suffices when \(b+\log(2A)+1\le cK/4\), and otherwise \(A=O(K)=O(b+L)\) permits full enumeration. Trigonometric range reduction and binary powering use \(O(L+\log(2+b))\) guard bits for the denominator, power and sum. Another \(O(L)\) bits cover the division by \(\gamma\). A uniform comparison threshold pays any excess precision. [Fourier precision for the native clock](sampling-a-mixed-clock-residue-from-low-totient-bits.md#deterministic-partial-totients-and-a-single-random-comparison)

## Inverting the smoothed triangle through its extrema

With \(T_h\) the degree-\(h\) Chebyshev polynomial, define on \([-1,1]\)
\[
 D_z(u)=\sum_{\substack{h\ge1\\h\ {\rm odd}}}
        \frac{8}{\pi^2h^2}\exp(-2\pi^2s_z^2h^2)\,T_h(u).
\]
The ordinary triangle Fourier series gives \(F_{s_z}(v)=D_z(\cos(2\pi v))\). All mixed derivatives of \(D_z(u)\) up to any fixed total order have effective polynomial bounds in \(L\) on the indicated \(z,u\) ranges. Indeed \(s_z^2\) is a quadratic with bounded \(z\)-derivatives. One has \(\|T_h^{(b)}\|_\infty\le h^{2b}\) on the closed interval. For the first derivative, \(T_h'(\cos t)=h\sin(ht)/\sin t\) expands into a cosine sum of total absolute coefficient at most \(h^2\) and degrees below \(h\). Iterating gives the asserted bound including the endpoints. The remaining sum has Gaussian decay \(\exp(-ch^2/(L+1)^2)\).

There is an absolute \(c_0>0\) such that \(D_z'(u)\ge c_0\) even as \(u\to\pm1\). To prove it, use symmetry and \(0\le v\le1/4\). Differentiating the convolution with the triangle gives
\[
        -F_s'(v)=8\int_0^v [g_s(t)-g_s(1/2-t)]\,dt .
\]
The integrand is nonnegative. In Jacobi's product for \(g_s(t)\), each phase-dependent factor \(1+2q^{2k-1}\cos(2\pi t)+q^{4k-2}\), \(q=\exp(-2\pi^2s^2)\), decreases on \([0,1/2]\). On \(0\le t\le s\le1/32\) the integrand is at least \(c/s\). In the periodized normal sum the nearest lift at \(t\) has exponential at least \(\exp(-1/2)\), whereas the sum of exponentials at \(1/2-t\) is at most \(2\sum_{k\ge0}\exp[-(k+1/2-s)^2/(2s^2)]<\exp(-1/2)/2\). Hence \(-F_s'(v)\ge c\min(v/s,1)\). Division by \(2\pi\sin(2\pi v)\) bounds \(D_z'\) below for \(0<v\le1/4\). Oddness of \(D_z\) and continuity extend the bound to both endpoints and the entire interval. [Jacobi product](https://dlmf.nist.gov/20.5.E9)

Put \(d_z=D_z(1)\), \(J_z=D_z^{-1}\) on \([-d_z,d_z]\). Its derivatives of any fixed order in its argument and in \(z\) are polynomially bounded, including one-sided endpoint values. Implicit differentiation of \(D_z(J_z(w))=w\) uses only the preceding bounds and divisions by \(D_z'\ge c_0\). Also \(d_z\ge1-4s_z\mathbb E|Z|>1/2\). We need a smooth evaluation rule at trial arguments outside this moving interval. For \(w=d_z+y,\ y>0\), put
\[
 \widetilde J_z(w)=1+\psi(y/\epsilon)
                 \sum_{k=1}^{6} J_z^{(k)}(d_z)y^k/k!,
\]
and use \(J_z\) on its original interval and odd reflection to the left. Take a fixed piecewise-polynomial \(\psi\) equal to one for arguments \(\le0\) and zero for arguments \(\ge1\), with matching derivatives through order six. On \([0,1]\) one can use the normalized integral from the argument to one of \(t^6(1-t)^6\). Choose positive rational \(\epsilon\le1/4\) of inverse-polynomial size in \(L\) small enough that the added Taylor polynomial has absolute value at most one throughout \(0\le y\le\epsilon\). This gives \(|\widetilde J_z|\le2\). In local coordinates \((z,y=w-d_z)\) the endpoint jets agree through order six. Differentiating those matching coefficients in \(z\) gives continuous mixed derivatives through total order four, bounded by a polynomial in \(L\). The joins at \(y=\epsilon\) have the same regularity. This extension is used only to run the coin transformation on every possible finite sample count.

The extended function and its first two argument derivatives can be evaluated at rational \(w,z\) to \(b\) absolute bits in \(\operatorname{poly}(L+b+\text{input bit length})\) work. The series for \(D_z\) and its fixed-order derivatives can be truncated at \(C(L+1)\sqrt{b+\log(2L)+1}\), increasing \(C\) for all the required orders. The Chebyshev recurrence permits \(O(h)\) additional precision bits even if polynomial coefficients are expanded. Bisection for \(J_z\) uses \(D_z'\ge c_0\): an unresolved comparison at \(b'\) bits confines the inverse within \(O(2^{-b'})\) of the tested value. Endpoint derivatives follow from the same implicit formulas at \(u=1\) or \(u=-1\). When comparison to a join is unresolved, use the corresponding endpoint formula with the polynomial derivative guard times the comparison uncertainty. Matching derivatives and the Lipschitz bounds give the required enclosures, including at coincident arguments.

## A bias factory with a slowly varying arithmetic parameter

Define \(F(z,a)=(1+\widetilde J_z(2a-1)/4)/2\) on \(0\le a\le1\). Its values lie in \([1/4,3/4]\). We will obtain an \(F(z,a_\rho)\)-coin using independent straightened agreement coins and public arithmetic. The required \(z=B/n\) is hidden. For each \(X\), trial division through \(X\) gives \(z_X=\prod_{p\mid n,\ p\le X}(1-1/p)\), with \(0\le z_X-z\le L/X\) and both in the stated parameter interval.

Here are the details that allow this approximation even on arbitrarily fine levels of the bias factory. For a numerical degree \(m'\) and count \(k\), set \(u=k/m'\),
\[
 C_{m'}(z,k)=F(z,u)-u(1-u)\,\partial_u^2 F(z,u)/(2m').
\]
For \(0\le \ell\le2m'\) let \(J\) be the hypergeometric count in a uniform subset of size \(m'\) of \(2m'\) positions containing \(\ell\) heads. Write \(\Delta_{m'}(z,\ell)=C_{2m'}(z,\ell)-\mathbb E C_{m'}(z,J)\). Uniformly in \(z,\ell\),
\[
          |\Delta_{m'}(z,\ell)|+|\partial_z\Delta_{m'}(z,\ell)|
                         \le P(L)\,(m')^{-3/2}.
\]
For \(w=\ell/(2m')\), the count fraction has mean \(w\), variance \(w(1-w)/(2m'-1)\), and third absolute central moment \(O((m')^{-3/2})\). Pair the positions by a uniform matching and take one of each pair independently to see the last estimate from the conditional fourth central moment \(O((m')^2)\) of the count. Taylor expansion at \(w\) through the quadratic term cancels the order \(1/m'\) contribution against the displayed derivative correction. The variation of \(u(1-u)F_{uu}\) in the correction costs \(O(P(L)(m')^{-3/2})\) by its Lipschitz bound. The same argument applied to \(\partial_z F\) gives the derivative estimate. It is essential here that the hypergeometric weights are independent of \(z\). [Corrected Bernstein coefficients and hypergeometric evaluation](the-smaller-prime-size-coin-and-unshifted-critical-menon-parity.md#a-change-of-coin-bias-with-bounded-mean-cost)

Take \(\delta_i=2^{-9}(3/8)^i\), \(S_0=\sum_i\delta_i\), and degrees \(m_i=m_0 2^i\), where \(m_0\) is a sufficiently large public polynomial in \(L\). Choose it so all \(C_{m_i}\) lie in \([1/8,7/8]\) and both \(|\Delta_{m_i}|\) and \(|\partial_z\Delta_{m_i}|\) are at most \(\delta_i/2\). This is possible because \(2^{-3/2}<3/8\). With probability \(1-2S_0\), take \(m_0\) agreement coins of bias \(a_\rho\), count the heads \(k\), and use probability \((C_{m_0}(z,k)-S_0)/(1-2S_0)\). On branch \(i\) of probability \(2\delta_i\), take \(2m_i\) such coins, count the heads \(\ell\), and use probability
\[
                   \frac12+\frac{\Delta_{m_i}(z,\ell)}{2\delta_i}.
\]
These probabilities are in \([0,1]\). Given the total heads among \(2m_i\) flips, the first \(m_i\) have exactly the specified hypergeometric law. Averaging the branch probabilities telescopes to \(F(z,a_\rho)\), since the binomial count fraction converges in mean square to \(a_\rho\) and the coefficient correction vanishes uniformly.

Each displayed final probability has \(z\)-derivative bounded by \(\operatorname{poly}(L)\) independent of \(i\), by the estimate for \(\partial_z\Delta\) before division by \(\delta_i\). Hold a fresh uniform comparison threshold fixed and use \(X=1,2,4,\ldots\) capped at the first power of two at least \(n\). At \(z_X\) approximate the probability to \(1/X\), with a further \(\operatorname{poly}(L)/X\) enclosure for the missing primes. Advance only if the comparison is unresolved. Conditional on branch, count and earlier data, the probability of advancing past \(X\) is at most \(\min(1,\operatorname{poly}(L)/X)\) because this threshold is fresh. It pays \(O(X\operatorname{poly}(L))\) trial-division work at each doubling. At complete factorization any extra comparison precision has an unconditional geometric tail under that same threshold.

On branch \(i\) each evaluation to \(b\) bits costs \(O((1+m_i)\operatorname{poly}(L+i+b))\) bit operations. For the hypergeometric sum start at a mode with unnormalized weight one and use consecutive rational weight ratios outward. Each multiplier is at most one, the normalization is at least one, and rounding at precision \(b'\) costs \(O(m_i^2\,2^{-b'})\) in total weight error. The binomial ratios have \(O(\log(2m_i))\)-bit inputs. Use \(O(\log(2m_i)+\log(1/\delta_i))\) guard bits for weights, coefficient evaluations and the division. There are \(O(L)\) ordinary cutoffs. The finite mean cost on the random level follows from \(\sum_i\delta_i m_i\operatorname{poly}(i)<\infty\) for fixed \(m_0\), with its \(m_0=\operatorname{poly}(L)\) factor included. This pays the input agreement calls as well. The baseline branch uses only \(m_0\) coins and one coefficient at each cutoff.

## Restoring the phase orientation

For \(\rho=0\) the transformed signed output has expectation \(\cos(2\pi\beta)/4\). For \(\rho=1/4\) it has expectation \(\sin(2\pi\beta)/4\). These statements use the inverse on the actual range, including at its two endpoints. Choose one axis fairly and return its signed real or imaginary unit. The resulting complex variable \(V\) has mean \(e(\beta)/8\). For either desired component of \(e(B/m)\), compare a fresh threshold with \((1+\Re[e(-\xi B)V])/2\) or its imaginary-component counterpart \((1+\Im[e(-\xi B)V])/2\). The multiplier has modulus one and \(z\)-derivative at most \(2\pi n|\xi|=\operatorname{poly}(L)\). The same partial-totient comparison pays the cost uniformly in the realized \(V\). The output is a first-harmonic coin with attenuation \(1/8\).

Fresh copies give the two independent input streams of the [single-level full-residue sampler](sampling-a-mixed-clock-from-two-first-harmonic-coins.md#a-bounded-observation-at-any-harmonic). This proves the asserted fixed-rotation equivalence. It supplies one fresh full timestamp residue per invocation and does not condition a redraw on an agreement already observed.

## Two literal marks with the common rotation fixed at zero

The equivalence also holds when every call uses \(H=0\). At the same one level a query of type \(\rho\in\{0,1/4\}\) then returns just the sign
\[
        M_\rho(W)=f(W/d-\rho)f(s_0W/q),\qquad q=q_j,\quad s_0=(q-1)/d .
\]
The waiting path is fresh on each call. Both relative rotations and the common rotation can thus be fixed before the experiment. We establish the orientation and the inverse slope for this observation.

Write \(\widehat M_\rho(h)=A^{-1}\sum_{w=0}^{A-1}M_\rho(w)e(-hw/A)\). Under uniform \(w\bmod A\), the two variables \(w\bmod d\) and \(s_0w\bmod q\) are independent uniforms by the Chinese remainder theorem, since \(\gcd(d,q)=\gcd(s_0,q)=1\). The identity \(w/A=w/d-s_0w/q\) factors this coefficient as \(e(-h\rho)\widehat f_d(h)\widehat f_q(-h)\), where \(\widehat f_a(h)=a^{-1}\sum_{v=0}^{a-1} f(v/a)e(-hv/a)\). The shift is an integral number of \(d\)-sites. The first coefficient vanishes at every even \(h\), including zero and the Nyquist frequency \(A/2\). At odd \(h\) the two unshifted factors are
\[
           \widehat f_d(h)=\frac4{d(1-e(-h/d))},\qquad
           \widehat f_q(-h)=\frac2{q(1-e(h/(2q)))}.
\]
For the odd clock the positive half comprises \((q+1)/2\) sites. If \(q\nmid h\), the positive half-sum in the sign transform has numerator \(1+e(h/(2q))\) by oddness of \(h\), giving the displayed cancellation. If \(q\mid h\), the coefficient equals the mean \(1/q\), which the same formula gives since \(h/q\) is odd. It follows that
\[
       \widehat M_\rho(h)=c_h e(h(\delta-\rho)),\qquad
       \delta=\frac1{2d}-\frac1{4q},\qquad
       c_h=\frac2{dq\,\sin(\pi h/d)\sin(\pi h/(2q))}
           \quad(h\ {\rm odd}).
\]
Here \(c_{-h}=c_h\) and \(|c_h|\le1\) by the original finite transform. Including the public displacement \(\delta\) accounts for the half-site conventions of both grids.

Replace \(D_z\) in the preceding proof by the finite polynomial
\[
       D_z^*(u)=2\sum_{\substack{1\le h<A/2\\h\ {\rm odd}}}
                      c_h\exp(-2\pi^2s_z^2h^2)T_h(u).
\]
By finite inversion and the centered characteristic expansion, the signed physical mean \(\mathbb E M_\rho(W)\) differs from \(D_z^*(\cos(2\pi(\beta+\delta-\rho)))\) at the true \(z\) by \(O(L/\sqrt K+Ae^{-cK})\). Indeed the proof of the [native coefficient estimate](sampling-a-critical-clock-from-one-blurred-totient-phase.md#correction-to-the-physical-waiting-time) bounds the **sum of absolute differences** between the native and Gaussian coefficients in the signed fundamental range by this amount. Each is multiplied here by a coefficient of absolute value at most one. Positive and negative odd frequencies pair after incorporating \(\delta-\rho\) in the angle.

For \(1\le h\le d/2\) odd, the ratio \(c_h/(4/(\pi^2h^2))\) is the product of the two inverse sinc factors at \(\pi h/d,\pi h/(2q)\). Since \(q\ge d\) for large inputs, it is \(1+O(h^2/d^2)\) on this range. Thus \(|c_h-4/(\pi^2h^2)|=O(d^{-2})\). At higher modes use \(|c_h|\le1\), and bound the infinite comparison tail by the same Gaussian decay. Using \(\|T_h'\|_\infty\le h^2\) gives
\[
 \begin{aligned}
   \|D_z^*-D_z\|_\infty &\le C/(d^2s_z)
                +\operatorname{poly}(L)e^{-c s_z^2d^2}=O(L^{-3}),\\
   \|(D_z^*)'-D_z'\|_\infty &\le C/(d^2s_z^3)
                +\operatorname{poly}(L)e^{-c s_z^2d^2}=O(L^{-1}).
 \end{aligned}
\]
These bounds are uniform on the whole interpolation interval because \(d\ge L^2\) and \(s_z\ge c'/(L+1)\). In particular \((D_z^*)'\ge c_0/2\) at both endpoints and in between for large \(n\). The proxy head probabilities and their complements remain \(\Omega(1/(L+1))\) by the first bound. One has \(D_z^*(1)>1/2\), and \(D_z^*\) is odd. The needed mixed derivative bounds of all fixed orders follow directly from \(|c_h|\le1\) and the Gaussian sums.

These facts allow the same physical-to-proxy gate, moving-endpoint extension and corrected Bernstein sampling with \(D_z^*\) in place of \(D_z\). For the physical probability on the factored gate use its exact finite transform \(\widehat M_\rho(h)\). For the inverse and its derivatives use the finite Chebyshev series truncated by the previous Gaussian tail bounds. At odd frequencies the sine denominators, when evaluated separately, are bounded below in absolute value by a constant times \(1/d\) and \(1/q\), respectively. Their precision charge is \(O(\log A)=O(L)\). All evaluation and stopped-level costs remain polynomial in \(L\) in expectation. The two transformed signs yield the cosine and positive sine of \(2\pi(\beta+\delta)\), with the same \(1/4\) attenuation. Remove the known \(\delta\) together with the slow term \(\xi B\) in the final rotation. The resulting two first-harmonic coins again supply the full original residue. Conversely evaluating either \(M_\rho\) on a fresh full residue produces its literal physical sign.

There is a conditional use for a single bit already reported at a specified \(\rho\). Given its sign, draw independent full residues and evaluate the same mark until it matches. For the randomized common-rotation version draw a new independent common rotation for each proposal when conditioning just on the sign. The estimates above for the two physical outcome probabilities give \(O(L+1)\) expected proposals in either experiment. This returns a draw of the full residue conditional on that one reported sign.
