# A single reciprocal multiplier of the doubled modal digit

Let \(N>1\) be odd, \(L_N=\lceil\log_2(2N)\rceil\), and let \(t\ge2\) be coprime to \(N\). Throughout one search the multiplier is fixed at \(v=[t^{-1}]_N\), using least nonnegative residues. At a written unit low \(u\) take the axial conic common high pair \((J,T)\) with equality power \(m=N^3L_N\). Its tangent \(T\) is uniform independently of the stationary digit \(J\). Consider either of these measurements from the same pair.

* Return \(A=T+2vJ\bmod N\) and one half-interval bit of \(T\).
* At a public offset \(s\bmod N\), return just the bit comparing half-interval membership of \(T\) and \(T+2vJ+s\).

At \(t=3\) and \(3\nmid N\), these measurements split each composite with at least two distinct primes at \(2^{O(\omega(N))}\operatorname{poly}(L_N)\) expected cost beyond the readings. A single denominator growing as the square root of input bit length gives a polynomial reduction for every odd input after powering the modulus. A residue condition below also gives a same-modulus bound when relatively few whole prime powers have arbitrary residues modulo \(t\). These statements use one specified reciprocal multiplier per queried modulus.

## The phase and its local frequencies

Put \(I=\{0,\ldots,\lfloor N/2\rfloor-1\}\). The first measurement estimates \(e_N(2vJ)\), where \(e_d(x)=\exp(2\pi i x/d)\), by multiplying \(e_N(A)\) by \(2\mathbf1_I(T)-1\) and dividing by its known nonzero first Fourier coefficient with the appropriate conjugation. For the bit-only measurement choose \(s\) uniformly and encode agreement by \(+1\), disagreement by \(-1\). Multiply by \(e_N(-s)\) and divide by the squared magnitude of that same coefficient. Both are unbiased given \(J\), with absolute value at most \(\pi^2\). They cost one draw each. [Exact half-mask formulas and the axial model](dyadic-multipliers-of-a-doubled-modal-digit.md)

For each whole \(D=p^e\parallel N\), set \(P_D=N/D\) and let \(r_D(u)\) be the least signed residue of \(2P_D^{-2}u\bmod D\). The modal lift \(U_*=u+NJ_*\) satisfies \(2U_*\equiv\sum_D P_D^2r_D(u)\bmod N^2\). Thus phase correction by \(e_{N^2}(2vu)\) targets exactly
\[
       f_v(u)=\prod_D e_{D^2}(v r_D(u)).
\]
The discrepancy in the mean from nonmodal draws is at most \(2(N-1)e^{-\pi^2L_N}\) at every unit low. The modal expression extends arithmetically to all lows, with \(f_v(0)=1\). [Mode and concentration](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

At global frequency \(k\) the normalized Fourier coefficient is a product of local Dirichlet coefficients with local frequency \(h=kP_D2^{-1}\bmod D\). For \(l_D=\lfloor v/D\rfloor\), let \(c_D=[-D^{-1}]_t\) and put \(\alpha_D=c_D/t+1/(tD)\). Provided \(D>1\), one has
\[
      \frac vD=l_D+\alpha_D,\qquad 1\le c_D<t .
\]
Indeed \(t[v]_D=1+c_D D\) by reduction modulo \(D\) and \(t\), and the two sides lie between \(1\) and \(tD\). The integer \(l_D\) shifts the local Fourier labels. For \(h=l_D+j\), their magnitudes are
\[
          \frac{|\sin(\pi(\alpha_D-j))|}
               {D\,|\sin(\pi(\alpha_D-j)/D)|}.                              \tag{1}
\]
This follows by summing \(D^{-1}e_D((v/D-h)r)\) over all signed local residues. The two sites \(j=0,1\) are distinct at every odd prime power.

## A fixed denominator

For \(t=3\), \(D\ge5\) and \(1/3\le\alpha_D\le 2/3+1/(3D)<3/4\). Both \(j=0\) and \(j=1\) have amplitudes at least \(2\sqrt2/(3\pi)>1/4\), by bounding the numerator below by \(\sqrt2/2\) and the denominator above by \(3\pi/4\). All \(2^r\) CRT choices for \(r=\omega(N)\) have magnitude at least \(4^{-r}\). Addresses differing in just one chosen local label differ by a unit on that whole prime power and agree on all others. Their difference has a proper gcd with \(N\) when \(r\ge2\). The shift \(l_D\), though generally unknown, cancels in this gcd.

A direct coarse reading gives an alternative third-root measurement. Write \(3v=1+HN\), and \(x=(\sum_D P_D^2r_D(u)-2u)/N\). Then \(x\) is integral, \(x\equiv2J_*\bmod N\), and
\[
                    e_N(vx)=e_3(Hx)\exp(2\pi i x/(3N)).
\]
After trial division through \(200L_N\), \(|x|/N<1/16\). A circular estimate of \(2vJ_*\) to error \(N/8\) identifies \(Hx\bmod3\) by nearest-third rounding, since \(1/8+1/48<1/6\). This estimate is available from exact \(A\) and the four-bin index \(\lfloor4[T]_N/N\rfloor\), using the midpoint of that real bin. Multiplying the decoded third root by \(e_3(2H N^{-1}u)\) gives \(\prod_D e_3(HN^{-1}P_D^2r_D(u))\). Its local frequencies lie near \(D[HN^{-1}P_D^2]_3/3\), with distances \(1/3,2/3\) to the nearest two integers since all displayed residues are units modulo three. Both amplitudes are at least \(3\sqrt3/(4\pi)\). Their mixed addresses again give gcds. This is a third-root phase of the short integer \(x\), distinct from division of its real representative by three.

Use the capped interval-energy search on the real and imaginary parts of the bounded score. It requests pairs of individually uniform, correlated written addresses and uses fresh independent conditional draws. Test all pairwise gcds of differences of returned sites. Check nonunit addresses by gcd before querying, and use the true modal score for their hypothetical continuation after a split. A small-prime pretest handles three in an original input. To eliminate unknown \(r\), try successive stages \(s=1,2,\ldots\) at thresholds \(4^{-s}/8\). For \(s\ge r\) one of the real or imaginary components of each needed coefficient exceeds the threshold, apart from the negligible nonmodal loss. Their two lists together cover the needed sites with bounded positive probability. Stage cost grows by at most a fixed exponential factor per stage under the polynomial search bound. Run a sufficiently large fixed number of fresh searches per stage so the summed work after stage \(r\) is \(2^{O(r)}\operatorname{poly}(L_N)\). Verify all splits and handle primes and perfect powers directly. The nonmodal error is smaller than \(4^{-r}/8\) for large inputs since \(r\le L_N\). [Bounded-score search](mixed-fourier-frequencies-from-uniform-address-scores.md) [Unknown-rank search budget](parity-of-a-modal-lift-from-coarse-conic-projections.md)

## A single growing denominator

For general \(t\), let \(\delta_D=\|\alpha_D\|_{\mathbb R/\mathbb Z}\), and put \(E_t=\sum_D\delta_D^2\). The closer of \(j=0,1\) has amplitude at least \(\sin(\pi\delta_D)/(\pi\delta_D)\ge\exp(-C\delta_D^2)\) for an absolute \(C\). For example use \(\sin z/z\ge1-z^2/6\) and \(0\le z\le\pi/2\). The other has amplitude at least \(2\delta_D/\pi\). Since \(1\le c_D<t\) and \(D\ge3\), \(\delta_D\ge(1-1/D)/t\ge 2/(3t)\). Thus a principal global frequency and any one-component change both have magnitude at least \((4/(3\pi t))\exp(-C E_t)\). Their difference splits \(N\). Ties in the closer site allow either choice.

Consequently a threshold schedule at \(t^{-1}2^{-s}\) suffices in \(\exp(O(E_t))\operatorname{poly}(t,L_N)\) expected calls and overhead whenever the nonmodal error is smaller than a fixed fraction of the displayed amplitude. This holds on the regimes below. At the original bit length, for example take a power of two \(t\asymp\sqrt{L_N}\). If all but \(b\) of the whole prime powers are \(\pm1\bmod t\), then \(E_t\le4r/t^2+b/4\) since at these good components the fractional part lies within \((1+1/D)/t\) of an integer. Hence \(b=O(\log L_N)\) gives polynomial overhead, and \(b=O((\log N)^{1/4}(\log\log(3N))^{3/4})\) preserves the quarter-scale overhead. No class list or value of \(b\) is needed by the searches. More generally the same estimate holds with \(4r/t^2\) replaced by a constant multiple of \(\sum_D(\|D^{-1}\|_t/t)^2\) for the good components, with \(\|\cdot\|_t\) the least absolute residue.

For every original odd input \(b_0>1\), set \(L_0=\lceil\log_2(2b_0)\rceil\). Test primality and perfect powers, then trial divide \(b_0\) through \(10^5L_0^2\) and return any verified proper split. On a remaining composite take the least power of two \(t\ge8\sqrt{L_0}\) and query at the single modulus \(N=b_0^{t/2}\). Every whole prime power of \(N\) is \(1\bmod t\) by Euler's theorem. All \(\delta_D=(1-1/D)/t\), so \(E_t\le L_0/t^2\le1/64\). The principal coefficient has magnitude at least \(1-\pi^2E_t/6>.97\), using the product of the local bounds \(1-\pi^2\delta_D^2/6\). Its neighbor changing component \(D\) has magnitude at least \(.97(4/(3\pi t))>.4/t\).

At every nonunit search address modulo \(N\), enter score zero and continue. Unit addresses use the phase-corrected measurements. Zero-filling changes any Fourier coefficient from its ideal modal value by at most the nonunit density plus the unit nonmodal error, since \(|f_v|=1\). The density is at most \(\sum_{p\mid b_0}1/p\le1/(10^5L_0)<1/(100t)\), as \(t<16\sqrt{L_0}\). The nonmodal error is also below \(1/(100t)\) for sufficiently large inputs. Searches on the real and imaginary parts at threshold \(1/(16t)\) therefore cover the principal frequency and its one-component neighbors with bounded positive probability. For every candidate pair \(k,k'\), test \(g=\gcd(N,k-k')\) by computing \(d=\gcd(b_0,g)\). Accept only \(1<d<b_0\), and continue the list search in all other cases. A principal/neighbor pair gives \(g=N/D\), which omits exactly one underlying prime of \(b_0\) and thus gives a verified original split. Independent restarts, direct handling of bounded inputs and recursion with recomputed parameters give the all-input polynomial oracle reduction.

Here \(\log_2 N=(t/2)\log_2 b_0\). Thus the last construction uses \(O(L_0^{3/2})\) bits for a queried modulus. A supplier polynomial in the actual written length gives polynomial overall time. A supplier promised quarter-scale time measured specifically in \(b_0\) on this padded family would likewise preserve that guarantee. A quarter-scale bound measured instead in \(N\) gives \(\exp(O(L_0^{3/8}(\log(2L_0))^{3/4}))\) by substitution. The fixed-denominator and residue-promise constructions use the original bit length. The explicit prime-prefix sampler has a charge in the numerical magnitude of the signed multiplier, which is \((N-1)/t\) on this padded family. The small written denominator alone does not bound that charge.
