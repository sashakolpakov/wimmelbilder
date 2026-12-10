# Hidden first-residue windows at a fixed output modulus

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), and \(\rho=1-1/B\). Fix a written \(m\ge3\) coprime to \(n\). A positive geometric wait \(G\) of mean \(B\) gives \(X=G-B,\ U=[X]_n,\ Y=[X-B]_m\), where brackets denote least nonnegative residue. Prescribe a nonempty window \(I\) of \(w\le n\) consecutive first residues. The sole observation is **the raw value \(Y\) conditional on \(U\in I\)**. The value of \(U\) inside that window stays hidden.

* If \(m\mid w\), every such window, including a cyclic window, has an exact sampler in expected bit work polynomial in \(m,L\), uniform in the binary width \(w\). Each new call may prescribe its window using preceding records and receives a fresh conditional observation.
* If \(m\nmid w\), fresh conditional records at caller-selected nonwrapping windows of this one width recover the full factorization of \(n\). The receiver uses \(O(m^4w^2 L\log(2L))\) records in expectation with polynomial bit overhead in \(m,w,L\). Conversely, supplied factors give an exact conditional sampler for every width.

For a fixed output label \(f(Y)\), the corresponding criterion is \(f(x+w)=f(x)\) on the output grid. An invariant label has the exact supplier, and any noninvariant label gives the factoring receiver. At growing numerical widths the receiver retains the stated quadratic dependence on \(w\). The parity versions and the experiment which also discloses \(U\) have separate proofs. [Even widths at modulus two](sampling-raw-parity-on-even-first-residue-windows.md) · [Odd widths at modulus two](factoring-from-parity-conditioned-on-a-first-residue.md#conditioning-on-three-consecutive-residues) · [Windows disclosing their first residue](returned-first-residues-in-broad-parity-windows.md)

## Conditional weights and their uniform bounds

Put \(\tau=n-B,\ z(u)=[u+B-1]_n,\ q_u={\bf1}_{\{u>\tau\}}\). Given \(U=u\) we have \(G=1+z(u)+nT\), where \(T\) is independent of \(U\) with \(\Pr(T=j)=(1-\rho^n)(\rho^n)^j\). The mass of \(u\) is proportional to \(\rho^{z(u)}\). In particular
\[
       Y=[1+z(u)-2B+nT]_m=[u-B-nq_u+nT]_m.                         \tag{1}
\]
Along the cyclic first grid the exponent \(z\) increments by one with its unique drop from \(n-1\) to zero at the transition \(\tau\to\tau+1\). Call a window crossing when this transition occurs between successive sites inside it. [Fixed-residue conditional law](full-first-residue-and-a-conditional-second-interval.md#conditional-distribution-of-the-survivor)

Write \(p_y=\Pr(Y=y\mid U\in I)\). With \(T\) fixed, each consecutive exponent run selects one residue class for each \(y\). The count of a particular color in any prefix differs from its length divided by \(m\) by at most one. By summation by parts, the corresponding weighted discrepancy using the decreasing weights \(\rho^z\) has magnitude at most the first weight, hence at most one. There are at most two runs in a window. The denominator \(\sum_{u\in I}\rho^{z(u)}\) is at least \(w\rho^{n-1}\). Averaging over \(T\) gives for every width
\[
                  |m p_y-1|\le 2m\rho^{-n}/w .                      \tag{2}
\]
If \(m\mid w\) and the window is noncrossing, write its exponent run as \(z_0,\ldots,z_0+w-1\). The weights of the \(m\) colors relative to its start are then proportional to \(1,\rho,\ldots,\rho^{m-1}\). Translation by the start and by the term involving \(T\) in (1) preserves their bounds about uniform. With \(\beta=n/(L+1)\le B\), if \(m\le\beta/8\) their largest-to-smallest ratio is at most \(\exp(2m/B)\), so
\[
                    |m p_y-1|\le 4m/\beta .                         \tag{3}
\]

## Exact sampling at a divisible width

Use the effective bound \(\rho^{-n}\le P_L=(4L)^{300}\). For example, separate prime divisors of \(n\) through \(L\), compare their Euler factors to those at \(1+1/\log L\), and use \(\sum_{p\le L}(\log p)/(p-1)\le4\log L\) from \(\log(L!)\). This gives \(n/B\le e^5(1+\log L)\); then \(-\log\rho\le2/B\) gives the displayed bound. If \(m>\beta/8\), direct trial factorization already costs polynomial work in \(m,L\). Otherwise set \(g=2mP_L/w,\ d=4m/\beta\). [Effective totient bound and the two guarded strips](sampling-raw-parity-on-even-first-residue-windows.md#two-bounds-on-the-conditional-bias)

Propose \(y\) uniformly modulo \(m\) and draw an independent uniform real \(R\in[0,m)\) by lazy binary bits. Accept exactly when \(R<m p_y\). Outside \(|R-1|\le g\), comparison with one decides by (2). If unresolved and \(|R-1|\le d\), find the factors by trial division and compare with the actual probability. On the rest of the unresolved strip, either factor or certify that the window is noncrossing. A certificate allows comparison with one by (3). If factors are obtained, complete the same comparison with the held \(y,R\).

For this certificate the candidate thresholds are the first \(w-1\) sites in cyclic window order. Formally let \(H\) be the product of all even integers \(n-u\in[2,n-1]\) from those sites, with empty product one. Crossing implies \(B\mid H\). Use the verified witness-or-split procedure on the input and its unresolved divisors: a unit with \(x^H\ne1\) at any divisor certifies \(B\nmid H\). When the group exponent fails to divide \(H\), at least half the units witness this. When it divides \(H\), independent local two-parts of element orders at two distinct odd prime bases differ with probability at least \(1/2\), giving a split by the squaring ladder. Primes and prime powers are handled directly. Successive powering by the candidates' odd parts and a counter for their total power of two stream the ladder in \(O(w\operatorname{poly}(L))\) expected bit operations through the factor tree. The certificate need not determine which side contains a noncrossing window. [Streamed witness-or-split procedure](sampling-raw-parity-on-even-first-residue-windows.md#certifying-a-noncrossing-window)

With factors, split \(z(I)\) into at most two exponent runs. For each residue \(j\bmod m\), sum the weights with \(z\equiv j\) in each run by a geometric progression of ratio \(\rho^m\). Multiply that sum by the probability that \(T\bmod m\) equals \([n^{-1}(y-1-j+2B)]_m\); the latter weights are \((1-\rho^n)(\rho^n)^k/(1-\rho^{nm})\) at \(0\le k<m\). Summing over \(j\) and dividing by the total run weight gives \(p_y\). This uses \(O(m)\) binary-power computations. Nonzero geometric denominators are at least \(1/B\), and the run normalization is at least \(w/P_L\). Thus absolute precision \(2^{-v}\) costs \(\operatorname{poly}(v,m,L)\) bit work. The held threshold, even conditional on the rational guard strips and independent verification tapes, has a geometric precision tail after a polynomial bit guard. These formulas give the known-factor converse by sampling among the \(m\) outcomes.

The unconditional probability per trial of requiring the candidate search is at most \(\min(1,2g/m)\); its cost contributes \(O(P_L\operatorname{poly}(L))\). The direct trial division contributes at most \((2d/m)O(\sqrt n\operatorname{poly}(L))\). Each fresh proposal has mean acceptance \(1/m\); on acceptance its label has exactly the conditional law. This proves the polynomial invoice. For any width, (2) alone also gives a sampler by using complete factorization on the outer strip; for sufficiently large \(w\) this can already be inexpensive.

## A calibrated first harmonic when the width leaves a remainder

Now suppose \(m\nmid w\); use only ordinary windows \([t,t+w-1]\subset[0,n-1]\). Write \(\zeta=\exp(2\pi i/m)\). If the whole window lies on one side of the threshold, \(q_u=q\) is constant and \(u-t\) has weights proportional to \(\rho^j,\ 0\le j<w\). By (1),
\[
 \mathbb E[\zeta^{\,Y-t}\mid U\in I]
    =\zeta^{-nq}V,\qquad
 V=\zeta^{-B}\frac{1-\rho^n}{1-\rho^n\zeta^n}
            \frac{1-\rho}{1-\rho^w}
            \frac{1-\rho^w\zeta^w}{1-\rho\zeta}.                     \tag{4}
\]
The first fraction in \(V\) has magnitude at least \((1-e^{-1})/(1+e^{-1})>2/5\), since \(\rho^n\le e^{-1}\). The middle fraction is at least \(1/w\). For \(|z|=1,\ 0\le r\le1\), the triangle inequality gives \(|1-rz|\ge|1-z|/2\). Since \(m\nmid w\), \(|1-\zeta^w|\ge2\sin(\pi/m)\ge4/m\), while \(|1-\rho\zeta|\le2\). Thus \(|V|\ge2/(5mw)\). Coprimality gives the same lower bound \(4/m\) for \(|1-\zeta^{-n}|\), so the distance between \(V\) and \(\zeta^{-n}V\) is at least \(8/(5m^2w)\), including composite \(m\). The unknown phase \(\zeta^{-B}\) is common to both sides.

First apply the witness-or-split search to all candidate totients in \([n-w+1,n]\cap[2,n-1]\). If the totient is in this list, it returns the factorization. A certificate permits assuming \(\tau\ge w\), so the calibration window starting at zero lies entirely on the left. Estimate its mean \(V\) to error \(1/(10m^2w)\) and use its known rotation for the right-side prediction. Estimate every subsequent window mean to the same precision and classify it by its nearer predicted mean. Each coordinate is bounded by one; \(O(m^4w^2\log(2L))\) fresh records give the stated complex accuracy with failure probability at most \(1/(100(L+1))\) by Hoeffding's inequality, leaving a constant factor for numerical rounding. A crossing window may receive either classification.

Maintain a bracket \([l,h]\) for \(\tau\), initially \([0,n-1]\). While its inclusive length exceeds \(4w\), place a width-\(w\) window \([t,t+w-1]\) centrally in it. For a left classification keep \([t,h]\); for a right classification keep \([l,t+w-2]\). A crossing means \(t\le\tau\le t+w-2\), so either answer is valid. A wholly left or right window is classified correctly whenever the estimates attain their precision. Each step shrinks the bracket by a fixed fraction. Conditional concentration at every reached window and a union bound over the \(O(L)\) steps give constant probability of a final bracket of \(O(w)\) sites containing \(\tau\), with no location assumption at the other endpoint.

Use the corresponding positive even candidate totients \(n-u\) in the final bracket. If verification gives factors, check their primality and product and return them; on a nonmembership certificate, restart the batch. The expected bit-work bound and the record budget per batch also apply on incorrect classifications. This gives verified complete factorization with the stated expected record count. The hidden-window conditional law and this calibration extend the raw parity results to a general coprime output modulus.

## A fixed output label without output rotations

More generally, let the sole response be a fixed written label \(f(Y)\), for any finite table \(f\) on \(\mathbb Z/m\). The criterion becomes
\[
                              f(x+w)=f(x)\quad\text{for all }x\bmod m.
\]
If this holds, \(f\) factors through the residue modulo \(d=\gcd(m,w)\), because the subgroup generated by \(w\) consists of the multiples of \(d\). For \(d=1\) the output is constant. Otherwise \(d\mid w\) and the divisible-width sampler above gives \(Y\bmod d\), including the parity case \(d=2\). Evaluating the induced table gives the exact label for every window.

If the criterion fails, choose \(x\) witnessing failure and put \(g(y)={\bf1}_{\{f(y)=f(x)\}}\). A raw label suffices to evaluate this indicator. Write \(\widehat g(h)=m^{-1}\sum_xg(x)\zeta^{-hx}\). The difference \(g(\,\cdot+w)-g\) has at least two nonzero sites, since its entries sum to zero. Parseval implies
\[
       \max_{h\ne0}|\widehat g(h)(1-\zeta^{hw})|\ge\sqrt{2}/m .
\]
Evaluate these products to error \(1/(10m)\) and take an approximate maximizer, obtaining a nonzero \(h\) with product magnitude at least \(1/(2m)\). This takes polynomial work in \(m\) and the written table size.

For each score at anchor \(t\), choose an independent uniform \(d'\in\{0,\ldots,m-1\}\) and query the ordinary width-\(w\) window at \(t+d'\). Observe the fixed raw label and score \(g(Y)\zeta^{-h(t+d')}\). If the enlarged block of \(W=w+m-1\) sites starting at \(t\) is wholly on side \(q\), all \(m\) query starts are legal there and have the same side. Fourier expansion of \(g\) and orthogonality across the \(m\) starts give the mean \(\widehat g(h)V_h\zeta^{-hnq}\), where \(V_h\) is (4) with \(\zeta\) replaced by \(\zeta^h\). The start randomizes only the first-residue window; the label table and output interpretation are identical on every call. As above,
\[
 |\widehat g(h)V_h|
 \ \ge\ \frac{2}{5w}\,\frac{|\widehat g(h)(1-\zeta^{hw})|}{4}
 \ \ge\ \frac1{20mw}.
\]
Since \(h\ne0\bmod m\) and \(n\) is a unit, the known rotation \(\zeta^{-hn}\) separates the two predicted means by at least \(1/(5m^2w)\).

Use the same verification and search as before with enlarged block width \(W\). First test the candidate totients belonging to \(\tau<W\), using all possible thresholds if \(W\ge n\). Only after an absence certificate calibrate the left mean at zero. During bisection classify a centered enlarged block via independent scores as above. If that block crosses the jump, either side update keeps the threshold; its individual width-\(w\) windows always remain inside the domain. Mean error \(1/(100m^2w)\) at each anchor suffices, giving the same \(O(m^4w^2 L\log(2L))\) sample count, with \(O(W)\) final candidates and polynomial bit overhead in \(m,w,L\) and the written label size. Thus failure of the criterion gives a factoring reduction even when each conditional record exposes just this one fixed label.
