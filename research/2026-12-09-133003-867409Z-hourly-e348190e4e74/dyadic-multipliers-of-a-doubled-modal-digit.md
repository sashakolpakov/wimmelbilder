# Dyadic multipliers of a doubled modal digit

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\) and \(m=n^3L\). At a written unit \(0\le u<n\), take the conic Fourier high pair at the axial low \((u,0)\) and condition \(m\) independent copies there to coincide. Its common pair is \((J,T)\bmod n\), where \(T\) is uniform independently of \(J\). With \(e_N(x)=\exp(2\pi i x/N)\), the lift \(U=u+nJ\) has weights proportional to \(\left|\sum_{z^2=1\bmod n^2}e_{n^2}(zU)\right|^{2m}\). The low is fixed before this conditional draw. [Axial conic law and the doubled-coordinate sampler](coarse-joint-projections-at-concentrated-equality-powers.md)

**A polynomial number of written-address queries splits every odd input with at least two distinct prime divisors.** A query uses a public dyadic multiplier \(a\le\sqrt n\) and returns \(A=T+2aJ\bmod n\) together with \(1_I(T)\) for \(I=\{0,\ldots,\lfloor n/2\rfloor-1\}\). Alternatively, a query at a further public offset \(s\) returns just the bit saying whether \(T\) and \(T+2aJ+s\) have the same membership in \(I\). Each call uses an independent conditional draw. The receiver has expected polynomial additional bit cost on the original modulus and needs no bound on its number of prime factors. It tolerates a fixed positive fraction of exceptional unit addresses per multiplier. This is a reduction to the stated joint measurement.

## A bounded character measurement

Put \(\sigma=2\mathbf1_I-1\) and \(c=n^{-1}\sum_t\sigma(t)e_n(-t)\). Geometric summation gives \(|c|=2\sin(\pi\lfloor n/2\rfloor/n)/(n\sin(\pi/n))\ge1/\pi\). With the full \(A\), the score \(e_n(A)\sigma(T)/\bar c\) has conditional mean \(e_n(2aJ)\) given \(J\). With the comparison bit, choose \(s\) uniformly and independently modulo \(n\), and encode agreement by \(Y=1\), disagreement by \(Y=-1\). Then
\[
                 \mathbb E_{s,T}[Y e_n(-s)\mid J]=|c|^2e_n(2aJ).
\]
Indeed \(Y=\sigma(T)\sigma(T+2aJ+s)\), so changing variables to \(T+2aJ+s\) separates the two Fourier factors. All these scores have absolute value at most \(\pi^2\) after normalization. The shift acts before the second membership test. The two tested positions have uniform marginals for each supplied low and offset.

## One active prime-power frequency

Write \(D=p^e\parallel n\) for a whole prime power and \(P_D=n/D\). Let \(r_D(u)\) be the least signed representative of \(2P_D^{-2}u\bmod D\). The unique modal lift \(U_*=u+nJ_*\) satisfies \(2U_*\equiv\sum_D P_D^2r_D(u)\bmod n^2\). The probability that \(J\ne J_*\) is at most \((n-1)e^{-\pi^2L}\), uniformly at every unit low. Multiplying the score by the public phase \(e_{n^2}(2au)\) therefore estimates the function
\[
   f_a(u)=e_{n^2}(2au)e_n(2aJ_*)=\prod_{D\parallel n} e_{D^2}(a r_D(u)).
                                                                         \tag{1}
\]
The congruence proves (1) directly with no choice of a signed lift. The right side defines it at all residues. [Mode congruences and the concentration bound](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

Take the normalized Fourier transform on \(\mathbb Z/n\). The change from \(u\bmod D\) to \(r_D(u)\) and CRT give local coefficients
\[
   C_D(t)=D^{-1}\sum_{j=-(D-1)/2}^{(D-1)/2}e_D((\alpha_D-t)j),\qquad
   \alpha_D=a/D,\qquad t=kP_D2^{-1}\bmod D
\]
at a global address \(k\). Thus \(\widehat f_a(k)=\prod_D C_D(t)\). For \(0<\alpha_D\le1/4\), the geometric sum and \(|\sin z|\le|z|\) give
\[
     C_D(0)\ge\frac{\sin(\pi\alpha_D)}{\pi\alpha_D}
                 \ge 1-\frac{\pi^2}{6}\alpha_D^2,\qquad
     |C_D(1)|\ge\frac{\sin(\pi\alpha_D)}{\pi(1-\alpha_D)}
                 \ge\frac{2\alpha_D}{\pi}.                               \tag{2}
\]
Strip primes through \(200L\), exit on a split, and handle primes and perfect powers directly. For the remaining composite put \(H=(\sum_D D^{-2})^{-1/2}\) in the proof. The least \(D\) exceeds \(200L\), so \(H\ge \min D/\sqrt L>8\). Also \(H\le\min D\le\sqrt n\). The public menu contains a dyadic \(a\in[H/8,H/4]\), without computing \(H\). At this multiplier \(1/64\le\sum_D\alpha_D^2\le1/16\). In particular the product of the DC coefficients is at least \(1-\pi^2/96>.89\).

For each component choose the one frequency \(k_D\) with local \(t=1\) there and \(t=0\) everywhere else. This gives \(\gcd(k_D,n)=n/D\), a proper divisor. By (2) its coefficient has magnitude at least \(.89(2/\pi)\alpha_D\). Hence
\[
       \left(\sum_D|\widehat f_a(k_D)|^2\right)^{1/2}
                           \ge .89(2/\pi)/8>1/16.                         \tag{3}
\]
Even one component much smaller than all the others is covered by this sum.

## Accuracy, search and supplier cost

Let \(g_a\) be the mean of the phase-corrected score. If \(\|g_a-f_a\|_2\le1/32\) in the normalized physical norm, (3) and Parseval give \(|\widehat g_a(k_D)|\ge1/(32\sqrt L)\) for some \(D\). Either the real or imaginary score has Fourier magnitude at least \(1/(64\sqrt L)\) there. The written-address interval-energy search finds all frequencies above this threshold with fixed high probability and polynomially many calls. It evaluates pairs of correlated addresses, each individually uniform, with independent responses and fresh offsets on the one-bit channel. Try all \(O(L)\) dyadic multipliers, run the capped searches for both real and imaginary parts, and test gcds of listed frequencies. Only the good multiplier needs to succeed. Independent restarts give the stated expected cost. [Bounded-score interval search at correlated uniform addresses](mixed-fourier-frequencies-from-uniform-address-scores.md)

At a nonunit written address, check its gcd with \(n\) first. A proper divisor finishes the run, and \(f_a(0)=1\). For analysis one can continue after an early split using the true value at nonunits. On good units the exact normalized score mean differs from (1) by at most \(2(n-1)e^{-\pi^2L}\). Arbitrary fresh bounded channel answers with fixed means on a fraction \(2^{-20}\) of units at each multiplier add at most \((1+\pi^2)2^{-10}\) in normalized \(L^2\). Together these are below \(1/32\) for sufficiently large \(n\), with bounded exceptions handled directly. An average supplier cost bound must cover exceptional addresses as well. Recursing on verified divisors gives full factorization if the channel is available on residual moduli. A uniform supplier at \(\exp(O((\log n)^{1/4}(\log\log(3n))^{3/4}))\) cost would preserve that scale.

The existing exact modal-bin algorithm gives one concrete supplier with a numerical multiplier charge. For \(A=T+2aJ\) use the same independent uniform \(A\), multiply the known prime-prefix center and uncertainty radius for \(2J_*\) by \(a\), and decide the bin of \(A-2aJ_*\). For \(B\) bins the ambiguity probability at prime cutoff \(T_0\) is at most \(\min(1,BaL/T_0+2B/n)\). The original dyadic prime searches and rare nonmodal correction now cost \((1+\min(\sqrt{Ba},n^{1/4}))\operatorname{poly}(L)\) in expectation. With \(B=2\) the same draw evaluates the comparison at any public offset. This cost is polynomial in the numerical square root of the multiplier. The reduction requires a uniform efficiency guarantee over the entire dyadic menu to inherit its input-bit complexity.
