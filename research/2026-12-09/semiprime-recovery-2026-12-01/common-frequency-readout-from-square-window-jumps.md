# Reading the same frequency with real square-window masks

For the positive square-window chart, two intensities per bit suffice to recover an unknown odd address up to sign. The tolerances are constant, the window width is fixed, and the masks are real. This is a conditional readout theorem. Each measurement must evaluate its specified combined mask at the **same hidden frequency**. The success rate for supplying a factor frequency remains open. [Definition of the square-window projection](dyadic-projections-of-weighted-square-windows.md)

## Producing a bright jump at the original width

For odd \(N\), put \(B=\lfloor\sqrt N/2\rfloor\), let \(D\) be the largest power of four with \(DB\le N\), and set \(S=4\lceil\sqrt N\rceil\). We give the proof for sufficiently large \(N\). Define \(V=1+2(U_1+U_2)\) for independent uniforms on \(\{0,\dots,S-1\}\). Let \(\mu\) be the law of \(D^{-1}V^2\bmod N\); its largest numerator is \(H=4S-3\). Write \(F(x)=N\mu([x,x+B))\) for cyclic integer windows and \(e_D(z)=\exp(2\pi i z/D)\). With \(I=N^{-1}\bmod D\), the terminal projection is
\[
 \Phi_m(t)=D^{-1}\sum_{j=0}^{D-1}e_D(mj)
 F\big(\lceil(t+jN)/D\rceil\bmod N\big).
\]
Between ticks \(t\) and \(t+1\) exactly one ceiling changes. Its index is \(j_0=-It\bmod D\) and its initial position is \(x=(t+j_0N)/D\bmod N\), taking \(0\le j_0<D\). Thus the actual signed difference of the two real vectors has a single nonzero coordinate when the endpoint masses differ. Its Fourier amplitude, including at wraparound, satisfies
\[
 J_m(t)=\Phi_m(t)-\Phi_m(t+1)=K e_D(-mIt),
 \qquad K=\frac ND\,[\mu(x)-\mu(x+B)] . \tag{1}
\]

Choose \(v\) uniformly among the odd integers in \([S+1,S+D]\) and put \(t=v^2\). For \(\sqrt N\ge6\), \(\sqrt N/2<D\le3\sqrt N\) and \(4\sqrt N\le S\le5\sqrt N\). In particular \(S/2\le(v-1)/2<S\). Exactly \(1+(v-1)/2\) of the \(S^2\) ordered pairs give \(v\). Its left endpoint contribution to \(K\) is at least \(N/(2DS)\ge1/30\). Additional left roots have positive weights.

Reject this choice of \(v\) if the right endpoint has any mass. Such a hit means that \((v')^2+jN=v^2+DB\) for some odd \(1\le v'\le H\) and integer \(j\). Testing \(-400\le j\le65\) suffices because \(v\le8\sqrt N\), \(H<20\sqrt N\), and \(DB\le N\). Each test is an exact integer square root. For each fixed \(j\) the nonzero integer \(DB-jN\) has magnitude \(O(N)\); it cannot vanish since \(\gcd(D,N)=1\) and \(0<B<N\). The identity
\[
 (v'-v)(v'+v)=DB-jN
\]
therefore gives at most \(2\tau(|DB-jN|)\) ordered positive pairs. For any fixed \(\epsilon>0\), \(\tau(n)\ll_\epsilon n^\epsilon\): large primes satisfy \(a+1\le p^{a\epsilon}\), and the finitely many remaining primes contribute a bounded factor each. There are \(D/2\) possible choices of \(v\). The rejected fraction is \(N^{-1/2+o(1)}\) as an upper bound. Repeating until the right endpoint is empty costs expected polynomial bit work, without factoring any of these differences. Compute the exact positive left mass by the same bounded lift and square tests, replacing \(v^2+DB\) by \(v^2\), and adding the known triangle weights. This supplies the normalization \(K\ge1/30\).

## Two powers give the relative phase

Translate a jump by \(uN\) ticks. This cyclically shifts the real vector of length \(D\) and gives \(J_m(t+uN)=e_D(-mu)J_m(t)\). Use the real sum of the original and translated jump as one mask. Its normalized joint intensity at a common address is
\[
 P_u=\frac{|J_m(t)+J_m(t+uN)|^2}{K^2}
       =2+2\cos(2\pi m u/D). \tag{2}
\]
The real sum is formed before power is taken. Its four signed window terms have an explicit description. Equivalently it is a sum of two explicitly located impulses using (1). Knowing only the separate powers of the two jumps omits the cross term.

For odd \(m\), \(\varepsilon=\sin(\pi m/2)\) is a fixed sign throughout the sequence. With \(\theta=2\pi m u/D\), translating the second jump by a further quarter-period gives
\[
 P_{u+D/4}=2-2\varepsilon\sin\theta,\qquad
 (P_u-2)/2+i(2-P_{u+D/4})/2=e_D(\varepsilon m u).
\]
A normalized absolute error of \(0.1\) in each power gives complex error below \(0.071\). Since \(K\ge1/30\), absolute error \(1/9000\) in the unnormalized joint powers suffices uniformly. There is no external phase reference between measurements.

Write \(D=2^s\). For \(i=1,\ldots,s\), choose \(u=2^{s-i}\). Given the already decoded residue of \(\varepsilon m\bmod 2^{i-1}\), rotate away its contribution to \(e_{2^i}(\varepsilon m)\). The two possibilities for the next bit are \(+1\) and \(-1\); taking the sign of the real part resolves it. Computing rotations to an additional absolute error of \(0.01\) suffices. This gives \(\varepsilon m\bmod D\) in at most \(2s\) intensity readings. Real masks have conjugate Fourier coefficients at opposite frequencies, so their individual powers agree on the two orientations. The setup, real masks and decoder cost polynomial bit work. If the measured powers have randomized errors, their joint reliability must cover all the probes at the common address.

## Distinguishing an address and obtaining it

If \(N=pq\), \(p<q<2p\), and the shared address is \(\pm p\) or \(\pm q\bmod D\), recovery up to sign leaves a constant number of positive integers in the balanced factor interval. Testing them by gcd verifies an answer. More generally a latent address might have a different distribution; the decoder by itself gives no probability that it belongs to these classes.

For the isolated impulse, all odd frequencies have equal power. Even if a frequency is sampled proportionally to a single two-impulse power \(P_u\) on the odd group, every nondegenerate choice \(u\ne0,D/2\bmod D\) has average power two and maximum four. The average follows by summing the character over all odd residues. Hence the law assigns at most \(16/D\) to the union of the four named classes. The shift zero gives the uniform distribution and the half-period shift is identically dark there. For comparison, exact energy sampling of the original centered weighted chart has mass at most \(N^{-1/2+o(1)}\) on those four entire terminal classes. These statements concern the specified laws and target classes. [Original chart power-share bound](dyadic-projections-of-weighted-square-windows.md#what-the-power-share-measures)

Thus individual real-mask readings can distinguish a retained address at fixed precision. A classical source supplying a sufficiently likely useful address through those coherent probes would be a further acquisition theorem. The formulas for computing every requested intensity at a caller-chosen address are already explicit in (2).

## Finite check

On the fixed-width synthetic rings \(3^7,5^5,3^8,3^9,5^7\), 704 integer cyclic autocorrelation checks of the real difference vectors passed. Across 71,680 odd-address powers the largest numerical discrepancy from (2) was below \(3.2\times10^{-15}\). All 352 odd addresses across the five rings decoded up to sign. Across 2,624 bit decisions, all 10,496 corner perturbations with normalized errors \(\pm0.1\) gave the correct bit; the smallest rotated real decision margin was greater than \(0.929\). The addresses were supplied for this finite test.
