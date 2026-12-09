# One half-bin of an undoubled concentrated normal

Let \(n=pq\) be a product of two distinct odd primes, \(L=\lceil\log_2(2n)\rceil\), and \(m=n^3L\), written in binary. Put \(e_N(v)=\exp(2\pi i v/N)\). At a supplied unit \(u\bmod n\), define a residue \(j\bmod n\) by the normalized weights
\[
 \Pr_u(j)\ \propto
 \left|\sum_{z^2=1\bmod n^2}e_{n^2}((u+nj)z)\right|^{2m}.
 \tag{1}
\]
Draw an independent uniform \(t\bmod n\). Let \(I=\{0,\ldots,(n-1)/2\}\), a fixed ordinary half-bin. The proposed source returns just
\[
                 A=i+t\bmod n,\qquad B=1_I(t),\qquad i=j.
 \tag{2}
\]
The caller prescribes only \(u\); neither a variable bin nor a variable stride is requested. Each marginal in (2) is already elementary: \(A\) is uniform and \(\Pr(B=1)=|I|/n\). Their joint law is the additional operation.

**A supplier for (2) gives a verified factor of every promised distinct semiprime in expected polynomial overhead.** Fresh independent replies may have total-variation error whose mean over uniform unit addresses is at most \(10^{-3}\). Its expected work need only be bounded on average over those same addresses. A bound \(T(n)\) gives total expected work \(\operatorname{poly}(L)(1+T(n))\). In particular, a uniform \(L_n[1/4,O(1)]\) bound for this source preserves that scale on the semiprime promise. The argument does not supply the source or claim an all-input extension. Given the factors, (1) and (2) are sampled in expected polynomial bit work by the known binary-power local sampler. [Binary equality powers](equality-powers-of-centered-digits-and-physical-differences.md)

The receiver arose in joint discussion with ROOT. It uses a parity feature of the undoubled stationary high digit. The related doubled-low receiver obtains a factor from two modes, while a passive receiver uses several complete modal lifts. Neither of those output contracts is assumed here. [Doubled lows](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md) [Passive complete lifts](factoring-a-semiprime-from-independent-modal-lifts.md)

## A fixed-axis realization by actual conic frequencies

Take \(\lambda=1\), \(T(N)=\{(x,y)\bmod N:x^2+y^2=1\}\), and \(S_{n^2}(f)=\sum_{r\in T(n^2)}e_{n^2}(f\cdot r)\). Condition the conic Fourier intensity on the low frequency \(w=(u,0)\). Write the high pair as \((i,t)\), so \(f=(u+ni,nt)\). The tangent condition at a base conic point is \(uy=0\bmod n\). Since \(u\) is a unit, its critical points have \(y=0\) and \(x^2=1\bmod n\). The lifts above each such point are exactly
\[
                    (\zeta,nv),\qquad \zeta^2=1\bmod n^2,
                    \quad v\bmod n.
\]
Here each root modulo \(n\) has a unique lift \(\zeta\), since \(2\zeta\) is a unit. All other base points cancel under tangent summation. Consequently
\[
 S_{n^2}(u+ni,nt)
   =n\sum_{\zeta^2=1\bmod n^2}e_{n^2}((u+ni)\zeta),
 \tag{3}
\]
independently of \(t\). Condition \(m\) independent full high pairs at this fixed low to be equal. Their common pair consists of (1) and an independent uniform \(t\). The two physical readouts in (2) are the fixed full projection \(i+t\) and the fixed half-bin of \(t\), on this same powered word. The normalization is per supplied low. Conditioning an independently drawn low together with a global collision event would change that low's distribution and is not this interface. [Conic tangent summation](one-complete-high-digit-of-the-conic-fourier-intensity.md)

The acquired transverse binary-power source returns one complete projection at a randomly drawn low. It does not provide the joint output (2) at a prescribed axis low. The two individual outputs in (2) remain trivial even at this prescribed low; their correlation contains the normal-coordinate information. [One transverse projection at binary powers](one-transverse-high-digit-at-binary-equality-powers.md)

## Extracting one bounded harmonic

Put
\[
 \beta=\frac1n\sum_{v\in I}e_n(-v),\qquad
 |\beta|=\frac{\sin(\pi|I|/n)}{n\sin(\pi/n)}\ge\frac14.
\]
Given an ideal reply, return the real score
\[
              X(u)=\frac12\Re\left(\frac{B e_n(-A)}{\beta}\right).
 \tag{4}
\]
Its magnitude is at most two. Conditioning on \(i\) and averaging the uniform mask gives
\[
       \mathbb E_t[B e_n(-i-t)/\beta]=e_n(-i),
 \qquad \mathbb E X(u)=\tfrac12\mathbb E_u\cos(2\pi j/n).
 \tag{5}
\]
Geometric summation evaluates \(\beta\), and polynomial-bit arithmetic rounds (4) to error at most \(10^{-3}\), keeping it in \([-3,3]\). Total-variation error \(\delta(u)\) in the joint reply changes the mean of the unrounded score by at most \(4\delta(u)\). A guarantee only for the two marginal distributions would not control (5).

## The modal parity and its four large coefficients

For every \(u\bmod n\), let \(r_p(u)\) and \(r_q(u)\) be the least signed residues of \(2q^{-2}u\bmod p\) and \(2p^{-2}u\bmod q\), respectively. Define
\[
 S(u)=q^2r_p(u)+p^2r_q(u),\qquad
 \epsilon(u)=(-1)^{r_p(u)+r_q(u)}.
 \tag{6}
\]
These are used for the proof; they are not computed without factors. At a unit low the unique modal lift \(U_*(u)=u+nj_*(u)\in[0,n^2)\) satisfies
\[
 2q^{-2}U_*(u)=r_p(u)\pmod {p^2},\qquad
 2p^{-2}U_*(u)=r_q(u)\pmod {q^2}.
\]
Every nonmodal site loses at least \(\pi^2/n^3\) in the one-copy log weight, so (1) has
\[
       \Pr_u(j\ne j_*(u))\le(n-1)e^{-\pi^2L}=:\eta<10^{-3}.
 \tag{7}
\]
These mode congruences and the gap hold at every unit low. [Concentrated mode and its gap](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

CRT gives \(2U_*(u)=S(u)\bmod n^2\). Since \(n^2\) is odd, lifting this congruence through division by two retains a parity sign:
\[
 e_n(j_*(u))
   =(-1)^{S(u)}\exp\left(\pi iS(u)/n^2-2\pi iu/n^2\right)
   =\epsilon(u)e^{i\theta(u)},
 \quad
 |\theta(u)|\le\frac\pi2\left(\frac1p+\frac1q\right)+\frac{2\pi}{n}.
 \tag{8}
\]
In particular, its real part differs from \(\epsilon(u)\) by at most \(\theta(u)^2/2\).

For an odd prime \(p\), define \(\chi_p(r)=(-1)^r\) on its centered representatives. At the two frequencies \(a=\pm(p-1)/2\), direct geometric summation yields
\[
 \frac1p\sum_{r=-(p-1)/2}^{(p-1)/2}(-1)^r e_p(-ar)
      =\frac{1}{p\sin(\pi/(2p))}\ge\frac2\pi.
 \tag{9}
\]
Use the convention \(\widehat\epsilon(K)=n^{-1}\sum_u\epsilon(u)e_n(-Ku)\). The CRT character on the \(p\)-component has frequency \(Kq^{-1}\); the change \(r_p=2q^{-2}u\) makes (9) apply exactly when \(K=\pm q^{-1}\bmod p\). Similarly at \(q\). Hence the four distinct unit frequencies
\[
                 K=\pm q^{-1}\pmod p,\qquad
                 K=\pm p^{-1}\pmod q
 \tag{10}
\]
have coefficients at least \(4/\pi^2\). Their signs in (10) are independent. Each coefficient of \(\epsilon/2\) is therefore at least \(2/\pi^2\).

## Uniform-address recovery and verification

First test divisibility by all primes at most 1000 and handle a square input directly. Assume henceforth \(p,q>1000\). At a queried uniform address \(u\), compute \(\gcd(u,n)\): a proper gcd is already a verified factor; otherwise use score zero for nonunits, rather than resampling them. To analyze the whole algorithm, define the score to be zero at every nonunit address, even when the implementation exits with a factor.

Let \(g\) be the mean of the rounded approximate score on units, extended by zero. By (5), (7), and (8),
\[
 \frac1n\sum_{u\bmod n}|g(u)-\epsilon(u)/2|
 \le \frac12\left(\frac1p+\frac1q\right)
      +\eta+\frac14\sup_{u\in(\mathbb Z/n)^\times}\theta(u)^2
      +4\,\mathbb E_{u\ {m unit}}\delta(u)+10^{-3}
 <\frac1{50}.
 \tag{11}
\]
Thus all four coefficients in (10) remain larger than \(1/8\) in modulus. Apply the bounded-score uniform-address energy search with threshold \(\gamma=1/8\). It lists every such frequency with constant success probability in expected \(\operatorname{poly}(L)(1+T(n))\) work. Its paired queries are \(U\) and \(U+s\) for an independent uniform \(U\), so both are marginally uniform even when the searched frequency interval is adaptive. Fresh reply randomness is used for each call. This is why a work bound averaged over uniform unit addresses suffices. The gcd exits can only end a run successfully. [Uniform-address energy search and its runtime accounting](mixed-fourier-frequencies-from-uniform-address-scores.md)

For each returned candidate \(K\), first test its gcd with \(n\). If it is a unit, put \(h\) equal to the least signed residue of \(K^{-1}\bmod n\). For one of the four guaranteed frequencies,
\[
                         h\in\{\pm(p+q),\ \pm(q-p)\}.
\]
There is no wrap since \(p+q<n/2\) after the fixed trial divisions. Test whether either \(h^2-4n\), when nonnegative, or \(h^2+4n\) is an integer square. The sum case gives the difference of the primes; the difference case gives their sum. Form the candidate factors by halving the sum and difference, and verify their product and properness. Unintended Fourier peaks cause only these polynomial-time checks. Independent repetition yields a verified factor in bounded expected attempts. On the stated promise this completes the factorization.

## Why the doubled masked digit is different

For the alternative joint output \(A'=2i+t\bmod n\), \(B=1_I(t)\), the complex extraction in (5) has mean \(e_n(-2i)\). At the mode, squaring (8) removes \(\epsilon(u)\), leaving a phase close to one. Recovering \(e_n(-i)\) by this particular Fourier extraction would require the mask coefficient at \(2^{-1}\bmod n=(n+1)/2\), whose magnitude is at most
\[
 \frac{1}{n\sin(\pi(n+1)/(2n))}\le\frac2n.
\]
Dividing by it produces numerical score range. Dividing the full \(A'\) by two gives \(i+t'\), where \(t'=2^{-1}t\bmod n\), but its recorded bit is \(1_I(2t')\), not \(1_I(t')\). This explains the distinction for the displayed receiver; it is not a lower bound on all uses of the doubled joint law. No target-cost construction of (2) is inferred from its elementary marginals, the transverse source, or the globally reweighted collision experiment.

There is an exact alternative formulation using a parity bit. Set \(T=[2t]_n\) and \(A_2=[2i+T]_n\). Then \([2^{-1}A_2]_n=A\), and \(t\in I\) holds precisely when the canonical representative \(T\in[0,n)\) is even: below the wrap \(T=2t\), and above it \(T=2t-n\) is odd. Thus the joint output \((A_2,1_{\{T\ {m even}\}})\) is equivalent to (2), with the same receiver. A canonical parity bit is distinct from one ordinary interval bit of \(T\), despite its small written modulus.
