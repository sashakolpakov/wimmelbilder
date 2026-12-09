# Sampling a physical lag under a mixed finite Fourier mark

Use the globally normalized two-replica law on an odd modulus \(n>1\) at power \(m\ge1\). At a common unit low \(u\), the scalar lag is \(W=2(J_1-J_2)\bmod n\). Write \(A=W^2\), \(Y=u^2\), and \(\Delta=uW\), all modulo \(n\). Given nonnegative functions \(F_i(A,Y)\) and their sum \(H\), the output here is the **full lag and a label** with joint law
\[
        \Pr(\delta,i)=\frac{\mathbb E[{\bf1}_{\Delta=\delta}F_i(A,Y)]}
                              {\mathbb E H(A,Y)}.                          \tag{1}
\]
Thus the returned lag itself is drawn under the mark. [Global law and conditional coordinates](hard-interval-tests-at-a-returned-physical-lag.md#conditioning-at-each-prime-power)

**Theorem.** Supply each \(F_i\) as at most \(S\ge1\) Fourier modes on \((\mathbb Z/n)^2\), with ordinary binary Gaussian-rational coefficients \(c_{i,a,b}\) on \(e_n(aA+bY)\), where \(e_q(t)=\exp(2\pi i t/q)\). Collect equal pairs modulo \(n\), assume nonnegativity on the full product grid, and require \(\gcd(a,b,n)=1\) for every listed nonconstant pair. The menu is written before the lag is drawn. Let \(c_i=c_{i,0,0}\) and assume \(h_0=\sum_i c_i>0\). Set
\[
 B=1+\lceil2\sqrt m\rceil,\qquad
 T=\max\{2m,32(Sm+1),(16S)^4,(8B)^8\}.
\]
Suppose at least one prime \(p>T\) divides \(n\), and every such base occurs to exponent at least two. Then (1) has an exact sampler in expected bit work polynomial in numerical \(m,S\), \(\log n\) and the written menu size. The normalization can be scaled arbitrarily small. The number of prime bases is unrestricted.

## Which conditional sums are needed

Find all bases at most \(T\) dividing \(n\) by trial division. To start an attempt, propose label \(i\) with probability \(c_i/h_0\), omitting zero means. Draw a fresh, unweighted lag \(\delta\). At each known small-base power retain an actual local record giving \(\delta_D,A_D,Y_D\). On the remaining modulus use the exact lag promotion sampler. This constructs the original product law on the CRT components. [Full lag source and known-component sampler](warm-sampling-of-physical-lags-at-a-common-square-low.md)

For a whole power \(D=p^e\parallel n\) with \(p>T\), write \(P=n/D\). Before conditioning, \(x=P^{-1}W\bmod D\) is independent of the uniform unit \(u_D\), and its relative density on all residues is
\[
    f_D(x)=\sum_{|j|\le m}h_j^2 e_D(jx),\qquad
    h_j={\binom{2m}{m+j}}/{\binom{2m}{m}},\qquad C_m=\sum_jh_j^2\le B.
\]
At a unit \(\delta_D\), conditioning on \(u_DPx=\delta_D\) gives \(x\) mass \(f_D(x)/(D U_D)\) at each unit, with \(U_D=1-1/p\) since \(e\ge2\). Then \(A_D=P^2x^2\) and \(Y_D=(\delta_D/P)^2x^{-2}\). These conditional choices are independent across the powers. In the global Fourier mode the local CRT multiplier is \(P^{-1}\). Thus the normalized unit sum for label \(j\), before the factor \(h_j^2/U_D\), is
\[
       D^{-1}\sum_{x\in(\mathbb Z/D)^\times} e_D(f(x)),\qquad
       f(x)=jx+\gamma x^2+\eta x^{-2},\quad
       \gamma=aP,\quad \eta=b\delta_D^2P^{-3}.                           \tag{2}
\]
At least one of \(\gamma,\eta\) is a unit at every such prime, by the primitive-pair assumption.

The unit critical points modulo \(p\) satisfy \(2\gamma x^4+jx^3-2\eta=0\). At \(j=0\) a critical point requires both \(\gamma,\eta\) nonzero modulo \(p\), and \(f''(x)=8\gamma\bmod p\) there. At \(j\ne0\) we have \(p\nmid j\). Simultaneous vanishing of \(f'\) and \(f''\) at a unit forces \(\gamma x^4=-3\eta\), \(jx^3=8\eta\), hence \(\gamma,\eta\) are both units and
\[
                 4096a^3b\,\delta^2+27j^4=0\pmod p.                      \tag{3}
\]
In (3) the original cofactors cancel through \(\gamma^3\eta=a^3b\delta_D^2\).

## Exposing the exceptional powers

In the remaining modulus take the gcd with \(\delta\) times all the expressions (3) for the proposed label's nonconstant modes and \(0<|j|\le m\), multiplying modulo that modulus. Call its prime bases exceptional. For a given \(p>T\), \(\Pr(p\mid\delta)=1/p\), and conditional on a unit, \(\delta\bmod p\) is uniform on nonzero residues. If \(p\mid ab\), (3) has no solution. Otherwise it has at most two residues. Thus conditional on the proposed label the probability of exposing \(p\) is at most \(1/p+4Sm/(p-1)<1/4\). The independence of the proposed label from this fresh lag matters for this estimate.

Factor the gcd by ordinary trial division up to its largest prime divisor and recover each entire exceptional power from \(n\). The expected numerical search length is bounded by \(1+\sum_{p\mid n}p\Pr(p\text{ exceptional})=O((1+Sm)\log(2n))\). At these powers draw \(A_D,Y_D\) conditional on the actual \(\delta_D\). For a unit lag use the unit density above. At a nonunit lag restrict \(x\) to its prescribed valuation, then lift \(u_D\) uniformly among units solving \(u_DPx=\delta_D\). At zero take \(x=0\) and a uniform unit \(u_D\). The nonzero strata have mean \(f_D\) at least \(1/2\) under their uniform law, so rejection with envelope \(B\) has polynomial expected work. Conditioning on exposure changes nothing further at fixed \(\delta,i\). [Nonunit conditioning and its finite-bit implementation](hard-interval-tests-at-a-returned-physical-lag.md#conditioning-at-each-prime-power)

Let \(N\) be the product of the remaining whole powers. At each \(D\mid N\) the lag is a unit, all the unit critical points for (2) are simple, and there are at most four per \(j\). Find the roots of the critical polynomial modulo \(p\) by intersecting with \(X^p-X\) by gcd and splitting the linear factors. Discard zero and lift the unit roots uniquely to roots \(r\) modulo \(D\). The bounded-degree splitting and lifting use expected \(\operatorname{poly}(\log n)\) bit work with the factors supplied. For \(e=2t\), each critical root contributes \(p^{-t}e_D(f(r))\) to (2). For \(e=2t+1\ge3\) it contributes
\[
     p^{-t}e_D(f(r))G_p(\gamma+3\eta/r^4),\qquad
     G_p(v)=p^{-1}\sum_{z\bmod p}e_p(vz^2).
\]
Indeed the sums on classes modulo \(p^t\) require \(f'=0\bmod p^t\). At the full critical lift the linear term disappears, and at odd exponent the last quadratic digit has unit coefficient \(f''(r)/2\). The Gauss factor has magnitude \(p^{-1/2}\) and the ordinary explicit Legendre-symbol value. This grouping works on the unit domain of the rational function. [Even and odd exponent formulas and root listing](hard-interval-tests-at-a-returned-physical-lag.md#character-sums-for-the-inverse-square)

Every nonconstant mode of this label therefore has conditional characteristic on the good powers bounded in magnitude by
\[
           (8C_m)^{\omega(N)}N^{-1/2}\le N^{-3/8}.                        \tag{4}
\]
The known and exceptional components give a known phase of modulus one. After factoring \(N\), the good coefficient is computable to \(b_0\) absolute bits in expected \(\operatorname{poly}(m,\log n,b_0)\) bit work using (2), the critical lifts and the original \(P=n/D\). In particular it requires no table of \(p\) phases.

## Relative acceptance and the returned lag

Given all the draws so far let \(t_i\) be the remaining conditional expectation of \(F_i\). Implement a coin of mean \(t_i/(2S c_i)\). If \(N=1\), both words are known and this is direct, since positivity gives \(|c_{i,a,b}|\le c_i\) and \(F_i\le S c_i\). If \(N>1\), first continue with probability \(1/S\), returning rejection otherwise. On continuation a constant filter uses a fair coin. For \(M_i>0\) nonconstant modes, choose one uniformly, let \(\Psi\) be its good-power characteristic times the known phase, and put
\[
  Z=M_i\operatorname{Re}[(c_{i,a,b}/c_i)\Psi],\qquad
  \theta=2M_i/\lfloor N^{3/8}\rfloor.
\]
Since \(N>T\), equation (4) gives \(\theta\le1\) and \(|Z|/\theta\le1/2\). On a closed gate of probability \(1-\theta\) use a fair coin. On opening, factor \(N\) and draw a coin with probability \((1+Z/\theta)/2\). Averaging gives \(t_i/(2c_i)\) on continuation. The factorization charge \(N^{1/4}\operatorname{poly}(\log n)\) is paid by \(\theta\le4S N^{-3/8}\). Ratios of the rational input coefficients have polynomial bit length. The remaining divisions have \(U_D>1/2\) and \(\theta^{-1}\le n\), giving polynomial precision guards for exact lazy comparisons. [Frequency-gated relative coin](relative-sampling-of-finite-fourier-marks-on-a-squared-lag.md#relative-coin-on-a-rough-modulus)

Fix any one prime \(p>T\) dividing \(n\) for the analysis. With probability greater than \(3/4\) it is good, so \(N>1\). On this event the conditional acceptance probability is at least \(1/(4S)\). Independent attempts thus have expected count \(O(S)\). Upon acceptance return the very \((\delta,i)\) proposed in that attempt. Multiplication of the unweighted lag probability, label proposal \(c_i/h_0\), and mean acceptance conditional on the lag gives (1) after normalization. The case \(N=1\) uses the same acceptance scale and needs no lower bound on its own acceptance probability.

## Dependence on the unit lag

The conditional mark can distinguish lags in the same valuation stratum. Take \(n=p^2\) with \(p>T\), \(p\equiv2\bmod3\), and \(m=1\). At the primitive pair \((0,1)\), the terms \(j=1,-1\) give respective critical lifts \(r,-r\) where \(r^3=2\delta^2\bmod p^2\). Cubing permutes the units here. Both phases equal \(3r/2\) modulo \(p^2\), and the \(j=0\) sum vanishes. Therefore
\[
        \mathbb E[e_{p^2}(Y)\mid\Delta=\delta]
                       =\frac{e_{p^2}(3r/2)}{2(p-1)}
\]
for every unit \(\delta\). The positive mark \(1+\cos(2\pi Y/p^2)\) assigns different mean weights at \(\delta=1\) and \(\delta=1+p\), since the two critical lifts agree modulo \(p\) and differ modulo \(p^2\), hence are unequal even up to sign. The dependence is through \(\delta^2\), preserving sign symmetry at each whole prime power.

The primitive-pair condition ensures full local conductor on every good power. For instance, dividing both coefficients by a common \(p\)-power can leave conductor \(p\) with two unit coefficients and only \(j=0\). Substitution \(z=x^2\) then gives a sum of \(e_p(c_1z+c_2/z)\) over \(z\ne0\) with multiplier \(1+(\frac zp)\), containing an ordinary Kloosterman sum. The critical-lift evaluation used in (4) requires exponent at least two. The exceptional-prime test and the sampler for the full marked lag were developed in joint discussion.
