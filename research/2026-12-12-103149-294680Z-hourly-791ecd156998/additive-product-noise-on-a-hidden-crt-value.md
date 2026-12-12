# Additive product noise on a hidden CRT value

Alexander Kolpakov — Thanksgiving 2026

Let \(n=pq\) be a product of distinct odd primes. Fix which component is named \(p\), and define the idempotent \(e=1\bmod p,\ e=0\bmod q\). For written residues \(A,B\) put \(C=eA+(1-e)B\bmod n\). Take independent uniform residues \(X,Y\) and set
\[
                         Z=C+XY\bmod n.
\]
Thus \(Z\) adds the product of two uniform residues to the mixed CRT representative. We give an exact sampler for \((X,Z)\), an estimate of the mass of every physical interval with absolute error at most \(3/n\), and a polynomial-cost additive-error estimator for an arbitrary contiguous Fourier band. A more accurate physical prefix oracle, with error strictly below \(1/(8n)\) for each of four public center pairs, factors \(n\). All complexity statements use bit arithmetic, with \(L=\lceil\log_2(2n)\rceil\).

## Sampling the physical value

The ordering may be public by convention, for example \(p<q\). Alternatively a unit of known signature \((-,+)\) identifies \(p\) once the primes have been found. In an application using guessed local sign representatives, the asserted oriented law is conditional on the correct guess. For instance two independent uniform units of Jacobi sign minus have ordered signatures \((-,+),(+,-)\) with probability \(1/4\). If the desired experiment chooses a fresh fair orientation, tossing and retaining that single orientation bit relative to the sorted factors gives its exact mixture.

Draw \(X\) uniformly. If \(X\) is a unit, return it together with a fresh uniform \(Z\). If \(\gcd(X,n)\) is a proper divisor, this gives both primes, so determine the orientation, calculate \(C\), and generate \(Z\) directly. In the remaining case \(X=0\), obtain the primes by trial division and return \(C\). The final branch costs \(O(\sqrt n\,\mathrm{poly}(L))\) with probability \(1/n\). The exact joint draw has polynomial expected cost. This is a statement about the masked value with one revealed multiplier; revealing both multipliers would reveal \(C\) by subtraction.

There is an all-input version of the physical sampler. For any odd \(n>1\), suppose the rule selecting \(C\bmod p^a\) can be evaluated from \(n\), each named \(p^a\parallel n\), and the public data. An example selects \(A\) or \(B\) using the Legendre symbol of a supplied unit at \(p\). After drawing \(X\), factor only \(g=\gcd(X,n)\) by trial division, extract the corresponding full powers from \(n\), and compute \(C\bmod g\) by CRT. Return \(X\) and a uniform member of \(C+g\mathbb Z/n\mathbb Z\). Multiplication by \(X\) has exactly this translated image and constant fiber size. The trial count for factoring \(g\) is \(O(1+\sum_{p\mid g}p)\), apart from multiplicity divisions, and its expectation is \(O(1+\omega(n))\) because \(\Pr(p\mid g)=1/p\). For a run of \(m\) residues this conditional probability differs from \(m/n\) by at most \(g/n\). Averaging gives discrepancy at most \(n^{-1}\prod_{p^a\parallel n}(1+a(1-1/p))\le\tau(n)/n\), since \({\mathbb E}\,p^{\min(v_p(X),a)}=1+a(1-1/p)\). Sorting all the unknown prime factors would be an additional requirement on an orientation rule.

In an equal-target quadratic bank the value at the true address is \(S=f(U)\). For a mixed native parent this has the displayed form with \(A=f(1)\), \(B=f(V)\), where \(V\) represents the generic parent at its prime. The simulator need not pretend that \(V\) was disclosed to a coefficient-only client. More generally, suppose a bank can be generated together with its hidden values in polynomial expected time **given the factors**, and its exposed part has a supplier on the bare semiprime. To attach \(s\) independent product-noise marks \(S_i+X_iY_i\), draw all \(X_i\) first. When all are units, run the exposed-part supplier and append independent uniform residues. Otherwise determine the factors and generate the entire bank afresh before applying the masks. A proper gcd suffices unless every nonunit \(X_i\) is zero, in which event the trial-division branch has probability at most \(s/n\). This gives the exact joint law for an exact exposed-part supplier and preserves its total-variation bound for an approximate one. A verified-search simulation of the exposed part can instead invoke its verified continuation on the unit branch and return any discovered factor directly. Its guarantee concerns verified success. These constructions generate a fresh bank jointly; they do not condition on previously supplied coefficient rows. [Coefficient-bank experiment and verified-search reduction](https://github.com/sashakolpakov/wimmelbilder/blob/e4dee4fff1b9fdd824284c6b5491482fa0fea4c8/research/2026-12-12-101950-898594Z-hourly-f4ff3eb37856/seeded-quadric-simulation-of-one-unlabelled-quadratic-bank.md)

## Physical windows and the four-center threshold

Over a prime \(\ell\) the product of two uniform field elements has \(\ell-1\) preimages at each nonzero value and \(2\ell-1\) at zero. Independence of the two native components gives the exact density relative to uniform:
\[
 g_{A,B}(z)=n\Pr(Z=z)
 =\bigl(1-1/p+{\bf1}_{p\mid z-A}\bigr)
  \bigl(1-1/q+{\bf1}_{q\mid z-B}\bigr).                     \tag{1}
\]
Write \(P_{A,B}(I)=\Pr(Z\in I)\). For any consecutive run \(I\) of \(m\le n\) residues (possibly wrapping), let \(N_p,N_q\) count respectively its members congruent to \(A\bmod p,B\bmod q\). Expanding (1) gives
\[
 nP_{A,B}(I)=(1-1/p)(1-1/q)m+(1-1/q)N_p+(1-1/p)N_q+{\bf1}_{C\in I}.
\]
The three counts \(N_p,N_q,{\bf1}_{C\in I}\) each differ by less than one from \(m/p,m/q,m/n\), respectively, unless already equal. Substitution of those means gives \(m\). Consequently \(m/n\) is a deterministic answer with absolute error at most \(3/n\) for every center and interval. Supplied factors give exact answers by integer divisions.

Keep the same orientation across the following four centers. In the alternating combination the uniform term and each one-prime count cancel:
\[
 n[P_{1,0}(I)+P_{0,1}(I)-P_{1,1}(I)-P_{0,0}(I)]
 ={\bf1}_{e\in I}+{\bf1}_{1-e\in I}-{\bf1}_{1\in I}-{\bf1}_{0\in I}.   \tag{2}
\]
The left side also has this value for the fair orientation mixture at each query, because exchanging the prime labels only swaps the two mixed corners in the sum. At prefix \(I=[0,t]\), four estimates each accurate to strictly better than \(1/(8n)\) give the integer (2) by rounding. Adding back the two known indicators and binary-searching the first positive prefix recovers the smaller canonical representative of \(e,1-e\). Its gcd with \(n\) is a proper factor. Only \(O(L)\) prefixes and polynomial further bit work are required. This proves a separation in constants at the same accuracy exponent. It requires access to probabilities beyond that supplied by an individual exact physical sample.

Even a restriction to center pairs with \(A-B\) a unit retains a randomized version for a fixed orientation. Strip small primes and take a Haar unit \(r\bmod n\). Use the square of choices \(A\in\{0,r\}, B\in\{3r,4r\}\). Every difference is a unit after stripping 2 and 3. The corresponding rectangular difference in (2) now counts four distinct signed CRT corners. Each pairwise difference of unscaled corners has additive order \(d\) in \(\{p,q,n\}\). Under the common random scale its reduced numerator is uniform among the units modulo \(d\). For a fixed large integer \(K\), the probability its circle distance from zero is at most \(2n/K\) is at most \((4d/K+2)/\varphi(d)\). The union bound on six pairs is less than \(1/2\) for large absolute \(K\) and sufficiently large trial cutoff. In \(K\) consecutive blocks, each then contains at most one signed atom. Compute block counts by differences of already rounded prefix counts. Bisect one nonempty block by the same rule; testing the resulting residue against the two possible \(A\)'s by gcd yields a verified factor. On an unsuccessful attempt restart with fresh \(r\). The factor test keeps this an expected \(O(L)\)-query reduction.

## Contracting a signed Fourier band

Write \(\mathrm e_n(t)=\exp(2\pi i t/n)\). For a cyclic run \(J\) of \(m\le n\) frequencies and a written detector position \(a\), consider the **unnormalized sum** of characteristic coefficients
\[
 F_{A,B}(J,a)=\sum_{k\in J}{\mathbb E}\mathrm e_n(k(Z-a)).
\]
Pointwise, \({\mathbb E}\mathrm e_n(kZ)=(\gcd(k,n)/n)\mathrm e_n(kC)\), by summing over \(Y\) first. A nonzero unit frequency has amplitude \(1/n\). There is a width-independent way to estimate the entire sum.

Draw a fresh uniform \(T\bmod n\) and define
\[
 G(z,T)=({\bf1}_{p\nmid T}+{\bf1}_{p\mid z-A})
         ({\bf1}_{q\nmid T}+{\bf1}_{q\mid z-B}).
\]
The two parts of \(T\) are independent, so this is an unbiased score for (1) in \([0,4]\). Compute the three ordinary gcds with \(T,z-A,z-B\). Any proper one gives the labelled primes; otherwise each tested residue is zero or a unit modulo both primes, which supplies all flags. This pointwise calculation has polynomial cost even in the worst case.

Set \(D_J(u)=\sum_{k\in J}\mathrm e_n(ku)\), with the empty run treated separately. Then \(F_{A,B}={\mathbb E}_{z,T}G(z,T)D_J(z-a)\), with \(z\) uniform here. For \(d=|z-a|_n\), the least circle distance, the geometric sum satisfies \(|D_J(0)|=m\) and \(|D_J(z-a)|\le\min(m,n/(2d))\) when \(d>0\). At zero give proposal weight \(H=m\); on \(2^i\le d<2^{i+1}\) give \(H=\min(m,n/2^i)\), clipping the last shell. The finite mass \(C_H=n^{-1}\sum_z H(z)\) is \(O(1+\log n)\), computable exactly from \(O(L)\) shell lengths. Draw \(z\) with mass proportional to \(H\), sample \(T\), and use \(C_H G(z,T)D_J(z-a)/H(z)\). Its modulus is bounded by \(4C_H\). Median amplification or bounded-variable concentration gives either complex component to absolute error \(\varepsilon\) with failure probability \(\delta\) in \(O((1+\log n)^2\varepsilon^{-2}\log(2/\delta))\) samples. The geometric quotient has denominator of modulus at least \(4/n\) away from zero; \(O(L+\log(2+1/\varepsilon))\) guard bits suffice for the elementary phases and arithmetic, after decreasing the internal evaluation tolerance by a fixed polynomial in \(n\). All shells and cyclic band endpoints use binary arithmetic. The signed sum can thus have numerical cost polynomial in \(L,1/\varepsilon,\log(1/\delta)\), uniformly in its width.

A sharper deterministic estimate holds for the alternating sum of four such Fourier bands. In physical space its density difference in (1) is just the four signed corner indicators. Thus its value is \(n^{-1}\sum_{i,j}(-1)^{i+j}D_J(C_{ij}-a)\). Any corner with equal axis values is public. For a remaining pair \(A_i,B_j\), a proper gcd of its difference splits \(n\); otherwise the difference is a unit. Search within circle distance \(D\ge1\) of \(a\) for roots of the public monic quadratic \((z-A_i)(z-B_j)=0\bmod n\). Its two ordinary roots are known. Any other root splits \(n\) and permits the exact corner classification. Coppersmith's univariate small-root theorem lists roots in a translated range of radius \(\sqrt n\) in polynomial bit time; covering a larger range costs \(O(1+D/\sqrt n)\) such calls. If any factor was found, evaluate the four Dirichlet kernels to the requested precision. Otherwise every unknown mixed corner lies farther than \(D\) away, so dropping those terms incurs absolute error at most \(2/D\). This gives \(O(n^{-1/2})\) accuracy for every translated band of this contrast at polynomial cost without computing an individual hidden phase. [Coppersmith, *Finding Small Solutions to Small Degree Polynomials*, §1](https://cr.yp.to/bib/2001/coppersmith.pdf)

## Finite checks

For each of 15, 35 and 77, an independent exact test enumerated the product distribution and both native orientations. Across 31,064 interval comparisons and 4,160 signed perturbation cases, the discrepancy bound and integer prefix decoder passed. All six searches returned a verified factor. A separate check compared 508 conditional histograms and 508 mean scores, then evaluated 144 addressed finite Fourier sums and 36 four-center contrasts, including wrapped and singleton bands. These experiments use small known factors to check the formulas. The numerical Fourier tolerance was one part in a billion. The fine prefix supplier in the reduction remains an assumption.
