# Four masks capture the label correlation visible at both ends of a prime

In the prescribed-digit prime experiment, compare every bounded real mask of the \(g\) specified high bits and the \(b\) specified low bits. For each nonconstant target tag, one of **four fixed masks of the lowest three bits** attains its best possible absolute correlation to within a uniform analytic error. The four masks are the principal character and the three nonprincipal real Dirichlet characters of conductor 4 or 8. This supplies a short list to test even when the possible binary addresses or learned masks cannot be enumerated.

## The joint experiment

Fix an odd semiprime \(N=pq\) with distinct primes, a good two-tag table, \(M=2^b,\ b\ge3\), and a common \(L\) and prefix length \(g\) as in the prescribed-prime construction. Choose the visible pattern \(J=j,A=a\) from any public distribution on prefixes and odd suffixes **before drawing the fresh labeled row**. Use the prime sampler to completion at that pattern. Its output is a uniformly sampled prime in the corresponding trimmed interval and suffix class. The law of the visible patterns is consequently the chosen law. Everything below also holds conditional on past data that determine this choice, keeping the table, \(b,g,L\) fixed. Deliberately assigning the visible pattern from the label of the current row would define another experiment. [Construction and price](labeled-primes-with-prescribed-binary-digits.md)

Let \(I_j\) be the integral of \(1/\log t\) over the trimmed prefix interval, and if there is an exceptional character modulo \(Q=NM\) let \(I_{\beta,j}\) be the integral of \(t^{\beta-1}/\log t\) there. Put \(\theta_j=I_{\beta,j}/I_j\in(0,1]\). The endpoints depend only on \(j\), since trimming uses multiples of \(Q\). For any nonzero word \(v\) in the two observed tag bits let \(Y_v\in\{-1,1\}\) be its sign. At the *same modulus* \(Q\) for all cells and all three words, the prime-counting calculation gives
\[
 \mathbb E[Y_v\mid J=j,A=a]=
 \begin{cases}
 -\theta_j\psi(a)+e_v(j,a), & v=v_*,\\
 e_v(j,a), &\text{otherwise}.
 \end{cases}
\]
Here \(v_*\) is present only if a real exceptional character occurs. Its nontrivial odd component is the word \(v_*\), and its dyadic component is one of the four masks \(\psi\). The uniform errors satisfy \(|e_v(j,a)|\le\varepsilon\), with \(\varepsilon=O(Q\,2^g L e^{-c\sqrt L})\). In particular for \(L=C(\lceil\log_2(2NMH)\rceil+g)^3\) this is exponentially small in the \(3/2\) power of the combined bit parameter, for sufficiently large parameters. The formula follows by summing the prime count at \(Q\) with the tag over all odd-modulus unit residues. Orthogonality leaves a possible exceptional term for only one word. Dividing by the prime count at \(M\), which has no exceptional term, gives the stated error uniformly. [Exceptional term and its sign](prime-readings-that-preserve-the-original-record.md#when-a-prime-density-gives-a-chosen-sign) · [Montgomery and Vaughan, Corollary 11.20](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=400)

## Comparing all masks

Let \(\mathcal D\) be the four dyadic characters, evaluated at the observed suffix. Then
\[
 0\ \le\
 \sup_{|f(J,A)|\le1}\big|\mathbb E[Y_v f(J,A)]\big|
   -\max_{\eta\in\mathcal D}\big|\mathbb E[Y_v\eta(A)]\big|
 \ \le 2\varepsilon .
\]
For a regular word the conditional mean is everywhere bounded by \(\varepsilon\). For the exceptional word the supremum is at most \(\mathbb E\theta_J+\varepsilon\); taking \(f=\psi\) gives absolute correlation at least \(\mathbb E\theta_J-\varepsilon\). This works for nonuniform and correlated choices of the two ends. In prediction terms a sign and its negative can be compared on a calibration sample, and success on a fresh row is \((1+\mathbb E[Y_v f])/2\) for a sign predictor \(f\).

For completeness, conditional on the two ends the law of the two tag bits differs in total variation by at most \(3\varepsilon/2\) from the probability mass
\[
 \frac14\bigl(1-\theta_j\psi(a)(-1)^{v_*\cdot y}\bigr),
 \qquad y\in\mathbb F_2^2 ,
\]
with the second summand removed when the exception is absent. This follows by the four-term Fourier inversion on \(\mathbb F_2^2\). It expresses the limitation on joint prediction from these visible bits as well as on prediction of a single tag.

The twelve empirical correlations (four masks times three words) can be estimated simultaneously with \(O(\gamma^{-2}\log(24/\delta))\) independent accepted primes to absolute error \(\gamma\). Each accepted reading costs \(O(L)\) proposals in expectation on a good table. If any visible-bit mask has inverse-quarter-scale or stronger correlation, and \(\varepsilon\) is sufficiently smaller, one of the four tests detects it at that scale. A fresh calibration and a translated stream for a supplied unit \(T\) can then use that same mask to read the corresponding sign at \(T\), by the multiplier identity and identical per-cell acceptance under translation. Use the same distribution of patterns for calibration and translation. [Multiplier readout](linear-bit-prime-addresses-and-fixed-multipliers.md)

This comparison applies to the prime sampled in the specified experiment. The unobserved middle digits, measurements involving several coupled rows, and label-dependent choices of the current address can carry other information. A lower bound on the occurrence of a useful proper-conductor bias, or a method to locate the conductor in the regular case, is still needed for the factoring objective.

## A folded Fourier reading that the sufficient bias actually supplies

Suppose \(\gcd(N,30)=1\), the calibrated word is a proper conductor \(p\), and its calibrated bias has magnitude at least \(\gamma\). The shifted tests at \(T=2,5\) recover \(u=(2/p)\) and \(v=(5/p)\) with any stipulated error probability \(\delta\). They use the same observed word, so their prime orientation agrees. These two signs determine \(p^2\bmod240\). Its residues modulo \(16,3,5\) are respectively
\[
                    5-4u,\qquad 1,\qquad v .
\]
The first identity is the supplementary law at 2. The last follows from \(p^2=(p/5)\bmod5\) and quadratic reciprocity. Thus \(q/p=N(p^2)^{-1}\bmod240\) is determined without ordering the factors by size. Drawing uniform \(K\bmod240\) and returning \((K,(q/p)K\bmod240)\) gives the project’s synchronized folded reading in this orientation, with total-variation error at most the sign-estimation failure probability. Earlier work identified the width-240 alignment decision and the limits of the associated congruence lists. Here the source of its two aligned signs is the calibrated prime correlation under the stated bias condition. Width 240 alone gives only a fixed amount of residue information as \(N\) grows. [Folded-grid law and earlier alignment criterion](when-two-exact-folded-grids-can-be-aligned.md)
