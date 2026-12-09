# Sampling labels for a single mixed square root

Let \(N=pq\) with distinct odd primes. Write \(U=(\mathbb Z/N)^\times\), \(\phi=|U|\), \(J\) for the public Jacobi symbol, and \(\chi_\ell\) for the quadratic character at \(\ell\), extended by zero. Fix a public unit \(d\) of Jacobi sign \(-1\). It can be found in expected polynomial bit work by sampling and testing the gcd and sign. Use \(p\) to *name* the prime where \(\chi_p(d)=1\). This convention fixes the same prime for all calls, without determining its numerical value.

The [previous conic readings](paired-conic-measurements-and-factor-frequencies.md) produced examples on which all four shifts by roots gave the same label. Here the public sampler can distinguish one specific mixed root even from the known roots. Signed averages and a positive distribution of independently noisy examples are both available. The construction uses elementary square cosets and a fractional linear change of variable.

## A sample from one local square subgroup

The subgroup \(H=\langle d\rangle U^2\) equals \(\ker\chi_p\). Indeed the sign pair of \(d\) is \((+,-)\), and \(U^2\) is the kernel of both signs. For independent uniform \(v\in U,\ j\in\{0,1\}\), \(d^jv^2\) is exactly uniform in \(H\). Thus for every bounded public \(g\),
\[
 \mathbb E_{x\in U}\chi_p(x)g(x)=\mathbb E_H g-\mathbb E_U g .
\]
The right side costs two independent public samples. This identity provides a signed expectation even when no element nonsquare at both primes is known.

There is also a positive sampling law. Choose \(H\) or \(U\) with equal probabilities and draw \(X\) uniformly from the selected set. In the \(H\) branch output sign \(K=+1\). In the \(U\) branch output an independent sign that is \(+1\) with probability \(1/4\). For every fixed unit \(x\),
\[
 \Pr(X=x)=\frac{1+\chi_p(x)/2}{\phi},\qquad
 \Pr(K=\chi_p(x)\mid X=x)=\tfrac34 .
\]
For \(x\in H\) the conditional branch probabilities are \(2/3,1/3\). For \(x\notin H\) only the second branch can occur. This gives exactly independent label noise of rate \(1/4\) and a position density between one half and three halves of uniform, on every input.

## Transferring the labels to a mixed residue

Choose public \(L,R\) whose difference is a unit, and denote by \(h\) the unique residue with \(h=L\bmod p,\ h=R\bmod q\). For units \(S+L,S+R\),
\[
 J(S+h)=J(S+R)\chi_p(X),\qquad X=(S+L)/(S+R).
\]
The transformation is a bijection from these \(S\) to units \(X\) with \(X-1\) a unit. Its inverse is \(S=(L-RX)/(X-1)\). Apply it to the positive sampling law, rejecting nonunit \(X-1\), and release \(S\) and \(KJ(S+R)\). The result is a noisy evaluation of \(J(S+h)\) with conditional correctness \(3/4\) at *every* released position. For uniform units the acceptance probability is \((p-2)(q-2)/\phi\), so the thinning has constant expected cost in the positive law as well. The released positions have density between \(1/3\) and \(3\) times uniform on the admitted positions. Uniform units, inverses, gcds and Jacobi symbols have polynomial expected bit cost in \(\log N\). Any proper gcd can instead be returned immediately, with claims about the sampling law understood on the full process that continues past such opportunities.

A bounded unbiased sample is available for the full-space average \(\mathbb E_S J(S+h)w(S)\) for any public \(|w|\le1\). In the displayed subgroup difference take
\[
 g(X)=\mathbf1_{(X-1,N)=1}J(S(X)+R)w(S(X)).
\]
Multiply the difference by an independent Bernoulli variable of mean \(\phi/N\), implemented by a gcd of a uniform raw residue. This accounts for all \(S\) with \(S+L,S+R\) units with their original normalization. To include the missing positions, take one more independent uniform raw \(S\). If either linear term yields a proper gcd, the factorization is known and this term's summand can be computed. Add \(J(S+h)w(S)\) on that missing event only. At \(S=-L,-R\bmod N\) the summand is zero since at least one local character vanishes. The full sample has absolute value at most three. Operationally one can stop at a proper factor, as follows by coupling with this unconditional estimator. No conditioning of the sample average on absence of early factors is required.

In particular take \(L=1,R=-1\). Then \(h^2=1\bmod N\), and \(\gcd(h-1,N)=p\). The score against any candidate \(c\) obtained by taking \(w(S)=J(S+c)\) has the exact value
\[
 \mathbb E_S J(S+h)J(S+c)=
 \left(\mathbf1_{c=h\bmod p}-\frac1p\right)
 \left(\mathbf1_{c=h\bmod q}-\frac1q\right).
\]
This is the product of the two prime character autocorrelations. At unequal shifts the prime sum is \(-1\), as follows by summing the character of \((S+h)/(S+c)\) over the prime field with its one pole removed. At equal shifts the sum is \(\ell-1\). The score equals \(\phi/N\) at \(h\), is negative when exactly one coordinate agrees, and equals \(1/N\) when neither agrees. Its gap from every competitor is at least \((\phi-1)/N=1-1/p-1/q\). The same \(O(\log(N/\delta))\) independent signed samples give empirical scores with a unique correct maximizer, simultaneously over all candidates, with probability \(1-\delta\). Indeed each sample is a data record of at most three labelled positions with bounded coefficients independent of \(c\). A uniform Hoeffding bound and union bound apply to the empirical averages. This produces the records in polynomial bit work. Evaluating all \(N\) candidate scores individually has a separate search cost.

The positive noisy samples alone also isolate \(h\). For clarity, trial-divide through 31 first. On the full uniform residue line the product score at any \(c\ne h\) is at most \(1/N\). Restricting to \(S+L,S+R\) units removes mass at most \(2/p+2/q\). There the true sign has magnitude one. Counting a zero prediction as half a mismatch, the mismatch probability under uniform admitted positions is at least \((1-1/N-2(2/p+2/q))/2\). Indeed on the full domain the loss \((1-J(S+h)J(S+c))/2\) is in \([0,1]\), and its unconditioned mean is at least \((1-1/N)/2\). Under the released positive position law the loss is at least one third as large. The independent \(1/4\) label noise halves the expectation of the signed correlation. Consequently every false candidate has a constant expected score gap from \(h\), and the same logarithmic sample bound follows for this ordinary binary-labelled dataset.

## Reading a product of adjacent shifts

Let \(D=L-R\). For every positive integer \(m\), including cases where local factors vanish,
\[
 \prod_{j=0}^{m-1}J(S+h+jD)
  =\chi_p(S+R+mD)\chi_q(S+R)
     \prod_{j=1}^{m-1}J(S+R+jD).
\]
Each interior argument occurs once at either prime. If \(mD\) is a unit, the two remaining endpoint characters are exactly the preceding mixed-residue sampler with endpoints \(R+mD,R\), using the same \(p\). Include the interior product in the test weight. If \(mD\) supplies a proper gcd, return it. When \(mD=0\bmod N\) the two endpoint characters multiply to the ordinary public Jacobi symbol. Thus the weighted expectation of the product has bounded variance independent of \(m\), and one draw uses \(O(m)\) Jacobi evaluations and polynomial overhead per evaluation. This gives a joint product reading for a prescribed block. Individually requested evaluations of an entire block at a supplied position have a different cost.

## An experimentally scoreable condition that would give a factor

One can also use the first subgroup sampler to test a candidate *real* weight \(g\) on residues with \(|g|\le1\) for
\[
 \rho=|\mathbb E_{x\bmod N}g(x)\chi_p(x)|.
\]
On units use the subgroup difference times an independent raw-unit coin. At nonunits a raw draw either reveals a factor or is zero modulo \(N\), where the summand vanishes. Reset calls give additive precision \(\eta\) at expected cost \(O(\eta^{-2}\log(2/\delta))\) samples times the costs of the primitive operations and weight evaluations.

With normalized additive Fourier coefficients on \(\mathbb Z/N\), the transform of \(\chi_p\) is supported on the \(p-1\) nonzero multiples of \(q\), has magnitude \(1/\sqrt p\) there, and has squared norm \(1-1/p\). This follows by periodicity and the prime quadratic Gauss sum. Parseval and Cauchy–Schwarz imply
\[
 \sum_{\substack{q\mid k\\ k\ne0\bmod N}}|\widehat g(k)|^2
 \ \ge\ \frac{\rho^2}{1-1/p}.
\]
In particular, if a proposed feature comes with a paid *classical* sampler for its normalized squared Fourier coefficients, one sample produces a proper gcd with probability at least \(\rho^2\), since \(\mathbb E|g|^2\le1\). A sampler within total variation \(\rho^2/2\) still suffices at probability \(\rho^2/2\). Factors can be verified without knowing the chosen orientation. Searching for features on the public signed data and independently validating them is possible, with the search, each evaluation and each spectral sample all charged. A feature family attaining inverse-quarter correlation and classical spectral sampling at quarter cost, with adequate acquisition probability on every input, is still missing. Equally, the isolation result does not supply a quarter-cost numerical decoder for \(h\).
