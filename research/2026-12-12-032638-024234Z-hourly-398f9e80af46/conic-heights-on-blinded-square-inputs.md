# A blinded comparison of conic heights on small roots and uniform squares

Alexander Kolpakov — Thanksgiving 2026

We tested whether the size of a point on a soluble ternary conic changes when its public square residue comes from an unusually small root. The observed differences of means were 0.0129, 0.0079 and 0.0052 on the three fixed moduli. All three simultaneous 95% confidence intervals include zero. The experiment leaves open a smaller effect of either sign and the behavior on growing inputs.

## Experiment

For each modulus in the table, let \(B_0=\lfloor N/\operatorname{bitlen}(N)\rfloor\). Draw \(t\) uniformly from the units in \([1,B_0]\) in one group and from all units modulo \(N\) in the other. The public input in both groups is \(c=t^2\bmod N\). Squaring a uniform unit induces the uniform distribution on the group of unit squares because squaring is a homomorphism with equal fiber sizes.

Given only \(N,c\) and a fresh random seed, generate two positive integers \(A,B\equiv c\pmod N\), each the product of two distinct known primes equal to 3 modulo 8. The construction enforces that \(B=-1\) modulo each prime of \(A\), and that \(A\) is a quadratic residue at each prime of \(B\). On these small inputs we search each chosen progression for its first prime within the cap in the code. This is an implementation choice for this experiment. The mathematical construction in the accompanying manuscript uses a different prime search with a proved expected running time. [Soluble conics and signed square gaps](https://github.com/sashakolpakov/wimmelbilder/blob/6dde5a2e07cdc11c31bd6c490e91f01933ee109d/research/2026-12-12-032109-864042Z-hourly-b46dcff5074e/compatible-conic-coefficients-in-prescribed-residue-classes.md)

The recorded score is
\[
                 S=\frac{z^2}{z^2+AB},\qquad A x^2-B y^2=z^2.
\]
We used PARI/GP 2.17.4 to verify the four primes and return one rational direction with the known helper primes supplied. We divided by the common integer content and checked the equation on the primitive triple. Scaling the coordinate \(z\) by \(\sqrt{AB}\) produces a bounded score for both groups. Search-cap and solver errors were assigned score zero in the protocol. All 1,536 trials returned verified points. An independent replay from the saved seeds reproduced the entire results file byte for byte. Every address and every helper draw used separately generated seeds. The protocol, generator, moduli, score and confidence calculation were fixed before the seed draw. [Protocol](protocol.txt) · [Generator](conic_height_panel.py)

| \(N\) | \(B_0\) | Small-root mean | Uniform-square mean | Difference | Simultaneous 95% interval |
|---:|---:|---:|---:|---:|---:|
| 1147 | 104 | 0.08076 | 0.06786 | +0.01290 | [−0.124, 0.150] |
| 3127 | 260 | 0.08213 | 0.07427 | +0.00786 | [−0.129, 0.145] |
| 8633 | 616 | 0.08665 | 0.08144 | +0.00521 | [−0.132, 0.142] |

Each mean uses 256 independent trials under the sampling model, implemented with separate random seeds. Hoeffding's inequality gives a two-sided error bound \(2\exp(-256t^2)\) for a difference of these independent means since scores lie in \([0,1]\). Across the three prespecified differences the simultaneous radius is \(\sqrt{\log(120)/256}=0.1367521\). The table rounds the endpoints outwards. The samples are too small to distinguish differences on the scale observed. [Seeds](seeds.json) · [All exact scores and points](results.json)

To reproduce the sample, place the program, protocol and seeds together in a fresh directory and run the program with Python 3, SymPy 1.14.0 and PARI/GP 2.17.4 installed. Running without arguments reuses the saved seeds. The SHA-256 of the output for this environment is `e7cd5a538a7f982bff6c6f3d6de5266715deb83675d2928ecbcb255a93bc8a84`.

## Why compare the two input distributions?

There is a simple reason a repeatable difference would matter for factoring. Let \(F_N(c)\) be any bounded public score of a unit square. Put \(\mu=\mathbb E_{t\in (\mathbb Z/N)^\times}F_N(t^2)\) and define \(f(t)=F_N(t^2)-\mu\) on units and zero elsewhere. Its mean on the additive group \(\mathbb Z/N\) is zero. A difference \(\Delta\) between the two score means gives an additive correlation of absolute value \(\lvert\Delta\rvert\,\#([1,B_0]\cap(\mathbb Z/N)^\times)/N\) between \(f\) and the interval indicator. The indicator has Fourier coefficient at nonzero frequency \(j\) bounded by \(1/(2\min(j,N-j))\), with Fourier coefficients normalized by \(1/N\). Fourier inversion and the harmonic sum therefore give some nonzero coefficient of \(f\) of magnitude at least this correlation divided by \(1+\log N\).

For a product of two distinct odd primes, each mixed CRT sign \(\lambda\) with \(\lambda^2=1\) fixes \(f\) under multiplication of its argument. The Fourier coefficients at \(j\) and \(\lambda j\) coincide. A list of all coefficients above a supplied threshold can therefore expose a factor. A nonunit index gives its gcd directly. For a unit index the gcd of \(j-\lambda j\) with \(N\) splits the modulus. One tries every pair of listed indices. The randomized heavy-coefficient learner prices such a list in work polynomial in the inverse threshold and \(\log N\) using bounded function queries. The constant centering term can be estimated to any required additive accuracy by independent samples. If a randomized implementation has a uniform time cap and allows a public random seed, freeze one seed for the entire function on each attempt. A mean coefficient of magnitude \(\epsilon\) implies that a fraction at least \(\epsilon/2\) of seeds retain magnitude at least \(\epsilon/2\), since individual coefficients have magnitude at most one. [Akavia, Goldwasser and Safra, Theorem 5](https://www.cs.tau.ac.il/~safra/PapersAndTalks/hardcore.pdf)

The resulting cost depends on the size of the correlation on the actual input. The three comparisons give no uniform lower bound for it. Establishing such a lower bound, or finding another efficiently evaluable score with one, remains necessary for this approach to prove an all-input factoring bound.
