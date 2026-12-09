# How much correlation must the labelled grids retain?

Let \(U=N+1\) and \(s=p+q<U\) for \(N=pq\) with distinct odd primes. Take all the auxiliary primes \(B\in[Y,2Y)\), returning any proper divisor of \(N\) encountered. Let \(S=\sum_B\log_2 B\), \(K=\lceil S\rceil\), \(a=\lceil\log_2(2U)\rceil\), and \(\theta=\sqrt{aK}/S\). Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). For \(Y=\exp(CQ_N)\) with fixed \(C>0\), \(S\asymp Y\) and \(\theta\asymp\sqrt{(\log N)/Y}\).

On each \(2B\)-grid take a bounded reading \(Z_B(j)\), real or complex with modulus at most one. It can use the label \(j\), the input and fresh or shared randomness. Write \(v_B(j)=\mathbb E Z_B(j)\) for the **actual source** and normalize the DFT by \(1/(2B)\). The sufficient condition is
\[
 \frac1S\sum_B\log_2 B\,|\widehat v_B(1+s)|\ \ge\ 12\theta .
\]
No phase alignment between primes is required. This replaces the constant-precision model at every grid in the [fixed-width calculation](rational-width-parity-and-factor-residues.md). If each fresh whole batch is available at expected quarter cost, the condition gives a classical expected quarter-cost factorization. Polynomial work in \(Y,\log N\) per reading also suffices, since there are fewer than \(4Y^2\) readings up to an absolute constant. Scope includes every attempted batch and verification of the output. Obtaining the displayed correlation for every input is a premise.

## Decoding measured words

First fix an entire realized batch \(z_B\). For each \(v\bmod B\), lift \(1+v\bmod B\) to its unique odd index \(k_v\bmod 2B\); the true \(1+s\) is odd. Put \(A_B(v)=|\widehat z_B(k_v)|\). Parseval gives \(\sum_v A_B(v)^2\le1\). Assign an integer multiplicity
\[
  0\le m_{B,v}\le K A_B(v),\qquad m_{B,v}\ge K A_B(v)-2 .
\]
A conservative approximation with absolute accuracy \(1/(4K)\), shifted downward by that accuracy and rounded down, suffices.

Use degree \(d=\lceil K\sqrt{K/a}\rceil\). For each listed residue impose the divisibilities \(P^{[i]}(v)=0\bmod B^{m_{B,v}-i}\) for \(0\le i<m_{B,v}\), on the integer coefficients of a polynomial of degree at most \(d\). Here \(P^{[i]}(v)\) is the coefficient of \(t^i\) in \(P(v+t)\). Their total lattice index has logarithm at most
\[
 \sum_{B,v}\log_2 B\,m_{B,v}(m_{B,v}+1)/2\le K^2 S.
\]
Every integer \(x=v\bmod B\) then has \(B^{m_{B,v}}\mid P(x)\), by the same Taylor expansion. The interpolation is the classical soft-decision CRT construction. [Guruswami, Sahai and Sudan](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf) · [Earlier application to short rays](short-ray-training-law-and-noisy-residue-masks.md)

Scale coefficient \(i\) by \(U^i\). The determinant gains \(U^{d(d+1)/2}\). A first LLL vector gives a nonzero polynomial whose value at any \(|x|\le U\), when nonzero, satisfies
\[
 \log_2 |P(x)|\le \tfrac12\log_2(d+1)+d/4+K^2 S/(d+1)+(d/2)\log_2 U
 <4K\sqrt{aK}
\]
when \(K\ge a\ge2\). On the other hand, if the measured weighted target amplitude exceeds \(6\theta\), the divisibility at \(s\) has logarithm at least \(K\sum_B\log_2 B\,A_B(s)-2S>4K\sqrt{aK}\). Thus \(P(s)=0\) over the integers. List its integer roots and check the square discriminant and divisibility for each. The congruences can be intersected by integer lattice basis operations. The lattice contains \((\prod_B B^K)\mathbb Z^{d+1}\) before coefficient scaling, so a reduced integer basis can be kept at polynomial bit length in \(Y,\log N\). The dimensions, all moduli, transforms and polynomial root listing fit the same budget.

For the random batch, convexity of the complex absolute value makes the expected measured target amplitude at least the corresponding amplitude of the mean words. The measured score lies in \([0,1]\). Consequently the \(12\theta\) premise ensures probability at least \(6\theta\) of exceeding \(6\theta\), even with arbitrary dependence within a batch. Independent new batches and verification then give expected \(O(1/\theta)\) attempts, still within the quarter budget. A verified proper factor produced by any earlier operation can be used directly. This statistical argument does not promote an arithmetic source conditioned on an unpriced event to an available batch.

## Two actual readings

At numerator \(j\bmod B\) let \(k=\lfloor (j\bmod B)N/B\rfloor\) and \(J(k)=(k/N)\). I tested \(J(k)\) and the adjacent product \(J(k)J(k+1)\), in each case modulating by \((-1)^j\) on the doubled grid. Both words have polynomial bit cost per labelled site, without a factorization. For a check put \(r=(jN)\bmod B\). Because \(Bk\equiv-r\bmod N\), their unmodulated values are exactly \(J(-B)J(r)\) and \(J(-1)J(r)J(B-r)\). Zero symbols are included.

As a scale comparison the explicit complex word \((-1)^j\exp(2\pi i j^2/B)\) has magnitude \(1/\sqrt B\) at every odd Fourier index. Indeed squaring the absolute Gauss sum and changing variables to the difference of the two indices leaves only the zero difference after summing a complete linear character. This signal is equally strong at every candidate. In the scoring experiment the two actual Jacobi words tracked this scale. Their addresses and values are generated from \(N\); the supplied factors enter only to identify the frequency at which to score them.

The [reproducible computation](score_labelled_rational_grids.py) gives the log-weighted mean absolute amplitudes. The comparison column uses the flat chirp above. The sufficient threshold is asymptotic and one-sided. A small score on finitely many inputs is an experimental finding.

| Input bits | \(Y\) | Single | Adjacent product | Flat comparison |
|---:|---:|---:|---:|---:|
| 201 | 512 | 0.032774 | 0.026001 | 0.036480 |
| 201 | 2,048 | 0.016747 | 0.014023 | 0.018293 |
| 201 | 8,192 | 0.008137 | 0.007120 | 0.009152 |
| 201 | 32,768 | 0.004043 | 0.003633 | 0.004579 |
| 196 | 512 | 0.029855 | 0.025191 | 0.036480 |
| 196 | 2,048 | 0.016437 | 0.013284 | 0.018293 |
| 196 | 8,192 | 0.008098 | 0.007081 | 0.009152 |
| 196 | 32,768 | 0.004062 | 0.003647 | 0.004579 |

There is also a precise limit to a proposed purely local guarantee. For fixed \(N=c\bmod B\ne0\), the values \(x+c/x\) occupy at least \((B-1)/2\) distinct residues as \(x\) runs through the units. Each quadratic has at most two roots. For any one bounded word chosen using only this class, Parseval puts at least one compatible target at amplitude at most \(\sqrt{2/(B-1)}\). This addresses worst-case guarantees at one grid. It leaves open joint arithmetic across the primes, use of the full integer \(N\), and stronger public readings.
