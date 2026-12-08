# Composite theta coefficient source interface

On distinct-prime semiprimes, one coefficient of the fixed four-square theta series at precision \(128\) gives the null-conic parity in every residue class. In the class \(N\equiv5\bmod8\), the two-square series also gives it at precision \(32\). The cited coefficient algorithm requires the index in factored form for both series. [Null-conic parity](orbit-parity-of-the-binary-norm-count.md) · [Earlier coefficient interface check](even-character-acquisition-at-the-half-input-shift.md#a-two-correlation-benchmark-for-acquisition)

Write \(\vartheta(q)=\sum_{y\in\mathbb Z}q^{y^2}\) and \(r_j(n)=[q^n]\vartheta(q)^j\). For odd \(n\), the Jacobi identities give
\[
 a(n)=r_2(n)/4=\sum_{d\mid n}\chi_{-4}(d),\qquad
 b(n)=r_4(n)/8=\sigma_1(n).
\]
These are coefficients of the fixed theta series at level four, of respective weights one and two before dividing the nonconstant coefficients by their displayed normalization. On squarefree \(n>1\), \(a(n)=2^{\omega(n)}\) if every prime is one modulo four, and is zero otherwise. In particular \(a(n)\bmod4\) is publicly evaluable on squarefree inputs by primality testing and the residue modulo four. If \(N=pq\equiv5\bmod8\) has distinct primes, \(a(N)=4\) for the pair \(\{1,5\}\bmod8\) and is zero for \(\{3,7\}\bmod8\). The next residue is \(a(N)\bmod8\), or \(r_2(N)\bmod32\). At a squarefree index with at least three prime factors, that same residue is zero and supplies no parity there. [Bruin, §6.3](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=16)

For a distinct-prime semiprime \(N\), put \(s(N)=\#\{p\mid N:p\equiv5\bmod8\}\bmod2\). The identity \(b(N)=(p+1)(q+1)\) gives this complete table:

| \(N\bmod8\) | Test for \(s(N)=1\) |
| --- | --- |
| \(1\) | Never |
| \(3\) | \(b(N)\equiv0\bmod16\) |
| \(5\) | \(b(N)\equiv4\bmod8\) |
| \(7\) | \(b(N)\equiv8\bmod16\) |

Indeed, the two possible residue pairs in class three are \(\{1,3\}\) and \(\{5,7\}\), giving \(v_2(b(N))=3\) and at least four. In class five the pairs are \(\{1,5\}\) and \(\{3,7\}\), with valuations two and at least five. In class seven they are \(\{1,7\}\) and \(\{3,5\}\), with valuations at least four and three. In class one the two residues agree, so the number in class five is even. This table gives a single fixed level and weight at which a paid composite coefficient residue would suffice for all distinct-prime residue pairs. The residue \(b(n)\bmod4\) is already public on squarefree inputs, since a composite has at least two even factors \(p+1\) in its divisor sum. Direct divisor sums checked both identities and the table on eight fixed small inputs.

## What the coefficient algorithms take as input

Bruin's Theorem 1.1 fixes \(n_0\), takes a squarefree level factor \(n_1\) coprime to \(n_0\), a weight \(k\), a coefficient field given by a multiplication table, a normalized eigenform at level \(n_0n_1\) specified by initial \(q\)-coefficients through \(k\,d(\Gamma_1(n_0n_1))\), and the coefficient index in factored form. Here \(d(\Gamma)=[\mathrm{SL}_2(\mathbb Z):\{\pm1\}\Gamma]/12\). Its expected polynomial time assumes the Riemann hypothesis for number-field zeta functions. Theorem 6.5 specializes to the number of representations as a sum of an even number of squares, and still takes the index in factored form. The initial \(q\)-data are constant-size for the two fixed series here. Raising the level or weight would require accounting for the actual level, weight and initial coefficient data. [Bruin, Theorems 1.1 and 6.5](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=2)

The prime-index Galois-representation route gives prime Frobenius data. To assemble a composite coefficient by Hecke multiplicativity and prime-power recurrences one needs the primes and exponents of the index. For the particular Eisenstein coefficients above the prime-index values are already \(1+\chi_{-4}(p)\) and \(1+p\). A direct \(T_N\) calculation acts at index \(N\), but its first positive \(q\)-coefficient is the original \(N\)-th coefficient. Using the standard \(q\)-expansion formula directly therefore requires that coefficient among its input data. This leaves open a different direct implementation of \(T_N\) on a small space. [Bruin, §2.2 and Remark 1.3](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=3)

Directly producing the \(q\)-series through \(q^N\) keeps \(N+1\) coefficients even at fixed precision. To obtain \(r_2(N)\bmod32\) the truncation can be squared modulo \(32\), and to obtain \(r_4(N)\bmod128\) it can be squared twice modulo \(128\). Packed convolution gives \(\widetilde O(N)\) bit work including the dense coefficient initialization. For a single two-square coefficient, enumerating one coordinate through \(\lfloor\sqrt N\rfloor\) and testing the complementary square gives the elementary \(O(\sqrt N\operatorname{poly}(\log N))\) alternative. The reductions from the informative residues to the parity are paid. Acquiring those residues for an unfactored composite index remains open at the required time bound.
