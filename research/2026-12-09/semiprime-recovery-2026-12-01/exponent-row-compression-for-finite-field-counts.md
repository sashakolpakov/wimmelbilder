# Exponent-row compression for finite-field counts

A written polynomial with few distinct exponent rows admits an exact compression of its ambient variables. The fibers are explicit on both the torus and affine space. Combining this compression with a uniform single-count algorithm gives a classical small-state interface. A reduction of the desired integer statistic into this interface at all-input \(L_N[1/4,O(1)]\) cost remains missing.

Let \(K_0=\mathbb F_q\), \(q=p^a\), be supplied by an irreducible degree-\(a\) polynomial over \(\mathbb F_p\). The input is a written sum
\[
 f(x)=\sum_{j=1}^{s} c_j\prod_{i=1}^{n}x_i^{A_{ij}},
 \qquad c_j\in K_0,\quad A\in\mathbb Z^{n\times s}.
\]
Coefficients, binary exponents, and the field presentation are charged inputs. Combine identical terms and delete zero coefficients first. Negative exponents are allowed only on the torus. Let \(C=\max(1,\max_{i,j}|A_{ij}|)\). The identically zero and constant cases are directly countable.

## Equal rows and exact fibers

Partition the coordinates with nonzero exponent row into classes \(I_1,\ldots,I_k\) of identical rows. Let \(k_\ell=|I_\ell|\), let \(v_\ell\) be their common row, and let \(n_0=n-\sum_\ell k_\ell\) count zero rows. Define
\[
  Y_\ell=\prod_{i\in I_\ell}x_i,\qquad
  F(Y)=\sum_j c_j\prod_{\ell=1}^{k}Y_\ell^{(v_\ell)_j}.
 \tag{1}
\]
Then \(f(x)=F(Y)\). Row comparison constructs (1) in polynomial bit work in the written input. It leaves at most \(s\) terms and exponent entries of magnitude at most \(C\); it does not expand an arithmetic circuit.

On \((K_0^\times)^n\), the map to \(Y\in(K_0^\times)^k\) is surjective with every fiber of size \((q-1)^{n-k}\). In a class of size \(k_\ell\), choose its first \(k_\ell-1\) coordinates arbitrarily and solve uniquely for the last one; zero rows contribute free coordinates. Consequently
\[
 \#\{x\in(K_0^\times)^n:f(x)=0\}
   =(q-1)^{n-k}\#\{Y\in(K_0^\times)^k:F(Y)=0\}.               \tag{2}
\]
There is no root extraction, multiplicative generator, or factorization of \(q-1\) in this change of variables.

If all exponents are nonnegative, the same map works on affine space. For one class its fibers have sizes
\[
 a_\ell=(q-1)^{k_\ell-1}\quad\text{at every }Y_\ell\ne0,
 \qquad b_\ell=q^{k_\ell}-(q-1)^{k_\ell}
       \quad\text{at }Y_\ell=0.                              \tag{3}
\]
Let \(F_J\) be obtained from \(F\) by setting \(Y_\ell=0\) for \(\ell\notin J\), and let \(Z_J\) count its zeros with all remaining coordinates nonzero. Then the exact affine count is
\[
 q^{n_0}\sum_{J\subseteq\{1,\ldots,k\}}
       \left(\prod_{\ell\in J}a_\ell\right)
       \left(\prod_{\ell\notin J}b_\ell\right)Z_J.             \tag{4}
\]
The empty support and constant restrictions are evaluated directly. This uses \(2^k\) supports, even when the original number of coordinates \(n\) is much larger. All scalar weights and the final count have \(O(n\log q+1)\) bits; binary powering and summation charge those bits.

## A sufficient rank-and-entry promise

The useful parameter \(k\) is the actual number of distinct nonzero rows, computed directly. A separate sufficient bound uses \(r=\operatorname{rank}_{\mathbb Q}(A)\):
\[
                           k\le(2C+1)^r-1.                 \tag{5}
\]
Indeed choose \(r\) independent columns spanning the column space. The entries of a row in those columns determine the entire row, because every other column is a rational linear combination of the selected columns. These selected entries lie in the integer box \([-C,C]^r\). At most one pattern is zero, and a row with all selected entries zero is the zero row. For nonnegative exponents the stronger bound \(k\le(C+1)^r-1\) follows in the same way. Computing the rational rank or finding the selected columns is not necessary to perform the row grouping.

Thus fixed \(r,C\) make the reduced number of variables constant, with an explicit bound. Rank alone, without either a row-pattern bound or an entry-size bound, does not yield that conclusion.

## Uniform classical cost

On the torus, multiply a Laurent \(F\) by \(\prod_{\ell=1}^kY_\ell^C\). This is nonzero everywhere on the torus, preserves its zeros, retains at most \(s\) terms, and yields an ordinary polynomial of degree at most \(2Ck\). In the affine case \(F\) already has degree at most \(Ck\). Put \(d=\max(1,2Ck)\) when \(k\ge1\).

Lauder–Wan Proposition 36 with extension index one counts torus zeros in dimension \(v\) and degree \(d\) in
\[
 \widetilde O\!\left(a^{3v+7}v^{3v+5}d^{3v}p^{2v+4}\right)
\]
bit operations, with an explicit field and coefficient input; no smoothness promise is needed. Apply it once for (2), or to the at most \(2^k\) restricted polynomials in (4). Allowing the dimension-dependent constants in the proof gives the common bound
\[
 \operatorname{poly}(\text{written input size},n,a,\log p)
   +\widetilde O\!\left(
        2^{O(k)}a^{3k+7}k^{3k+5}d^{3k}p^{2k+4}\right).       \tag{6}
\]
Coefficient-array expansion, if used, costs at most \((d+1)^k\) field entries and is absorbed. [Primary source, Proposition 36 and §6.4](https://arxiv.org/pdf/math/0612147)

For fixed \(p,r,C\), (5)–(6) are polynomial in the written input size, \(n\), and \(a=\log_p q\), and compute the exact count. For a family indexed by the integer \(N\), define \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). If the input construction, writing, and scalar-recovery work cost \(\exp(O(Q_N))\), \(n,s,a\) have polynomial size in \(\log N\), and \(p\) is fixed, a sufficient additional condition is
\[
 k\bigl(\log(a+1)+\log(k+1)+\log(C+1)\bigr)=O(Q_N).          \tag{7}
\]
For variable characteristic add \(k\log p\) and the field construction to the bill. Formula (7) uses the computed \(k\), not the possibly much larger upper bound (5). The polynomial input-cost term in (6) is charged separately. A known normalization of a desired integer statistic must also be supplied and evaluated exactly.

## Binary additive phases

For \(q=2^a\), write \(\psi(t)=(-1)^{\operatorname{Tr}(t)}\). The same fiber formulas apply to sums of \(\psi(f(x))\): replace each zero count \(Z_J\) in (4) by \(S_J=\sum_{Y\in(K_0^\times)^J}\psi(F_J(Y))\). The torus formula (2) likewise holds for the corresponding signed sums.

These scalar sums also have an exact point-count implementation. If
\[
 T_J=\#\{(Y,Z):Y\in(K_0^\times)^J,\ Z\in K_0,\
                          Z^2+Z=F_J(Y)\},
\]
then \(S_J=T_J-(q-1)^{|J|}\), because a binary Artin–Schreier fiber has two points for trace zero and no points for trace one. Count the \(Z=0\) and \(Z\ne0\) parts separately, using respectively at most \(|J|\) and \(|J|+1\) torus variables. For a Laurent phase clear only the \(Y\) denominators; multiplying by \(\prod Y_\ell^C\) preserves the equation on that torus and gives total degree at most \(2Ck+2\). The affine case uses the nonnegative-exponent fiber weights already specified.

Thus (6) applies with dimension \(k+1\), degree at most \(2Ck+2\), and at most \(2^{k+1}\) calls. This is an exact integer calculation. Its sufficient budget is (7) with \(k+1\) in place of \(k\), together with the same input and output charges. It does not evaluate a complex Gauss phase or remove a required integer-recovery normalization.

## What the quantum approximation theorem supplies

Maeda–Yano's Theorem 1.2 fixes augmented support rank \(\rho\) and entry bound. Its torus-count error is \(\epsilon q^{n+s/2-\rho}\). Proposition 3.2 gives classical Smith preprocessing and character-index sampling, but its generator finding and Gauss-product observations use quantum circuits. Theorem 3.3 charges \(\epsilon_B^{-2}\), with \(\epsilon_B=\min(1,\epsilon/B_U)\) and \(B_U=\prod_i\gcd(d_i,q-1)\) from the Smith invariants. [Primary paper, Theorems 1.2 and 3.3, Proposition 3.2](https://arxiv.org/pdf/2608.23929)

The bounded-support promise also bounds \(r\le\rho\), so (5) gives a distinct classical exact algorithm in fixed characteristic. This does not make the complex Gauss observation classical or change the quantum theorem's variable-characteristic cost. To recover an integer statistic from a count \(Z=\alpha+\beta T\), an approximate count must have error below \(|\beta|/2\); the stated quantum accuracy therefore requires \(\epsilon q^{n+s/2-\rho}<|\beta|/2\). No guard precision or normalization is free.

The current packed multiplication phases have no established all-input encoding satisfying (7). The compression proves a sufficient paid interface and exact fibers; it gives neither an algorithm lower bound for other encodings nor a smaller substitute complexity goal. No numerical fixture was run.
