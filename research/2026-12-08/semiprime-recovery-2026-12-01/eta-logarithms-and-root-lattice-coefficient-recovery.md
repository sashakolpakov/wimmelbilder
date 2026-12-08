# Eta logarithms and root-lattice coefficient recovery

For each odd prime \(\ell\), the residue \(\sigma(N)\bmod\ell\) follows from one \(A_{\ell-1}\) theta coefficient at index \(N\) and precision \(\ell^2\), including when \(\ell\mid N\). At higher precision, ordinary and index-\(\ell\) sublattice coefficients at the same index suffice. These transfers specify coefficient sources that would preserve the quarter-exponential factoring bound if acquired at that cost. [Factorization from exact \(\sigma(N)\)](weighted-divisor-coefficients-and-singleton-primes.md) · [Analytic extraction of fixed Eisenstein coefficients](ramanujan-rows-and-eisenstein-coefficient-extraction.md)

## The integral eta logarithm

Write \(P(q)=\prod_{j\ge1}(1-q^j)\) and \(H_\ell(q)=P(q)^\ell/P(q^\ell)\). Frobenius gives \(H_\ell=1+\ell U\) for \(U\in q\mathbb Z[[q]]\). The formally defined logarithm divided by \(\ell\) satisfies
\[
 L_\ell(q):=\ell^{-1}\log H_\ell(q)\equiv U(q)\pmod\ell .           \tag{1}
\]
Indeed, the term of order \(j\ge2\) has scalar valuation \(j-1-v_\ell(j)\ge1\) since \(\ell\) is odd. The coefficient of \(\log P(q)\) at \(n\ge1\) is \(-\sigma(n)/n\) by expanding the logarithm of each factor. At \(N=\ell^v m\), \(\ell\nmid m\), this gives
\[
 [q^N]L_\ell=-\frac{\sigma(N)-\mathbf1_{\ell\mid N}\sigma(N/\ell)}{N}
             =-\frac{\sigma(m)}m .                               \tag{2}
\]
Include \(\sigma(N/\ell)\) only when \(N/\ell\) is integral. At \(v\ge1\) the numerator is \(\ell^v\sigma(m)\) by multiplicativity. Also \(\sigma(N)\equiv\sigma(m)\pmod\ell\), so \([q^N]H_\ell\bmod\ell^2\) suffices for the first residue of \(\sigma(N)\).

## The integer norm coefficient

Let \(\zeta=e^{2\pi i/\ell}\) and \(T(z,q)=\sum_{x\in\mathbb Z}z^x q^{x^2/2}\). By the Jacobi triple product,
\[
 T(z,q)=P(q)\prod_{j\ge1}(1+z q^{j-1/2})(1+z^{-1}q^{j-1/2}).
\]
Multiplying the translates \(z\mapsto\zeta^j z\) for \(0\le j<\ell\) gives \(H_\ell(q)T(z^\ell,q^\ell)\), using \(\prod_{j=0}^{\ell-1}(1+\zeta^j t)=1+t^\ell\). Taking the constant term in \(z\) gives
\[
 H_\ell(q)=
   \sum_{\substack{x\in\mathbb Z^\ell\\\sum_j x_j=0}}
       \zeta^{\sum_j jx_j}q^{\frac12\sum_jx_j^2}.                  \tag{3}
\]
Each formal coefficient in \(q^{1/2}\) has finite Laurent support in \(z\), and the sum-zero condition makes its surviving exponent integral. [Jacobi triple product, DLMF (20.5.9)](https://dlmf.nist.gov/20.5.E9)

Let \(R_\ell(N)\) count these vectors of norm \(N>0\) with the phase omitted. Cyclic rotation preserves the phase because its exponent changes modulo \(\ell\) by \(\sum_j x_j=0\). The action is free: \(\ell\) is prime, and a vector fixed by a nonidentity rotation would be constant, hence zero. After dividing by \(\ell\), the twisted coefficient is one phase per orbit, and the ordinary coefficient is the number of orbits. Reduce the phases modulo \((1-\zeta)\), using \(\mathbb Z[\zeta]/(1-\zeta)\cong\mathbb F_\ell\). Both divided coefficients are integers, so the resulting congruence, together with (1) and (2), is
\[
       \boxed{\ \sigma(N)\equiv
              -\frac{N}{\ell^{v_\ell(N)}}\,\frac{R_\ell(N)}{\ell}
                   \pmod\ell\ } .                                \tag{4}
\]
Both divisions in (4) take place over the integers before reduction. In particular the query for \(R_\ell(N)\) needs precision \(\ell^2\).

In coordinates \(x_0=-\sum_{j=1}^{\ell-1}x_j\), the lattice has Gram matrix \(I+J\), with \(J\) the all-ones matrix, and norm \((x^{\mathsf T}(I+J)x)/2\) in the independent coordinates. Its determinant is \(\ell\), and the inverse \(I-J/\ell\) shows that its even level is \(\ell\). For \(\ell=3\) the form is \(x^2+xy+y^2\), whose ordinary coefficient is \(6\sum_{d\mid N}\chi_{-3}(d)\). This agrees with the binary norm normalization. [Hexagonal theta coefficient](prime-power-periods-and-quadratic-unit-count-coefficients.md#a-squarefree-identity-at-precision-three)

To reconstruct exact \(\sigma(N)\) by CRT, take odd primes \(\ell\) until their product exceeds \(N^2\ge\sigma(N)\). Primes \(\ell=O(\log N)\) suffice. For an elementary size bound, \(\binom{2h}{h}\) divides \(\operatorname{lcm}(1,\ldots,2h)\), since each prime-power floor difference in its valuation is zero or one. The logarithm of the lcm is therefore at least \(2h\log2-\log(2h+1)\). Prime powers beyond the first contribute at most \(\sqrt{2h}\log(2h)\) to that logarithm, so the product of the primes grows exponentially in the cutoff. A sieve and the CRT use polynomial bit work in \(\log N\). Every query is at index \(N\), with rank at most \(O(\log N)\) and residue length \(O(\log\log N)\). The forms are uniformly specified by the rank through \(I+J\). A dense encoding can also be built at polynomial cost, but a source whose runtime is parameterized by the total dense input length would need a separate quarter-exponential accounting.

## Higher precision at a fixed prime

For \(i\ge1\), let \(C_i(N)\) count norm-\(N\) vectors in \(A_{\ell-1}^{\oplus i}\), and \(D_i(N)\) count the vectors with total phase exponent zero modulo \(\ell\) in the \(i\) copies of (3). Multiplication of coordinate labels by a unit modulo \(\ell\) permutes each block and multiplies the total phase exponent by a unit. All nonzero phase classes therefore have equal counts. Summing the roots of unity gives
\[
                 [q^N]H_\ell^i
                      =\frac{\ell D_i(N)-C_i(N)}{\ell-1}.          \tag{5}
\]
The phase condition defines an index-\(\ell\) sublattice. In independent coordinates its linear form has weights \(1,\ldots,\ell-1\) in each block. Choose a coordinate of weight one as the first basis vector \(e_1\). For the other weights \(w_j\), a basis of the sublattice is \(\ell e_1\) and the vectors \(e_j-w_j e_1\). Both forms have rank \(i(\ell-1)\) and are constructible in polynomial bit work in \(i,\ell\).

For output precision \(\ell^k\), put \(S_j=[q^N](H_\ell-1)^j\). Compute \(S_j\) by binomial expansion using (5) for \(i\le j\), with the \(i=0\) coefficient zero at \(N>0\). Since \(S_j\) is divisible by \(\ell^j\), the terms with \(j\ge2k+1\) in
\[
                 [q^N]L_\ell=\sum_{j\ge1}
                               \frac{(-1)^{j-1}S_j}{\ell j}
\]
vanish modulo \(\ell^k\). Indeed \(j-1-v_\ell(j)\ge(j-1)/2\) as \(j\ge\ell^{v_\ell(j)}\ge2v_\ell(j)+1\).

The queried counts need precision only \(\ell^{K}\), where \(K=k+1+\lfloor\log_\ell(2k)\rfloor\). The denominator \(\ell-1\) in (5) is a unit. For each \(\ell j\) in the logarithm, divide the residue by \(\ell^{1+v_\ell(j)}\) over the integers and invert the remaining unit modulo \(\ell^k\). This preserves the precision \(\ell^k\).

Multiplying (2) by \(-m\,\sigma(\ell^v)\) gives \(\sigma(N)\bmod\ell^k\). The prime-power correction and all arithmetic outside the \(O(k)\) count queries use polynomial bit work in \(k,\ell,\log N\). At fixed \(\ell=3\), take \(k=O(\log N)\) with \(\ell^k>N^2\). The largest queried rank is \(2k(\ell-1)\), the residue bit length is \(O(\log N)\), and every index is \(N\). The norm counts in (5) still need a uniform evaluator at the quarter-exponential bound.

## The partition and local-congruence interfaces

Using \(1/P(q)=\sum_{n\ge0}p(n)q^n\) and Euler's pentagonal formula, the direct logarithmic derivative instead gives
\[
 \sigma(N)=-\sum_{\substack{j\in\mathbb Z\\0<g(j)\le N}}
                  (-1)^j g(j)\,p(N-g(j)),
       \qquad g(j)=j(3j-1)/2.
\]
This literal sum uses \(\Theta(\sqrt N)\) partition coefficients, including \(p(N-1)\). Johansson's exact isolated-coefficient algorithm takes \(O(n^{1/2}\log^{4+o(1)}n)\) bit operations. An exact \(p(N-1)\) alone has \(\Theta(\sqrt N)\) bits. Computing exact partition outputs and then reducing their residues incurs that output cost. The identity above makes no lower-bound claim about a direct modular partition evaluator. [Euler's identities, DLMF §27.14(ii)](https://dlmf.nist.gov/27.14.ii) · [Johansson, (1.3) and Theorem 5](https://fredrikj.net/math/hrr.pdf#page=9)

An integer norm shell is stronger data than fixed local congruence counts. For example, fix a modulus \(M\) divisible by six. Choose distinct primes \(p,q\equiv1\bmod M\) and distinct primes \(r,s\equiv-1\bmod M\). The products \(pq,rs\) agree modulo \(M\), so all norm congruence counts modulo its divisors agree. Yet \(R_3(pq)=24\) and \(R_3(rs)=0\) by the hexagonal theta formula. The quotient \(R_3/3\bmod3\) separates them. Dirichlet's theorem supplies these primes for each fixed \(M\). This comparison concerns the fixed congruence counts. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)
