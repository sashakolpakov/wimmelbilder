# Weighted divisor coefficients and singleton primes

One supplied untwisted coefficient \(\sigma(N)=\sum_{d\mid N}d\) suffices for complete factorization by Bach, Miller and Shallit's randomized polynomial-time theorem. Thus exact evaluation of this fixed coefficient at an unfactored index is a sufficient source for the classical quarter-exponential target. The alternative receiver below uses variable quadratic character coefficients at the original index. It gives an explicit way to isolate and read a prime, including at repeated multiplicity. [Bach, Miller and Shallit, Theorem 2](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=1) · [Dirichlet convolution for unit counts](quadratic-unit-counts-from-batched-character-prefixes.md)

For odd \(N>1\), a written unit \(v\bmod N\), and the Jacobi symbol on odd denominators, define
\[
                  B_v(N)=\sum_{d\mid N} d(v/d).
                  \tag{1}
\]
The evaluator's input length is \(O(\log N)\), with \(v\) reduced to \(1,\ldots,N-1\). Its answer can be signed. The bound \(|B_v(N)|\le N\tau(N)\le N^2\) means a residue modulo \(2N^2+1\) suffices by centered recovery.

For \(v=1\), one exact value \(B_1(N)=\sigma(N)\) at the original index is enough for the cited theorem. Theorem 5 gives a split probability at least \(1/[32(a+1)]\) for some integer \(a\le\log_2 N\) on a composite input. Sweep the possible \(a\) and repeat with independent randomness. This costs expected polynomial bit work for a certified split. The splitter also accepts a supplied positive multiple of \(\sigma(N)\), with the written length of the multiple charged. [Bach, Miller and Shallit, Theorem 5](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7)

The coprime refinement keeps the components as products of whole prime powers. For each such component \(M\), multiplicativity gives \(\sigma(M)\mid\sigma(N)\), so the same supplied multiple is reused without further coefficient queries. Exact gcd and integer-root tests, followed by deterministic primality and product verification, give a Las Vegas receiver for the complete factorization including exponents. The paper also deduces the four-square corollary. For odd \(N\), the exact coefficient \(r_4(N)=[q^N](\sum_{j\in\mathbb Z}q^{j^2})^4=8\sigma(N)\) suffices. Strip powers of two before applying the odd-index version. A uniform target-cost evaluator for these sufficient sources remains to be supplied. [Bach, Miller and Shallit, coprime refinement and four-square corollary](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=8)

## Exact singleton receiver

In the proof only, write \(N=\prod_p p^{e_p}\), and put \(S_e(z)=\sum_{j=0}^e z^j\). Multiplicativity of the Jacobi symbol gives
\[
                  B_v(N)=\prod_{p\mid N} S_{e_p}(p(v/p)).
                  \tag{2}
\]
Both the even and odd power sums are positive and their difference is \(S_e(-p)=(1-(-p)^{e+1})/(1+p)\ne0\). Consequently
\[
                 R_p=\frac{S_{e_p}(p)}{|S_{e_p}(-p)|}>1 .
                 \tag{3}
\]

Take \(E=\lceil\log_2N\rceil\), let \(D=2^k\) be the first power of two at least \(8E\), and sample \(k\) independent uniform units \(u_1,\ldots,u_k\bmod N\). For each \(b\in\mathbb F_2^k\), query \(B_{a_b}(N)\), where \(a_b=\prod_j u_j^{b_j}\bmod N\). The unobserved signature of \(p\) is \(s_p\in\mathbb F_2^k\) with \((u_j/p)=(-1)^{s_{p,j}}\). For each nonzero \(\sigma\in\mathbb F_2^k\), form
\[
    W_\sigma=\prod_{b\in\mathbb F_2^k}|B_{a_b}(N)|^{(-1)^{\sigma\cdot b}}
       =\left(\prod_{\substack{p\mid N\\s_p=\sigma}}R_p\right)^{D/2}.
                  \tag{4}
\]
The \(p\)-factor of \(|B_{a_b}(N)|\) is \(|S_{e_p}(-p)|R_p^{(1+(-1)^{s_p\cdot b})/2}\). The constant exponent cancels against every nonzero Walsh sign. Orthogonality retains \(D/2\) precisely at signature \(\sigma\).

Reduce the fraction \(W_\sigma\), and take exact positive integer \((D/2)\)-th roots of its numerator and denominator. These roots exist by (4). Denote their ratio by \(V_\sigma\). Skip \(V_\sigma=1\). Otherwise test
\[
                  q_\sigma=\left\lfloor\frac{V_\sigma+1}{V_\sigma-1}\right\rfloor
                  \tag{5}
\]
and accept only \(1<q_\sigma<N\) dividing \(N\).

For a singleton signature, \(V_\sigma=R_p\), and (5) returns \(p\). The ratio before flooring is the larger of the even and odd power sums divided by the smaller. If \(e=2m+1\), the odd sum is exactly \(p\) times the even sum. If \(e=2m\ge2\), set \(J=\sum_{j=0}^{m-1}p^{2j}\). The even sum is \(1+p^2J\), the odd sum is \(pJ\), and their ratio is \(p+1/(pJ)<p+1\). This covers every multiplicity. The divisibility test certifies any accepted answer when several primes have the same signature.

The signatures are independent uniform binary words over the distinct prime divisors of \(N\), since the Legendre signs of each uniform unit are independent by CRT. For a chosen prime, the chance that its signature is nonzero and distinct from all other signatures is \((1-1/D)^{\omega(N)}\ge 1-E/D\ge7/8\). On an odd composite each prime factor is proper, including when \(N\) is a prime power. Test every nonzero signature and start a fresh trial if no split verifies.

## Bit cost and coefficient access

Uniform unit rejection uses at most \(1+\omega(N)\) draws on average. The \(j\)-th distinct prime is at least \(j+1\), so \(\varphi(N)/N=\prod_{p\mid N}(1-1/p)\ge1/(1+\omega(N))\). A trial uses \(D=O(\log N)\) coefficient queries, always at index \(N\). Each product in (4) has numerator and denominator lengths \(O(D\log N)\) before cancellation. Gcd reduction, integer roots by binary search with comparison of integer powers, and the candidate tests take polynomial bit work. Evaluating all \(D\) products separately is already polynomial in \(\log N\).

Strip powers of two, test primality at each remaining node, and recurse on a certified proper divisor and quotient. Use the current odd index for \(N\) and \(E\) in each trial. The number of nodes is \(O(\log N)\), and the expected number of trials per split is bounded by \(8/7\). A uniform evaluator that always returns the exact coefficient (1) or its exact stated residue, with \(L_N[1/4,O(1)]\) expected bit cost for every written unit \(v\), would yield Las Vegas factorization at the same expected scale.

For a receiver that uses only the original odd index, take the first \(D\ge8E^2\). By a union bound all prime signatures are nonzero and pairwise distinct with probability at least \(7/8\). On this event the candidate list contains every prime. Test the candidates for divisibility and primality, recover their exponents by repeated exact division, and verify the complete prime-power product. Repeat with fresh units until this verification passes.

The arithmetic coefficient has the ordinary Lambert series expression
\[
  [q^N]\sum_{\substack{d\ge1\\d\ {\rm odd}}}
    d(v/d)\frac{q^d}{1-q^d}=B_v(N).
                  \tag{6}
\]
Each Jacobi value and each summand has a compact description. Extracting the coefficient at an unfactored composite index is the source requirement. Any identification with character Eisenstein coefficients must also pay for the written parameter \(v\), whose character conductor can grow with \(N\). A fixed-level complexity estimate or a bound polynomial in the numerical level would leave the required uniform bit cost unproved.

The fixed check used eight small odd composites and 24 seed tables, including deliberate zero signatures and collisions. Direct divisor enumeration verified 2,016 signed coefficients, of which 464 were negative. All 1,992 nonzero-frequency products gave the predicted exact rational roots. Nineteen singleton readings recovered the correct verified prime, including six at even exponent. All six nonsingleton candidates in this check were rejected by divisibility. The supplied small factorizations were used only to check the arithmetic.

## Dirichlet power shifts

Write \(*\) for Dirichlet convolution on odd indices, \(\mathbf e\) for its unit at index one, and \(\Psi_jF\) for the arithmetic function supported on perfect \(j\)-th powers with \((\Psi_jF)(m^j)=F(m)\). Over \(\mathbb F_\ell\), for a prime \(\ell\),
\[
                              F^{*\ell}=\Psi_\ell F .
\]
Cyclic rotation of the \(\ell\) factors cancels all size-\(\ell\) orbits in each convolution coefficient. Fixed tuples have all factors equal to \(m\) with \(m^\ell=n\), and \(F(m)^\ell=F(m)\). This is a multiplicative index operation. Frobenius in an ordinary \(q\)-series instead multiplies the additive exponent by \(\ell\).

Functions supported on nonsquarefree integers form a convolution ideal \(I\). All \(\Psi_j F\) with \(j\ge2\) reduce to \(F(1)\mathbf e\) modulo \(I\), and \(F^{*\ell}\equiv\mathbf e\) if \(F(1)=1\). Put \(\eta=\mathbf1*\chi\) with \(\chi(n)=(a/n)\). The unit-count recurrence gives \(K_a=\operatorname{id}*\eta^{-1}*\delta\) with \(\delta-\mathbf e\) supported on nonsquarefree indices. Hence
\[
         K_a(n)\equiv\bigl(\operatorname{id}*\eta^{*(\ell-1)}\bigr)(n)
                       \pmod\ell
         \qquad(n\text{ squarefree}).
\]
The power shifts disappear, but the expression retains a mixed coefficient at \(n\). The Frobenius identity itself gives no rule for evaluating that coefficient from the individual point values. [Unit-count recurrence](quadratic-unit-counts-from-batched-character-prefixes.md)

## Unweighted coefficients at powers of the input

Fix an odd output prime \(\ell\ge5\) and any character modulus \(L\), enlarging it to a multiple of \(8\ell\). Choose units \(u,v\bmod L\) with residues \(2,2^{-1}\bmod\ell\) and \((2/u)=+1,(2/v)=-1\), respectively. These signs are set independently modulo eight. Set \(w=(uv)^{-1}\bmod L\). Dirichlet's theorem realizes \(u,v,w\) and \(u^{-1},v^{-1},w^{-1}\) by distinct-prime triples, giving two squarefree inputs both one modulo \(L\). The three classes in each triple are distinct modulo \(\ell\).

For every character \(\kappa\bmod L\) and every integer \(j\ge0\), the unweighted coefficient \(\sum_{d\mid N^j}\kappa(d)\) is the product of \(S_j(\kappa(p))\) over the three primes. Inverting all three classes preserves this product since \(S_j(z^{-1})=z^{-j}S_j(z)\) and \(\prod_p\kappa(p)=1\). Yet \(K_2(N)\bmod\ell\) is zero on the first triple and \(-3\) on the second. The split prime's factor changes from \(2-2\) to \(2^{-1}-2\) while the other factors on the second triple are \(2\) and one. This equality of unweighted coefficient data holds at every power index for every character of the fixed modulus. It leaves open algorithms using the full numerical input or variable weighted queries. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)
