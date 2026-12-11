# Composite Jacobi products with a supplied cyclotomic orientation

LOCAL theoretical audit; no archive request and no arithmetic experiments. This treats a supplied orientation, separately from acquiring one. The construction is proved directly from the primary Lenstra–Silverberg theorem and elementary character identities. Tal's TR26-211 abstract motivates the interface; its PDF endpoint was inaccessible during this audit, so no uninspected theorem or composite-modulus extension from that paper is assumed.

## 1. Input and exact output

Let \(N>1\) be odd and squarefree. Supply an odd prime \(m\), prime to \(N\), and \(r\in\mathbb Z/N\mathbb Z\) with \(\Phi_m(r)=0\). Equivalently, \(r\) has order exactly \(m\) modulo every prime dividing \(N\); the equivalence follows because \(\Phi_m(1)=m\) and \(m\) is prime. In particular each such prime is \(1\bmod m\). No factorization of \(N\), or method to acquire \(r\), is an input to the algorithm below.

Put \(A=\mathbb Z[\zeta_m]\), with complex conjugation \(\zeta_m\mapsto\zeta_m^{-1}\), and \(\lambda=1-\zeta_m\). Choose \(a,b\not\equiv0\pmod m\) with \(a+b\not\equiv0\pmod m\). For \(1\le t<m\), define
\[
 I_t=(N,\zeta_m-r^t),\qquad
 e_t=\left\lfloor\frac{\langle at\rangle_m+\langle bt\rangle_m}{m}\right\rfloor\in\{0,1\},
 \qquad J=\prod_{t=1}^{m-1}I_t^{e_t},                 \tag{1}
\]
where brackets mean the representative in \(\{1,\ldots,m-1\}\). These are explicit integral ideals, obtained by integer lattice arithmetic. The ideals \(I_t\) are pairwise comaximal, their product is \(NA\), and \(\overline{I_t}=I_{m-t}\). Since \(e_t+e_{m-t}=1\),
\[
                         J\overline J=NA.              \tag{2}
\]

There is a deterministic algorithm, polynomial in the numerical \(m\) and \(\log N\), returning the unique \(j_N\in A\) such that
\[
       j_NA=J,\qquad j_N\overline{j_N}=N,\qquad
       j_N\equiv1\pmod{\lambda^2}.                    \tag{3}
\]
This is exact algebraic output, not an approximation or a probabilistic value. Its coefficients in the standard power basis have absolute value less than \(2\sqrt N\). Thus it is a polynomial-size dense output. If \(m\) itself fits the quarter-cost budget, this particular supplied-orientation operation does too.

## 2. Why the polarized ideal is principal

The following argument uses hidden primes only in the proof, never in the algorithm. For \(p\mid N\), let \(r_p=r\bmod p\) and let \(\chi_p:\mathbb F_p^\times\to\langle\zeta_m\rangle\) be characterized by
\[
       \chi_p(x)\bmod(p,\zeta_m-r_p)=x^{(p-1)/m}.
\]
Extend nontrivial characters by zero at zero, and define
\[
 j_p=\sum_{x\in\mathbb F_p}\chi_p(x)^{-a}\chi_p(1-x)^{-b}.
 \tag{4}
\]
The usual character orthogonality identity gives \(j_p\overline{j_p}=p\). For example it follows by expressing the sum as the quotient of the two nontrivial Gauss sums by the Gauss sum for their product; each Gauss sum has absolute value \(\sqrt p\). This holds at every complex embedding, and hence \(|\operatorname{Norm}_{\mathbb Q(\zeta_m)/\mathbb Q}j_p|=p^{(m-1)/2}\).

The precise ideal exponents in (1) can also be checked without a separate ideal-factorization algorithm. Modulo \(\mathfrak p_{p,t}=(p,\zeta_m-r_p^t)\), (4) reduces to
\[
 \sum_{x\in\mathbb F_p}x^{A_t}(1-x)^{B_t},\quad
 A_t=\frac{p-1}{m}(m-\langle at\rangle_m),\quad
 B_t=\frac{p-1}{m}(m-\langle bt\rangle_m).
\]
If \(e_t=1\), then \(A_t+B_t<p-1\), and this sum vanishes. If \(e_t=0\), then \(p-1<A_t+B_t<2(p-1)\); the sole surviving monomial has exponent \(p-1\), with coefficient
\(-(-1)^{p-1-A_t}\binom{B_t}{p-1-A_t}\ne0\bmod p\). Here \(B_t<p\), so the binomial is a unit. There are exactly \((m-1)/2\) indices with \(e_t=1\). The absolute norm just computed forces each corresponding ideal valuation to be exactly one and all others to be zero. Consequently
\[
       (j_p)=\prod_t\mathfrak p_{p,t}^{e_t},\qquad
       J=\left(\prod_{p\mid N}j_p\right).              \tag{5}
\]
Thus the principal generator in (5) has the supplied polarization \(N\).

The required algorithm is [Lenstra–Silverberg, *Testing Isomorphism of Lattices over CM-Orders*, Theorem 1.3, author manuscript p.2](https://arxiv.org/pdf/1706.07373). It takes an explicit CM-order, a fractional ideal and a positive element \(w\) with \(I\overline I=wA\); it deterministically decides and constructs a generator of that exact polarization in polynomial bit time. Apply it to \((A,J,N)\). All hypotheses, including existence, have now been verified. No maximal-order acquisition is needed: \(\mathbb Z[\zeta_m]\) is the known maximal cyclotomic order.

The complete input length is polynomial in \(m\) and \(\log N\). For instance, the quotient map at \(r^t\) gives a basis for \(I_t\) with entries of \(O(\log N)\) bits, and there are only \(m-1\) factors. Product-ideal HNF entries have bit length bounded by the logarithm of the index \(N^{(m-1)/2}\), up to the usual polynomial overhead for the basis arithmetic. The ring multiplication and conjugation tables also have polynomial size. LS therefore returns a dense generator \(\alpha\) in the asserted invoice.

## 3. Removing the global root-of-unity ambiguity

Two generators of \((J,N)\) differ by a unit \(u\) with \(u\bar u=1\). Every conjugate of \(u\) has absolute value one, so \(u\) is a root of unity. In this cyclotomic field the possibilities are exactly \(\pm\zeta_m^j\), \(0\le j<m\).

For each prime in (4),
\[
                         j_p\equiv-1\pmod{\lambda^2}. \tag{6}
\]
Indeed, write each character value as a power of \(\zeta_m=1-\lambda\). The constant contribution is \(p-2\equiv-1\pmod{\lambda^2}\), since \(m\mid p-1\) and \(m\in\lambda^{m-1}A\subseteq\lambda^2A\). The coefficient of \(\lambda\) vanishes modulo \(m\): summing the discrete exponents over \(\mathbb F_p\setminus\{0,1\}\) gives \((p-1)/m\) times \(0+\cdots+(m-1)\), which is a multiple of \(m\). This is only a proof of the congruence, not an algorithm requiring those exponents.

The residues of the \(2m\) roots \(\pm\zeta_m^j\) modulo \(\lambda^2\) are distinct. One may enumerate them and select the unique root \(\omega\) for which \(\omega\alpha\equiv1\pmod{\lambda^2}\). Existence follows from (5)–(6). The result is exactly
\[
                      j_N=\prod_{p\mid N}(-j_p).       \tag{7}
\]
In particular neither the parity of the number of input primes nor any factor of \(N\) is needed to fix the sign. This primary normalization is special to the stated odd-prime conductor and should not be silently substituted for the general-conductor orientation step in other Jacobi-sum algorithms.

Finally every complex conjugate of \(j_N\) has modulus \(\sqrt N\). If \(j_N=\sum_{i=0}^{m-2}c_i\zeta_m^i\), append \(c_{m-1}=0\). The cyclotomic trace identity gives
\[
 c_i=\frac{\operatorname{Tr}(j_N\zeta_m^{-i})-
                 \operatorname{Tr}(j_N\zeta_m^{-(m-1)})}{m},
\]
so \(|c_i|\le2(m-1)\sqrt N/m<2\sqrt N\), proving the output bound.

## 4. What this evaluates, and an exact matched-index mismatch

The acquired element is the oriented product (7). It is not automatically a coefficient at the composite index \(N\). Its displayed reductions have a completely synchronized zero pattern:
\[
 \gcd\bigl(j_N(r^t),N\bigr)=
 \begin{cases}N,&e_t=1,\\1,&e_t=0.\end{cases}           \tag{8}
\]
This follows from the exact ideals (1), and persists under every global root-of-unity twist. Complex conjugation exchanges the quotient at \(r^t\) with the quotient at \(r^{-t}\); it does not fix the supplied quotient. Thus this is not the native marked involution setting in which a relative norm-one unit automatically reduces to a root of one.

There is a concrete mismatch even when all input primes split. Take \(m=3\), \(a=b=1\), and \(N=pq\) with \(p\equiv q\equiv1\pmod3\) and \(q<p<3q\). The degree-three Fermat coefficient at the matched composite index is
\[
       \beta_N=\frac{(N-1)!}{(((N-1)/3)!)^3}.
\]
Lucas's carry criterion gives \(\gcd(\beta_N,N)=q\): in base \(p\) the three parts add without carry, while in base \(q\) their second digit sum is \(p-1\ge q\). In contrast, (8) has \(e_1=0,e_2=1\); its two reductions have gcds \(1\) and \(N\). No choice of the global root-of-unity ambiguity converts either reduction into this \(\beta_N\). This compares the literal outputs; it does not rule out a different additional operation on the reconstructed coefficients.

Tal's [TR26-211 abstract](https://eccc.weizmann.ac.il/report/2026/211/) explicitly takes a prime input and reconstructs finite-field Jacobi sums before a factorial reduction. The LS operation above genuinely extends to this supplied composite orientation, but the prime factorial identities cannot be transferred by replacing their prime index with \(N\). Acquiring a suitable orientation, or obtaining the matched-index coefficient from the acquired product, remains a separate operation. No all-input factoring bound is claimed.

## 5. The same contractor for arbitrary odd N

The squarefreeness hypothesis is unnecessary if the full input congruence \(\Phi_m(r)=0\bmod N\) is retained. More precisely, let \(N>1\) be any odd integer, let \(m\) be an odd prime with \(\gcd(m,N)=1\), and supply such an \(r\). Then (1)–(3), the deterministic polynomial invoice, the coefficient bound, and the synchronized gcd formula (8) remain valid. Local primitiveness modulo the primes alone is not an equivalent input promise when \(N\) has repeated prime factors: the root must also be supplied modulo their full powers.

To verify the extension, write \(N=\prod p^{e_p}\) only in the proof. At each such prime, \(r_p\) has order \(m\), so \(p\equiv1\pmod m\). The polynomial \(\Phi_m\) has distinct roots modulo \(p\), and the given \(r\bmod p^{e_p}\) is the unique Hensel lift of \(r_p\) to that precision. In the split algebra \(A\otimes\mathbb Z_p\cong\mathbb Z_p^{m-1}\), the generators \(N\) and \(\zeta_m-r^t\) therefore generate \(p^{e_p}\) on the component indexed by \(r_p^t\) and the unit ideal on every other component. Consequently
\[
             I_t=\prod_{p\mid N}\mathfrak p_{p,t}^{e_p},
 \qquad
             J=\left(\prod_{p\mid N}j_p^{e_p}\right).
\]
The displayed generator has product with its complex conjugate exactly \(\prod p^{e_p}=N\). The same \(\lambda^2\) argument singles out
\[
                         j_N=\prod_{p\mid N}(-j_p)^{e_p}
\]
without learning any \(p\) or \(e_p\). In particular, neither squarefree decomposition nor testing squarefreeness is required by this stronger supplied-orientation contractor. The earlier semiprime mismatch remains an example within its scope.

## 6. Exact multiplicative postprocessing of these outputs

The following additional audit was supplied by the writer and independently checked here. Hold one input orientation fixed and let \(J_i\) be any of the normalized outputs above, allowing their complex conjugates and cyclotomic automorphisms as well. Each has a known carry profile \((e_{i,t})_t\), with \(e_{i,t}+e_{i,-t}=1\), and polarization \(N\). For any signed integer exponents, form
\[
                x=N^c\prod_i J_i^{n_i},\qquad
                d_t=c+\sum_i n_i e_{i,t}.
\]
Then at every hidden prime \(p^{e_p}\Vert N\),
\[
                         v_{\mathfrak p_{p,t}}(x)=e_p d_t.
\]
The integer \(d_t\) is independent of \(p\). Whenever the word is integral at the quotient indexed by \(t\), its zero/unit label is therefore synchronized over all input primes. Cancellation by powers of \(N\) changes the same public profile at every prime. No new input-prime distinction appears from these multiplicative words alone.

If all \(d_t=0\), the word is a global unit: its entire ideal support was over \(N\). Also
\(x\bar x=N^{2c+\sum_i n_i}=1\), because \(d_t+d_{-t}=2c+\sum_i n_i=0\). It is consequently a global root of unity. Every normalized output and its automorphisms are one modulo \(\lambda^2\), and \(N\equiv1\pmod m\) gives the same congruence for \(N\). Thus \(x\equiv1\pmod{\lambda^2}\); distinctness of the root-of-unity residues proves \(x=1\) exactly. An explicitly inserted root-of-unity prefactor can only return that known prefactor in this zero-profile case. This statement does not cover additive combinations, modular exponent tests of the residues, or newly adjoined roots, and it asserts no general limitation on postprocessing the acquired dense elements.
