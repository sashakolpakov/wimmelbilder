# Prime-power periods and quadratic unit-count coefficients

The quadratic unit-count sequence cannot agree at all sufficiently large odd composite indices modulo three or modulo \(2^j\), \(j\ge2\), with a fixed finite sum of forms in finite integral-weight Hecke modules. The obstruction uses good-prime powers and applies even when the forms are not eigenforms. At squarefree indices a square parameter does have a fixed hexagonal theta formula modulo three. The checked extraction algorithms still require the index in factored form. [Quadratic unit count](variable-quadratic-unit-counts-factor-every-input.md) · [Earlier coefficient interface](composite-theta-coefficient-source-interface.md)

Fix a nonzero integer \(a\) and let \(K_a(n)=\#\{x\bmod n:\gcd(x^2-a,n)=1\}\) for odd \(n\), with \(K_a(1)=1\). For \(p\nmid 2a\), its prime-power values are
\[
 K_a(p^e)=p^e\left(1-\frac{1+(a/p)}p\right)\qquad(e\ge1).
\]
The formula counts the lifts of the forbidden roots modulo \(p\); their number is two when \((a/p)=1\) and zero when it is \(-1\). The count is multiplicative in \(n\).

## Good-prime Hecke sequences are periodic from the first term

Use a finite Hecke module at a fixed integral weight \(k\) and level \(L\), with scalar coefficients modulo \(m\), or over a finite coefficient ring receiving those integers. It is enough that the module is finite, has the usual good-prime Hecke recurrence and the first \(q\)-coefficient functional, and that the scalar two is nonzero. For example, reducing a finite-rank Hecke-stable integral \(q\)-expansion module modulo \(m\) gives this setup when \(m\nmid2\). The integral modules, the recurrence and the coefficient functional are given in [Bruin, §§2.2 and 2.5](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=5).

For \(p\nmid mL\), put \(D=p^{k-1}\langle p\rangle\). This is invertible, since \(p\) is a unit in the coefficient ring and the diamond operator has inverse \(\langle p^{-1}\rangle\). The operators \(A_e=T_{p^e}\) start at \(A_0=I\), \(A_1=T_p\), with
\[
                        A_{e+2}=T_p A_{e+1}-D A_e .
\]
On pairs of endomorphisms of the finite module, the update \((X,Y)\mapsto(Y,T_pY-DX)\) is a bijection. Its inverse recovers \(X\) as \(D^{-1}(T_pY-Z)\) from \((Y,Z)\). The sequence of pairs is therefore periodic starting at \(e=0\), with no initial exceptional segment. Applying \([q]\) to \(A_eF\) gives \([q^{p^e}]F\). Hence all the prime-power coefficients, including the coefficient at index one, are periodic from the first term. A finite sum of such coefficient sequences remains periodic by taking a common period at a prime good for each module.

Choose \(p\equiv1\bmod(4|a|m\prod L)\) by Dirichlet's theorem. Then \((a/p)=1\) by quadratic reciprocity, \(p\) is good for each form, and
\[
                     K_a(1)=1,\qquad K_a(p^e)\equiv-1\pmod m
                                     \quad(e\ge1).
\]
The normalized count \(K_a(n)/n\bmod m\) is interpreted at indices coprime to \(m\). The same values hold for it at these prime powers. If two is nonzero, neither sequence is periodic from the first term. In particular, there is no congruence with one of these modular coefficient sequences or a fixed finite sum at all eligible odd indices. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)

Finite additive polynomial corrections do not change this test. Choose two distinct good split primes \(p,r\equiv1\bmod(4|a|m\prod L)\). Choose arbitrarily large \(e,f\) that are multiples of the respective pair-state periods in every module, so \(T_{p^e}=T_{r^f}=I\) there. Coprime Hecke multiplicativity gives \(T_{p^er^f}=I\) as well. Hence the prescribed coefficient sum has equal values at \(p^e\) and \(p^er^f\). The two counts are \(-1\) and \(1\) modulo \(m\), by multiplicativity. Both indices can be taken composite and beyond the degree of any fixed additive correction. The argument also applies to the normalized counts since both indices are one modulo \(m\). [Coprime Hecke multiplicativity, Bruin, equation (2)](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=5)

A fixed division by a nonzero integer \(c\) does not avoid the test when the divided coefficients are integral and the undivided forms admit the finite Hecke reduction at precision \(|c|m\). Use that precision, choose the good primes also one modulo \(|c|m\), and compare the prescribed values \(-c\) and \(c\). They differ modulo \(|c|m\) when \(m\nmid2\). Fixed rational normalizations reduce to this case by clearing a fixed denominator first. These tests concern identities in the stated finite Hecke modules with fixed weights and levels for the chosen \(a\). They leave open squarefree-only identities, multiplication by a \(q\)-shift, quotients outside those modules, and direct coefficient algorithms on input \(N\).

## A squarefree identity at precision three

Suppose \((N,3a)=1\). Put \(\psi(p)=(-3/p)\) and \(\chi(p)=(a/p)\) for \(p\mid N\). Modulo three the local normalized factor for \(K_a(N)/N\) is one when \(\chi(p)=-1\). When \(\chi(p)=1\), it is \(-1\) for \(p\equiv1\bmod3\) and zero for \(p\equiv2\bmod3\). This uses \(p^{-1}\equiv p\bmod3\) and holds with arbitrary prime exponents. The zero condition measures whether any inert prime for \(\psi\) is selected by \(\chi\).

For squarefree \(N\) and a square parameter \(a\), the identity is particularly simple:
\[
              K_a(N)\equiv \prod_{p\mid N}(1+\psi(p))
                        =\sum_{d\mid N}\psi(d)\pmod3.             \tag{2}
\]
This is one sixth of the \(N\)-th coefficient of \(\Theta(q)=\sum_{x,y\in\mathbb Z}q^{x^2+xy+y^2}\). The norm in the Eisenstein integers gives the usual divisor sum: the ring is Euclidean, split primes give \(e+1\) choices of exponents, inert primes contribute only in even degree, and each ideal gives six generators. The lattice has Gram matrix with diagonal two and off-diagonal one, so its even level is three and its theta series has weight one. [Theta series of even lattices, Bruin, §6.2](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=15)

The precision in the undivided theta coefficient must retain the factor three in six. A residue modulo eighteen suffices for (2); reducing that coefficient modulo three loses the count. With the primes supplied, (2) takes polynomial bit work. One elementary coefficient computation without factors enumerates the integer pairs in the bounding square \(|x|,|y|\le\sqrt{2N}\), costing \(O(N\operatorname{poly}(\log N))\), or fixes \(y\) and solves the resulting monic quadratic in \(x\) in \(O(\sqrt N\operatorname{poly}(\log N))\). This matches the scope of the conditional coefficient interface and gives no required-cost extraction at an unfactored index.

Eleven fixed arithmetic checks compared the mod-three local formula with direct gcd counts, including the squarefree identity (2) on the eligible fixtures.
