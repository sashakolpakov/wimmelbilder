# Ramanujan systems and finite-precision coefficient ambiguity

Date: 2026-12-07. The nonlinear differential representation below is genuine and is outside the earlier exclusion of fixed linear differential equations. Its equations, reduced to one fixed arithmetic precision and supplied with a finite initial jet, nevertheless fail to specify the entire residue sequence. This is a uniqueness statement about those data, not an algorithmic lower bound.

## The exact system and a substitution symmetry after reduction

Put \(\sigma_s(n)=\sum_{d\mid n}d^s\), and use the normalized integral series
\[
E_2=1-24\sum_{n\ge1}\sigma_1(n)q^n,\quad
E_4=1+240\sum_{n\ge1}\sigma_3(n)q^n,\quad
E_6=1-504\sum_{n\ge1}\sigma_5(n)q^n.
\]
With \(D=q\,d/dq\), Ramanujan's identities are
\[
DE_2=(E_2^2-E_4)/12,\qquad
DE_4=(E_2E_4-E_6)/3,\qquad
DE_6=(E_2E_6-E_4^2)/2.
\]
These are equation (30), section 7, in Ramanujan's original paper, with his \(P,Q,R\) corresponding to \(E_2,E_4,E_6\). [Primary source](https://ramanujan.sirinudi.org/Volumes/published/ram18.html)

Fix a prime \(\ell\ge5\), an integer \(k\ge1\), and \(R=\mathbb Z/\ell^k\mathbb Z\). The displayed denominators are units in \(R\), so reduction gives a polynomial differential system in \(R[[q]]\). If \(U\in1+qR[[q]]\) satisfies \(DU=0\), then \(h=qU\) satisfies \(Dh=h\). For every formal series \(F\), the chain rule gives
\[
D(F(h))=(Dh)F'(h)=hF'(h)=(DF)(h).
\]
Composition also preserves sums and products. Thus composing each entry of any solution triple with this \(h\) gives another solution of the same reduced system.

In particular, take \(U=1+cq^T\), where \(c\in R\) and \(T\) is a positive multiple of \(\ell^k\). Then \(DU=Tcq^T=0\). The weaker condition \(Tc=0\) in \(R\) would also suffice; divisibility of \(T\) is a convenient uniform choice for every \(c\).

## Equal finite jets and unequal later coefficients

Given any finite jet length \(J\), choose an odd positive multiple \(T>J\) of \(\ell^k\). Write \(E_i^{(c)}(q)=E_i(q+cq^{T+1})\) in \(R[[q]]\). All three entries agree with their canonical series through degree \(T\). Since \(T\ge5\), expanding the first two nonconstant terms gives exactly
\[
[q^{T+1}](E_2^{(c)}-E_2)=-24c,\qquad
[q^{T+2}](E_2^{(c)}-E_2)=-144c.
\]
Indeed the coefficients of \(q,q^2\) in \(E_2\) are \(-24,-72\), and \(h^2=q^2+2cq^{T+2}+c^2q^{2T+2}\). No other term contributes to these two differences. Both 24 and 144 are units in \(R\). Consequently the \(\ell^k\) choices of \(c\) give \(\ell^k\) distinct solution triples with the same supplied initial jet; for every nonzero \(c\) the second displayed difference is nonzero at the odd index \(T+2\).

Thus the reduced system and any fixed finite jet do not determine the complete sequence of \(E_2\) coefficients, even if the later request is restricted to odd indices. The normalization \(E_2(0)=E_4(0)=E_6(0)=1\) and all finitely many initially supplied coefficients are preserved.

This does not say that every prescribed index is ambiguous from those data. Nor does it say that the deformed triples are reductions of canonical characteristic-zero solutions or satisfy the original modular transformation laws, Hecke relations, or other global arithmetic conditions. Such additional conditions can distinguish the intended triple.

## What exact computation is supplied

The system does supply a direct computation of the entire initial segment in characteristic zero. At its constant solution \((1,1,1)\), the Jacobian of the right-hand side is
\[
A=\begin{pmatrix}
1/6&-1/12&0\\
1/3&1/3&-1/3\\
1/2&-1&1/2
\end{pmatrix},\qquad \det(mI-A)=m^2(m-1).
\]
After fixing the canonical coefficient vector at \(q\), the equation for the coefficient vector at \(q^m\), \(m\ge2\), is an invertible constant-size linear system with matrix \(mI-A\). Its right-hand side is obtained from lower-degree quadratic convolutions. This proves formal uniqueness over characteristic zero with the stated normalization. Straight coefficient recursion computes through degree \(M\) in \(O(M^2)\) arithmetic operations. For these particular integral series, coefficient sizes and the fixed-degree intermediate products have \(O(\log M)\) bits, giving \(O(M^2\operatorname{polylog}M)\) bit work by elementary arithmetic. This is a prefix algorithm, not a bound for a faster isolated coefficient.

There are genuine single-coefficient algorithms under additional input promises. If the factorization \(N=\prod p^e\) is supplied, then
\[
\sigma_s(N)=\prod_{p^e\parallel N}(1+p^s+\cdots+p^{es})
\]
computes the three desired coefficients in polynomial time in \(\log N\), for fixed \(s=1,3,5\); this special case is unconditional. More generally Bruin's Theorem 1.1 gives an exact expected-polynomial-time algorithm for specified modular eigenforms under the stated Riemann hypotheses, with the target index explicitly supplied in factored form. His Remark 1.3 explains why dropping that index condition for Eisenstein coefficients would already supply polynomial-time semiprime factorization. His section 5.1 also includes the weight-two pseudo-Eisenstein series at prime indices. [Primary algorithm and its input conditions](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf)

For an unfactored index, an elementary divisor-pair scan up to \(\lfloor\sqrt N\rfloor\) gives an exact coefficient in \(O(\sqrt N\operatorname{polylog}N)\) bit work. The cited modular theorem and the nonlinear system do not provide an isolated unfactored-index evaluator at the required \(L_N[1/4,O(1)]\) cost. This is a statement about the checked sources and constructions, not a claim that all modular or nonlinear methods fail.

## Precision and model limits

For unit \(c\), this particular substitution ambiguity begins at an index above \(\ell^k\). Raising working precision as a function of the requested index can move it beyond that index. This observation neither proves uniqueness at the raised precision nor prices a coefficient algorithm: the more general condition \(Tc=0\) can still permit high-digit ambiguities, and working precision must be distinguished from requested output precision. Cross-argument modular identities, a characteristic-zero lift, or an index-dependent computation are outside the fixed-precision data-only exclusion.

The earlier holonomic result excludes a fixed linear differential representation of the unit-count sequence. It does not exclude the nonlinear Ramanujan system or give a complexity bound for evaluating its coefficients. The positive recurrence above and the ambiguity theorem are compatible. [Earlier scope](holonomic-unit-counts-and-modular-window-isolation.md)

Verification: exact symbolic identities and primary source statements checked; no numerical fixture was run.
