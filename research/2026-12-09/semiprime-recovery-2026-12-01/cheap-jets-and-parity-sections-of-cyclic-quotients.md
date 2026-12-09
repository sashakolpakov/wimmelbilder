# Cheap jets and parity sections of the cyclic quotient

Two proposed compact operations can be performed exactly: Taylor jets of a paired quadratic lift, and parity sections of its cyclic coefficient sequence. The jets describe a local evaluation rather than the required global coefficient. The parity sections retain a compact cyclic expression, but their terminal coefficient is still the original acquisition problem. No state-size lower bound or general impossibility claim is used here.

Keep odd \(N\), a unit \(1\le u<N\), and \(H=(N-1)/2\). The required source is the constant coefficient of \(R_u=P_u/P_1\), or equivalently \(E_u=(1-R_u)/2\), in the cyclic ring. [All-input coefficient interface](one-constant-coefficient-for-all-odd-inputs.md)

## Taylor jets that are actually paid

Choose the paired unreduced lift
\[
 \widetilde P_u(X)=1+2\sum_{y=1}^{H}X^{uy^2}.
\]
It represents \(P_u\) modulo \(X^N-1\), and is one modulo two even before cyclic reduction. Its jet at \(X=1+T\) has constant coefficient \(N\); for \(j\ge1\) its coefficient is
\[
                  a_j=2\sum_{y=1}^{H}\binom{uy^2}{j}.
\]
All coefficients through order \(r-1\) are computable in polynomial bit work in \(r,k,\log N\), without iterating through the \(H\) inputs. Expand the binomial as a degree-\(2j\) polynomial in \(y\), retaining its integer numerator and the denominator \(j!\). The power sums through degree \(2r\) follow by the exact telescoping recurrence
\[
 (H+1)^{d+1}=\sum_{i=0}^{d}\binom{d+1}{i}
                       \sum_{y=0}^{H}y^i.
\]
Isolate the last sum by dividing by \(d+1\) over the integers. The intermediate integers have polynomially many bits in \(r\) and \(\log N\). Perform the exact divisions before reducing modulo \(2^{k+1}\); no even denominator is inverted in that residue ring. The constant \(N\) of \(\widetilde P_1(1+T)\) is odd, so truncated series inversion gives the quotient jet with polynomial work. Its reduction modulo two is one, allowing the divided \(\widetilde E_u=(1-\widetilde P_u/\widetilde P_1)/2\) jet modulo \(2^k\).

These computations concern the chosen unreduced lift. In the truncated jet ring \(A[T]/(T^r)\), with \(A=\mathbb Z/2^k\mathbb Z\), the cyclic relation becomes
\[
 (1+T)^N-1=T\,U(T),\qquad U(0)=N.
\]
The factor \(U\) is a unit, so imposing the cyclic relation forces \(T=0\). The common quotient of the cyclic ring and this jet ring is just the augmentation at \(X=1\), where \(R_u=1\) and \(E_u=0\). More explicitly, adding \((X^N-1)V(X)\) to a representative can change its higher jet coefficients arbitrarily: modulo \(T^r\), multiplication by \(TU(T)\) has image exactly the ideal \((T)\). Only the constant jet survives a change of cyclic representative.

A chosen lift can still be used in a separate global formula. The calculation above only rules out treating its cheap higher jets as well-defined higher coordinates of the cyclic quotient near one. Any idempotent in this local jet ring with augmentation zero is zero, since the ideal \((2,T)\) is nilpotent. A local idempotent computation therefore does not recover the other cyclic components.

## Compact closure of periodic parity sections

For a cyclic element \(Q=\sum_{j=0}^{N-1}q_jX^j\), its periodic ordinary generating function is
\[
 G_Q(z)=\sum_{n\ge0}q_{n\bmod N}z^n
                    =\frac{Q_{\rm can}(z)}{1-z^N}.
\]
Here \(Q_{\rm can}\) denotes the degree-less-than-\(N\) representative. Let \(\nu=2^{-1}\bmod N\). Keeping the coefficients with indices \(2j+b\), for \(b=0,1\), gives exactly the cyclic numerator
\[
              \mathcal S_bQ=X^{-\nu b}Q(X^\nu)
                         \pmod{X^N-1}.                  \tag{1}
\]
Indeed its coefficient at \(j\) is \(q_{2j+b\bmod N}\). After \(a\) successive sections with binary offset \(c\), the expression is
\[
             X^{-2^{-a}c}Q(X^{2^{-a}})\pmod{X^N-1}.
\]
Unit substitutions preserve \(R_u\): their Fourier values depend on the reduced denominator of the frequency, which such a substitution preserves. Consequently every periodic section of \(R_u\) is merely a public monomial shift of \(R_u\). The same substitution can be retained in a cyclic quadratic-sum circuit without expanding its coefficients. Numerator state blowup is therefore not required for this periodic representation.

For comparison, write \(S_b\) for ordinary polynomial parity extraction. The exact numerator update over the denominator \(1-z^N\) is
\[
                  F\longmapsto S_b((1+z^N)F).
\]
Multiplying the two denominator signs gives \(1-z^{2N}\), whose even section is again \(1-z^N\). The denominator retains degree \(N\) and two monomials. If \(\pi_N\) folds polynomial exponents modulo \(N\), then
\[
 \pi_N S_b((1+X^N)F)=\mathcal S_b\pi_N F.                \tag{2}
\]
The two shifted terms collect the two parity classes of exponents having the same residue modulo odd \(N\). Thus folding commutes with this full numerator update, though it does not commute with ordinary parity extraction alone.

The companion also gave the unreduced numerator explicitly. For \(F(X)=\sum_\ell f_\ell X^\ell\), \(M=2^a\), and an offset \(0\le b<M\), it is
\[
 F_{a,b}(Y)=\sum_\ell f_\ell
                  Y^{(\ell+Nt_\ell-b)/M},\qquad
 t_\ell=[(b-\ell)N^{-1}]_M.
\]
Among the \(M\) shifts \(\ell+Nt\) for \(0\le t<M\), exactly this one has the retained residue. The exponent is nonnegative, since its numerator is a multiple of \(M\) greater than \(-M\). Modulo \(N\) it is \(M^{-1}(\ell-b)\), recovering (1). This formula gives a compact description per exponent tuple. For a mixed square sum \(\ell=\sum_i u_i y_i^2\), the carry depends on the whole sum, so independent evaluation of its one-variable factors does not directly sum the section. If \(\deg F<N\), every resulting exponent is also below \(N\), and the formula is literally a permutation of canonical coefficients.

## The terminal coefficient has not been evaluated

At dyadic precision \(2^k\), put \(A_u=\sum_{y=1}^H X^{uy^2}\). A finite polynomial representative of the quotient is
\[
 F_k=(1+2A_u)\sum_{j=0}^{k-1}(-2A_1)^j
                         \pmod{2^k}.
\]
The bound \(\deg F_k\le(u+k-1)H^2\) gives a public choice with \(LN\ge\deg F_k\): take \(L\) to be the maximum of one and the ceiling of this bound divided by \(N\). The offsets have \(O(\log N+\log(k+1))\) bits, and there are \(O(\log N+\log(k+1))\) halving rounds. Then the cyclic constant is the ordinary coefficient
\[
                     [X^{LN}]\frac{F_k(X)}{1-X^N}.       \tag{3}
\]
Apply the ordinary updates while halving that index. After \(a\) steps, with \(2^a>LN\), the remaining numerator degree is at most
\[
 \left\lfloor\frac{\deg F_k+N(2^a-1)-LN}{2^a}\right\rfloor
                         \le N-1.
\]
Its canonical cyclic class, by (1) and (2), is \(R_u\) again: the total binary offset was \(LN\), which is zero modulo \(N\), and unit substitution leaves \(R_u\) fixed. Hence the final numerator in this calculation is precisely the canonical representative of \(R_u\). An explicit polynomial implementation can read its constant coefficient. An implicit cyclic circuit still needs the coefficient operation that was the target of (3).

Formal evaluation of the stored unreduced quotient at zero is not that operation. Both \(\widetilde P_u(0)\) and \(\widetilde P_1(0)\) equal one, so it returns one for the quotient and zero for the idempotent. Evaluation at zero does not descend to the cyclic ring: it sends \(X^N-1\) to \(-1\). For example, at \(N=15,u=11\), the actual cyclic idempotent constant is \(2/3\), by the mixed-prime formula. The ordinary zero evaluation and the local augmentation are both zero.

The [fixed-fixture checker](check-cyclic-quotient-parity-sections.py) compares 260 boundary/section identities and 16 complete terminal polynomials with independently Newton-inverted cyclic quotients, including a repeated-prime input and the \(N=15,u=11\) example. Its [saved output](cyclic-quotient-parity-sections-check-2026-12-07.json) records exact agreement. The power-sum jet construction and its local quotient are verified algebraically, not claimed as covered by this checker.

These are paid compact operations and exact identities for a proposed evaluator. They do not give a quarter-cost terminal coefficient calculation, and they do not exclude another algorithm operating on the chosen compact representation.
