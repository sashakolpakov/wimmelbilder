# Cyclotomic measurements with cheap complex logarithms

The [odd-unit product formula](pointwise-odd-cyclotomic-unit.md) reduces mixed-sign recovery to a constant number of products indexed by public quadratic characters. There is a way to change the evaluation point so that **every complex embedding can be approximated cheaply** and the entire modular readout stays the same. The price is an ideal. Its size and support can be proved explicitly on the Blum branch.

## A simultaneous change of evaluation point

Use the public discriminant \(\Delta\) and each index set \(H_S\subset(\mathbf Z/f_S)^\times\) from the product formula. For a requested precision \(P\ge1\), take the integer \(B=1+2^{P+2}N\Delta\) and put
\[
 A_S=\prod_{u\in H_S}(1-\zeta_{f_S}^u/B).
\]
This is a specification of an element of the same multiquadratic field, integral away from \(B\). In the ring of integers localized at \(B\), \(A_S\equiv U_S\pmod N\), since \(B\equiv1\pmod N\). This congruence descends from the cyclotomic field to the smaller field: the difference divided by \(N\) belongs to both the smaller field and the localized ring of integers. In particular the same multiplication, normalization by helper radicals, single phase choice and trace from the product formula have exactly the same residues. Inverses used in that recipe exist locally at the input primes. No phase correction for the new complex arguments is made.

For every embedding, choose the logarithm of each factor by its convergent series about 1. The sum of the absolute values of those logarithms is at most
\[
 |H_S|\sum_{k\ge1} B^{-k}/k \ \le\ f_S/(B-1)<2^{-P}.
\]
Thus zero approximates each complete complex logarithm to the requested absolute precision. The public choice of \(B\) has \(O(P+\log N)\) bits since \(\Delta=N^{O(1)}\). This costs polynomial written work even without the cardinality of \(H_S\). The unknown residues of \(A_S\) still enter the trace. Approximating these nearby values as complex numbers does not evaluate that trace modulo \(N\).

## What the ideal costs on Blum inputs

Take \(N=pq\) with distinct \(p,q\equiv3\bmod4\). Fix relatively prime integers \(b>a>0\) prime to \(N\) with \(b\equiv a\pmod N\). This includes \(a=1,b=B\) above. With \(\chi=(\cdot/N)\), \(\zeta=\zeta_N\), and \(K=\mathbf Q(\sqrt N)\), set
\[
 \beta_j=\prod_{\chi(u)=1}(b^j-a^j\zeta^u),\qquad j\ge1.
\]
Each product is over invertible residue classes and has \(d=\varphi(N)/2\) terms. It is a totally positive algebraic integer in \(K\), since the subgroup is invariant under negation. At the prime over \(p\), \(\zeta\) reduces to a primitive \(q\)-th root, and each nonzero residue modulo \(q\) occurs exactly \((p-1)/2\) times in the subgroup. The reductions of \(\beta_j\) at the two ramified primes are therefore \((q/p)\) and \((p/q)\). Here the scalar \(a^{jd}\) reduces to 1 at both primes since \(d\) is a multiple of both \(p-1\) and \(q-1\). The two signs are opposite by reciprocity, for every \(j\). For \(a/b\le1/2\) the relative logarithm also has an effective expression at this *fixed* base pair. The primitive quadratic Gauss sum gives
\[
 \tfrac12\log(\beta_j/\beta_j')=
 -\tfrac{\sqrt N}{2}\sum_{k\ge1}\frac{\chi(k)}{k}(a/b)^{jk}.
\]
The prime on \(\beta_j\) denotes its other real conjugate. The tail after \(M\) terms has absolute value at most \(\sqrt N\,2^{-j(M+1)}\). Jacobi symbols and this geometric error bound give polynomial written cost for \(P\) bits of absolute accuracy in the relative logarithm. If \(j\) is supplied in binary and is already larger than \(P+\log_2 N+2\), zero suffices.

Write \(F_j=\Phi_N(b^j,a^j)\) for the homogeneous cyclotomic value. Multiplying the two conjugates gives \(N_{K/\mathbf Q}\beta_j=F_j\). For \(x=(a/b)^j\),
\[
 F_j=b^{j\varphi(N)}
      \frac{(1-x^N)(1-x)}{(1-x^p)(1-x^q)}
      \ \ge\ b^{j\varphi(N)}(1-x)
      \ \ge\ b^{j(\varphi(N)-1)}.
\]
The first inequality uses \(1-x^N\ge 1-x^q\) and \(1-x^p\le1\). This lower bound also applies when \(x>1/2\).

The ideals \((\beta_j)\) and \((\beta_j')\) are coprime. Neither has a prime over \(N\). A common prime away from \(N\), lifted to the full cyclotomic field, would identify two \(N\)-th roots indexed by opposite Jacobi classes in residue characteristic prime to \(N\). Roots of \(X^N-1\) are distinct there. Primes over \(ab\) divide neither product. Indeed every rational prime \(\ell\mid F_j\) satisfies \(\ell\equiv1\bmod N\): in its prime field, \((b/a)^j\) is a primitive \(N\)-th root. No proper rational denominator can divide \(\beta_j\) integrally, since it would divide its conjugate as well. Thus rational rescaling cannot reduce the norm of its primitive integral ideal. Even an explicit binary listing of this norm takes at least \(j(\varphi(N)-1)\log_2 b\) bits. This is a cost for expanded ideal data. A compact expression for the original product still exists.

## Combining measurements along one rational power sequence

For this fixed \(a,b,N\), suppose a finite word \(\prod_j\beta_j^{v_j}(\beta'_j)^{w_j}\) is a rational scalar times a global unit of \(K\), with integer exponents. Divide off the rational factors \(F_j^{w_j}\). If any difference \(v_j-w_j\) survives, take the greatest such \(j\). Since \(Nj>6\), the primitive divisor theorem gives a prime \(\ell\) for which the order of \(b/a\) is exactly \(Nj\). Consequently \(\ell\mid F_j\) and \(\ell\nmid F_i\) for \(1\le i<j\): otherwise \(Nj\mid Ni\). Also \(\ell\equiv1\bmod N\) splits in \(K\). Above \(\ell\), the two valuations of \(\beta_j\) are a positive integer and zero, by coprimality with its conjugate. The quotient by rational factors therefore has unequal valuations at the two primes. A rational scalar times a global unit has equal valuations. This proves \(v_j=w_j\) at every position, leaving a rational product of the \(F_j\). [Primitive divisor theorem for exponents greater than six](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/CC8969923369008EE487155720A6C2C7/S1461157000000024a.pdf/primitive-divisors-on-twists-of-fermats-cubic.pdf#page=3)

The valuation argument concerns exact global units from one fixed base pair and its powers. A primitive prime's multiplicity may be even, so it gives no squareclass-independence assertion. The measurement has acquired low-cost archimedean data and exact mixedness on the successful fields. A quarter-cost procedure producing the needed finite residues remains open.
