# Artin–Hasse reparametrizations and modular prefixes

At finite \(\ell\)-adic precision, changes of variable can preserve both the Ramanujan differential system and every polynomial identity coupling the series at \(q,q^\ell,q^{\ell^2},\ldots\). Their exact form gives a sharp guard-precision threshold for this ambiguity in a normalized scalar branch. The classical modular polynomial also gives a paid prefix algorithm. Its cost depends on the numerical prefix length. [Differential data alone](ramanujan-systems-and-finite-precision-coefficient-ambiguity.md) · [Coefficient sources and precision targets](low-weight-lifts-and-dyadic-states-for-the-divisor-sum.md)

## All substitutions commuting with the characteristic dilation

Let \(\ell\) be prime, \(K\ge1\), \(R=\mathbb Z/\ell^K\mathbb Z\), and \(D=q\,d/dq\). The Artin–Hasse series
\[
 \mathcal E(t)=\exp\left(\sum_{i\ge0}t^{\ell^i}/\ell^i\right)
      =\prod_{\substack{a\ge1\\\ell\nmid a}}(1-t^a)^{-\mu(a)/a}
      \in1+t\mathbb Z_\ell[[t]]
\]
has the displayed Euler product by taking logarithms and summing \(\mu(a)\) over the divisors of the prime-to-\(\ell\) part of each index. Each exponent in that product is \(\ell\)-adically integral. Its binomial coefficients are integral by approximation by nonnegative integer exponents. In particular \([t]\mathcal E=1\), and
\[
 \mathcal E(t)^\ell/\mathcal E(t^\ell)=\exp(\ell t),\qquad
 t\,\mathcal E'(t)/\mathcal E(t)=\sum_{i\ge0}t^{\ell^i}.
\]
[Artin–Hasse exponential and its identities](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/robert.pdf#page=409)

Write a normalized substitution as \(h(q)=qU(q)\), with \(U(0)=1\) in \(R[[q]]\). There is a unique factorization
\[
 U(q)=\prod_{m\ge1}\mathcal E(q^m)^{c_m}\pmod{\ell^K},
                  \qquad 0\le c_m<\ell^K.
\]
Match coefficients in order, using the leading coefficient \(c_m\) of each new factor. The specified integer representatives are essential because changing an exponent by \(\ell^K\) can affect its higher coefficients. Use the resulting infinite product as an integral lift. Its exact ratio \(U(q)^\ell/U(q^\ell)\) is \(\exp(\ell\sum_m c_m q^m)\). The formal exponential and logarithm map \(\ell^K q\mathbb Z_\ell[[q]]\) onto \(1+\ell^Kq\mathbb Z_\ell[[q]]\) and back. The valuation of the \(j\)-th term is at least \(Kj-v_\ell(j!)\) for the exponential and \(Kj-v_\ell(j)\) for the logarithm, both at least \(K\). Hence
\[
 h(q^\ell)=h(q)^\ell\text{ in }R[[q]]
 \quad\Longleftrightarrow\quad \ell^{K-1}\mid c_m\ \text{for every }m.
                                                               \tag{1}
\]
Under (1), the coefficient of \(q^n\) in \(DU/U\) is
\[
        \sum_{i=0}^{v_\ell(n)}(n/\ell^i)c_{n/\ell^i}\pmod{\ell^K}.
\]
Only the term with \(n/\ell^i\) coprime to \(\ell\) can survive. Thus \(Dh=h\) holds as well exactly when \(c_m=0\) at every \(\ell\)-free \(m\). The simultaneous substitutions are precisely the products in (1) supported on \(m\) divisible by \(\ell\).

Composing each series with \(h\) preserves identities in the series evaluated at \(q^{\ell^i}\) with coefficients in \(R\), since \(h(q^{\ell^i})=h(q)^{\ell^i}\). When \(Dh=h\), it preserves polynomial differential identities by the chain rule as well. This applies to both power series and Laurent series, with \(h=q\) times a unit. In particular for \(\ell\ge5\) it applies to the reduced Ramanujan system, including in the presence of polynomial modular identities solely at these arguments. Identities with explicit coefficients depending on \(q\) require separate consideration.

## Guard precision and an addressed ambiguity

Let output precision be \(\ell^k\) and let \(g=K-k\ge0\). For an integral series \(B\), the congruence \(B(q)^\ell=B(q^\ell)\bmod\ell\) lifts by subsequent powering. Thus
\[
  \mathcal E(q^m)^{\ell^{K-1}}
     \equiv \mathcal E(q^{m\ell^g})^{\ell^{k-1}}\pmod{\ell^k}.
\]
Without the differential constraint, all substitutions in (1) agree with \(q\) through degree \(\ell^g\) at output precision. With the differential constraint they agree through degree \(\ell^{g+1}\). Both thresholds are sharp for the substitution itself, using only the factor with \(m=1\) or \(m=\ell\), respectively.

These facts give a uniqueness threshold for a supplied scalar equation with a reference solution. Suppose \(f_0(q)=q+\cdots\) satisfies \(f_0(q^\ell)=R_0(f_0(q))\) over \(R\). Every other normalized solution is \(f=f_0\circ h\), by taking \(h=f_0^{-1}\circ f\), and its scalar equation holds exactly when (1) holds. This follows by applying the compositional inverse of \(f_0\) to the two substituted equations. If the scalar equation is supplemented by \(Df=F(f)\) for a supplied series \(F\) and both solutions are required to satisfy it, substitution gives \(f_0'(h)(Dh-h)=0\). The derivative is a unit, so the stronger threshold applies. In particular \(g=\lceil\log_\ell N\rceil\) removes these substitution ambiguities through \(N\). The classification concerns the stated scalar equations or reparametrizations of a family, with no classification of arbitrary triples solving the reduced Ramanujan system.

For a target \(N\) prime to a fixed \(\ell\ge5\), the ambiguity still reaches \(N\) at many growing precision schedules. Choose \(j\equiv N\bmod \ell^{g+1}\) with \(j\sigma_1(j)\) an \(\ell\)-unit. If \(N\not\equiv-1\bmod\ell\), take \(j\) prime in that class. Otherwise take \(j=2p\), with \(p\) an odd prime in the class \(N/2\bmod\ell^{g+1}\). This last class avoids \(0,-1\bmod\ell\) and \(\sigma_1(2p)=3(1+p)\). Linnik's bound, using an extra oddness constraint modulo two in the latter case, gives \(j\le C_\ell\ell^{L(g+1)}\) for an absolute \(L\). If \(N>2j\) and \(T=(N-j)/\ell^g\) is at least the supplied power-series jet length, then \(T>0\) is divisible by \(\ell\). Use just \(U(q)=\mathcal E(q^T)^{\ell^{K-1}}\). It preserves the jet at working precision. At output precision its first changed term is \(\ell^{k-1}q^{T\ell^g}\). Thus
\[
     [q^N]\big(E_2(h(q))-E_2(q)\big)
          =-24\,j\,\sigma_1(j)\,\ell^{k-1}\pmod{\ell^k},
\]
which is nonzero. Higher multiples of \(T\ell^g=N-j\) exceed \(N\), so the indicated term is the only one. A Laurent jet of pole order bounded by \(d\) is preserved through degree \(J\) if \(T>J+d\). In particular this can apply with \(k=O(\log N)\) and \(g\) a sufficiently small positive fraction of \(\log_\ell N\), subject to the jet bound. [Linnik bound as stated by Xylouris](https://arxiv.org/abs/0906.2749)

If \(h(q^r)=h(q)^r\) is also required for some integer \(r>1\) coprime to \(\ell\), the first nonzero coefficient \(u_m\) of \(U-1\) would give \(ru_m=0\) by comparing degree \(m\) in \(U(q^r)=U(q)^r\). Thus \(U=1\). This excludes these reparametrizations under that extra condition. It supplies neither a classification of more general alternative modular systems nor an isolated coefficient algorithm.

## A paid nonlinear prefix from the classical modular polynomial

First take a scalar branch \(R_0(t)=t^\ell A(t)\) with \(A(t)\in1+\ell t\mathbb Z_\ell[[t]]\). In characteristic zero write \(f(q)=qU(q)\) and factor \(U=\prod_{m\ge1}\mathcal E(q^m)^{c_m}\) with now \(c_m\in\mathbb Z_\ell\), using the ordinary binomial definition of \(\ell\)-adic powers. The functional equation \(f(q^\ell)=R_0(f(q))\) is equivalent to
\[
         c_m=-[q^m]G(qU(q)),\qquad G(t)=\ell^{-1}\log A(t).
                                                               \tag{2}
\]
Since \(G\) has zero constant term, the right side uses only \(c_1,\ldots,c_{m-1}\). This gives a unique normalized solution over \(\mathbb Z_\ell\) and a triangular algorithm.

For \(U\) through degree \(M\) modulo \(\ell^k\), compute \(c_m\) to exponent precision \(k_m=k+\lfloor\log_\ell(M/m)\rfloor\) for \(1\le m\le M\). An exponent error \(\delta\in\ell^{k_m}\mathbb Z_\ell\) in \(\mathcal E(q^m)^{c_m}\) can lose at most \(\lfloor\log_\ell(n/m)\rfloor\) base-\(\ell\) digits of precision through degree \(n\ge m\). Indeed \(\binom{\delta}{j}=(\delta/j)\binom{\delta-1}{j-1}\), and only \(j\le n/m\) can contribute. For (2), the required earlier precision is at most \(k_n+\lfloor\log_\ell(n/m)\rfloor\le k_m\). The same allocation suffices to assemble the output prefix. Supply \(A\) through degree \(M\) modulo \(\ell^{k+\lfloor\log_\ell M\rfloor+1}\), giving one guard for division in \(G\). To compute \(G\), use \(A=1+\ell B\) and the log terms \((-1)^{j-1}\ell^{j-1}B^j/j\), truncated at \(j=O(k+\log M)\) by their valuations. To build \(\mathcal E\) through \(M\), sieve \(\mu(a)\) on \(a\le M\) and use its displayed product. For each exponent in that product, use a nonnegative integer representative with an extra \(\lfloor\log_\ell M\rfloor\) guard in the exponent, and apply the same binomial estimate. All operations, including repeated ordinary truncated compositions in (2), use polynomial bit work in \(M,k,\log\ell\).

For the actual classical branch put \(f(q)=1/j(q)\). Let \(\Phi_\ell(X,Y)\) be the classical modular polynomial, monic of degree \(\ell+1\) in each variable and satisfying \(\Phi_\ell(j(q),j(q^\ell))=0\). Reverse both variables to obtain \(\Psi(t,s)=t^{\ell+1}s^{\ell+1}\Phi_\ell(t^{-1},s^{-1})\). Monicity gives \(\Psi(t,0)=t^{\ell+1}\) and \(\Psi(0,s)=s^{\ell+1}\). Every remaining monomial \(t^a s^b\) has \(a,b\ge1\), hence has degree \(a+\ell b\ge\ell+1\) in \(t\) after \(s=t^\ell z\). The polynomial \(t^{-(\ell+1)}\Psi(t,t^\ell z)\) has constant term in \(t\) equal to \(1-z\): only the axis term and \(ts\) can contribute, and the canonical branch has \(z=1+O(t)\). Therefore the equation determines \(z=A(t)\) by unit recursion or series Newton iteration. The branch is integral and \(A\equiv1\bmod\ell\) by Frobenius on \(f\), which has integral coefficients and compositional inverse. At fixed \(\ell\), \(\Phi_\ell\) is a fixed explicit polynomial. Building \(A\) through numerical degree \(M\) at the prescribed precision uses polynomial bit work in \(M,k\) by elementary series arithmetic with that polynomial. [Bröker, Lauter and Sutherland, classical modular polynomial](https://arxiv.org/pdf/1001.0402#page=1)

For \(\ell\ge5\), this computes the divisor-sum prefix as well. Put \(u=Df/f\), formed by dividing \(D(f/q)\) by \(f/q\) and adding one. The identities \(f=\Delta/E_4^3\), \(D\Delta/\Delta=E_2\) and the Ramanujan system give
\[
       u=E_6/E_4,\qquad
       E_4=u^2/(1-1728f),\qquad
       E_2=3\,DE_4/E_4+u .
\]
All divisions are by unit series, and \(-24\) is an \(\ell\)-unit. Thus the prefix of \(f\) through \(M+1\) yields \(\sigma_1(n)\bmod\ell^k\) for \(1\le n\le M\) at the stated polynomial prefix cost. [Modular identities and normalizations](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.4171/176-1/33/HirzebruchLectureECM2016.pdf#page=20)

This implementation writes numerical prefixes. Neither its cost nor the finite-precision uniqueness result supplies the isolated coefficient at an unfactored index in \(L_N[1/4,O(1)]\) bit work.
