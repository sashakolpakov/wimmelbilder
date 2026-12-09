# Known cofactors and four-square complement automorphisms

Let \(N=pq\), \(5\le p<q\), \(H\) odd squarefree and coprime to \(N\), and \(M=NH\). Trial division handles prime factor \(3\). Put \(L_A=A^\perp\cap\mathbb Z^4\). A **mixed** automorphism has opposite discriminant signs at \(p,q\), irrespective of helper primes.

We use the [shell/factorization law](uniform-four-square-and-orthogonal-twins.md) and [complement automorphism test](four-square-complement-automorphism-test.md). The peeling argument is ROOT's, independently checked here and by both peers.

The discriminant group is cyclic of order \(M\). A primitive reflection normal has divisibility \(D\mid M\) and squared length \(kD\), \(k=1,2\); it flips precisely the primes dividing \(D\). Every mixed automorphism entails a mixed reflection: up to \(-I\), rotation orders are \(1,2,3,4,6\); odd orders give trivial signs, order four has no \(-1\) eigenvalue at odd primes, and cubing order six preserves the signs and gives order two. Thus relevant divisors are \(D=pd,qd\), \(d\mid H\).

## Uniform enlarged shell

Let \(A\) be uniform on the ordered, signed integral norm-\(M\) shell, of size \(8\sigma(M)\), and let \(r_3(t)\) count ordered, signed three-square representations. For \(D\mid M\), \(K=M/D\), the expected number of reflection axes of divisibility \(D\) is
\[
W_D=\frac{2^{\omega(D)-1}}{\sigma(M)}
\left[r_3(K)\prod_{\ell\mid D}{\bf1}_{(-K/\ell)=1}
+r_3(2K)\prod_{\ell\mid D}{\bf1}_{(-2K/\ell)=1}\right]. \tag{1}
\]
Symbols are Legendre symbols. Write \(A=\gamma\delta\) with independent uniform factors of norms \(D,K\); each \(A\) has eight factorizations. A normal is \(\gamma u\), with \(\|u\|^2=k\), \(u\cdot\delta=0\), and every local row of \(\gamma\) an eigenline of \(u\bar\delta\). This traceless matrix has determinant \(kK\), giving zero or two eigenlines. The four norm-one directions up to sign contribute \(4r_3(K)\); the twelve norm-two directions contribute \(4r_3(2K)\), using \((a,b,c)\mapsto(b+c,b-c,2a)\) and the unique even coordinate in a representation of \(2K\). Divide by \(8\sigma(K)\).

For relevant \(D\), at most one axis occurs: a common row for two distinct short directions would make their commutator singular at a prime \(\ell\mid D\), \(\ell\ge5\), but its norm is \(4K^2\) times an integer in \(\{1,2,3,4\}\). Thus (1) is also that divisor event's probability.

Since \(r_3(t)\ll_\epsilon t^{1/2+\epsilon}\), summing (1) over all \(pd,qd\) gives
\[
\Pr(\text{mixed})\ll_\epsilon
N^\epsilon\frac{\sqrt p+\sqrt q}{N}\,
H^{-1/2+2\epsilon}. \tag{2}
\]
Indeed \(\sigma(M)\ge M\), and
\(\sum_{d\mid H}2^{\omega(d)}/\sqrt d
=\prod_{\ell\mid H}(1+2/\sqrt\ell)\ll_\epsilon H^\epsilon\).
This is a uniform-shell bound, not a bound for a planted product.

## A positive all-input source

[Kalai, Claims 2–3](https://link.springer.com/content/pdf/10.1007/s00145-003-0051-5.pdf), supplies uniform factored \(T\in[1,2N]\) at expected polynomial bit cost. Retain odd \(T\) with Jacobi symbol \((T/N)=-1\), with exact acceptance \(\varphi(N)/(4N)\gg1\). Choose a known prime \(r\mid T\) with \((r/N)=-1\). It is odd, coprime to \(N\), and at most \(2N\).

Choose fairly between \(M=N,rN\), then sample its uniform shell. At the hidden prime \(\ell\) with \((r/\ell)=-1\), put \(K=M/\ell\) using integer division. The two choices toggle \((-2K/\ell)\); exactly one makes it positive. Also \(r_3(2K)>0\) for odd \(K\), by the three-square theorem. Equation (1) with \(D=\ell\) proves
\[
\Pr(\text{mixed})\ge
\frac{1}{2(p+1)(q+1)(2N+1)}. \tag{3}
\]
This proves positive incidence, not a quarter-cost success bound.

## A preselected one-sided multiplier

Fix integral \(\lambda\) of norm \(H\), independently of fresh uniform norm-\(N\) \(\alpha\), and put \(A=\alpha\lambda\). This is not the uniform enlarged shell. For every such \(H\), however large,
\[
\Pr(\operatorname{Aut}(L_A)\text{ mixed})
\le 22464\left(\frac1{p+1}+\frac1{q+1}\right). \tag{4}
\]

For a reflection of divisibility \(pd\), write \(\alpha=\gamma_p\delta_q\) using independent uniform prime-norm factors, and put \(\eta=\delta_q\lambda\). Since \(v\bmod p\) is proportional to \(A\bmod p\), left division gives \(v=\gamma_p w\) with integral primitive \(w\perp\eta\) and \(w^2=kd\). At every \(\ell\mid d\), invertibility of \(\gamma_p\) shows \(w\bmod\ell\) proportional to \(\eta\). Hence \(d\mid\operatorname{div}_{L_\eta}(w)\). Conversely this divisibility divides both \(w^2\) and \(\det L_\eta=qH\), so it equals \(d\). Thus \(w\) is a reflection axis of the fixed positive ternary lattice \(L_\eta\).

There are at most \(C=|\mathrm{GL}_3(\mathbb F_3)|=11232\) such axes: its finite automorphism group injects modulo \(3\), since the principal level-three congruence subgroup is torsion-free. Conditional on \(\eta\), each axis requires the row of \(\gamma_p\) to be an eigenline of \(w\bar\eta\bmod p\). This matrix is traceless with nonzero norm \(kdqH\bmod p\), so is nonscalar and has at most two eigenlines. The row is uniform, giving \(2C/(p+1)\). Reverse the factor order for divisibility \(qd\), proving (4). No factorization is executed in this probability argument. Current-sample-dependent choices of \(\lambda\) are outside its scope.

Hurwitz-gcd uniformization extends to odd squarefree \(M\) without factoring it. Modular-unit acceptance is at least \(1/[2(\omega(M)+1)]\), giving expected polynomial work in \(\log M\), including the seed. The ternary automorphism test is polynomial in fixed rank. Test every discriminant action by gcd with \(N\), so a known helper is not counted as success. Reference samplers reject failed unit gates; optional proper-factor exits only add success by coupling. No adaptive multiplier or quarter-cost all-input factoring algorithm is obtained.
