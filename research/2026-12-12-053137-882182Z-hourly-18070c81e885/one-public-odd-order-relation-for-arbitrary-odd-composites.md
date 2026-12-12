# One public odd-order relation for arbitrary odd composite inputs

Fix \(0<\varepsilon<1/4\). After elementary preprocessing, the shrinking prime-twist and one-relation reduction extends to every odd nonsquare composite \(N\), including inputs with repeated prime factors and an unbounded number of distinct prime divisors. It acquires two distinct prime helpers
\[
 \ell_1,\ell_2\le 2N^{1/4+\varepsilon},
\]
and a bank of \(k\) exact independent uniform classes in one held imaginary quadratic order, in expected \(k\operatorname{poly}_\varepsilon(\log N)\) bit work. Its public odd-order keys have canonical reduced ideal norms \(O(N^{5/8+\varepsilon/2})\). One verified nonzero integer relation selected only from the permitted public transcript gives a proper factor with probability at least
\[
                  1-2^{1-\omega(N)}\ge \tfrac12.             \tag{1}
\]
Here \(\omega(N)\) counts distinct prime divisors. The sampler and receiver need neither the factorization of \(N\) nor its squarefree kernel. The relation is still a required input. No method for acquiring it at \(L_N[1/4,O(1)]\) cost is asserted.

This extends the [one-public-relation theorem](https://github.com/sashakolpakov/wimmelbilder/blob/4ce8aa1ea66c199d18b0d8bf624ba57a4a7ff41e/research/2026-12-12-051607-613134Z-hourly-f22c64c9d8fa/one-public-odd-order-relation-after-an-effective-prime-twist.md) and [Shrinking the prime twists in the one-relation factoring criterion](https://github.com/sashakolpakov/wimmelbilder/blob/068e5f351ba2750f3de86461f78f238c0c657831/research/2026-12-12-052003-441576Z-hourly-06bf90244ea7/shrinking-prime-twists-from-factored-quadratic-ideal-norms.md). The additional points are the full prime-power sign map, the nonmaximal-order genus count, the imprimitive character estimate, and an exact sampler valid at unknown conductors. The extension and the uniform character estimate were checked in the project discussion with the connected-relations reviewer.

## 1. Inputs and the written orders

Primality testing, removal of factors two and three, and exact perfect-power detection are polynomial-time operations. A nontrivial perfect power already gives a proper divisor, after which its base can be factored recursively. Thus the unresolved residual inputs may be assumed odd, coprime to three, nonsquare, and to have at least two distinct prime divisors. The proof below does not otherwise require the residual to be free of perfect powers. Finite inputs below any effective threshold in the estimates can be factored directly.

Put \(\chi(a)=(a/N)\), evaluated by the Jacobi algorithm. Because \(N\) is nonsquare, its primitive inducing character \(\chi_0\) is nonprincipal. Its conductor \(q\) is the product of the primes appearing to odd exponent in \(N\), so \(1<q\le N\) is odd and squarefree. These facts are used only in the proof.

Use the following admissible residue table:
\[
\begin{array}{c|c|c}
 N\bmod8&\mathcal A_N&b\text{, the excluded residue}\\ \hline
 1&\{3,5,7\}&1\\
 3&\{1,3,5\}&7\\
 5&\{1,3,7\}&5\\
 7&\{1,3,5\}&7 .
\end{array}                                                   \tag{2}
\]
A helper is an odd prime \(\ell\nmid N\) with \(\chi(\ell)=-1\) and \(\ell\bmod8\in\mathcal A_N\). Given it, write \(\theta^2=-\ell N\) and define the order
\[
 O_\ell=
 \begin{cases}
 \mathbb Z[(1+\theta)/2],&\ell N\equiv3\pmod4,\\
 \mathbb Z[\theta],&\ell N\equiv1\pmod4.
 \end{cases}\qquad
 \Delta_\ell=
 \begin{cases}
 -\ell N,&\ell N\equiv3\pmod4,\\
 -4\ell N,&\ell N\equiv1\pmod4.
 \end{cases}                                                  \tag{3}
\]
These are the written orders, not an instruction to compute the maximal orders. For the proof write \(N=n f^2\) with \(n>1\) squarefree. Since \(f\) is odd and \(f^2\equiv1\pmod8\), the order in (3) has conductor exactly \(f\) in \(\mathbb Q(\sqrt{-\ell n})\). In particular its conductor is odd, even if some native prime powers are large.

## 2. Acquiring the small helpers without the primitive conductor

Choose a nonprincipal dyadic quadratic character \(\eta\) whose kernel on odd classes modulo eight is \(\{b,r\}\), where \(r\ne b\). For \(b=1\) or \(5\), the character of discriminant \(-4\) works; for \(b=7\), use discriminant \(8\). Fix a rational \(\alpha\) with \(1/4<\alpha<1/4+\varepsilon\), and take the first power of two \(T\) at least \(N^\alpha\). Integer-power comparisons compute this cutoff exactly. In a second helper search also exclude the first helper. Let \(S\) be the prime support of \(6N\), together with that previous helper when present. Coprimality to \(S\) is tested by a gcd with \(6N\), or \(6N\ell_1\) in the second search, without listing the native primes.

Each attempt chooses fairly between two raw trials.

* Draw a uniform integer up to \(T\). Accept a prime in class \(r\bmod8\), coprime to \(S\), with \(\chi=-1\).
* Draw a factored integer \(n\le T=2^j\) with raw probability \(\tau(n)/[(j+1)T]\). Reject it if it meets \(S\). At a known prime \(a\mid n\), compute \(\chi(a)\eta(a)\). If this is \(+1\), give exponent \(e\) local weight \(e+1\); if it is \(-1\), give weight one for even \(e\) and zero for odd \(e\). Let \(a(n)\) be the product of these weights. Retain with probability \(a(n)/\tau(n)\), and then require \(\chi(n)=-1\).

The factored-integer proposal uses random factored integers, not calls to factor arbitrary integers. It has expected polynomial bit cost. Its exact ordered-product normalization is the same as in the smaller-helper proof. [Kalai, *Generating Random Factored Numbers, Easily*](https://www.cs.cmu.edu/afs/cs/user/akalai/genfactor/web/factor/factor.html).

For interpretation, \(a(n)\) is the number of integral ideals of norm \(n\) in the quadratic field of primitive character \(\xi_0=\chi_0\eta\), which may be real or imaginary. No defining discriminant or conductor of this field is needed computationally. All sampled primes lie outside \(2N\), where its splitting symbol is precisely the Jacobi product just used. In a retained \(n\), some prime \(\ell\) has odd valuation and \(\chi(\ell)=-1\). The local weight forces this prime to split, hence
\[
 1=\chi(\ell)\eta(\ell),\qquad \eta(\ell)=-1.
\]
It is outside the kernel \(\{b,r\}\), so it is admissible. Return the least such prime, for example. Every integer used here has \(O(\log N)\) bits.

The required uniform cancellation is
\[
 \sum_{\substack{n\le T\\(n,S)=1}}\chi(n)a(n)
                  \ll_\varepsilon T N^{-\delta_\varepsilon}
                  \quad(\delta_\varepsilon>0).               \tag{4}
\]
On the retained units this is the convolution \(\chi_0*\eta\), with its factors at \(S\) deleted. To check the conductor dependence, allow \(N^{1/4+c}\le X\le2N\) for fixed \(c>0\), and split the hyperbola at
\[
 U=N^{1/4+c/2},\qquad V=X/U.
\]
The bounded partial sums of the fixed character \(\eta\) make the first leg and overlap \(O(U)\). For the other leg, Burgess with a sufficiently large fixed parameter gives
\[
 \left|\sum_{a\le H}\chi_0(a)\right|
                \ll_c H N^{-\kappa_c}
 \quad(U\le H\le2N),                                         \tag{5}
\]
uniformly in the unknown \(q\le N\). Indeed its bound
\(H^{1-1/r}q^{(r+1)/(4r^2)+\gamma}\) is at most the same expression with \(q=N\); choose \(r\) large and then \(\gamma>0\) small. For lengths exceeding \(q\), remove complete periods and apply the bound to the remainder, whose length is at most \(H\). Finitely small conductors satisfy the same conclusion by periodicity. The second leg is therefore \(O_c(X(1+\log X)N^{-\kappa_c})\). The odd conductor is squarefree, so the arbitrary-fixed-\(r\) Burgess estimate applies. [Burgess inequality for cubefree moduli, Theorem 1.1 and introductory bound](https://arxiv.org/pdf/2511.17778#page=2).

Deleting the Euler factors multiplies the convolution series by
\[
 \prod_{a\in S}(1-\chi_0(a)a^{-z})(1-\eta(a)a^{-z}).
\]
Its total absolute coefficient sum is at most
\(4^{|S|}\le4^{\omega(N)+3}=N^{o(1)}\), uniformly over all inputs. For terms indexed by \(d\le N^\lambda\), apply the preceding estimate at \(T/d\), taking \(\lambda\) smaller than half the fixed margin \(\alpha-1/4\). For \(d>N^\lambda\), use
\(\sum_{m\le T/d}\tau(m)\ll(T/d)(1+\log T)\).
The \(N^{o(1)}\) factor is absorbed by the fixed power savings in both ranges. This proves (4). These Euler factors are proof devices, not an instruction to factor \(N\).

The fixed-modulus prime number theorem supplies \(\gg T/\log T\) primes in class \(r\bmod8\), after deleting \(O(\log N)\) primes in \(S\). If at least half have \(\chi=-1\), the first trial succeeds with probability \(\gg1/\log T\). Otherwise at least half have \(\chi=+1\). Since \(\eta=1\) in this class, these primes split in the field of \(\xi_0\), and already supply \(\gg T/\log T\) ideals. Thus
\[
 \sum_{\substack{n\le T\\(n,S)=1}}a(n)\gg T/\log T.
\]
Subtract (4) and divide by two. The second trial then accepts with probability \(\gg_\varepsilon1/[(j+1)\log T]\). This argument applies even if the field has an exceptional real character. Repeating after adding the first helper to \(S\) produces two distinct helpers in expected \(\operatorname{poly}_\varepsilon(\log N)\) bit work. The constants and the finite initial cutoff are effective. [Prime number theorem in fixed arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf).

## 3. Full prime-power signs in the nonmaximal order

Let \(G=\operatorname{Pic}(O_\ell)\), the proper invertible ideal class group. For every full native prime power \(P=p^a\parallel N\), the ideal
\[
 I_P=(P,\theta)
\]
is integral and invertible, and
\[
 I_P^2=P(P,\theta,-\ell N/P)=(P).                              \tag{6}
\]
The final equality uses \((P,\ell N/P)=1\). This directly proves invertibility even at conductor primes. A unit derivative at the repeated root is not required.

On \(G[2]\) define the native-sign homomorphism
\[
 \rho:G[2]\longrightarrow
 \{z\in(\mathbb Z/N)^\times:z^2=1\}/\{\pm1\}
                 \simeq C_2^{\,\omega(N)-1}.                 \tag{7}
\]
Take a representative \(J\) of norm \(A\) coprime to \(N\), write \(J^2=(\beta)\), and send its class to \(\sigma(\beta)/A\), where \(\sigma(\theta)=0\) and \(\sigma((1+\theta)/2)=1/2\) when needed. The norm of \(\beta\) is \(A^2\). Changing representatives multiplies numerator and denominator by the same scalar square modulo \(N\); the unit ambiguity of a generator is a global sign.

Surjectivity includes all native prime powers. The representative
\[
 J_P=\frac{P+\theta}{P}I_P,\quad
 A_P=P+\ell N/P,\quad
 J_P^2=(P-\ell N/P+2\theta)                                  \tag{8}
\]
has norm \(A_P\) coprime to \(N\). Its normalized scalar is \(-1\) modulo \(P\) and \(+1\) modulo every other full native prime power.

Put \(T_\ell=[(\ell,\theta)]\). In the even-discriminant case also put \(T_2=[(2,1+\theta)]\). Their squares are generated by \(\ell\) and \(2\), respectively, so they lie in the kernel of (7). The nonmaximal genus formula gives
\[
 |G[2]|=
 \begin{cases}
 2^{\omega(N)},&\Delta_\ell\text{ odd},\\
 2^{\omega(N)+1},&\Delta_\ell\text{ even}.
 \end{cases}                                                 \tag{9}
\]
Indeed the number of distinct odd prime divisors of \(\Delta_\ell\) is \(\omega(N)+1\). The even discriminant here is \(12\) or \(28\bmod32\). These are precisely the two corresponding cases in the order genus formula; it applies to proper ideals at arbitrary conductors. Also \(|G/G^2|=|G[2]|\). [Ibukiyama, *Genus character L-functions of quadratic orders*, Proposition 3.4, printed p. 12](https://arxiv.org/pdf/2303.14983#page=12).

For any odd \(p\mid N\), the norm symbol \((\operatorname{Nm}J/p)\), on representatives prime to \(p\), is a class character. A unit of the local written order has square norm modulo \(p\), including when \(p\) divides the conductor. The public character \(\chi\) is the product of these characters with multiplicities \(v_p(N)\) modulo two. Thus
\[
 \chi(T_\ell)=-1,\qquad \chi(T_2)=(2/N).
\]
The auxiliary character \(\chi_\ell\) satisfies
\[
 \chi_\ell(T_2)=(2/\ell),\qquad
 \chi_\ell(T_\ell)=(N/\ell),                                  \tag{10}
\]
using the representative of norm \(\ell+N\) for the last value.

Exactly as in the residue table (2), these characters are injective on the auxiliary subgroup. Explicitly, when \((2/N)=1\), the retained even cases \((N,\ell)\equiv(1,5),(7,3)\pmod8\) have \((2/\ell)=-1\). When \((2/N)=-1\), the retained even cases are \((3,3),(5,1)\), and reciprocity gives \((2/\ell)(N/\ell)=-1\). Hence the auxiliary subgroup has size two or four, respectively. Surjectivity and (9) identify it with the entire kernel:
\[
 K=\ker\rho=
 \begin{cases}
 \langle T_\ell\rangle,&\Delta_\ell\text{ odd},\\
 \langle T_2,T_\ell\rangle,&\Delta_\ell\text{ even},
 \end{cases}
 \qquad K\cap G^2=\{1\}.                                     \tag{11}
\]
This argument uses the full native support, not just the primes of odd valuation.

## 4. Exact Haar samples at the unknown conductor

The two helpers give distinct fundamental cores, because the first contains the prime \(\ell_1\) and the second contains \(\ell_2\), both outside \(N\). Write \(\Delta_j=f^2D_j\), where \(D_j\) is fundamental, only for the proof. Set \(M\ge\max|\Delta_j|\) with \(\log M=O(\log N)\). Tatuzawa's threshold-free first theorem, with common parameter \(1/\log M\), gives
\(L(1,\chi_{D_j})\ge c/\log M\) for at least one of the two fields. For that index \(j\), the order class-number formula yields
\[
 \frac{h(\Delta_j)}{\sqrt{|\Delta_j|}}
 =\frac1\pi L(1,\chi_{D_j})
             \prod_{p\mid f}(1-\chi_{D_j}(p)/p)
 \gg\frac1{(\log M)(1+\log_2 f)}.                             \tag{12}
\]
All these fields have only the units \(\pm1\). The product bound follows from
\(\prod_{p\mid f}(1-1/p)\ge1/(1+\omega(f))\).
The common-parameter exception is at most one field, irrespective of the size of its fundamental conductor. [Tatuzawa, Theorem 1, printed p. 164](https://www.jstage.jst.go.jp/article/jjm1924/21/0/21_0_163/_pdf/-char/en#page=2) · [Conrad, quadratic order class-number formula, Theorem 5.3](https://kconrad.math.uconn.edu/blurbs/gradnumthy/conductor.pdf).

Use the exact all-order descriptor sampler, rather than the maximal-order ideal-count proposal. At \(\Delta<-4\), let \(A=\lfloor\sqrt{|\Delta|/3}\rfloor\),
\(H=1+\lfloor\log_2\lfloor\sqrt A\rfloor\rfloor\), and
\(Z_*=2A\lceil\log_2(2A)\rceil\).
That sampler gives each canonical primitive reduced form raw mass \(1/(8HZ_*)\), in expected polynomial bit work per raw trial. It generates factored leading coefficients, ranks all roots of \(b^2\equiv\Delta\pmod{4a}\), including multiple roots, and rejects nonprimitive or noncanonical forms. It never factors the conductor. Thus its acceptance is exactly \(h(\Delta)/(8HZ_*)\). [Exact uniform sampling in a held order](https://github.com/sashakolpakov/wimmelbilder/blob/44aea42625accc73463ed25e3abe98aa9775ee4d/research/2026-12-10-105511-750594Z-hourly-66a6950c7c0f/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order).

Run one independent raw trial in each order per round and stop when one has \(k\) acceptances, using a fixed tie rule. By (12) one order has inverse-polynomial acceptance. Conditional on the winning order and all acceptance indicators, its accepted classes are independent Haar samples. Stopping uses indicators, not running times. Consequently the expected total cost is \(k\operatorname{poly}_\varepsilon(\log N)\). Random factored norms in this source are generated together with their factorizations. There is no recursive factoring assumption in the acquisition.

## 5. The public relation and a factor at every native power

Choose a public \(B=O(\log N)\) with \(2^B>|G|\), using the elementary count of reduced forms. Keep the original \(g_1,\ldots,g_k\) private and publish only \(h_i=g_i^{2^B}\), their canonical representatives, the held order, and helper-selection and acceptance data. The permitted transcript excludes the original classes, their norm factorizations, and internal powering certificates exposing them.

Given a verified nonzero relation \(\prod h_i^{c_i}=1\) selected using only this transcript and independent coins, remove the largest common power of two from its coefficients, obtaining \(v\) with an odd coordinate. This is still a relation on the odd-order keys. Then
\[
                         u=\prod g_i^{v_i}
\]
has trivial odd part and is exactly Haar in \(G_2\), conditional on the held group, the permitted transcript, and a successful relation. Take its terminal involution when \(u\ne1\). If \(u\) has order at least four, its terminal lies nontrivially in \(G^2\), so (11) makes it mixed. If it has order two, it fails precisely when \(u\in K\). Including the identity, the exact failure event is \(u\in K\). Hence
\[
 \Pr(\text{mixed terminal}\mid G,\text{ verified public relation})
       =1-\frac{|K|}{|G_2|}
       \ge1-\frac{|K|}{|G[2]|}
       =1-2^{1-\omega(N)}.                                  \tag{13}
\]

Reading a computed involution does not require enumerating the native primes. Let its primitive reduced form be \(F(X,Y)=aX^2+bXY+cY^2\). Test \(\gcd(a,N)\). A proper gcd is already a factor. If it is one, the represented ideal is native-unit. If it is \(N\), every \(p\mid N\) divides \(a\); the discriminant relation forces \(p\mid b\), and primitivity forces \(p\nmid c\). Thus \(F(1,1)=a+b+c\) is coprime to \(N\). The proper variable change with first column \((1,1)\) supplies a native-unit representative. Only two values are needed, regardless of \(\omega(N)\).

Square this representative and compute its equivalence to the principal form, retaining the usual generator certificate. Its normalized scalar in (7) is a root of one modulo every \(p^{v_p(N)}\). A mixed scalar \(z\) yields the proper divisor \(\gcd(z-1,N)\), a product of full native prime-power blocks. Binary-form arithmetic and these certificates have polynomial cost in the written discriminant, bank, and relation bit lengths. The auxiliary native-unit representative may have a larger norm than the canonical reduced norm; it is used for this readout only and is not submitted for factorization. Early proper gcds can only improve the overall success probability over (13).

## 6. The recursive allowance and the remaining operation

Every canonical class representative computed in the held order, including all public keys and any later class products or powers, has leading norm at most
\[
 \sqrt{|\Delta_\ell|/3}
       =O(N^{\,5/8+\varepsilon/2})<N                         \tag{14}
\]
for all sufficiently large \(N\). Calls to factor these arbitrary integers are now within the same all-input domain after the elementary preprocessing in Section 1. They are a conditional resource allowance, not a supplied principal relation.

For example, put \(Q(N)=(\log N)^{1/4}(\log\log N)^{3/4}\). If all smaller factoring calls have a uniform bound \(\exp(AQ(n))\), a bank of \(\exp(o(Q(N)))\) calls on the norms in (14) has total cost
\[
 \exp\!\left((A(5/8+\varepsilon/2)^{1/4}+o(1))Q(N)\right).
\]
All actual setup, class arithmetic, verification, and the constant expected number of independent successful relation calls fit the quarter-scale budget whenever the stipulated relation procedure and its written output do. Failures of that procedure, including their repetition cost, belong to its acquisition budget. One must still construct that public odd-key relation with a uniform cost and success bound. The extension proves that neither repeated native prime powers nor arbitrary smaller norm inputs obstruct the stated reduction.
