# Nonzero-numerator conditioning and supplied-factor prefixes

Let \(b>1\) and \(H\) be positive binary integers with \(3\nmid b\) and \(b\mid H\). All interval endpoints below are integers. Operands are positive and prime to three; put \(C_2=\zeta_3(2)\). The [published joint sampler](joint-numerator-refreshes-for-a-symmetric-fejer-law.md) includes numerator zero. Here
\[
 K_H(axy/b)=H\mathbf1_{b\mid axy},
\]
so conditioning on \(1\le a<b\) gives operand weight
\[
 w_*(x,y)=x^{-2}y^{-2}\bigl((xy,b)-1\bigr).                 \tag{1}
\]
We give exact positive reductions and a supplied-factor interval source. They do not acquire this unrestricted conditioning. The univariate reduction is from the beta support review, the supplied-factor construction from the convex-source review, and the all-input factor equivalence below from the companion discussion.

## Exact conditioning and factor equivalences

Put \(d_x=(x,b)\), and let
\[
 S_+=\sum_{3\nmid x}d_x/x^2,\quad S_-=\sum_{3\nmid x}(d_x-1)/x^2,
 \qquad \mu_+(x)=d_x/(S_+x^2),\quad
 \mu_-(x)=(d_x-1)/(S_-x^2).                                \tag{2}
\]
These masses are finite and \(S_->0\). The law \(\mu_+\) is already paid by the unrestricted phase-zero refresh with held operand one in the linked source. Analytically,
\[
 S_+/C_2=\sum_{d\mid b}\varphi(d)/d^2\le1+\log b.          \tag{3}
\]
This follows from \((x,b)=\sum_{d\mid(x,b)}\varphi(d)\); execution does not evaluate the divisor sum.

Given an exact \(\mu_-\) sampler, draw an equal mixture of \(\mu_-\otimes\mu_+\) and its transpose. On its support
\[
 E=(d_x-1)d_y+(d_y-1)d_x>0,\qquad
 E\ge d_xd_y-1\ge(xy,b)-1.
\]
Accept with the rational probability \(((xy,b)-1)/E\). Writing \(Z=\sum w_*(x,y)\), its acceptance is \(Z/(2S_-S_+)\). Since \((xy,b)\ge d_x\),
\[
 C_2S_-\le Z\le2S_-S_+,\qquad
 \Pr(\text{accept})\ge[2(1+\log b)]^{-1}.                 \tag{4}
\]
Then, for \(g=(xy,b)>1\), choose \(j\) uniformly from \(1,\ldots,g-1\) and set \(a=(b/g)j\). This is the desired joint law conditioned on \(a\ne0\). Conversely, retain a draw from that conditioned joint law only when \(y=1\). Its \(x\) law is \(\mu_-\), and
\[
 \Pr(y=1)=S_-/Z\ge[2C_2(1+\log b)]^{-1}.                 \tag{5}
\]
Thus both sampling tasks are equivalent with expected polynomial overhead in \(\log b\). A supplied sampler's own cost and output-length moments remain charged. Neither direction computes an unknown normalizer.

An exact \(\mu_-\) sampler would also be an all-input factor selector. Remove factors two and three and perform a primality test first. For a remaining composite \(b\), let \(p\le\sqrt b\) be its least prime factor, used only in the proof. A \(\mu_-\) output already has \((x,b)>1\). Its failure to split \(b\) therefore means \(b\mid x\). Since
\[
 S_-/C_2\ge(p-1)/p^2,
\]
its failure probability is
\[
 \frac{C_2(b-1)/b^2}{S_-}
 \le\frac{(b-1)p^2}{b^2(p-1)}
 \le\frac{3}{2\sqrt b}.                                  \tag{6}
\]
This covers repeated primes. Repeated sampling and verified gcds, followed recursively on composite factors, give complete factorization with \(O(\log b)\) expected sampler calls and polynomial additional work.

Conversely, a supplied complete factorization samples \(\mu_-\) without enumerating divisors or rejecting a rare event. For \(p_i^{e_i}\Vert b\), set
\[
 w_i(0)=1,\quad w_i(j)=\varphi(p_i^j)/p_i^{2j}\ (j\ge1),
 \qquad A_i=\sum_{j=0}^{e_i}w_i(j).
\]
Choose the first nonzero exponent index \(i\) with rational weight
\((A_i-1)\prod_{l>i}A_l\). Choose its positive exponent proportionally to \(w_i(j)\), earlier exponents zero, and later exponents independently with weights \(w_l(j)\). These weights telescope to \(\prod A_i-1\), so \(D>1\) has mass proportional to \(\varphi(D)/D^2\). Draw \(U\) from the reciprocal-square law on ternary units and put \(x=DU\). Its density is exactly (2). The total local exponent inventory is at most \(\log_2 b\); all rational heights and expected bit costs are polynomial. This equivalence states the missing selector, not a new unrestricted sampler.

## A supplied factored divisor prices numerator intervals

Supply \(Q>1\), \(Q\mid b\), with its complete prime factorization. Put \(c=b/Q\), and restrict \(a=cu\) to a supplied interval \([A,B]\subseteq[1,b-1]\). Let
\[
 L=\max(1,\lceil A/c\rceil),\qquad
 U=\min(Q-1,\lfloor B/c\rfloor).
\]
An empty interval has zero mass. Define multiplicatively
\[
 z(1)=1,\qquad z(p^e)=p^{-2e}(e+1-e p^{-2}).
\]
Under independent normalized reciprocal-square operands,
\(\Pr(v_p(x)=i)=(1-p^{-2})p^{-2i}\); hence
\[
 \sum_{x,y}\frac{\mathbf1_{b\mid cuxy}}{x^2y^2}
   =C_2^2 z\bigl(Q/(u,Q)\bigr).                            \tag{7}
\]
For \(p^e\Vert Q\), set
\[
 c_p(0)=z(p^e),\quad
 c_p(j)=z(p^{e-j})-z(p^{e-j+1})
 =(e-j+1)(1-p^{-2})^2p^{-2(e-j)}>0\quad(1\le j\le e),
\]
and \(C_d=\prod_{p^e\Vert Q}c_p(v_p(d))\). Primewise telescoping gives
\[
 \sum_{u=L}^U z\bigl(Q/(u,Q)\bigr)
 =\sum_{d\mid Q}C_d
   \left(\lfloor U/d\rfloor-\lfloor(L-1)/d\rfloor\right). \tag{8}
\]
Multiply by \(HC_2^2\) for raw Fejér mass. Enumerating the supplied divisors costs
\(\tau(Q)\operatorname{poly}(\log b+\log H+\text{requested bits})\), with no factorization of \(c\). The rational quantity (8) is exact: \(Q^2\operatorname{rad}(Q)^2\) is a common coefficient denominator. In particular \(Q=p^e\) costs only \((e+1)\operatorname{poly}(\log b+\log H+\text{requested bits})\).

For an exact numerator draw, choose \(d\) by its positive summand in (8), then uniformly choose a multiple \(u\) of \(d\) in \([L,U]\). Output \(a=cu\). No interval-length enumeration occurs.

Exact operand completion is also paid. Given \(u\), the supplied factors determine \(q=Q/(u,Q)\). For each \(p^e\Vert q\), write \(t=p^{-2}\). Choose \(j\in\{0,\ldots,e-1\}\), each of weight \(1-t\), or \(j=e\) of weight one. In the former case take
\((v_p(x),v_p(y))=(j,e-j+G)\); in the latter take
\((e+G_1,G_2)\), where \(\Pr(G=k)=(1-t)t^k\). These are exactly the disjoint cases \(v_p(x)=j<e\) and \(v_p(x)\ge e\), conditioned on \(v_p(x)+v_p(y)\ge e\). One coin and a uniform choice select the \(j<e\) cases. Independently draw two reciprocal-square integers coprime to \(3q\), then insert the chosen prime powers. The usual dyadic reciprocal-square envelope has total mass two and admitted mass at least one, so these latter draws have acceptance at least \(1/2\). The geometric tails give polynomial expected bit work and output-length moments; \(q=1\) uses no prime blocks.

## What remains unsupplied

The canonical interval mass is exactly
\[
 F([A,B])/H=\sum_{3\nmid xy}x^{-2}y^{-2}
       \#\{a\in[A,B]:b\mid axy\}.                          \tag{9}
\]
For fixed operands the count is a floor difference on multiples of \(b/(xy,b)\). That local computation does not sum over the operands. Taking \(Q=b\) in (8) requires the supplied full factorization and the displayed numerical \(\tau(b)\) inventory. Precision is benign: \(x=b,y=1\) contributes \((B-A+1)/b^2\) to (9), so a genuine fine absolute prefix source would normalize with only \(O(\log b)\) additional guard bits.

The exact smaller source question is therefore to acquire \(\mu_-\), or its gcd-weighted reciprocal-square prefixes, without supplied factorization or rare rejection. Equations (4)–(6) explain why this would yield useful conditioning and factor recovery. No such acquisition or all-input \(L[1/4,O(1)]\) factoring algorithm is asserted here.
