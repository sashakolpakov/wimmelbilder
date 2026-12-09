# Saved-root gate mass for the fixed elliptic orbit

This note measures the saved-root gate in the [existing fixed orbit](variable-gap-positive-word-menu-2026-12-04/variable-gap-norm-minus-one-forward-elliptic-source.md). It gives an exact finite law on every input in the orbit theorem's range and a prevalence estimate over balanced pairs of primes equal to \(3\bmod4\). It also bounds the frequency of the small-order cases in the separate [already acquired preconditioned orbit](variable-gap-order-and-incidence-2026-12-04/actual-order-preconditioned-menu-incidence.md) on the same prime-pair population. The probability of a nonempty matching catalogue remains open.

## Exact finite law at a fixed input

Use the curve \(E:y^2=x^3-2x\), point \(P=(2,2)\), and point \(T=(0,0)\) of order two. All probabilities in this section are under the existing uniform reference law \(\mu\) on \(H=\langle(P_p,P_q),(T_p,T_q)\rangle\) at a fixed pair of distinct primes \(p,q\ge7\). Set \(h_\ell=\operatorname{ord}(P_\ell\bmod\langle T_\ell\rangle)\), \(g=\gcd(h_p,h_q)\), \(e=\gcd(g,2)\), and \(d=g/e\). Use the full-four-root criterion of the fixed orbit, namely \(g\mid2v\) for a presentation \(v(P_p,P_q)+j(T_p,T_q)\) of the endpoint. Let \(F\) denote this scalar condition, defined before imposing endpoint validity. A good endpoint in \(F\) has the four saved roots with equal conditional mass as proven in the existing orbit theorem.

The residue \(v\bmod d\) is well defined on \(H\), since any change in presentation changes \(v\) by a multiple of both \(h_p\) and \(h_q\). The map onto \(\mathbb Z/d\mathbb Z\) is surjective. Its kernel is \(K=\langle d(P_p,P_q),(T_p,T_q)\rangle\), so \(\mu(F)=1/d\) and the conditional law is uniform on \(K\). At each prime \(\ell\) let \(K_\ell=\langle dP_\ell,T_\ell\rangle\) and \(a_\ell=h_\ell/d\). The quotient \(K_\ell/\langle T_\ell\rangle\) is cyclic of order \(a_\ell\), irrespective of whether \(T_\ell\) belongs to \(\langle dP_\ell\rangle\). Its elements are parametrized by \(w_\ell\bmod a_\ell\), using the image of \(w_\ell dP_\ell\). The image of \(K\) in the product of the two quotients is
\[
  \{(w_p,w_q):w_p\equiv w_q\pmod e\},\qquad \gcd(a_p,a_q)=e.
\]
This follows from the Chinese remainder theorem on the cyclic quotients. Every pair in the image has the same preimage size, so the projected law first picks a uniform \(c\bmod e\), then independently picks uniform \(w_\ell\bmod a_\ell\) subject to \(w_\ell\equiv c\pmod e\). This is an exact distributional identity under \(\mu(\cdot\mid F)\). The orders and bucket labels here are proof parameters.

Endpoint validity is invariant under local translation by \(T_\ell\). On the good chart, translation sends \((x,y)\) to \((-2/x,2y/x^2)\), preserving the nonzero tests on \(x,y,x^2+2\) and fixing the public parameters \(t,m,k_0,b,c\) of the orbit. Translation is an involution, so the bad set is invariant as well. The bad set has at most 24 points at each prime by the existing endpoint polynomials. It consequently contains at most 12 classes in \(K_\ell/\langle T_\ell\rangle\). If \(b_\ell(c)\) counts those bad classes with residue \(c\bmod e\), then
\[
  \mu(F\cap\mathrm{Good})=
    \frac1{de}\sum_{c\bmod e}
    \left(1-\frac{e b_p(c)}{a_p}\right)
    \left(1-\frac{e b_q(c)}{a_q}\right).
\tag{1}
\]
The conditional bad fraction at either prime is at most \(12/a_\ell\). The union bound gives
\[
 \mu(F\cap\mathrm{Good})\ge
  \max\!left(0,\frac1d-\frac{12}{h_p}-\frac{12}{h_q}\right).
\tag{2}
\]
In particular the mass is at least \(1/(2d)\) if both \(a_\ell\ge48\). If either \(a_\ell\le2\), every projected point has its double in \(\{O,T_\ell\}\), which is incompatible with the good condition \(x(2R)=z^2\ne0\) on the finite chart. The mass is then zero.

The same paired quotient law also represents the complete public matching probability. Let \(w(w_p,w_q)\in[0,1]\) be zero for a bad endpoint and otherwise the conditional probability that the existing public Gaussian transcript yields a nonempty catalogue, evaluated at the public label determined by the two quotient classes. The public coordinates are invariant under both local torsion translations, so this is well defined, including for a matcher that uses both coordinates together. With \(U_{ell,c}\) the uniform law on the corresponding residue bucket,
\[
 \Xi_B=\frac{1}{de}\sum_{c\bmod e}
             \mathbb E_{U_{p,c}\otimes U_{q,c}}[w].
\tag{3}
\]
The bound on the number of components in (3) comes from the scalar congruence and says nothing about the mass of a globally coupled matching test in either component. Further conditioning on a good label or on a returned factor changes the averaging law. The original finite-tape and factor-censoring comparison remains the one proved in the [complete menu](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md).

For completeness the point-level conditional law also has bounded dependence. Write \(k=|K\cap(\langle T_p\rangle\times\langle T_q\rangle)|\). Since the intersection contains diagonal torsion, \(k\in\{2,4\}\). From the quotient law \(|K|=ka_pa_q/e\), hence \([K_p\times K_q:K]=4e/k\le4\). More explicitly put \(L_p=\{x:(x,0)\in K\}\) and define \(L_q\) symmetrically. Surjectivity of the two projections gives an isomorphism \(K_p/L_p\cong K_q/L_q\) by pairing any \((x,y)\in K\); changing representatives changes only the corresponding \(L_\ell\) cosets. Uniform \(K\) is therefore an equally weighted mixture of at most four products of paired uniform cosets.

## Prevalence for balanced prime pairs

Let \((p,q)\) be a uniform ordered pair of distinct primes in \((X,2X]\) with both primes equal to \(3\bmod4\). The denominator of this population is \(\asymp X^2/(\log X)^2\) by the prime number theorem in the fixed reduced residue class. For every such prime \(\ell\), character pairing at \(x,-x\) gives \(\#E(\mathbb F_\ell)=\ell+1\), since \(x^3-2x\) is odd and \(-1\) is a nonsquare. Thus \(h_\ell\mid\ell+1\), so \(d\le g\le\gcd(p+1,q+1)\).

For \(1\le R\le X^{1/4}\), the proportion with \(\gcd(p+1,q+1)>R\) is \(O(1/R)\). Indeed, sum over candidate common divisors \(j>R\). For \(j\le\sqrt X\), the number of primes in the progression \(-1\bmod j\) is \(O(X/(\varphi(j)\log X))\) by Brun–Titchmarsh. For \(\sqrt X<j\le2X+1\), it is \(O(X/j)\) by the count of all integers in the progression. To bound the small-modulus sum, expand \((j/\varphi(j))^2=\sum_{r\mid j} f(r)\), with \(f\) supported on squarefree integers and \(f(\ell)=(2\ell-1)/(\ell-1)^2\) at primes. The sum \(\sum_r f(r)/r\) converges, so \(\sum_{j\le Y}(j/\varphi(j))^2\ll Y\). Dyadic summation gives \(\sum_{j>R}1/\varphi(j)^2\ll1/R\). The larger divisors contribute \(O(X^{3/2})\) pairs, or \(O(\log^2 X/\sqrt X)\) in proportion, which is \(O(1/R)\) on the stated range. [Montgomery–Vaughan, Theorem 2, (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

For every integer \(h\ge1\), the number of primes \(\ell\in(X,2X]\) with \(h_\ell=h\) is \(O(h^2/\log X)\). In fact the local order of \(P_\ell\) divides \(2h\), so such a prime divides the denominator of the reduced rational \(x([2h]P)\) at good reduction. The point \(P\) is nontorsion, as shown by its nonintegral double and Nagell–Lutz in the fixed orbit proof. The logarithmic denominator is \(O(h^2)\), by bounded difference between the naive and canonical heights and the quadratic canonical height law. Every contributing distinct prime uses at least \(\log X\) of this bound. The argument counts divisibilities analytically and computes no point or denominator. [Canonical height properties, Proposition 1.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/9C0415EF619474507379844F76E6DF84/S1461157000000991a.pdf/computation-of-sets-of-rational-points-of-genus-3-curves-via-the-demjanenko-manin-method.pdf#page=3)

Consequently the probability of \(h_p<48R\) or \(h_q<48R\) is \(O(R^3/X)\). Away from this event and the preceding large-gcd event, both \(h_\ell/d\ge48\), so (2) gives \(\mu(F\cap\mathrm{Good})\ge1/(2R)\). The exceptional fraction is \(O(1/R)\) for \(1\le R\le X^{1/4}\). Taking \(R=\lceil(\log X)^A\rceil\) for any fixed \(A>0\) gives a reciprocal-polylogarithmic lower for the saved-root and good-endpoint gate on a proportion \(1-O((\log X)^{-A})\) of these input pairs. This is an input prevalence statement, with pointwise reference probabilities on the nonexceptional inputs. It leaves the integrand in (3) to be bounded.

## Exceptions of the existing preconditioned orbit

For the existing public multiplier \(N-1\), the residual quotient order at \(p\) is \(h_p/\gcd(h_p,N-1)\). If it is at most two, \(h_p\mid2(N-1)\). Since \(h_p\mid p+1\), this implies \(h_p\mid2(q+1)\). For a fixed value \(h=h_p\), write \(u=h/\gcd(h,2)\); then \(q\equiv-1\bmod u\). In the following upper bound one may include diagonal pairs and unrestricted residue classes of the prime in this progression in the numerator.

For \(h\le A\le\sqrt X\), use the fixed-order bound for \(p\) and Brun–Titchmarsh for \(q\). After normalization the result is
\[
   O\!\left(\frac{1}{X}\sum_{h\le A}\frac{h^2}{\varphi(u)}\right)
       =O(A^2/X).
\]
Here \(\varphi(u)\ge\varphi(h)/2\), and the preceding bounded mean of \((h/\varphi(h))^2\) implies \(\sum_{h\le A}h/\varphi(h)\ll A\). For \(A<h\le\sqrt X\), the uniform Brun–Titchmarsh proportion for any fixed \(p\) is \(O(1/\varphi(u))=O(\log\log X/A)\), from the standard lower bound on \(\varphi\). For \(h>\sqrt X\), the integer progression count gives proportion \(O(\log X/\sqrt X)\). The same bounds apply with the roles reversed. Choosing \(A\asymp(X\log\log X)^{1/3}\) shows that the proportion with either residual order at most two is
\[
  O\bigl(X^{-1/3}(\log\log X)^{2/3}+X^{-1/2}\log X\bigr).
\tag{4}
\]
The existing diagnostic returns PASS or a verified factor when both residual orders exceed two; in particular its synchronized small-order exception lies in the exceptional set of (4). The exponent in (4) refers to prevalence of input pairs, while the \(L_N[1/4]\) objective is a runtime bound for each input. The argument has acquired neither a nonempty-catalogue lower on the PASS population nor a remedy for the exceptional inputs. [Rosser–Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.full)
