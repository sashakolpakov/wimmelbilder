# Cyclotomic products for a mixed Pell unit

Let \(N=pq\) be a product of distinct odd primes. A factor can be recovered from a unit whose reduction at one of the input primes is \(+1\) and at the other is \(-1\). This note identifies an exact cyclotomic product with that property, derives its local residues, and separates it from a small-conductor unit that can actually be evaluated. No approximation to a real regulator is used in the local calculation.

## Two auxiliary primes

First suppose \(p,q\equiv1\bmod4\). Choose distinct primes \(r,s>3\) with \(r\equiv3\bmod8\), \(s\equiv3N\bmod8\), and \(c=rs\) coprime to \(N\). Thus \(D=Nc\equiv1\bmod8\). Write \(\chi_m(a)=(a/m)\) for the Jacobi symbol at an odd squarefree positive modulus. The successful event is linear independence over \(\mathbb F_2\) of the two sign vectors
\[
 ((r/p),(r/q)),\qquad ((s/p),(s/q)),
\]
with \(+1,-1\) encoded as \(0,1\). Quadratic reciprocity permits reversing the symbols because \(p,q\equiv1\bmod4\).

Define \(\zeta_d=\exp(2\pi i/d)\) and
\[
 B=\{a\in(\mathbf Z/D)^\times:\chi_N(a)=\chi_r(a)=\chi_s(a)=1\},\qquad
 U=\prod_{a\in B}(1-\zeta_D^a).
\]
All three characters are public. For every \(d>1\) below with \(d\equiv1\bmod4\) write \(G_d=\prod_{\chi_d(a)=1}(1-\zeta_d^a)\), with the product over units. Define the public bit \(e=1\) if \(\chi_r(N)=\chi_s(N)=-1\), and \(e=0\) otherwise. On the independence event, with \(h_D\) the ordinary class number of \(\mathbb Q(\sqrt D)\) and \(\varepsilon_D>1\) its positive fundamental unit, one has
\[
 U=\pm\varepsilon_D^{-h_D/4}(G_NG_c)^e .
 \tag{1}
\]
The exponent \(h_D/4\) is an odd integer on this event. The scalar residue of \(U/G_c^e\) is mixed. Thus evaluation of one specified product at the ramified input, followed by a correction using only the two helper primes, would suffice.

### Archimedean identity

For an even primitive quadratic character \(\chi_f\) of positive fundamental discriminant \(f>1\), the Gauss sum identity gives
\[
 \sum_{a\bmod f}^{*}\chi_f(a)\log|1-\zeta_f^a|=-\sqrt f\,L(1,\chi_f).
\]
One proof uses \(\log|1-t e^{iu}|=-\sum_{j\ge1}t^j\cos(ju)/j\), followed by \(t\uparrow1\). Passing from \(f\) to a squarefree multiple \(D\) inserts \(\prod_{l\mid D/f}(1-\chi_f(l))\). Indeed, for a new prime \(l\nmid f\), the product over all lifts of each residue \(a\) is \(1-\zeta_f^a\), and discarding the lift divisible by \(l\) subtracts the character sum with weight multiplied by \(\chi_f(l)\). Iterate this identity. For the trivial character the total log is \(\log\Phi_D(1)=0\) since \(D\) has multiple prime factors. Odd characters give zero by conjugation. For a composite positive fundamental discriminant \(d\) in this note, \(\log G_d=-\sqrt d\,L(1,\chi_d)/2=-h_d R_d\) under the ordinary class number and regulator convention. Pairing residues \(a,-a\) makes \(G_d>0\). [Brent, §4.2, equations (44)–(52)](https://arxiv.org/pdf/1004.5466#page=13)

Expand \(1_B=(1+\chi_N)(1+\chi_r)(1+\chi_s)/8\) on the unit group. Its even terms are \(1,\chi_N,\chi_c,\chi_D\). For \(\chi_N\) the multiplier is \((1-\chi_N(r))(1-\chi_N(s))\). For \(\chi_c\) it is \((1-\chi_c(p))(1-\chi_c(q))\). For independent vectors both multipliers equal \(4e\): when the two vectors are the two distinct coordinate vectors, both are four. In the other four independent patterns one vector is \((1,1)\) in bit notation and both multipliers vanish. The primitive term is \(-\sqrt D L(1,\chi_D)/8=-h_D R_D/4\).

The CRT projections of \(B\) at \(p,q\) are surjective, and at \(r,s\) they are the square subgroups. Each projection contains a nonidentity element. Multiplying \(B\) by a suitable member therefore shows \(\sum_{a\in B}a=0\bmod D\), one prime at a time. Since \(|B|=\varphi(D)/8\) is even, \(U/\bar U=(-1)^{|B|}\zeta_D^{\sum_Ba}=1\). The preceding calculation proves (1) as an equality of real numbers. Genus theory gives \(2^3\mid h_D^+\) for the four prime discriminants. The prime \(r\equiv3\bmod4\) rules out norm minus one by reduction of the norm equation, so \(h_D^+=2h_D\) and \(4\mid h_D\). The oddness follows from the finite calculation below. [Stevenhagen, §§2–3](https://doi.org/10.1017/S0305004121000335)

### The small unit and its Frobenius signs

Write \(\zeta_D=\omega_p\omega_q\omega_c\) using the primitive roots afforded by CRT, so \(\omega_c=\zeta_c^{\,N^{-1}\bmod c}\) is public. Form
\[
 V=\prod_{b\bmod c:\ \chi_r(b)=\chi_s(b)=1}(1-\omega_c^b),
 \qquad E=V\bar V=-V^2.
\]
The two-helper product for \(V\) has odd cardinality and the sum of its indices vanishes modulo \(c\) by the same subgroup argument. Thus \(\bar V=-V\). The defining subgroup fixes it in \(\mathbb Q(\sqrt{-r},\sqrt{-s})\), and \(E\) belongs to \(\mathbb Q(\sqrt c)\). Since \(\Phi_c(1)=1\), these elements are units. The norm of \(E\) down to \(\mathbb Q\) is one by multiplying over all four signs. Also \(E=G_c\) when \(\chi_c(N)=+1\), since the indices of \(V\bar V\) are exactly the \(\chi_c\)-positive units and the CRT choice of \(\omega_c\) then preserves them. In particular this applies whenever \(e=1\).

Put \(\kappa=(s/r)\). For a unit \(t\bmod c\) denote by \(\sigma_t\) the automorphism sending \(\omega_c\) to \(\omega_c^t\). Its action on \(V\) is
\[
\begin{array}{c|rrrr}
(\chi_r(t),\chi_s(t)) &(+,+)&(-,-)&(+,-)&(-,+)\\ \hline
\sigma_t(V)&V&-V&\kappa/V&-\kappa/V .
\end{array}
\tag{2}
\]
For the third column multiply \(V\) by its translate. The resulting product ranges over all units square modulo \(r\). Write \(\omega_c=\omega_r\omega_s\). Multiplying over the nonzero \(s\)-coordinates by \(\prod_{j=1}^{s-1}(1-\omega_s^j X)=(1-X^s)/(1-X)\) gives \(\sigma_s(V_r)/V_r\), where \(V_r=\prod_{\chi_r(b)=1}(1-\omega_r^b)\). Here \(\bar V_r=-V_r,\ V_r\bar V_r=r\), so \(V_r=\pm\sqrt{-r}\) and the ratio is \((s/r)\). Interchanging the primes yields \((r/s)=-\kappa\).

### Reduction at the unknown input primes

Reduce at a prime above \(p\). Then \(\omega_p=1\). For each fixed nonzero \(q\)-coordinate and allowed \(c\)-coordinate the condition \(\chi_N(a)=1\) leaves \((p-1)/2\) possible \(p\)-coordinates. Multiplying out the \(q\)-coordinates by the same product identity gives
\[
 U\bmod p=\left(\frac{\sigma_q(V)}{V}\right)^{(p-1)/2}.
 \tag{3}
\]
Interchange \(p,q\) for the other reduction. All displayed reductions are valid for every residual embedding with the designated compatible roots of unity.

Write \(a_l=(l/r)\) and \(\delta_l=(l/c)\) for \(l=p,q\). At a residue prime over \(l\), raising \(V\) to the \(l\)-th power acts by \(\sigma_l\). If \(\delta_q=+1\), equation (2) gives \(\sigma_q(V)/V=\pm1\) and (3) gives \(1\). If \(\delta_q=-1\), the ratio is \(-\kappa a_q/E\). Since \(p\equiv1\bmod4\), (3) becomes \(E^{-(p-1)/2}\). For \(\delta_p=+1\), \(V^{p-1}=a_p\), making this value \(a_p\). For \(\delta_p=-1\), \(V^{p+1}=\kappa a_p\), giving \(E^{(p+1)/2}=-\kappa a_p\). In summary,
\[
 U\bmod p=
 \begin{cases}
 1,&\delta_q=+1,\\
 a_p,&\delta_q=-1,\ \delta_p=+1,\\
 -\kappa a_p E,&\delta_q=\delta_p=-1 .
 \end{cases}
\tag{4}
\]
When \(e=0\) and the two vectors are independent, one input prime has the two negative helper signs, splits in \(\mathbb Q(\sqrt c)\), and has \(a_l=-1\). The other prime is inert there. Equation (4) gives \(U=-1\) at the former and \(+1\) at the latter. When \(e=1\) and the vectors are independent, both input primes are inert, \(a_p=-a_q\), and \(U/E\) has opposite scalar signs. The group product \(G_N\) in (1) has residues \((q/p)\) and \((p/q)\), respectively: after reduction at \(p\), its defining product equals \(\Phi_q(1)^{(p-1)/2}=q^{(p-1)/2}\). The two signs agree since \(p,q\equiv1\bmod4\). Thus (1) and mixedness imply that \(h_D/4\) is odd and that \(\varepsilon_D\) is itself mixed. An even power of a norm-one unit has both scalar signs positive.

The real field containing \(U\) is contained in \(\mathbb Q(\sqrt N,\sqrt c)\), by its defining invariance and reality. Its integral reduction can be taken in \((\mathbb Z/N)[S]/(S^2-c)\) with \(\sqrt N\mapsto0\). Indeed \(N,c\) are coprime odd fundamental discriminants, and the products of their quadratic integral bases give an integral basis of the compositum. The denominators are powers of two. To put the supplied residue and the small unit in the same cyclotomic algebra, take \(S=\sum_{b\bmod c}\chi_c(b)\zeta_c^b\), the positive primitive quadratic Gauss sum before reduction. Its evaluation costs polynomial work in \(c,\log N\). If an evaluator supplies this residue, divide by the known \(E^e\), and test the two coefficient gcds together with \(N\) after subtracting 1. At each successful input prime the full residual algebra has the scalar specified above.

## The other input congruences

If \(p,q\equiv3\bmod4\), \(N\equiv1\bmod4\) and the two local residues of \(G_N\) just computed are opposite by quadratic reciprocity. Here \(G_N\) alone suffices if its modular value is supplied.

If \(N\equiv3\bmod4\), use a prime helper \(r>3\) with \(r\equiv N\bmod8\), and define \(U\) using \(D=rN\) and just the conditions \(\chi_N(a)=\chi_r(a)=1\). Now \(V_r=\pm\sqrt{-r}\). The identical reduction proof gives \(U\bmod p=(q/r)^{(p-1)/2}\), with the swapped formula at \(q\). Label \(p\equiv1\bmod4,\ q\equiv3\bmod4\) for the proof. The first residue is always \(1\); the second is \((p/r)\). Whenever \((r/p)=-1\) they are opposite. In this case the even-character expansion has only \(1,\chi_D\), and the sum-of-indices argument again makes \(U\) real. It gives \(U=\pm\varepsilon_D^{-h_D/2}\); \(2\mid h_D\) by the three-prime genus formula and absence of negative norm. The mixed residue forces \(h_D/2\) odd.

The choice between hidden congruence types does not require knowledge of \(p,q\). At \(N\equiv1\bmod4\) one may try both \(G_N\) and the two-helper product. The [earlier prime-list estimate](prime-power-mixed-pell-witnesses.md) gives the independent pair pattern with probability \(3/8+o(1)\) on the two-helper branch, and the single hidden nonresidue with probability \(1/2+o(1)\) for uniform helper primes of its required residue. These probabilities apply to balanced inputs outside \(X^{1/2+o(1)}\) ordered pairs for helper scales \(\exp(O(Q_X))\) with fixed positive exponent coefficient, where \(Q_X=(\log X)^{1/4}(\log\log X)^{3/4}\). Primes \(r,s\le3\) are excluded by the interval. A polynomial-in-\(\log N\) list instead retains the earlier fixed-power exceptional estimate. Under the [previous universal zero-free-strip hypothesis](phase-winding-readout-2026-12-02/real-fundamental-unit-mixed-sign-helper-source.md) the corresponding polynomial helper sampler has uniformly positive probabilities on all inputs in its scope, with proper gcd exits counted. These are statements about selecting helpers. They leave the cost of evaluating the large product open.

### A pointwise choice without searching for a helper prime

On every input \(N\equiv3\bmod4\) there is also a different public product with a mixed residue with probability exactly \(1/2\) on accepted draws. Its parameter can be composite. Its **description** has polynomial bit cost, while its dense evaluation can be larger than for the prime helper above.

Draw an odd \(m\) uniformly from \(1,3,\dots,2N-1\). These are a complete residue system modulo \(N\). Test the gcd with \(N\), taking a proper factor as an early success and resampling a multiple of \(N\). In the following calculation condition on a unit draw. For \(\eta\in\{+1,-1\}\), and \(b\) a unit modulo \(m\), specify
\[
 W_{\eta,b}=
 \prod_{\substack{a\bmod N\\ \chi_N(a)=\eta}}
 \prod_{j=1}^{(m-1)/2}
 \left(\zeta_N^a\zeta_m^{bj}-\zeta_N^{-a}\zeta_m^{-bj}\right),
 \qquad
 T_\pm=\sum_{\eta=\pm1}\sum_{b\bmod m}^{*}(W_{\eta,b}\pm1).
\]
Both sums are rational algebraic integers by Galois invariance. The description needs no factorization of \(m\) or \(N\). For \(m=1\), use the unit group of size one and the empty product.

For any primitive \(m\)-th root \(\omega\), put \(H_m=\prod_{j=1}^{(m-1)/2}(\omega^j-\omega^{-j})\). Then \(H_m^2=(-1)^{(m-1)/2}m\): multiplication by two permutes nonzero residues up to sign and \(\prod_{j=1}^{m-1}(1-\omega^j)=m\). More explicitly \(|H_m|^2=m\), and conjugation multiplies \(H_m\) by \((-1)^{(m-1)/2}\). For any odd prime \(l\nmid m\), the action \(\omega\mapsto\omega^l\) multiplies \(H_m\) by \((l/m)\). Indeed the signed squarefree part of \((-1)^{(m-1)/2}m\) is \(1\bmod4\), and the quadratic Frobenius sign at \(l\) equals this symbol by reciprocity. A square \(m\) gives sign \(+1\).

Reduce \(W_{\eta,b}\) at a prime above \(p\). Each nonzero \(q\)-coordinate of \(a\) occurs \((p-1)/2\) times for either \(\eta\). For \(X=\zeta_m^{bj}\), multiplying \(X\omega_q^u-X^{-1}\omega_q^{-u}\) over all \(u\bmod q\) gives \(X^q-X^{-q}\) for any primitive \(\omega_q\). Removing \(u=0\) divides by \(X-X^{-1}\), a unit at the prime above \(p\) because \(p\nmid m\) and \(0<j<m/2\). The full reduction, uniform in \(\eta,b\) and in the residual embedding, is consequently
\[
 W_{\eta,b}\bmod p=(q/m)^{(p-1)/2},
 \qquad W_{\eta,b}\bmod q=(p/m)^{(q-1)/2}.
\]
Label \(p\equiv1\bmod4,\ q\equiv3\bmod4\). The first scalar is always \(+1\), and the second is \((p/m)=(m/p)\), which is negative on exactly half the unit draws. Write \(d=2\varphi(m)\). At a mixed draw, \(T_-\) has local residues \(0,-2d\) and \(T_+\) has residues \(2d,0\). Since \(\varphi(m)<2N\) and \(\varphi(m)\) is even for odd \(m>1\), \(N\nmid d\) (also for \(m=1\)). At least one of the two gcds is proper. Computing both integers modulo \(N\) would implement this test with no extra knowledge of \(\varphi(m)\). The conclusion is the arithmetic incidence of the mixed signs and this exact reduction. No fast evaluator for the trace sums is assumed. Together with \(G_N\) for the two \(3\bmod4\) input primes, it gives pointwise arithmetic targets without a prime-distribution hypothesis whenever at least one input prime is \(3\bmod4\).

## What can be computed without the large product

Return to \(p,q\equiv1\bmod4\). The small unit \(E\) can be formed exactly modulo \(N\) using arithmetic in \((\mathbb Z/N)[T]/(\Phi_c(T))\), in time polynomial in \(c,\log N\). Form \(V\) by its literal list at conductor \(c\) and square. The unknown input factors never enter that computation. This gives an independently usable order property on every independent two-helper pattern.

Let \(o_l\) be the order of \(E\) in the residual algebra at \(l=p,q\). Since \(E\) is real quadratic of norm one, \(o_l\mid l-\delta_l\); the two split-field embeddings, when present, have inverse values and the same order. In the four independent patterns with \(e=0\), the split prime \(l\) has \(V^l=-V\), hence \(E^{(l-1)/2}=-1\) and \(v_2(o_l)=v_2(l-1)\ge2\). At the inert prime \(o_l\mid l+1\) with \(v_2(l+1)=1\). In the two other patterns both primes are inert. Formula (2) gives \(E^{(l+1)/2}=-\kappa a_l\) in each, with opposite signs. Thus exactly one order is even. In all six patterns \(v_2(o_p)\ne v_2(o_q)\).

For a cost comparison take \(B_0=\lceil e^{Q_N}\rceil\) and the odd part \(M\) of \((N-\chi_c(N))\operatorname{lcm}(1,\ldots,B_0)\). Its written size and the computation of \(E^M\) modulo \(N\) fit \(\exp(O(Q_N))\) for the helper sizes above. The prefactor removes every shared odd divisor of the two group sizes, since
\[
 \gcd(l-\delta_l,N-\delta_p\delta_q)=\gcd(p-\delta_p,q-\delta_q)
 \quad(l=p,q).
\]
If the odd part of at least one \(o_l\) divides \(M\), the sequence \(E^{2^jM}\) starting at \(j=0\) and continuing through \(j=\lceil\log_2(2N)\rceil\) is the identity at precisely one input prime for some \(j\). If both odd parts divide \(M\), use the smaller 2-order; if exactly one divides \(M\), only that component reaches the identity. The gcd of \(N\) with all coefficients after subtracting 1 yields a proper factor. This is the classical \(p\pm1\) order test applied to the explicit unit, and its odd-order condition has no established quarter-cost prevalence here. [Williams, “A \(p+1\) method of factoring”](https://doi.org/10.1090/S0025-5718-1982-0658227-7)

## How often the explicit small-unit test can succeed

Write \(S=\sqrt X\), take \(p,q\in[S,\sqrt2 S]\), and fix \(K>0\). Even if every allowed pair of helpers with \(c=rs\le\exp(KQ_X)\) is tried, the fraction of the balanced prime pairs where the small-unit identity test above can return a proper factor is
\[
 \ll_K \exp[-\Omega_K(\log X/Q_X)] .
 \tag{5}
\]
The bound permits any \(B_0\le\exp(KQ_X)\) and all squarings. It also holds as a fraction of the balanced pairs with both input primes \(1\bmod4\). It applies to the declared test that takes the gcd with **all** coefficients after subtracting 1. Factoring by a different operation, including evaluating \(U\), is outside (5).

First, the local orders involved are large away from a sparse set of primes, simultaneously for the whole small helper menu. For each \(c\), use the fixed \(G_c\) at \(\zeta_c\); \(E\) equals either \(G_c\) or its inverse, which have the same orders. This totally positive unit is nontorsion. Otherwise \(E=1\), and \(V^2=-1\) would put \(i\) in the biquadratic field with distinct quadratic subfields of squareclasses \(-r,-s,rs\). Both real conjugates of \(G_c\) have absolute value at most \(2^c\) by their defining products. For any \(j\ge1\) the nonzero integer \(\mathrm N_{\mathbb Q(\sqrt c)/\mathbb Q}(G_c^j-1)\) therefore has logarithmic absolute size \(O(cj+1)\). Any \(l\in[S,\sqrt2 S]\) with \(o_l\mid j\) divides this integer. Summing for all \(j\le S^{1/3}\) and \(c\le\exp(KQ_X)\) gives at most \(S^{2/3+o(1)}\) exceptional primes, or \(S^{5/3+o(1)}\) ordered pairs containing one. All helpers are coprime to both input primes for sufficiently large \(X\).

We may also remove \(O(S^{2-1/12})\) pairs so that, simultaneously for the four choices of signs, \(\gcd(p\pm1,q\pm1)\le S^{1/12}\) and the largest power of two dividing either shifted input prime is at most \(S^{1/12}\). For the gcd condition sum \(O((S/d+1)^2)\) over \(S^{1/12}<d\le\sqrt2S+1\). For the 2-part condition count the two residue classes modulo the least power of two exceeding \(S^{1/12}\), then multiply by the possible second inputs. These bounds hold before restricting to primes.

On every remaining pair, \(o_l>S^{1/3}\), its odd part exceeds \(S^{1/4}\), and removing its gcd with \(N-\delta_p\delta_q\) leaves an odd divisor \(d>S^{1/6}\) of \(l-\delta_l\). This uses the exact shifted-gcd identity above. For a coefficient-identity exit at \(l\) the odd part of \(o_l\) must divide \(M\). Thus \(d\) divides \(\operatorname{lcm}(1,\ldots,B_0)\), and all of its prime divisors are at most \(B=\lceil\exp(KQ_X)\rceil\). This necessary condition is independent of which helper produced \(d\).

The number of possible \(l\)'s even among all integers in the interval with such a divisor of either \(l-1\) or \(l+1\) is at most
\[
 O(S)\sum_{\substack{d>S^{1/6}\\P^+(d)\le B}}\frac1d
 \ \ll\ S^{1-\alpha/6}\prod_{\ell\le B,\ \ell\ \mathrm{prime}}
                  (1-\ell^{-1+\alpha})^{-1},\qquad
 \alpha=\frac1{\log(2B)}.
\]
Indeed in the actual divisor count \(d\le\sqrt2S+1\), so \(S/d+1\ll S/d\). The infinite sum is then an upper bound. The Euler product is \((\log(2B))^{O(1)}\): one has \(\ell^\alpha\le e\), finitely many small primes cost an absolute constant for large \(X\), and \(\sum_{\ell\le B}1/\ell=O(\log\log(2B))\) over primes. Multiplying by \(O(S)\) for the other input and dividing by the \(\asymp S^2/\log^2S\) ordered prime pairs proves (5), including both polynomially sparse exception sets. The same order of magnitude in the denominator holds when both primes are \(1\bmod4\). Finally \(\log X/Q_X\) grows faster than \(Q_X\), so this upper bound is smaller than any fixed inverse quarter-cost factor.

The full product \(U\) has \(\varphi(D)/8\) factors in the two-helper case. Neither the cardinality of its displayed representation nor a numerical approximation to its logarithm is a lower bound for exact modular evaluation by another method. Equations (3)–(4) give its residue when the input factors are supplied. They do not assemble the CRT residue from \(N\) and the public helper data. The constant incidence of a mixed residue for \(U/E^e\) survives (5); obtaining that residue directly at quarter cost remains open.
