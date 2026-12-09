# Prime denominators for mixed Pell witnesses

Let \(D=N=pq\), where \(p,q\) are distinct primes congruent to \(1\bmod 8\). Use helper \(c=1\). A primitive solution of \(x^2-Dy^2=z^2\), with \(x,z>0\), is mixed when \(x/z\) has opposite signs modulo \(p\) and \(q\). It gives a factor through \(\gcd(x-z,N)\). The results below allow arbitrary \(y\). The distinction between the size of a possible prime, the size of its required power, and the height of a generator matters for the factoring cost.

## One ordinary class specifies all the mixed denominators

Use the ordinary ideal class group \(C\) of \(F=\mathbb Q(\sqrt D)\). Put \(P=[\mathfrak p]\), where \(\mathfrak p^2=(p)\). For any primitive integral ideal \(I\) supported at unramified split primes, let \(a=\mathrm N I\). Put \(z=a\) for \(a\) odd and \(z=2a\) for \(a\) even. A primitive ideal here chooses at most one of the two prime ideals over each rational prime.

**Exactly the ideals with \([I]=P\) give mixed witnesses.** In particular, for odd \(z\) coprime to \(D\), every prime \(\ell\mid z\) must split. After choosing one prime ideal \(\mathfrak l_\ell\) above each, the complete test for existence is
\[
 \prod_{\ell\mid z}[\mathfrak l_\ell]^{\sigma_\ell v_\ell(z)}=P
 \quad\text{for some }\sigma_\ell\in\{-1,1\}.
\]
For even \(z\), one needs \(4\mid z\) and uses the same test on \(a=z/2\). This is a structural test in \(C\), which depends on the unknown factors.

Here is the proof. Primitivity and squarefreeness give \((x,z)=1\) and \((z,D)=1\). Put \(g=(x-z,x+z)\). For odd \(z\), reduction modulo four gives \(x\) odd and \(y\) even, so \(g=2\). For even \(z\), both \(x,y\) are odd and \(g=1\). The coprime positive integers \((x\pm z)/g\) have squarefree parts \(d_1,d_2\) with \(d_1d_2=D\). We consider \(y\ne0\); \(y=0\) cannot be mixed. Write the two integers as \(d_1u^2,d_2v^2\). Then
\[
 \beta=\frac{g}{2}(x+y\sqrt D)
       =\frac{g^2}{4}(\sqrt{d_1}\,u\ \pm\sqrt{d_2}\,v)^2 .
\]
Thus \(\beta\) is in squareclass \(p\) in \(F^\times/F^{\times2}\) precisely for a mixed solution. The other possibility is the identity squareclass. The classes of \(p\) and \(q\) agree, and \(p\) is a nonsquare in \(F\).

The integral \(\beta\) has norm \(a^2\), with \(a=gz/2\). Its ideal is \(I^2\) for exactly one primitive split-supported ideal \(I\). At odd primes primitivity rules out a rational prime factor of the ideal and the norm valuation rules out ramification. At two, the maximal order modulo two is \(\mathbb F_2\times\mathbb F_2\) and the image of \(\mathbb Z[\sqrt D]\) is the diagonal. When \(z\) is even, \(4\mid z\) by reduction modulo eight and \(\beta=(x+y\sqrt D)/2\) lies outside the written order, so precisely one prime over two divides it. Conversely, if \([I]=P\), write \(I=\mathfrak p(\gamma)\). Then \(\beta=p\gamma^2\) is integral, totally positive, and generates \(I^2\) with norm \(a^2\). For odd \(a\) its residue at two is \((1,1)\), so it has integer coefficients in the written basis. For even \(a\) the residue is off the diagonal and \(2\beta\) has odd integer coefficients. These choices return a primitive written triple in squareclass \(p\). Conjugation allows \(y>0\). This also proves necessity since \(I^2=(p\gamma^2)\) implies \(I=\mathfrak p(\gamma)\). [Earlier correspondence for all square-norm orbits](pell-phase-density-and-denominator-powers.md)

Let \(R_0=\log\varepsilon\), where \(\varepsilon>1\) generates maximal-order units modulo sign, allowing either norm. For each oriented \(I\) in class \(P\), any two of the mixed generators differ by a square unit. A square root in \(F\) of a unit has zero valuation at every finite prime and is itself a unit. Conversely every square unit preserves the specified squareclass and both real signs. The phases \(\log(\beta/a)\), using the positive real embedding, therefore form **one** residue class modulo \(2R_0\) for each such \(I\), regardless of the sign of the fundamental unit's norm. Other ideal classes contribute zero. In particular a mixed witness of this denominator exists with
\[
 |y|\le z\,\sinh(R_0)/\sqrt D.
\]
For \(M_P(Z)\) such oriented ideals through \(z\le Z\), the mixed centers have mutual circular distance at least \(d_Z=2\operatorname{arcosh}\sqrt{D/(2Z^2)}\) when \(D>2Z^2\). Indeed for two distinct lifted phases \(t_i\), \(x_1x_2-Dy_1y_2=z_1z_2\cosh(t_1-t_2)\) is congruent to \(+z_1z_2\) or \(-z_1z_2\bmod D\), since both witnesses are mixed. This gives the stated separation also for different lifts of the same orbit. Thus intervals of length \(0<H\le d_Z\) cover exactly \(M_P(Z)H/(2R_0)\) of the phase circle. This specializes the earlier separation estimate to the productive ordinary class, including fields with unmixed norm-one units.

## The first power of a fixed prime

Gauss genus theory gives 2-rank one for the narrow class group at discriminant \(pq\). The ordinary class group is its quotient and has cyclic 2-Sylow. Its genus character \(\chi([I])=(\mathrm N I/p)\), evaluated on ideals prime to \(D\), is well-defined on ordinary classes since \((-1/p)=1\) and norms of local units at the ramified prime are squares in the residue field. Moreover \(P=[\mathfrak q]\), because \(\mathfrak p\mathfrak q=(\sqrt D)\). Evaluation using \(\mathfrak q\), prime to \(p\), gives \(\chi(P)=(q/p)\). [Ellenberg, *Recent progress around Cohen–Lenstra heuristics*, §7](https://www.bourbaki.fr/TEXTES/Exp1250-Ellenberg.pdf)

For an odd split \(\ell\nmid D\), let \(h_\ell\) be the ordinary class order of an ideal above it. Orientation does not affect the test since \(P=P^{-1}\).

| Ordinary class at \(p\) | Positive exponents \(j\) giving a mixed witness with \(z=\ell^j\) |
| --- | --- |
| \(P=1\) | All multiples of \(h_\ell\). There is also a mixed witness at \(z=1\). |
| \(P\ne1,\ h_\ell\) even | Exactly the odd multiples of \(h_\ell/2\). |
| \(P\ne1,\ h_\ell\) odd | None. |

In the middle row, conjugate orientations and square units give the exact height test as well. Put \(j_0=h_\ell/2\) and choose one mixed generator at \(z_0=\ell^{j_0}\) with phase \(\theta\). For each odd \(s\ge1\), its \(s\)-th power retains squareclass \(p\), and all mixed phases at \(z=z_0^s\) are \(\pm s\theta\bmod 2R_0\). Consequently the smallest attainable \(|y|\) at this denominator is
\[
 \frac{z_0^s}{\sqrt D}\sinh\bigl(\operatorname{dist}(s\theta,2R_0\mathbb Z)\bigr).
\]
This identity specifies exactly what an early continued-fraction hit requires. Neither \(j_0\) nor \(\theta\) is supplied as input to the search.

If \((p/q)=-1\), then \(\chi(P)=-1\). An involution on which a quadratic character is negative cannot be a square, so the entire cyclic 2-Sylow has order two. In this case an odd prime \(\ell\) is eligible at *some* power exactly when \((\ell/p)=(\ell/q)=-1\). Indeed this sign pattern gives splitting and a negative genus character, and on split primes both signs agree. The genus character detects precisely the nontrivial 2-component. Thus \(h_\ell=2t_\ell\) with \(t_\ell\) odd for every eligible prime. The minimum denominator on that support is \(\ell^{t_\ell}\).

For every pair under the initial congruence hypotheses, there exists a simultaneous nonresidue prime \(\ell\ll_\epsilon D^{1/4+\epsilon}\) for each fixed \(\epsilon>0\). Use Pollack's Theorem 1.4 with the formal character combination \((1-\chi_p)(1-\chi_q)\), where now \(\chi_p,\chi_q\) are the two primitive rational Dirichlet characters. Its principal coefficient is one. Both conductor products are \(pq\), its length is four and the character group has exponent two. The prime avoids \(pq\), and two is already a residue at both primes. This theorem has an ineffective constant. Its \(D^\epsilon\) factor gives no specified \(\exp(O(Q_D))\) overhead, and it bounds \(\ell\) alone. [Pollack, *Prime splitting in abelian number fields and linear combinations of Dirichlet characters*, Theorem 1.4](https://www.pollack-math.net/generalsplit6.pdf#page=3)

## How often a quarter-cost list contains eligible primes

Take \(S=\sqrt X\), \(Q_X=(\log X)^{1/4}(\log\log X)^{3/4}\), \(Y=\exp(cQ_X)\) for any fixed \(c>0\), and let \(\mathcal L\) be the primes in \((Y/2,Y]\), with \(m=|\mathcal L|\). For all but \(X^{1/2+o(1)}\) ordered pairs of distinct primes in \([S,\sqrt2 S]\), the number of simultaneous nonresidues in \(\mathcal L\) is \((1/4+o(1))m\). The absolute exceptional bound survives restriction to \(p,q\equiv1\bmod8\) and \((p/q)=-1\). Within this branch these are eligible prime supports in the exact sense above. Listing \(\mathcal L\) fits the quarter budget. The theorem counts its useful local sign patterns without assuming the algorithm can identify them from \(D\).

For the proof put \(S(n)=\sum_{\ell\in\mathcal L}(\ell/n)\) for odd squarefree \(n\). Take \(U\asymp X\) or \(U\asymp\sqrt X\) and \(k=\lfloor\log U/\log Y\rfloor\). Let \(E_k(n)\) be the elementary symmetric polynomial of degree \(k\) in the \(m\) symbols. This is a character sum with coefficient one on each product of \(k\) distinct primes of \(\mathcal L\). All its indices are odd squarefree and at most \(U\). The quadratic large sieve yields
\[
 \sum_{n\le U}^{*}|E_k(n)|^2
 \ll_\epsilon U^{1+2\epsilon}\binom{m}{k},
\]
where the star restricts to odd squarefree integers. [Heath-Brown, *A mean value estimate for real character sums*, Theorem 1](https://doi.org/10.4064/aa-72-3-235-275)

To bound \(E_k(n)\) from below for a biased \(n\), discard the zeros and let \(m'\) be the remaining number of signs. Flip every sign if necessary so their sum is \(s=|S(n)|\). The generating polynomial \(E(v)=\prod_i(1+v\,\chi_i)\) satisfies \((1-v^2)E'(v)=(s-m'v)E(v)\). Hence \(A_j=j![v^j]E(v)\) satisfies \(A_0=1,\ A_1=s\) and
\[
 A_j=sA_{j-1}-(j-1)(m'-j+2)A_{j-2}.
\]
If \(s\ge\eta m\) and \(k\le \eta^2m/4\), induction gives \(A_j/A_{j-1}\ge s/2\) through \(k\). For instance take \(\eta=1/\log X\). The prime number theorem gives \(m\asymp Y/\log Y\), so the induction condition holds eventually. The number of exceptional moduli with \(|S(n)|\ge\eta m\) is bounded by
\[
 \ll_\epsilon U^{1+2\epsilon} k!\left(\frac4{\eta^2m}\right)^k
 =U^{2\epsilon+o(1)}.
\]
Here \(k\log m=\log U+o(\log U)\), while \(\log(k!)+k\log(4/\eta^2)=o(\log U)\). Taking each fixed \(\epsilon>0\) gives \(U^{o(1)}\). For the prime pairs, four times the required count is \(m-S(p)-S(q)+S(pq)\). A bad individual prime can appear in at most \(O(S)\) pairs, and a bad product \(pq\) in at most two. This proves the exceptional bound. The restricted branch has \(\asymp X/\log^2 X\) ordered pairs by the prime number theorem modulo eight and the same quadratic large sieve applied by Cauchy–Schwarz to \(\sum_{p,q}(p/q)\).

There is also a fixed-prime version. For each \(p\in[S,\sqrt2 S]\), replace each coefficient in the \(q\)-amplifier by \((d/p)\), where \(d\) is the product indexing it. The same proof bounds the number of \(q\)'s with \(|S(pq)|\ge\eta m\) by \(S^{o(1)}\), uniformly in \(p\), since \(p>Y\). Outside \(S^{o(1)}\) exceptions the count is \((m-S(p))/4+O(\eta m)\). Its center retains the actual bias of the fixed prime.

## An unconditional helper sampler on almost all balanced inputs

For this application allow **all** residue classes of the distinct odd input primes \(p,q\in[\sqrt X,\sqrt{2X}]\). Fix rational \(A>1\). A public sampler with expected polynomial bit cost and known helpers \(c\le(\log X)^{2A}\) has the following property. Outside at most
\[
 X^{\,1/2+1/(2A)+o(1)}
\]
ordered input pairs, it returns \(D'=cN\equiv1\bmod8\) whose fundamental positive norm-one unit has mixed signs at the input primes with probability at least \(3/16-o(1)\). The sampler selects the helper. Computing the fundamental unit is a separate operation. The previous helper proof establishes the sufficient sign patterns and a stronger *pointwise* source under a universal zero-free strip. Here the analytic input for the almost-all source is the unconditional quadratic large sieve. [Mixed-sign helper conditions, §2](odd-ray-index-gate-2026-12-03/dependencies/6da5adbfc517-real-fundamental-unit-mixed-sign-helper-source.md)

Take \(Y=\lfloor(\lfloor(\log_2 X)/2\rfloor)^A\rfloor\asymp(\log X)^A\), obtainable by integer arithmetic on a dyadic scale, and apply the amplifier to each of the four lists of primes in \((Y/2,Y]\) of a specified odd residue modulo eight. Each list has size \(m\asymp Y/\log Y\) by the fixed-modulus prime number theorem. Take \(\eta=1/\log\log X\). Now \(k\log m=\log U+o(\log U)\), \(\log(k!)=(1/A+o(1))\log U\), and \(k=o(\eta^2m)\). The same inequality therefore bounds the number of biased squarefree moduli by \(U^{1/A+o(1)}\). For prime pairs, summing the exceptional counts for \(p,q,pq\) and the four lists gives the stated exponent. Each of the four joint Legendre sign patterns in each list then occurs with frequency \(1/4+O(\eta)\), by signed expansion of its indicator. The argument also works with \(Y=\exp(c_0Q_X)\) for fixed \(c_0>0\), giving the earlier \(X^{1/2+o(1)}\) exception and a quarter-cost list. A dyadic input scale \(X\) can be fixed per run; any fixed balanced range \(p,q\asymp\sqrt X\) changes only the constants in the counts.

The sampler sieves the numerical interval and samples uniformly from the prescribed lists. There are enough primes in each for all sufficiently large \(X\), and none divides a balanced input eventually. If \(N\equiv3\bmod4\), choose a prime \(c\equiv N\bmod8\). Half the primes in this list, up to \(O(\eta)\), are nonresidues at the input prime \(p_1\equiv1\bmod4\). For these choices, the prime \(c\equiv3\bmod4\) excludes a norm-minus-one unit, and both \(c\) and \(-c\) are nonresidues at \(p_1\).

If \(N\equiv1\bmod4\), toss a fair coin. On one branch choose the same single-prime helper. On the other choose uniformly \(r\equiv3\bmod8,\ s\equiv3N\bmod8\) and set \(c=rs\), requiring distinct primes. If the lists coincide, sample without replacement. For \(p,q\equiv3\bmod4\), the single-prime branch has opposite signs of \(c\) at \(p,q\) with probability \(1/2+O(\eta)\). Negation flips both signs, and \(p\mid D'\) already precludes a norm-minus-one unit. For \(p,q\equiv1\bmod4\), on the two-prime branch the two sign vectors in \(\mathbb F_2^2\) are linearly independent with probability \(3/8+O(\eta+1/m)\). There are six ordered independent vector pairs among sixteen possibilities. The nontrivial divisors \(r,s,rs\) then all have a nonresidue symbol somewhere, unaffected by negation, and \(r\equiv3\bmod4\) excludes negative norm.

In each sufficient event, a global sign for the fundamental norm-one unit would force a nontrivial helper divisor \(d\mid c\) with \(d\) or \(-d\) a residue at both input primes. Indeed the coprime factors \((x-1)/2,(x+1)/2\) of its Pell certificate have complementary squarefree parts multiplying to \(D'\). Neither part can be one, by minimality of the positive norm-one unit and exclusion of a norm-minus-one unit. A global sign puts \(p,q\) in the same part, leaving a nontrivial divisor of \(c\) on the other side. Reducing the two consecutive integers at \(p,q\) gives the claimed residue condition. The sufficient events exclude this. Taking the smallest of the three success estimates proves the bound.

Conversely, on the narrower branch \(p,q\equiv1\bmod8,\ (p/q)=-1\), **every prime helper \(c\nmid N\) fails at unit norm**, at every height. More generally it fails for any squarefree helper coprime to \(N\) having at most one prime factor that is a nonresidue at either input prime. To see this directly, the coprime factors \((x\pm1)/g\), \(g\in\{1,2\}\), would have squarefree parts \(d_1,d_2\) separating \(p,q\). For a squarefree \(D'=cN\) the product is \(D'\); if \(g=2\) then \(y\) is even. At \(p\), the part containing \(q\) must be a residue since \(-1,2\) are residues at \(p\). As \((q/p)=-1\), that part must contain a helper prime that is a nonresidue at \(p\). At \(q\) the other part similarly requires a helper prime that is a nonresidue at \(q\). They must be distinct. The written-unit proof covers maximal-order units as well. For \(D'\equiv5\bmod8\), the maximal order modulo two is \(\mathbb F_4\), so cubing any unit puts it in the written order and preserves its two scalar signs. For \(D'\equiv1\bmod8\) all units are already written, and for squarefree \(D'\equiv2,3\bmod4\) the written order is maximal. The two-prime selection above supplies a positive proportion of mixed-unit fields even on this branch.

## The mixed classes for a squarefree helper

Let \(c\) be any positive squarefree helper coprime to \(N=pq\) such that \(D'=cpq\equiv1\bmod8\). Here \(p,q\) may have any odd residues. Work in the ordinary class group \(C'\) of \(\mathbb Q(\sqrt{D'})\). For each prime \(r\mid D'\) let \(\mathfrak r_r^2=(r)\), let \(P'=[\mathfrak r_p]\), and let \(H_c\) be the subgroup generated by \([\mathfrak r_r]\) for \(r\mid c\). Every generator of \(H_c\) has order dividing two.

For each primitive ideal \(I\) supported at unramified split primes, with \(z=a\) or \(2a\) as above, the number of distinct mixed phases modulo twice the ordinary regulator \(R'_0\) is
\[
 \begin{cases}
 2^{\omega(c)}/|H_c|,&[I]\in P'H_c,\\
 0,&[I]\notin P'H_c .
 \end{cases}
\]
Indeed, in the coprime factorization of \(x\pm z\), choose the side containing \(p\). Mixedness requires that its squarefree part be \(pe\) with \(e\mid c\). The two complementary parts have the same squareclass in the field. The possible \(pe\) give distinct field squareclasses, because their ratios are rational and have squarefree part supported only on \(c\); a rational number that becomes a square in the quadratic field belongs to either rational squareclass \(1\) or \(D'\). For each \(e\), write \(I=(\gamma)\mathfrak r_p\prod_{r\mid e}\mathfrak r_r\) if possible. The generator \(pe\gamma^2\) then gives exactly one orbit modulo square units by the proof for \(c=1\). The divisor-subset map onto \(H_c\) is a group homomorphism under symmetric difference, so all its nonempty fibers have the stated cardinality. In particular \(P'\in H_c\) is exactly the condition for a mixed norm-one unit. The multiplicity is at most two: within a fixed principal square ideal the totally positive generators modulo square units have at most two elements, and every ordinary ideal class can be represented prime to \(2D'\) and made primitive by removing its rational content. Equivalently one can bound the kernel directly by taking \((\gamma)=\prod_{r\mid e}\mathfrak r_r\) for a divisor in the kernel; the distinct \(e\)'s give distinct totally positive unit classes \(\gamma^2/e\) modulo square units.

Consequently if \(M_{P'H_c}(Z)\) counts the oriented primitive split ideals of this coset meeting the written denominator cap, the exact short-window coverage is
\[
 \frac{2^{\omega(c)}}{|H_c|}\frac{M_{P'H_c}(Z)H}{2R'_0},
 \qquad 0<H\le 2\operatorname{arcosh}\sqrt{N/(2Z^2)},\quad N>2Z^2 .
\]
The separation uses the two original prime signs, which is why its numerator inside the square root is \(N\).

There is a conditional existence consequence for this entire coset. Suppose \(P'\notin H_c\). Under GRH for Hilbert class characters, Sardari's Theorem 1.8 bounds the number of ordinary classes missing a prime ideal of norm \(<T\) by \(C h'^2\log^2(D')/T\), with an absolute degree-two constant and \(h'=|C'|\). Whenever this bound is strictly less than \(|H_c|\) and \(T\le\min(p,q)\), some class of \(P'H_c\) contains a prime ideal below \(T\). It cannot be an inert prime ideal, since those are principal, or a ramified helper prime, whose class is in \(H_c\). It therefore gives an actual mixed witness at some height with \(z<2T\), including the possibility of a prime over two. This use of the missing-class bound targets the whole coset and saves a factor of \(|H_c|\) in the sufficient norm threshold. It gives no bound on the location of the resulting mixed phase within its period. [Sardari, Theorem 1.8](https://arxiv.org/pdf/1802.06193#page=6)

The same primary paper gives a sharper estimate by projecting its character formula directly onto \(C'/H_c\). Let \(b=[C':H_c]\). This estimate also covers \(P'\in H_c\). If
\[
 T\ge C_1 b^2\log^2 D'
\]
for a sufficiently large absolute \(C_1\), there are \(\asymp T/(b\log T)\) unramified split prime ideals of the mixed coset with norm in \([T,2T]\). To see this, use a fixed nonnegative smooth test of integral one supported in \([1,2]\). For every ordinary class character \(\chi\), the GRH explicit formula for the weighted prime-power sum is \(\delta_\chi T+O(\sqrt T\log D')\). Project onto the desired coset by averaging over the \(b\) quotient characters with the conjugated coset weights. This gives \(T/b+O(\sqrt T\log D')\), since the errors are divided by \(b\) as well. Prime ideal powers of exponent at least two contribute \(O(\sqrt T)\): there are at most two ideals over each rational prime and one may sum \(O(\sum_{j=2}^{O(\log T)} (2T)^{1/j})\) by the Chebyshev bound for logarithmically weighted rational primes. Inert prime ideals of first power have square norm and contribute \(O(\sqrt T)\) by the same Chebyshev bound. The total weight of ramified primes of first power is \(O(\log D')\). Removing both proves the lower count on split primes. For the upper count take a smooth majorant of the interval supported in \([1/2,3]\); the same formula applies by the proof with that fixed weight, and each prime ideal in the target interval contributes at least \(\log T\). [Sardari, equation (3.13) and its proof](https://arxiv.org/pdf/1802.06193#page=10)

In particular, whenever \(N>8T^2\) and \(0<H\le2\operatorname{arcosh}\sqrt{N/(8T^2)}\), the fraction of the period covered by the mixed witnesses with **prime denominator** in this band is
\[
 \asymp\frac{2^{\omega(c)}\,H T}{h'R'_0\log T}.
\]
Both inequalities count the actual mixed class and use the exact separation above. For \(c=\exp(O(Q_N))\), \(T=N^{1/4+o(1)}\), and \(1\le H=O(\log N)\) satisfying the spacing bound, this is \(N^{-1/4+o(1)}\) wherever the displayed class-index hypothesis holds. Indeed the real quadratic class number formula, Siegel's lower bound and \(L(1,\chi_{D'})\ll\log D'\) give \(h'R'_0=N^{1/2+o(1)}\). Thus even an abundance of prime-denominator witnesses can yield very small coverage for a uniformly placed short interval. This last estimate concerns the band and the GRH regime just specified; a fixed early phase or composite denominators are separate questions.

## Norm and height consequences

For inputs in the \((p/q)=-1\) branch and a cap \(Z\), an eligible prime contributes a mixed witness within the denominator cap exactly when \(t_\ell\log\ell\le\log Z\). The favorable fraction of prime supports proved above counts every odd \(t_\ell\). For instance if \(Z=D^{1/4}\exp(O(Q_D))\), \(R_0\le\exp(C Q_D)\) and \(Y=\exp(cQ_X)\) with fixed \(c>C\), at most \(O(1+R_0/\log D)\) primes of this list can contribute at any height. Each contributing prime needs a distinct mixed center and \(d_Z\sim(\log D)/2\). Outside the exceptional input set this is a vanishing fraction of the eligible primes. The estimate allows a small number of productive primes.

One can obtain the right ordinary class directly under GRH for the Hilbert class characters of \(F\). If \(P\ne1\), Sardari's Corollary 1.9 gives a prime ideal in \(P\) of norm \(O(h^2\log^2 D)\), where \(h=|C|\). On the \((p/q)=-1\) branch, for balanced \(p,q\) and \(h^2\log^2D=O(D^{1/4})\), the prime is unramified for all large \(D\). An inert prime ideal is principal and a prime over two has trivial genus, so the norm is an odd split rational prime \(\ell\). Here \(t_\ell=1\) and the primitive denominator already satisfies \(z=\ell=O(D^{1/4})\). But the class number formula \(hR_0=\tfrac12\sqrt D\,L(1,\chi_D)\) and Siegel's theorem give \(R_0\ge D^{3/8-o(1)}\) in this range. A scan over the entire period costs too much. The lower bound on the period leaves open an early hit at the particular phase in the exact height formula. [Sardari, *The least prime ideal in a given ideal class*, Corollary 1.9](https://arxiv.org/pdf/1802.06193#page=6)

The deterministic continued-fraction search already checks the original triples for \(z^2\le K\sqrt D\) and \(\log_2 |y|\le T\) in time polynomial in \(K,T,\log D\). The missing quantitative assertion is that a class match occurs inside both of these bounds at \(K,T=\exp(O(Q_D))\), or that another paid source succeeds on inputs where it does not. The distribution of local signs alone gives no lower bound on this joint event. [Exact search coverage and cost](mixed-square-norm-coverage.md)
