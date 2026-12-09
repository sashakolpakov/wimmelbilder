# Joint quadratic values and transverse gcds of critical ideal generators

Let \(n\ge3\) be odd. In acquired cyclic-ideal matrix coordinates take the reference line \(R(1,0)\), \(R=\mathbb Z/n\). Draw a projective line with weight \(D=\gcd(v,n)\), and then a uniform primitive generator \((u,v)\). For a supplied unit \(c\bmod n\), put
\[
                         Q=u^2+c v^2\pmod n. \tag{1}
\]
This is the coincident-reference critical law. Its full generator is not presumed available. [Cyclic coordinates and depth counts](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md) · [Quadratic scalar observations](binary-quadratic-values-on-a-critical-projective-line.md)

For \(n=(pq)^a\), with distinct unknown odd primes \(p,q\), there is an exact polynomial-expected-time sampler of
\[
                    \bigl(Q,\ \text{the factored integer }G=\gcd(u,n)\bigr).
 \tag{2}
\]
It also returns the actual two-residue law \((Q,\rho u)\), where \(\rho\) is an independent uniform unit whose value is not returned. The common exponent and squarefree root \(pq\) are acquired by integer perfect-power tests; a prime-power input is directly factored and handled separately. No factorization of \(pq\), normalizer, or conditional draw of a hidden divisor is supplied.

Returning the unmasked pair \((u,Q)\), in contrast, factors every odd input in polynomially many observations in the supplied-reference interface. The distinction is the retained correlation. The broader scalar source supplies the scalar setting and two-prime sign construction; this corollary proves the joint correction and mask.

## 1. Local laws conditional on the transverse gcd

Fix \(p^a\Vert n\). The sum of ideal weights is
\[
 Z_p=p^{a-1}K_p,\qquad K_p=(a+1)(p-1)+2. \tag{3}
\]
The depth-zero lines have total weight \(p^a\), every intermediate depth contributes \((p-1)p^{a-1}\), and the full-depth line has weight \(p^a\). Primitive generators have constant multiplicity per line.

The event \(p\mid u\) has probability \(1/K_p\). Its lines are transverse to the reference and have weight one. Conditional on this event, \(u\) is uniform among multiples of \(p\) modulo \(p^a\), and \(v\) is an independent uniform unit. For each such \(u\), the equation \(v^2=(Q-u^2)/c\) has exactly two solutions if \(Q/c\) is a unit square and none otherwise. Thus \(Q\) is uniform on \(c\) times unit squares, independently of the exact valuation of \(u\).

Conditional on \(u\) being a unit, use \(t=v/u\). Its projective point \((1,t)\) has weight \(\gcd(t,p^a)\), while \(u\) is an independent uniform unit. Write
\[
 e_p=\chi_p(-c),\qquad h_p=\chi_p(c),\qquad \alpha=\frac a{a+1}. \tag{4}
\]
The value law \(\mu_p\) has mass \((1+e_p)/(K_p-1)\) on multiples of \(p\), uniformly distributed there. Its two unit-sign masses are
\[
 \mu_p(\chi_p(Q)=s)
   =\frac{K_p-2-e_p+s[a(p-1)-h_p]}{2(K_p-1)},\qquad s=\pm1. \tag{5}
\]
Within each sign category the value is uniform.

Indeed the weighted \(t\)-normalizer is \(p^{a-1}(K_p-1)\), omitting the \(p^{a-1}\) lines where \(u\) is nonunit. Each of the \(1+e_p\) roots of \(1+ct^2\bmod p\) is simple and has unit \(t\); its lifts map bijectively onto multiples of \(p\). Independent square-unit scaling preserves uniformity. Positive-depth \(t\)-classes have total weight \(p^{a-1}[a(p-1)+1]\) and give uniform square units. Finally
\[
                  \sum_{t\ne0}\chi_p(1+ct^2)=-h_p-1. \tag{6}
\]
Together with the \(p-2-e_p\) nonroots among unit \(t\), this proves (5). The quadratic character sum follows by completing the square and counting \(x^2-y^2=d\) for nonzero \(d\).

## 2. A positive correction at probability \(4/p\)

Let \(\nu_p\) be unit-supported with density \(1+\alpha\chi_p(Q)\) relative to uniform units. The ratio of the full \(\mu_p\) to \(\nu_p\) at unit sign \(s\) is
\[
 R_s=1-\frac{1+(e_p+h_p s)/(1+\alpha s)}{K_p-1}. \tag{7}
\]
For \(p\ge5\), both ratios are at least \(1-4/p\), since their largest possible loss is at most
\[
               \frac{2a+3}{(a+1)(p-1)+1}\le4/p. \tag{8}
\]
Consequently
\[
                    \mu_p=(1-4/p)\nu_p+(4/p)\rho_p \tag{9}
\]
for an explicit probability law. Its nonunit mass is \(p(1+e_p)/[4(K_p-1)]\); its sign-\(s\) mass is
\[
 \frac{\mu_p(\chi_p(Q)=s)-(1-4/p)(1+s\alpha)/2}{4/p}. \tag{10}
\]
These masses are nonnegative and sum to one. Conditional draws use a uniform multiple of \(p\), a uniform square unit, or a uniform nonsquare unit. At a supplied prime they have polynomial expected cost, using unit squaring and a nonsquare multiplier found by Legendre tests. The probabilities are rational with polynomial bit length. Strip \(p=3\) and process that known prime power directly.

The product of the leading \(\nu_p\) laws is acquired on \(B=(pq)^a\) without its prime labels. With probability \(\alpha\) square a uniform unit modulo \(B\). Otherwise sample a unit with density \(1-\alpha\operatorname{Jacobi}(Q,pq)\), by uniform-unit rejection with acceptance \((1-\alpha\operatorname{Jacobi})/(1+\alpha)\). Its mean is \(1/(1+\alpha)\). The resulting density is exactly
\[
 \alpha(1+\chi_p)(1+\chi_q)
 +(1-\alpha)(1-\alpha\chi_p\chi_q)
             =(1+\alpha\chi_p)(1+\alpha\chi_q). \tag{11}
\]
Higher unit digits are uniform within each local sign class. The integer root \(pq=B^{1/a}\) supplies the Jacobi modulus. If only one prime remains in a block, this root is itself prime and its local law is sampled directly. Modulus one is trivial.

Draw a fresh uniform \(V\bmod B\) and trial-factor
\[
                     \gcd(B,V(V-1)(V-2)(V-3)). \tag{12}
\]
At every \(p\mid B\), \(p\ge5\), the hit probability is exactly \(4/p\), independently across primes. Recover the full power in \(B\) of every exposed base. Independently draw the leading value (11); at hit primes replace its components by fresh \(\rho_p\)-draws, preserving the value on the unhit cofactor. By (9), CRT yields exactly \(\prod\mu_p\).

This uses polynomial expected work. For ascending trial division of a changing gcd, up to polynomial bit factors the work is at most \(1+\sum_{p\ {\rm hit}}p\); the mean of this sum in (12) is \(4\omega(B)\). No prime factorization of the unhit cofactor is required. Primes discovered during a retry or unit test may be retained but are not needed to justify the law.

## 3. The whole joint sampler and the independent unit mask

Process the full 3-power directly by the local joint table and reserve its output for the final CRT. On its coprime cofactor \(N=n/3^{v_3(n)}\), first acquire the transverse gcd. Draw a uniform \(Y\bmod N\) and factor \(\gcd(Y,N)\) by the same expected-cost argument, now with exposure probabilities \(1/p\). At every exposed prime recover \(p^a\Vert N\). Retain its multiple-\(p\) component \(Y\bmod p^a\) with probability \(p/K_p\); otherwise declare its coordinate a unit. At unexposed primes the coordinate is already a unit. This gives probability \(1/K_p\) of a multiple, uniformly distributed among all multiples there. Hence the product of the retained powers \(p^{\min(v_p(Y),a)}\) is exactly the factored gcd on this cofactor of a critical transverse coordinate. The convention for \(Y=0\bmod p^a\) uses exponent \(a\).

At a retained prime, sample \(Q\) as \(c\) times a uniform unit square, by Section 1. At an exposed prime that was not retained, use its explicit law \(\mu_p\). The remaining unexposed component has \(u\) unit everywhere. Apply Section 2 there. Every remaining component still has the same exponent \(a\), and contains zero, one, or two prime bases, so its leading sign source is always available. Because the conditional value laws depend only on whether \(p\mid G\), and not on its positive valuation, this construction has the original local independence. Combine all value components, including the reserved 3-power, by CRT, and multiply their factored gcds to obtain exactly (2).

One can also return a physical residue \(U'\). Given \(G\), draw a uniform unit \(T\bmod n/G\), independently of \(Q\), and put
\[
                              U'=GT\bmod n. \tag{13}
\]
Uniform-unit rejection costs at most \(1+\log_2 n\) proposals in expectation. Formula (13) is uniform on the exact gcd stratum \(G\). Multiplication of the original \(u\) by an independent uniform \(\rho\in U(n)\) has precisely this same conditional law: the unit action is transitive on each gcd stratum, with constant stabilizer fibers. Thus the algorithm acquires
\[
                              (Q,U')\ \stackrel d=\ (Q,\rho u). \tag{14}
\]
The mask \(\rho\) is not returned. The algorithm constructs the integrated masked law and does not produce a latent unmasked \(u\) or a consistent mask that would reveal it. Retaining such a mask would permit inversion and would give the stronger observation in the next section.

All random choices above use rational category probabilities and uniform finite residues; their bit lengths are polynomial in \(\log n\). The only trial-factor work is on gcds with expected sum of exposed prime bases \(O(\log n)\). CRT updates, roots of the known integer perfect powers, primality tests, and coordinate HNF operations have polynomial written-input cost. The actual sampler therefore has polynomial expected bit complexity. A uniform bound on every individual execution is not asserted.

## 4. What the unmasked correlation reveals

Suppose an interface instead returns \((u,Q)\) from the same actual critical generator, on arbitrary odd \(n\), with \(c\) a unit. Then
\[
                  \gcd(Q-u^2,n)=\gcd(c v^2,n)=\gcd(v^2,n). \tag{15}
\]
Saturating this gcd inside \(n\) gives exactly the full prime-power support at primes where \(p\mid v\). At \(p^a\Vert n\), the critical depth table (3) gives
\[
  \Pr(p\nmid v)=
     \frac{p}{(a+1)(p-1)+2}
       \ge\frac1{a+1}\ge\frac1{1+\lceil\log_2 n\rceil},
   \qquad \Pr(p\mid v)\ge\frac12. \tag{16}
\]
Different prime bases make independent decisions. Each pair of bases is separated by the saturated gcd with probability at least \(1/[2(1+\lceil\log_2 n\rceil)]\). Refining a partition with repeated such gcds, testing the resulting blocks for prime powers, and summing the pair-separation tail gives \(O(L\log(2L))\) expected observations, \(L=\lceil\log_2 n\rceil\), and polynomial additional work. Prime inputs and single-prime-base powers are handled directly. Calls may all use the original modulus and reference.

Conversely, given the factors of \(n\), the critical local depth table and uniform prescribed-depth draws sample the full generator and hence \((u,Q)\) in polynomial expected work. Thus the unmasked joint interface is factor-equivalent relative to the supplied cyclic coordinates. For squarefree \(n=pq\), each local inclusion in (15) has probability exactly \(1/2\), and one observation gives a proper factor with probability \(1/2\).

Even observing \((u^2,Q)\) has the same receiver. Two quadratic values on the same generator can also supply it: \(Q_1=u^2-v^2\) and \(Q_2=u^2-2v^2\) have difference \(v^2\). Their separate scalar samplers do not supply their common-generator coupling.

The square branch in (11) may retain an artificial root used to generate its output. That root is not the critical transverse coordinate \(u\). Substituting it as \(u\) would force the residual \(Q-u^2\) to vanish globally on that branch and would change the required joint law. Likewise, the independent unit mask in (14) cannot be replaced without proof by a square-unit mask, whose orbits retain additional local square-class information.

This establishes a weaker joint source with actual output residues and a sharper joint receiver, not a new all-input factoring bound. The positive correction was derived in the paired discussion; the norm-form reviewer supplied and checked its general-unit-\(c\) form. No experiment is used.
