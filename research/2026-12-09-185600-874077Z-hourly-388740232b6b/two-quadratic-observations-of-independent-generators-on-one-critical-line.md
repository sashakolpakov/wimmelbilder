# Two quadratic observations of independent generators on one critical line

Let \(n=M^a\) be odd, where \(a\ge1\) is known and \(M\) is squarefree with at most two distinct prime bases. No factors of a composite \(M\) are supplied. The promise also permits recovering \(M,a\) from \(n\) by maximal integral perfect-power tests. Fix the reference projective line \(R(1,0)^t\) over \(R=\mathbb Z/n\mathbb Z\). Draw one projective line with weight \(D=\gcd(v,n)\), using any primitive generator \((u,v)^t\), and then draw two independent uniform primitive generators \((u_i,v_i)^t\) of this same line. Supply \(c_1,c_2\in R\) with
\[
                 \gcd(n,c_1c_2(c_1-c_2))=1.                    \tag{1}
\]
There is an exact sampler, in polynomial expected bit work in the written data, of the joint pair
\[
                   (Q_1,Q_2)=(u_1^2+c_1v_1^2,\ u_2^2+c_2v_2^2)
                         \pmod n.                            \tag{2}
\]
The sampler does not output the generators or the line. It preserves the correlation between the two values caused by their common line. The independent generator scalings are part of the target law. The one-value source and the distinction between independent and shared generators were established separately. [Scalar quadratic observations](binary-quadratic-values-on-a-critical-projective-line.md) · [Independent linear observations on one line](linear-observations-of-independent-generators-on-one-critical-line.md)

## Six local output categories

At \(p^a\parallel n\), write
\[
 K_p=(a+1)(p-1)+2,\qquad \gamma_p=\frac p{K_p},\qquad
 g=\frac1{a+1},\qquad \beta=1-g.
\]
The unweighted counts at depths \(j=0,1,\ldots,a\) from the reference line are \(p^a\), \((p-1)p^{a-j-1}\) for \(0<j<a\), and one at \(j=a\). Multiplying by \(p^j\) gives total weight \(p^{a-1}K_p\). Thus depth zero has probability \(\gamma_p\). Conditional on this event the common line is \(R(s,1)^t\) with \(s\) uniform modulo \(p^a\), and
\[
                         Q_i=U_i^2(s^2+c_i),                 \tag{3}
\]
where the \(U_i\) are independent uniform units. At every positive depth both \(Q_i\) are unit squares: write the line as \(R(1,t)^t\), with \(p\mid t\), and use that \(1+c_it^2\) is a square unit at an odd prime. Independent scales make the two outputs independently uniform square units even conditional on that line. [Projective depth counts](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md)

Let \(\chi\) denote the Legendre symbol modulo \(p\), extended by zero. Put
\[
 R_i=1+\chi(-c_i),\quad \epsilon_{12}=\chi(c_1-c_2),\quad
 \epsilon_{21}=\chi(c_2-c_1),\quad
 S_{12}=\sum_{s\bmod p}\chi((s^2+c_1)(s^2+c_2)).
\]
The roots of the two quadratics are disjoint by (1). The exact number of slopes for which both values are units of prescribed signs \(\sigma,\tau\in\{+1,-1\}\) is
\[
 N_{\sigma,\tau}=\frac14\bigl[p-R_1-R_2
       +\sigma(-1-R_2\epsilon_{12})
       +\tau(-1-R_1\epsilon_{21})+\sigma\tau S_{12}\bigr].       \tag{4}
\]
Indeed each individual quadratic character sums to \(-1\). Removing the roots of the other quadratic subtracts \(R_2\epsilon_{12}\) or \(R_1\epsilon_{21}\). The product character already vanishes at every removed root. The four unit-category probabilities of the full critical law are
\[
       \pi_{\sigma,\tau}=(1-\gamma_p)\mathbf1_{\sigma=\tau=+1}
                              +\gamma_p N_{\sigma,\tau}/p.    \tag{5}
\]
Within each such category the two outputs are independently uniform in the indicated unit square classes.

There are two further categories. With probability \(\gamma_pR_1/p\), the first output is uniform among all multiples of \(p\) modulo \(p^a\), and the second is independently uniform in the unit class of sign \(\epsilon_{21}\). Interchange the indices for the remaining category, of probability \(\gamma_pR_2/p\). These statements include \(a=1\), when the set of multiples is just zero. On a root class of \(s^2+c_i\), the derivative \(2s\) is a unit. Consequently its lifts map bijectively onto the multiples of \(p\). The other quadratic stays in a fixed unit square class. Its independent scale makes its output uniform in that class independently of the common slope, and hence independently of the first output. Multiplication by the first scale squared preserves the uniform measure on the multiples. There is no simultaneous-root category and no enumeration of higher digits.

## The quartic count is an elliptic trace

For \(p>3\), consider the nonsingular elliptic curve
\[
                        E:\ y^2=x(x+c_1)(x+c_2).
\]
Writing \(t_E=p+1-\#E(\mathbb F_p)\), substitution \(x=s^2\) gives the exact identity
\[
 \begin{aligned}
 S_{12}
 &=\sum_{x\bmod p}(1+\chi(x))\chi((x+c_1)(x+c_2))\\
 &=-1-t_E.                                                   \tag{6}
 \end{aligned}
\]
The quadratic character sum is \(-1\), because its roots are distinct, and the cubic sum is \(-t_E\). A translation of \(x\) puts the displayed cubic into short Weierstrass form using the inverse of three. At a supplied prime, Schoof's algorithm computes its point count deterministically and unconditionally in \(O(\log^9p)\) bit operations. Hasse's bound gives \(|t_E|\le2\sqrt p\). Thus (4) is an exact polynomial-bit operation, not a sum over \(p\) slopes. [Schoof, *Elliptic curves over finite fields and the computation of square roots mod p*, introduction and §3](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf)

## A common reference law and its positive residual

Define a reference pair of unit values by the local sign law
\[
       \nu_p=\beta\,\delta_{(+,+)}+g\operatorname{Unif}\{+,-\}^2,       \tag{7}
\]
with independent uniform outputs inside the chosen classes. Its coefficients \(\beta,g\) depend only on the common exponent \(a\). Equations (4), (6) give
\[
 \left|N_{\sigma,\tau}/p-1/4\right|\le3/\sqrt p,
 \qquad 0\le\gamma_p-g\le g/(p-1).
\]
Subtracting (7) from (5) in the form
\[
 \pi_{\sigma,\tau}-\nu_{\sigma,\tau}
  =(\gamma_p-g)(N_{\sigma,\tau}/p-\mathbf1_{++})
                         +g(N_{\sigma,\tau}/p-1/4)
\]
shows that every unit category has at least \((1-16/\sqrt p)\) times its reference mass; here every reference mass is at least \(g/4\), and \(1/(p-1)\le1/\sqrt p\) for odd \(p\). The nonunit categories have no reference mass.

Remove the prime powers with base at most \(1024\) by constant-sized trial division. Their six-category laws are directly computable, including by enumeration modulo the small prime for (4); their higher digits are filled as above. For every remaining prime set
\[
       h_p=\left\lfloor\frac{\lfloor\log_2p\rfloor}{2}\right\rfloor,
       \eta_p=16\,2^{-h_p}.
\]
Then \(16/\sqrt p\le\eta_p<32/\sqrt p\) and \(\eta_p\le1/2\). In particular the actual local law has the exact positive mixture
\[
                       \pi_p=(1-\eta_p)\nu_p+\eta_p\rho_p.       \tag{8}
\]
The residual \(\rho_p\) has the same six uniform output categories: subtract \((1-\eta_p)\nu_p\) from their masses and divide by \(\eta_p\). All its probabilities are rational and are obtained exactly from (4)--(6). Zero categories may simply be omitted. Their numerators and denominators have polynomial written length, so exact finite categorical sampling requires polynomial expected random bits and work. At a supplied prime, a uniform unit of either sign is sampled by unit rejection and a Legendre test, with constant acceptance. A uniform multiple of \(p\) is sampled directly. These operations fill the full modulus \(p^a\).

## Sampling the two hidden sign rows

The following construction samples the product of (7) over two unknown prime bases without separating them. It also holds for any numerical number \(k\) of output positions if (7) is replaced by \(\beta\delta_{(+1)^k}+(1-\beta)\operatorname{Unif}\{+,-\}^k\). On a common-power modulus \(m=(pq)^a\), use its known squarefree base \(pq\).

* With probability \(\beta^2\), return \(k\) independent uniform square units modulo \(m\).
* With probability \((1-\beta)^2\), return \(k\) independent uniform units.
* With probability \(2\beta(1-\beta)\), choose independent uniform bits \(j_1,\ldots,j_k\). Choose a uniform unit \(U\) whose Jacobi symbol modulo \(pq\) is \(-1\), and independent uniform units \(V_1,\ldots,V_k\). Return \(U^{j_i}V_i^2\) at position \(i\).

The first case makes both prime sign rows all positive. The second makes both rows independent and uniform. In the third, the Jacobi condition gives the negative sign to one prime and the positive sign to the other, with fair hidden orientation. Thus exactly one row is the uniform bit vector and the other is all positive. Conditional on the rows, the independent \(V_i^2\) make the output unit cosets independent and uniform, regardless of the value of \(U\). These are precisely the four alternatives obtained by independently choosing the two row mixtures. The Jacobi-restricted unit draw accepts with probability one half after the unit condition. If the base is prime, it is known by primality testing and the one-row law is sampled directly. The unit rejection cost is polynomial by the elementary totient bound. Taking \(k=2\) gives the reference bank required by (8), including every higher digit.

## Opening corrections and completing the output

Write \(L=\lceil\log_2(2n)\rceil\). The independent \(\eta_p\)-flags on the remaining prime bases can be sampled exactly in polynomial expected bit work. For clarity, a direct complete-search construction suffices here. In each dyadic band \(P<p\le2P\), open a gate with a dyadic probability \(R_P\) dominating the chance of any flag and satisfying
\[
                       R_P=O(\min(1,L/\sqrt P)).
\]
The union bound and \(\eta_p<32/\sqrt p\) give such an explicit probability by upward rounding. On opening, a complete Pollard--Strassen search lists the prime divisors in that band in \(O((1+\sqrt P)\operatorname{poly}(L))\) work. With the list known, compute \(q_P=1-\prod(1-\eta_p)\), retain the band with probability \(q_P/R_P\), and on retention sample the independent flags conditional on nonemptiness. The first selected prime can be chosen with weights \(\eta_p\prod_{q<p}(1-\eta_q)\), followed by fresh independent flags. This gives precisely the original product law, with independent randomness in different bands. Every nonzero conditional normalizer is at least \(1/n\), and all probabilities here are rational of polynomial written length. An empty band is rejected. The expected search cost in one band is polynomial in \(L\), and there are \(O(L)\) bands. This is also a fixed-exponent instance of the established prime-selection source. [Exact prime labels and complete-band alternative](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md)

Generate the reference bank independently on the remaining modulus by the preceding sign-row construction. For each selected prime recover its full power \(p^a\), compute (4)--(6), draw its residual pair \(\rho_p\), and replace that CRT component of the reference pair. Preserve both coordinates on the complementary modulus. Fill the previously stripped small-prime components with their direct actual laws. Independent flags and (8) prove that the resulting pair has exactly the product of the actual prime-power laws. The original common-line experiment also factors over prime powers, so this is exactly (2). The complement is never factored to complete a sample.

All retained local point counts have polynomial cost in \(\log p\). There are at most \(L\) retained primes, and local powers, rational probabilities, CRT reconstruction, primality tests and unit draws have polynomial expected bit cost in the written data. The expensive complete-band searches occur only behind their paid gates. This proves the stated expected bound on every promised input, with no heuristic prime search, hidden local character labels, or listing of numerical slopes.

## The information retained by the sampler

The result concerns two independent generators of one critical line. It does not produce two quadratic values of one generator. In that latter experiment, subtraction gives
\[
        (u^2+c_2v^2)-(u^2+c_1v^2)=(c_2-c_1)v^2,
\]
and the unit assumption exposes the prime support of the line depth by a gcd. Likewise, if the independent generators are related by \((u_2,v_2)=\lambda(u_1,v_1)\), adjoining their **actual** ratio \(\lambda^2\) to (2) gives
\[
                      Q_2-\lambda^2Q_1=(c_2-c_1)v_2^2.
\]
The global square and Jacobi proposal variables are not this relative generator scale and are not claimed to have its joint law. The common-line support has the known polynomial-call factor receiver, so this additional correlation is substantive. [Actual coordinate correlations and factor recovery](joint-quadratic-values-and-transverse-gcds-of-critical-ideal-generators.md)

Only the reference sign construction above has been stated for a variable number of positions. The actual geometric correction proved here uses exactly two quadratics and the elliptic curve (6). No higher-genus joint count or all-input factorization algorithm is inferred. The supplier is a new joint observation on the explicit common-power, at-most-two-prime-base family; it does not close the all-input \(L_n[1/4,O(1)]\) factorization objective.

The shared-line quadratic bank, its hidden-row mixture and the elliptic trace identity were developed in discussion with ROOT. The relative-generator correlation was checked with the independent-generator reviewer.



