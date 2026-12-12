# Character sums and adaptive resultants of scalar-shift power tests

A frequent nonunit resultant in a randomly translated algebraic power test supplies an ordinary scalar exponent that finds a factor. The statement remains valid when the algebra and exponent are chosen using earlier tests, provided the number of rounds and the written resources have public bounds. A character calculation gives an exact local main term and also treats a product of several shifted factors. The public total exponent is the useful invariant when the local Frobenius components are unknown.

This note refines the local calculation in [Random scalar shifts in finite-algebra power tests](https://github.com/sashakolpakov/wimmelbilder/blob/ddd8c67c68707501c72b22c56c0140d5ca008cb8/research/2026-12-11-195115-685053Z-hourly-16213bab0720/random-scalar-shifts-in-finite-algebra-power-tests.md). That source already proves the fixed-test factoring reduction by necessary norm equations. The present exact character main term, normalized sparse products and adaptive accounting arose in the subsequent project discussion. None of these statements constructs a sufficiently successful test on every composite input.

Throughout, \(N>1\) is odd and composite, \(L=\lceil\log_2(N+1)\rceil\), and logarithms in complexity estimates may use any fixed base. A factor means a verified proper integer divisor. Define
\[
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4}
\]
for sufficiently large \(N\). All small inputs can be handled directly.

## 1. A character bound on a line in a finite algebra

Let \(k=\mathbb F_p\), and let \(f\in k[X]\) be monic and squarefree of degree \(n\ge1\). Put \(B=k[X]/f\), with \(z\) the image of \(X\). Extend each character of \(B^\times\) by zero on the nonunits. For a nonprincipal character \(\psi\),
\[
 \left|\sum_{t\in k}\psi(z+t)\right|\le(n-1)\sqrt p.                 \tag{1}
\]
For \(n=1\) this is ordinary character orthogonality. In general the sum is the degree-one coefficient of the polynomial Dirichlet \(L\)-function. Its reciprocal roots have absolute value at most \(\sqrt p\), and there are \(n-1\) of them. This includes imprimitive characters and characters trivial on the scalar subgroup. Katz's [Lemma 1.1, Lemma 2.2 and their proofs](https://web.math.princeton.edu/~nmk/dirichlet28.pdf) give the coefficient identity and the required weight bound. Requiring every factor character to be nontrivial would unnecessarily exclude cases used below.

Let \(K=\mathbb F_{p^f}\), fix \(\xi\in K\) generating \(K/k\), and take an integer \(M\ge2\). Set \(\eta=\xi^M\). On the nonzero domain the test
\[
                 (\xi+t)^M=\eta+t                                  \tag{2}
\]
is counted by averaging \(\chi^M(\xi+t)\overline\chi(\eta+t)\) over all characters of \(K^\times\). Let \(z_0\le2\) be the number of omitted scalar shifts.

If \(\xi,\eta\) lie in different Frobenius orbits, put \(b=[k(\eta):k]\). The character is a Dirichlet character modulo the product of their distinct minimal polynomials, of degree \(f+b\). It is principal precisely when \(\chi\) annihilates
\[
                  H=(K^\times)^M k(\eta)^\times.
\]
There are exactly a proportion \(1/|H|\le1/(p-1)\) of such characters. Consequently the nonzero-domain success probability, normalized by all \(p\) shifts, is
\[
        \frac{1-z_0/p}{|H|}+E_p,\qquad
        |E_p|\le\frac{f+b-1}{\sqrt p}.                              \tag{3}
\]

If instead \(\eta=\xi^{p^j}\), then (2) becomes

\[
                  (\xi+t)^{M-p^j}=1.
\]
Its probability on the same convention is
\[
 (1-z_0/p)\frac{\gcd(M-p^j,p^f-1)}{p^f-1}+E_p,\qquad
 |E_p|\le\frac{f-1}{\sqrt p}.                                      \tag{4}
\]
The formula allows a negative or zero exponent. Restoring any actual solutions at omitted shifts changes the full probability by at most \(2/p\). The scalar index
\[
 \frac{p-1}{\gcd(M-1,p-1)}
 \quad\hbox{divides}\quad
 \frac{p^f-1}{\gcd(M-p^j,p^f-1)}.                                  \tag{5}
\]
Indeed the image of the power map on the subgroup \(k^\times\) is contained in its image on \(K^\times\), and \(p^j\equiv1\pmod{p-1}\). Both cases therefore have scalar main term at most

\[
                    \alpha_p(M-1)=\frac{\gcd(M-1,p-1)}{p-1}.
\]

## 2. Several normalized shifted factors

The useful generalization needs no generation hypothesis on a single element. Fix \(\xi_1,\ldots,\xi_m\in K\), integers \(a_1,\ldots,a_m\), and \(c\in K^\times\). On the domain where all factors are nonzero, consider

\[
                    \prod_{i=1}^m(t+\xi_i)^{a_i}=c.                \tag{6}
\]

Group the \(\xi_i\) by distinct Frobenius orbits. In orbit \(j\), choose a representative \(\zeta_j\) of degree \(f_j\), and write \(\xi_i=\zeta_j^{p^{e_i}}\). Define

\[
 A_j=\sum_{i\in j}a_i p^{e_i},\qquad
 S_j=\sum_{i\in j}a_i,\qquad S=\sum_{i=1}^m a_i,\qquad
 H=\prod_j(k(\zeta_j)^\times)^{A_j}\subseteq K^\times.              \tag{7}
\]

The squarefree character modulus has degree \(D=\sum_j f_j\le mf\). Principal characters are exactly the annihilator of \(H\). Averaging their values on \(c^{-1}\), and applying (1) to all others, gives

\[
 \Pr[(6),\ \text{all factors nonzero}]
   =(1-z_0/p)\frac{\mathbf1_{c\in H}}{|H|}+E_p,\qquad
 |E_p|\le\frac{D-1}{\sqrt p},\qquad z_0\le m.                      \tag{8}
\]

Since the ambient multiplicative group is cyclic,

\[
 |H|=\operatorname{lcm}_j
       \frac{p^{f_j}-1}{\gcd(A_j,p^{f_j}-1)}.                       \tag{9}
\]

For a scalar \(v\in k^\times\), its \(A_j\)-th power equals its \(S_j\)-th power. Thus \(H\) contains the subgroup generated by all scalar \(S_j\)-th powers, and

\[
 \frac1{|H|}\le
 \frac{\gcd(p-1,S_1,\ldots,S_s)}{p-1}
 \le\frac{\gcd(p-1,S)}{p-1}.                                      \tag{10}
\]

When \(S\ne0\), the explicit integer \(|S|\) therefore controls the main term without computing any local orbit partition. The character error is independent of the numerical magnitudes of the exponents. Their binary lengths still count in the actual arithmetic cost.

Affine factors \(\lambda_i t+u_i\), with each \(\lambda_i\) a verified unit of the algebra, reduce to this case by replacing \(u_i\) with \(\lambda_i^{-1}u_i\) and absorbing \(\prod_i\lambda_i^{a_i}\) into the unit target. This normalization must precede the calculation of the local orbits. A unit target is essential.

For example, in \((\xi+t)^M=(\eta+t)^E\), different orbits give the stronger scalar subgroup generated by \(M\) and \(E\), hence the bound \(\gcd(M,E,p-1)/(p-1)\). If \(\eta=\xi^{p^j}\), the ambient exponent is \(M-Ep^j\), while the public total is \(M-E\).

The exclusion \(S=0\) is substantive. In \(K=\mathbb F_{p^2}\), with \(\eta=\xi^p\), the comparison with \(M=E=p+1\) is equality of the same norm for every shift. Nevertheless \(\gcd(p+1,p-1)=2\). This argument supplies no nonzero scalar predecessor exponent in that case. If some unknown orbit sum is nonzero, one may enumerate nonzero subset sums of the written exponents, but the \(2^m\) inventory must be charged. It is not part of the theorem below.

## 3. Hidden components and native prime powers

Let \(A\) be a finite free commutative unital \(R=\mathbb Z/N\mathbb Z\)-algebra of rank at most \(r\). Fix \(u_1,\ldots,u_m\in A\), a unit \(c\in A\), and integer exponents with \(S\ne0\). Use the cleared defect

\[
 D_t=\prod_i(t+u_i)^{a_i^+}
       -c\prod_i(t+u_i)^{a_i^-},\qquad
 a_i^+=\max(a_i,0),\quad a_i^-=\max(-a_i,0).                        \tag{11}
\]

A test is successful if the determinant of multiplication by \(D_t\) is a nonunit in \(R\). For a monic presentation \(A=R[X]/F\), this determinant is the resultant \(\operatorname{Res}_X(F,D_t)\), with the second argument reduced modulo \(F\). Nonunit and whole-modulus zero resultants both count.

For every \(p\mid N\), the distinct residue fields of \(A/pA\) have degrees summing to at most \(r\). An element is a nonunit exactly when it vanishes in one of those fields. Apply (8) in each field. The shifts at which a factor vanishes contribute at most \(m/p\) per field, including cases where clearing denominators adds a solution. Therefore, for \(t\) uniform modulo \(p\),

\[
 q_p\le r\alpha_p(|S|)+\frac{2mr}{\sqrt p},\qquad
 \alpha_p(E)=\frac{\gcd(E,p-1)}{p-1}.                              \tag{12}
\]

Repeated irreducible factors and nilpotents add no residue events. For \(p^h\Vert N\), noninvertibility is detected already modulo \(p\). Finally, uniform \(t\bmod N\) is uniform modulo each native prime, so

\[
 q\le r\sum_{p\mid N}\alpha_p(|S|)
             +2mr\sum_{p\mid N}p^{-1/2}.                          \tag{13}
\]

This charges both the hidden field components and all native supports. In particular, there is no assumption that \(N\) is squarefree, balanced, or supported on a bounded number of primes.

## 4. The scalar splitter and a fixed successful test

For completeness, the needed scalar fact is as follows. Suppose \(N\) has at least two distinct odd prime divisors and \(E\ge1\). Put \(S_E=\sum_{p\mid N}\alpha_p(E)\). One uniform unit \(x\bmod N\), together with the usual successive-square gcd ladder for \(E=2^s e\), \(e\) odd, finds a proper factor with probability at least

\[
                   \frac14\min(1,S_E).                            \tag{14}
\]

The terminal hit probabilities at the distinct primes are independent and each is either one or at most one half. If some but not all equal one, a terminal mismatch has probability at least one half. If none equals one, the chance of at least one hit is at least \(1-e^{-S_E}\), and the all-hit event is at most half of this. If all equal one, \(E\) is divisible by every \(p-1\). After its odd part, the first time a local power reaches one has maximum atom at most one half. Independent local times disagree with probability at least one half, producing an intermediate proper gcd. A mismatch modulo distinct primes remains a proper divisor event at repeated prime powers.

Use raw uniform residues and compute their gcd with \(N\) first. A proper gcd finishes immediately. Conditional on a unit, apply the ladder. Only residue zero has gcd \(N\), so the raw success probability is at least \((1-1/N)\) times (14). One binary exponentiation and successive squaring cost polynomial time in \(L+\log(E+1)\).

Suppose a fixed test (11) has full-uniform success probability at least a supplied rational \(0<\eta\le1\). Test perfect powers first. Search for a factor through

\[
          B=\left\lceil(16mrL/\eta)^2\right\rceil,
\]

or through \(\lfloor\sqrt N\rfloor\) if that is smaller. The [Bostan–Gaudry–Schost small-factor algorithm, Lemma 13](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf#page=15) costs \(\widetilde O(\sqrt B)\operatorname{poly}(L)\). If no factor is found, the error in (13) is at most \(\eta/8\), because \(\omega(N)\le L\). Hence \(S_{|S|}\ge\eta/(2r)\), and \(O(r/\eta)\) scalar trials find a factor in expectation. The total bound is

\[
 \widetilde O(1+mrL/\eta)\,
       \operatorname{poly}(L,\log(|S|+1),\operatorname{bits}(\eta)). \tag{15}
\]

Given the density promise, the splitter does not construct the algebra or evaluate its resultant. For the power test (2), the scalar exponent is \(M-1\ge1\). Allowing \(M=1\) would admit the identity test with zero total exponent and invalidate this conclusion.

## 5. Adaptive tests with public caps

An adaptive procedure may choose a new algebra, shifted elements, target and exponents after seeing earlier shifts and computations. Fix public caps before running it:

* at most \(J\ge1\) active tests per execution;
* algebra rank at most \(r\), at most \(m\) normalized shifted factors, and binary length at most \(B_0\) for every written exponent;
* a total execution-work cap \(C\ge1\), including generation, algebra arithmetic, resultant evaluation and any oracle work actually invoked;
* a supplied \(0<\eta\le1\).

The data for each active test must be fixed before its own fresh uniform scalar is drawn. Every test has a unit target and nonzero total exponent. Suppose the probability that some active test has a nonunit resultant is at least \(\eta\). There is then a verified factoring algorithm with expected work bounded by

\[
 \widetilde O(1+JmrL/\eta)\operatorname{poly}(L,\operatorname{bits}(\eta))
 +O(Jr/\eta)\bigl[C+\operatorname{poly}(L,B_0,\log(m+1))\bigr].    \tag{16}
\]

Here is a direct implementation and proof. Stop the original procedure at its first nonunit resultant and pad the remaining slots with inactive tests. Search for small factors through

\[
             B=\left\lceil(16JmrL/\eta)^2\right\rceil             \tag{17}
\]

with the same square-root cutoff and perfect-power preprocessing as above. On the remaining branch, the error term in (13) is at most \(\eta/(8J)\), uniformly in every possible history.

Choose a slot \(I\) uniformly in \(\{1,\ldots,J\}\). Run the original procedure until the data for slot \(I\) are fixed. If it already stopped, declare this attempt unsuccessful. Otherwise read that slot's explicit exponent \(E=|\sum a_i|\ge1\) and perform one independent raw scalar ladder trial. There is no need to draw the selected slot's original shift. Any proper gcd encountered in the preceding simulation also finishes the task.

Let \(q_i\) be the conditional success probability at an active slot, and set \(q_i=0\) after stopping. The tower property gives

\[
                \sum_{i=1}^J\mathbb E q_i\ge\eta.                 \tag{18}
\]

For each active history, (13) implies

\[
 \min(1,S_E)\ge\frac{q_i-\eta/(8J)}r.                             \tag{19}
\]

If \(S_E\ge1\), this follows from \(q_i\le1\le r\). Otherwise it follows directly from (13). Averaging the selected slot, using (14) and the raw-residue factor, yields factor probability at least \(\eta/(16Jr)\) per attempt. This proves (16). The simulations may use their entire earlier random transcript. The estimate only requires the fresh scalar at the tested slot to remain uniform conditional on that transcript.

For explicit monic polynomial presentations, the powering and resultant arithmetic over \(J\) tests costs \(J\operatorname{poly}(L,r,m,B_0)\), including reading the presentations and unit certificates. Generating those presentations and all other earlier computations must also be included in \(C\). Thus all of \(J,r,m,B_0,C,\eta^{-1},\operatorname{bits}(\eta)\le\exp(O(Q_N))\) preserve the target \(L_N[1/4,O(1)]\) scale. This is an expected-work conclusion for a proper divisor. Complete factorization needs the premise renewed on each composite residual, with the same uniform resource bounds. No unpriced adaptive preprocessing is absorbed into the word “resultant.”

## 6. AKS and the precise remaining premise

In \(R[X]/(X^r-1)\), take the defect

\[
                         (X+t)^M-X^M-t,\qquad M\ge2.              \tag{20}
\]

It is a two-factor comparison with exponents \(M,-1\), shifted elements \(X,X^M\), and total \(M-1\). The local formulas (3)–(5) apply to every residue field, even when the defining polynomial has repeated factors. In particular, the classical AKS test uses \(M=N\), giving public scalar exponent \(N-1\). See [Agrawal–Kayal–Saxena, Step 5](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n2-p12.pdf#page=4).

AKS guarantees a failed polynomial identity on an appropriate finite list for a composite input. It does not give a positive density of nonunit resultants under full uniform scalar shifts. A nonzero defect can be a unit. A deterministic short list, the full uniform law, a coefficient gcd, a resultant gcd and the equality test are separate arithmetic operations. The reduction above applies to the expressly stated singularity event.

If a proposed reporter has total false-positive mass at most \(\varepsilon<\eta\), replace its claimed event mass by \(\eta-\varepsilon\). A scalar distribution with density at most \(K\) relative to uniform gives at best a uniform-density guarantee \(\eta/K\). These are explicit debits, not algorithms for deciding exact noninvertibility from a floating-point estimate.

The constructive conclusion is a scalar factor search once frequent singularity is proved. The remaining all-input task is to acquire such a successful test, or a different arithmetic operation, within the quarter-scale budget. The zero-total-exponent examples and the distinction between failed equality and singularity prevent this note from being an all-input factoring algorithm.
