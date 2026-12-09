# A marked quaternary receiver and its ternary mass invoice

Let \(n\ge3\) be odd, \(c=(n+1)/2\), \(H=c^2+n=((n+3)/2)^2-2\), and \(L_n=\operatorname{diag}(1,n,n,n)\). The existing marked-genus method acquires a primitive vector of norm \(H\) together with a varying ambient lattice in the genus of \(L_n\), in expected polynomial bit work in \(\log n\). This is a joint operation, without a representation-count oracle. Accepting only the original ambient class, however, succeeds with probability at most \(n^{-3/2+o(1)}\). This invoice concerns that rejection strategy, not every possible readout or coupling.

The fixed receiver has exactly 36 trivial shell points, and 37 distinct points suffice after its stated preprocessing. This note does not acquire its fixed-lattice shell. [Quaternary receiver](one-quaternary-shell-with-thirty-six-trivial-points.md) · [Marked-complement sampler](uniform-primitive-orthogonal-pairs-in-five-coordinates.md) · [Exact genus mass sampler](exact-mass-sampling-in-unmarked-spinor-genera.md)

## 1. The actual marked receiver source

The supplied primitive vector \(v=(c,1,0,0)\) has norm \(H\), with \(\gcd(H,n)=\gcd(H,c)=1\). Its orthogonal complement has basis \(w=(n,-c,0,0),e_3,e_4\), hence
\[
             K=nT_H,\qquad T_H=\operatorname{diag}(H,1,1).             \tag{1}
\]
The index of \(\mathbb Zv\perp K\) in \(L_n\) is \(H\). Since \(e_1=(cv+w)/H\), the anti-gluing sends \(v/H\) to \(c^{-1}w/H\) modulo \(K\). Its pairing is \(nc^{-2}/H\equiv-1/H\pmod{\mathbb Z}\). The residue mark is \(c^{-1}w\in K/HK\); its stabilizer is the same as that of \(w\).

For odd \(H\), this is directly the rank-three, one-column instance of the linked marked sampler. For even \(H\), the same proof applies to this particular pair. At odd primes dividing \(H\), the last two directions in (1) are units; reflection in either fixes the discriminant mark and has determinant \(-1\). At 2, reflection in \(e_3\) is exactly the integral sign change of that original coordinate; it fixes \(v\), the glue in the first two coordinates, and the mark. At primes not dividing \(H\), the mark is absent and the full stabilizer has both determinants. Thus the marked determinant quotient is trivial everywhere, including the new dyadic case. The same unit-ticket argument with known multiple \(8\det(K)H\), good neighbors away from \(2nH\), and exact rare correction applies.

The finite class bound is that for the rank-three complement multiplied by \(H^3\), for one residue mark. Its logarithm is polynomial in \(\log n\); \(\det K=n^3H\), and all input coordinates have \(O(\log n)\) bits. Neighbor steps transport the mark by the explicit rule in the linked source; isometry and automorphism tests check it. The spectral bound, paired walk, positive integer correction and Kalai component randomization are unchanged. This pays the exact law on the genus \(\mathcal E_n\) of the labeled pair \((L_n,v)\), weighted by \(1/|\operatorname{Aut}(L',v')|\), in expected polynomial bit work. Rare exhaustive runs remain charged. No factorization, local-density evaluation, or ordinary-run class list is needed.

Write \(r_{\mathcal E_n}(L',H)\) for the primitive vectors whose pairs lie in this particular genus. Orbit–stabilizer gives the actual ambient law
\[
 \Pr([L'])=\frac{r_{\mathcal E_n}(L',H)}{|\operatorname{Aut}(L')|\mathcal Z_n},
 \qquad \mathcal Z_n=\sum_{[L']}\frac{r_{\mathcal E_n}(L',H)}{|\operatorname{Aut}(L')|}.
                                                                    \tag{2}
\]
No assertion that every primitive representation lies in one local orbit is required. Conditional on the original class, an isometry followed by a uniform automorphism gives the uniform law on its admitted vector subset.

There is a concrete ambient predicate: a lattice in this genus is isometric to \(L_n\) if and only if it represents 1. A unit vector splits off integrally. At each \(p^a\mid n\), the local model \(\langle1\rangle\perp nI_3\) shows that its complement Gram is divisible by \(p^a\). Dividing that complement globally by \(n\) gives a positive integral unimodular ternary lattice, hence \(\mathbb Z^3\). The converse is immediate. Fixed-rank isometry testing is already paid; that inexpensive test does not bound its success probability. [Isometry invoice](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md)

## 2. Primary mass normalization

Use the full-orthogonal mass \(\operatorname{Mass}(T)=\sum1/|\operatorname{Aut}(T')|\). Kirschmer's Definition 4.2.1, Theorem 4.2.4 and group table, Definition 4.2.6, and Proposition 4.2.7(1), printed pages 50–54, give in rank three over \(\mathbb Q\)
\[
 \operatorname{Mass}(T)=\frac1{24}\prod_p\lambda_p(T),\qquad
 \lambda_p(T)=\frac{p^{2v_p(\det T)}(1-p^{-2})}{\beta_p(T)}\quad(p\text{ odd}).
                                                                    \tag{3}
\]
The primary density \(\beta_p\) includes \([O:SO]^{-1}=1/2\). [Kirschmer, *Definite quadratic and hermitian forms with small class number*, §4.2](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Publications-kirschmer/Definite_quadratic_and_hermitian_forms_with_small_class_number.pdf#page=50)

For \(p^a\Vert H\), \(p\) odd, the Jordan ranks of \(T_H\) are two at scale 1 and one at scale \(p^a\). With \(\epsilon_p=(-1/p)\), the density exponent in Theorem 4.2.4 is \(a\), and the orthogonal factors are \(2(1-\epsilon_p/p)\) and 2. Therefore
\[
 \beta_p(T_H)=2p^a(1-\epsilon_p/p),\qquad
 \lambda_p(T_H)=\frac{p^a}{2}(1+\epsilon_p/p).                         \tag{4}
\]
This holds at every positive exponent, not only for squarefree \(H\). Other odd primes have \(\lambda_p=1\).

Put \(H_o=H/2^{v_2(H)}\). Our \(H\) is either 7 modulo 8 or 2 or 14 modulo 16. Thus \(v_2(H)\le1\), and \(T_H\) over \(\mathbb Z_2\) is one of \(\operatorname{diag}(7,1,1)\), \(\operatorname{diag}(2,1,1)\), \(\operatorname{diag}(14,1,1)\). This uses the square-ratio criterion for odd units equal modulo 8. Its dyadic factor consequently belongs to a fixed finite positive set; there is no growing-conductor assumption here.

Scaling identifies the genera of \(T_H\) and \(K=nT_H\); conversely every Gram in the latter genus is globally divisible by \(n\). The compatible cyclic discriminant-generator marks on \(T_H\) form a torsor for \(u^2=1\bmod H\), of size \(2^{\omega(H_o)}\). All lie in the specified local marked genus: each odd-primary sign is lifted by reflection in the scale-\(p^a\) line, and the 2-primary generator is unique. Forgetting the mark and summing orbit weights gives exactly
\[
 \mathcal Z_n=2^{\omega(H_o)}\operatorname{Mass}(T_H)
     =\frac{\lambda_2(T_H)}{24}\,H_o\prod_{p\mid H_o}(1+\epsilon_p/p). \tag{5}
\]
The scalar \(c^{-1}\) changes the chosen generator, not the count. This identity is used for analysis, not evaluated by the sampler. Ordering the distinct prime divisors gives \(\prod_{p\mid u}(1-1/p)^{-1}\le1+\omega(u)\le1+\log_2u\). Hence for an absolute \(c_0>0\),
\[
                     \mathcal Z_n\ge c_0H/(1+\log_2H).               \tag{6}
\]

## 3. The original-class rejection invoice

For \(n>1\), only \(\pm e_1\) have norm one in \(L_n\), so \(|\operatorname{Aut}(L_n)|=2\cdot2^3\cdot3!=96\). The target shell has \(|z|\le c\), \(z^2\equiv c^2\pmod n\), and at most two interval lifts per one of its \(2^{\omega(n)}\) root residues. Each residual \((H-z^2)/n\) is an integer between 1 and \(n\). Put \(D(n)=\max_{1\le t\le n}\tau(t)\). From \(r_2(t)\le4\tau(t)\) for \(t>0\) and \(r_2(0)=1\),
\[
                       r_{L_n}(H)\le24\,2^{\omega(n)}\sqrt n\,D(n).
\]
Equations (2) and (6), with \(r_{\mathcal E_n}\le r_{L_n}\), bound acceptance of the original ambient class by
\[
 C\,\frac{2^{\omega(n)}D(n)(1+\log n)}{n^{3/2}}
                           =n^{-3/2+o(1)}.                         \tag{7}
\]
Here the subpower notation means the elementary divisor bound: for each fixed \(\varepsilon>0\), \(\tau(t)\le C_\varepsilon t^\varepsilon\), and \(2^{\omega(n)}\le\tau(n)\). After changing constants, (7) is at most \(C_\varepsilon n^{-3/2+\varepsilon}\). Independent repetition until the unit-vector predicate succeeds therefore needs at least \(n^{3/2-o(1)}\) proposals in expectation. This is not a statement about other laws, structured coupling, or extracting a factor from rejected classes.

## 4. The related independent-collision mass

For \(T_n^\flat=\operatorname{diag}(1,n,n)\), the odd-primary Jordan ranks are one at scale 1 and two at scale \(p^a\), where \(p^a\Vert n\). The density exponent is \(3a\), whereas \(v_p(\det T_n^\flat)=2a\). Thus
\[
 \beta_p(T_n^\flat)=2p^{3a}(1-\epsilon_p/p),\qquad
 \lambda_p(T_n^\flat)=\frac{p^a}{2}(1+\epsilon_p/p).
\]
Its 2-adic unimodular rank-three type has square determinant and oddity \(1+2n\), so depends only on \(n\bmod4\). Calibrate these two cases at \(n=1,3\). The first has mass \(1/48\). In the second, every genus lattice of determinant 9 has an integer minimum at most \((4/3)9^{1/3}<3\), by the elementary three-dimensional reduced-basis bound. Norm 2 is excluded modulo 3. A unit therefore splits off, and its complement is 3 times a binary integral unimodular lattice, hence \(\mathbb Z^2\). The genus is the single class \(\operatorname{diag}(1,3,3)\), of automorphism order 16. Its odd factor at 3 is 1. Consequently, with \(\kappa_n=1\) for \(n\equiv1\pmod4\) and \(\kappa_n=3\) for \(n\equiv3\pmod4\),
\[
 \mathfrak m_n:=\operatorname{Mass}(T_n^\flat)
   =\frac{\kappa_n}{48}\,\frac{n}{2^{\omega(n)}}
           \prod_{p\mid n}(1+\epsilon_p/p)=n^{1+o(1)}.               \tag{8}
\]
The bound follows from the same divisor/product estimates, without assuming squarefree \(n\).

Let \(A_3=|\mathrm{GL}_3(\mathbb F_3)|\). Every positive ternary integral lattice has \(2\le|\operatorname{Aut}(T)|\le A_3\), by \(-I\) and injectivity modulo 3. The exact mass law \(\pi_T=(|\operatorname{Aut}(T)|\mathfrak m_n)^{-1}\) therefore satisfies
\[
       \frac1{A_3\mathfrak m_n}\le\sum_T\pi_T^2
                                   \le\frac1{2\mathfrak m_n}.       \tag{9}
\]
All atoms are within a fixed factor. The ordinary independent birthday channel consequently has expected first-collision sample count \(\Theta(\sqrt{\mathfrak m_n})=n^{1/2+o(1)}\). A lower bound follows by the union bound over pairs. For the upper bound, after \(j\) distinct draws their total mass is at least \(j/(A_3\mathfrak m_n)\); multiplying the no-collision probabilities and summing the resulting Gaussian tail proves the claim. This does not bound a separate factor readout from an individual class or its automorphisms.

One exact calibration also follows for the linked five-coordinate frame law. Its anti-gluing torsor has
\[
 |O_2(\mathbb Z/n)|=2^{\omega(n)}n\prod_{p\mid n}(1-\epsilon_p/p).
\]
This is the usual split/nonsplit binary orthogonal count at each odd prime power. Since the ambient signed-permutation group has order \(2^5 5!=3840\), orbit–stabilizer and (8) give the total number of saturated ordered \(nI_2\)-frames in \(\mathbb Z^5\) as
\[
                         80\kappa_nJ_2(n),\qquad
 J_2(n)=n^2\prod_{p\mid n}(1-p^{-2}).                                \tag{10}
\]
Neither this identity nor the collision calculation supplies a factor-free scalar evaluation of its prime product.

The positive operation here is the actual receiver-genus sampler, including its even-\(H\) extension. The mass calculations price only the specified independent conditioning and collision strategies. The all-input classical \(L[1/4,O(1)]\) factorization target remains open. Root proposed the receiver transfer, norm-one predicate and exact dyadic calibration; the analytic review derived the complement and mass invoices, with an independent local determinant/glue check by the convex reviewer. The collision application follows the beta reviewer's frame calculation.

Primary read-only PDF pin: `/tmp/rumor-kirschmer-definite-forms-primary.pdf`, 1,064,519 bytes, SHA256 `5d246423c8ff204ada863693fe89133bd5228920b44138480563d76f89b8990d`. No arithmetic target run or numerical experiment was used.
