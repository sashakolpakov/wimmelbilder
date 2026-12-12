# Hidden quadratic evaluations with transverse coefficient marks

One can approximately sample the full values at a hidden parent together with one linear measurement of the coefficients in selected rows, on an arbitrary unfactored odd modulus. The cost is polynomial in the bit length and the number of rows. The total-variation bound depends on the number of **unmarked** rows. There is a separate verified-search guarantee when every row is marked, including at the critical count on a balanced semiprime.

## Observation law and algorithm

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(h\ge1\). Initially \(U\) is a uniform unit modulo \(n\) and \(f_i(X)=X^2+A_iX+B_i\) are independent uniform monic quadratics. Observe each row at \(U,U^2\). At every prime power in \(n\), multiply a unit evaluation by a fresh uniform unit square; replace a nonunit evaluation by a fresh uniform unit. Condition on every observation equalling one. The requested output is the entire residue \(S_i=f_i(U)\) for every row. In a predetermined set of \(t\le h\) rows also return
\[
                       T_i=a_iA_i+b_iB_i\pmod n,\qquad (a_i-b_i,n)=1.    \tag{1}
\]
The pairs and the selected rows are supplied independently of this bank. One may choose \(T_i=A_i\) on some rows and \(T_i=B_i\) on others. [Original quadratic observation law](https://github.com/sashakolpakov/wimmelbilder/blob/beced4693026cf666591481cfdab6a74857e6e42/research/2026-12-12-083637-159965Z-hourly-2abb012b4712/conditioning-a-monic-quadratic-on-repeated-unit-observations.md)

Trial-divide through \(\max(8,4h)\), removing full prime powers. Sample each removed component from the true law. At \(p^e\parallel n\) the field parent equals one with probability \(1-\beta_p\), where
\[
       \beta_p=\frac{p-2}{p-2+(2-1/p)^h}.                               \tag{2}
\]
Otherwise its field value is uniform on \(G=\mathbb F_p\setminus\{0,1\}\). Its higher digits are conditionally uniform. At a coincident field parent, \(S\) has law \(\nu\), with mass \(1/(2p-1)\) at zero and \(4/(2p-1)\) at each nonzero square. Given \(S\), the field coefficient \(A\) is uniform. At a generic parent \(u\in G\), \(S=f(u)\) and \(W=f(u^2)\) independently have the law \(\mu\) of the square of a uniform field element. Interpolate the coefficients and lift them uniformly conditional on their field reductions. Use the same parent for all \(h\) rows at this component. These laws follow from the local likelihood being two on a nonzero square, one at zero, and zero otherwise, for each reading.

On the remaining cofactor use the **all-coincident reference law**. Independently in every row sample \(S\) from the coincident law at every native prime, lifted uniformly, and sample each requested \(T\) independently and uniformly. Indeed at \(u=1\) one has \(T=(a-b)A+b(S-1)\) in the field. The reference requires no list of the remaining primes: propose the zero sites by the gcd of a uniform residue with the cofactor, factor that gcd by trial division, and keep each proposed base \(p\) with probability \(p/(2p-1)\). The expected number of trial divisions is bounded by \(O(1+\sum_{p\mid n}p\Pr(p\text{ proposed}))=O(L)\) after removing repeated factors. Take full powers of the retained primes, draw uniform multiples of the prime on those powers and square a uniform unit on the complementary cofactor. Combine all components by CRT. The reference sampler runs in expected \(\operatorname{poly}(h,L)\) bit work, apart from reading or reducing the supplied coefficients in (1). [Coincident quadratic sampler and lifting proof](https://github.com/sashakolpakov/wimmelbilder/blob/dc8177ce314c7547819df1d8819daf3f07d9cf20/research/2026-12-12-095938-389871Z-hourly-845733da6aca/sampling-equal-target-quadratics-by-the-complementary-divisors.md)

The joint output has total-variation error at most
\[
 \min\!\left(1,L\{3\,2^{-(h-t)/2}+6h2^{-h}\}\right)
 \le 15 L\,2^{-(h-t)/2}.                                                \tag{3}
\]
For example \(h-t\ge 2b+2\lceil\log_2(16L)\rceil\) suffices for \(2^{-b}\) accuracy. The sampler draws the full residues, including zero and nonunit cases.

## The field calculation

Fix \(p>\max(8,4h)\) dividing \(n\). Remove from \(G\) any \(u\) with \(a_i-b_i u=0\) for some selected row. There are at most \(t\) such parents, by (1); for pure \(A\) or \(B\) there are none. Let the remaining set be \(G'\), of size at least \(p/2\). At a good parent, the change from \((A,B)\) to \((S,T)\) has determinant \(ub-a\), a unit. Against the reference \(\mu(S)\) and independent uniform \(T\), the density of the selected row is \(w_{i,u}=1+\chi(W)\), where \(\chi(0)=0\). This follows by pulling back the independent pair \((S,W)\), using
\[
 S=u^2+uA+B,\qquad W=S+(u^2-u)A+u^4-u^2.
\]
As a function of \(T\), \(W\) has nonzero leading coefficient \(D_{i,u}=(u^2-u)/(a_i-b_i u)\). Its root is the affine function
\[
 R_{i,u}(S)=\frac{b_i u^2-a_i}{u(u-1)}S+b_i u^3-a_i(u^2+u).             \tag{4}
\]
The density of an unmarked row against \(\mu\) is one.

For any law \(\rho\) on \(S\) and independent uniform \(T\), the exact single-row inner product is
\[
 \mathbb E[w_{i,u}w_{i,v}]
 =1+\chi(D_{i,u}D_{i,v})
          \left(\Pr_\rho[R_{i,u}(S)=R_{i,v}(S)]-1/p\right).              \tag{5}
\]
Indeed the average of \(\chi((T-r)(T-s))\) is \(-1/p\) for distinct roots, and \(1-1/p\) for identical roots. The distinct-root identity follows by mapping \(T\ne s\) to \((T-r)/(T-s)\), which runs once through the field except for one. For \(\max \rho\le2/p\), distinct affine functions in (4) give an inner product at most \(1+1/p\); identical functions give at most two. For a given row the slope in (4) has degree at most two as a rational map and is nonconstant: comparison with a constant multiple of \(u(u-1)\) would force \(a_i=b_i=0\). Thus for each \(u\) at most two \(v\) give identical affine functions in any one row.

Let \(m(v)\) count the identical functions across the marked rows for fixed \(u\). Then \(\sum_{v\in G'}m(v)\le2t\). For \(t>0\), convexity gives \(2^m-1\le m(2^t-1)/t\). Taking products in (5) over rows, and then averaging over the two independent trial parents \(u,v\in G'\), gives
\[
 K(\rho)\le (1+1/p)^t\left(1+\frac{2(2^t-1)}{|G'|}\right)
 \le 1+7\,2^t/p.                                                         \tag{6}
\]
The last inequality uses \(t/p<1/4\), \(|G'|\ge p/2\) and \(t\le2^t\). For \(t=0\), \(K=1\). This accounts for repeated or distinct choices of linear mark across the bank.

Take \(\rho=\mu\). The left side is one plus the chi-squared divergence of the good generic-parent mixture from \(\mu^{\otimes h}\) and uniform marks. Hence its total variation from that law is at most \(\sqrt{7\,2^t/p}/2\). Replacing \(\mu\) by \(\nu\) costs at most \(h/p\), since the nonzero parts are the same conditionally and their zero probabilities differ by at most \(1/p\). Restoring the discarded parents costs at most \(t/(p-2)\). The true coincident component already agrees with the reference. Multiplying the generic error by \(\beta_p\le\min(1,2p/2^h)\) gives at most \(3\,2^{-(h-t)/2}+6h2^{-h}\). The bound on \(\beta_p\) uses \((1-1/(2p))^h\ge1-h/(2p)\). CRT sums the errors over at most \(L\) prime bases. At each prime power, for a fixed parent lift the determinant of the marked change of variables is a unit in the good cases, including at a coincident field parent by (1). Higher digits of the outputs are therefore uniform given their field pair, independently of the chosen lift. Averaging a common parent lift preserves this property. Unmarked evaluations have the same uniform-lift property from the unit coefficient of \(B\). This proves (3).

## A verified-search bound even at full marking

The exact change of reference improves the second moment. On the support of field squares,
\[
 \frac{\mu(s)^2}{\nu(s)}=\frac{2p-1}{p^2},\qquad
 e_p=\sum_s\frac{\mu(s)^2}{\nu(s)}=1+\frac{p-1}{2p^2}.                  \tag{7}
\]
Thus the normalized tilted law \(\rho_*\) is uniform over all squares including zero; its largest atom is \(2/(p+1)\). Relative to the all-coincident reference \(C_p\), the second moment of the good generic mixture's density is **exactly** \(e_p^h K(\rho_*)\). The corresponding chi-squared divergence is \(O((h+2^t)/p)\) by (6) and \(h/p<1/4\). Mix this good law with \(C_p\) at weights \(\beta_p,1-\beta_p\). Its divergence from \(C_p\) gains the exact factor \(\beta_p^2\).

Let \(M\) be the full product of these local second moments after mixing, using the true laws on the small primes. The relevant product compares the true experiment with bad generic parents resampled uniformly from \(G'\), to the paid proposal. It obeys
\[
 \log M\ll (h+2^t)\sum_{p\mid n,\ p>\max(8,4h)}
        \min\{p/2^{2h},1/p\}
 \ll \frac{h+2^t}{2^h}\min\{\omega(n),L/h\}.                            \tag{8}
\]
Indeed the minimum is at most \(2^{-h}\); after division by \(\log p\) it is \(O(1/(h2^h))\). The latter bound follows on either side of \(2^h\) from monotonicity of \(x/\log x\) and \(1/(x\log x)\) for \(x\ge3\); bounded \(h\) can be absorbed in the constant. Repeated prime powers require no extra likelihood term.

When all marks are individual \(A\) or \(B\), the comparison is with the **actual** experiment, since no generic parent is bad. A verified client finding a factor with probability \(\xi\) on that law succeeds with probability at least \(\xi^2/M\) on the proposal by Cauchy–Schwarz, including its independent private coins. On an arbitrary prescribed transverse list, the discarded probability is at most \(e=\min(1,\sum_{p>\max(8,4h),p\mid n}\beta_p t/(p-2))\). For verified factor search a proper divisor found in the small-prime preprocessing is already a success. On a remaining composite, a uniform-residue gcd ticket gives a proper divisor with probability \(\gg\min(1,\sum_{p\mid n}1/p)\): the any-hit probability is \(1-\prod(1-1/p)\), and the sole full-gcd residue costs \(1/n\), at most half the any-hit probability on a composite. Therefore \(O(t+1)\) independent tickets in a separate half of the runs cover \(e\) up to an absolute factor. The other half yield at least \((\xi-e)_+^2/M\) before the half-branch factor. Together these give \(\gg \xi^2/M\) for every allowed mark list, with the same elementary expected polynomial work.

In particular \(M=O(1)\) on every semiprime, or \(M=O_r(1)\) for at most \(r\) distinct prime bases, even when \(t=h\). This is a verified-search conclusion at the balanced critical count without a size guess, a seed orientation, or a supplied lower bound on \(\xi\). The nearby total-variation guarantee (3) takes a gap in the number of marks. For general moduli (8) prices the full-marking loss as \(\exp(O(\min(\omega(n),L/h)))\). The algorithms output one coefficient measurement per selected row. With the aligned mark \(T=A+B\), the actual value \(S-(1+T)\) vanishes at a coincident prime and generically does not vanish at a noncoincident one, so its gcd can reveal the hidden type.

## Exact conditional mixed rows on a semiprime

For \(n=pq\) squarefree there is also a one-bank verified simulation with success \(\gg\xi\) even at \(t=h\). Its extra ingredient is a sign representative with the right hidden orientation. Give each of the four parent types probability \(1/4\). Both pure types can be simulated exactly: use the coincident reference in the first, and in the second draw \(V,V-1\) units, draw two independent squares of full uniform residues per row and interpolate. In the mixed type label the coincident prime \(p\) and the generic prime \(q\). A uniform unit tag \(g\) of Jacobi sign minus has \((\chi_p(g),\chi_q(g))=(-,+)\) with probability \(1/2\). The following conditional law is exact on that orientation. No test of the hidden orientation is required.

Draw \(V\) uniformly with \(V,V-1\) units. Its component at \(q\) is the actual generic parent; its component at \(p\) is auxiliary. Draw each full \(S\) independently with the coincident law at \(p\) and the generic law at \(q\). To implement this, start with the square of a uniform residue \(z\bmod n\). When \(p\mid z\), retain its field zero with probability \(p/(2p-1)\) and replace it otherwise by an independent nonzero square at \(p\); always keep its component at \(q\). A proper gcd of \(z,n\) provides both primes and lets us apply this operation in the guessed numeric order. If \(z=0\bmod n\), trial-factor \(n\) and perform the prescribed correction on this same proposal. This exceptional branch has probability \(1/n\) per row and costs \(O(\sqrt n\operatorname{poly}(L))\) if needed.

In each marked row draw an independent uniform residue \(z'\) and a fair bit \(j\). Put \(W=(z')^2g^j\). Its component at \(p\) is fully uniform, including zero, and its component at \(q\) has law \(\mu\) independently. At a good dummy site output the posted \(S\) and
\[
 A'=(W-S)/(V^2-V)-(V^2+V),\qquad T=b(S-V^2)+(a-bV)A'.                \tag{9}
\]
At \(q\) this is the actual generic interpolation, whether or not \(a-bV\) vanishes there. At \(p\) the coefficient of the independent uniform \(W\) is a unit if \(a-bV\ne0\), giving the required independent uniform \(T\). Before drawing any rows check all \(\gcd(a_i-b_iV,n)\). If any is proper, the factors are available. Draw the true rows directly in the guessed orientation **retaining the already drawn parent at \(q\)**. If a gcd is \(n\), (1) forces \(b_i\) to be a unit, so this is one specified value \(V=a_i/b_i\pmod n\). Trial-factor on that branch if necessary, preserving the same parent. Its probability is at most \(t/((p-2)(q-2))=O(t/n)\). Both trial fallbacks together cost expected polynomial work. This proves exactness conditional on the guessed type and good tag, including zeros and determinant failures. A client thus receives the true conditional bank on an unrecognized setup of constant probability for each actual type. The numerical values \(S\) and \(T\) are jointly available; an additional aligned independent measurement can instead expose the coincident prime by the gcd described above.

## Finite checks

A preregistered exact calculation over the fields of five and seven elements compared a direct enumeration of all polynomial coefficients with (5)–(7) in 30 configurations. The fixtures include mixed choices of linear marks, removed determinant-zero parents and \(u=-1\). At moduli 9 and 25, 70 parent-and-mark tables gave uniform higher digits on all 663 positive good field fibers. A second preregistered check tests (9) on both ordered orientations modulo 35. All 120 parent-and-mark configurations matched direct coefficient enumeration, including 16 singular generic marks and four globally singular configurations. Both checkers use only Python integers and rational arithmetic. The joint sampling bound comes from the field calculation and CRT; these fixtures verify its formulas on small moduli.

The mixed-parent interpolation and the collision inner product were developed in joint research discussion. This result concerns full hidden values and transverse marks; the earlier seeded-quadric simulation treats a client receiving both coefficients with the parent evaluations omitted. [Verified searches on unlabelled coefficient banks](https://github.com/sashakolpakov/wimmelbilder/blob/e4dee4fff1b9fdd824284c6b5491482fa0fea4c8/research/2026-12-12-101950-898594Z-hourly-f4ff3eb37856/seeded-quadric-simulation-of-one-unlabelled-quadratic-bank.md)
