# Positive affine relations with prescribed divisors and protected square roots

A public conic sampler can be combined with a two-dimensional lattice sampler to produce positive integers \(a+c=b\), prescribed divisors of all three integers, and protected square roots of \(a/b\) and \(c/b\) modulo an unfactored odd integer \(N\). The new factorizations required by the construction concern fixed-power smaller integers. The prescribed factors themselves can be much larger than the short sampling scale used in an unplanted construction.

The affine identity does not by itself close a multiplicative relation. On balanced semiprimes, the distribution proved here normally introduces three new odd prime valuations in each row, even when later rows deliberately reuse earlier primes as prescribed factors. We prove this statement for adaptive banks of quarter-exponential size. It concerns this sampling distribution and literal square products of its integer sites. It does not exclude a different correlated sampler, relations in ideal classes, or another factor readout.

The construction uses the Adleman–Estes–McCurley unit-conic algorithm and extends the fixed-ticket lattice method in [*Protected imaginary ideal classes from shrinking rational parents*](https://github.com/sashakolpakov/wimmelbilder/blob/971870dfe34f40e6d445f3ab0ccdf883d6dc9c97/research/2026-12-11-223921-391897Z-hourly-226b9a02b5b2/protected-imaginary-ideal-classes-from-shrinking-rational-parents.md). The public Haar uniformization, independent masking construction, prescribed-divisor refinement, and adaptive prime-support argument arose in the accompanying parallel research discussion. Earlier root-preserving class arithmetic is recorded in [*Two collisions in the odd part of a quadratic class group*](https://github.com/sashakolpakov/wimmelbilder/blob/971870dfe34f40e6d445f3ab0ccdf883d6dc9c97/research/2026-12-11-223921-391897Z-hourly-226b9a02b5b2/two-odd-image-collisions-in-orders-of-discriminant-minus-four-u-n.md). No class-group collision is supplied by the affine construction below.

## 1. Parameters and the supplied factors

Fix \(0<\delta\le1/2\), put \(\epsilon=\delta/4\), and write
\[
 L=\lceil\log_2(2N)\rceil,\qquad
 Q(L)=L^{1/4}\bigl(\log(2+L)\bigr)^{3/4}.
 \tag{1}
\]
Remove the prime factors of \(N\) at most \(L^3\) by trial division. The results below apply to the remaining odd integer, with \(L\) recomputed. All positive-law and acceptance statements are for sufficiently large \(N\), with a fixed threshold depending on the fixed rational \(\delta\). For a total factoring interface, handle integers below this threshold by trial division. We do not assert that every smaller input has an eligible box. No factorization of the remaining \(N\) is assumed.

Let \(A,B,C\) be positive pairwise coprime integers, with \((ABC,N)=1\). Set
\[
 P=ABC,\qquad D=\sqrt{NP},\qquad
 H_A=D/A,\quad H_B=D/B,\quad H_C=D/C.
\]
Assume
\[
             \max(H_A,H_B,H_C)\le N^{1-\delta}.
 \tag{2}
\]
Since \(H_AH_B=NC\), and similarly for the other pairs, (2) implies
\[
 N^\delta\le H_i\le N^{1-\delta},\qquad
 A,B,C\le N^{1-2\delta},\qquad D\le N^{2-3\delta}.
 \tag{3}
\]
Thus all supplied integers have \(O_\delta(L)\) bits. Choose integer thresholds
\[
 T=\lceil D N^\epsilon\rceil,\qquad
 S=\lfloor D N^{-\epsilon/2}\rfloor.
 \tag{4}
\]
One may fix rational \(\delta\), so comparisons and rounding in (4) use integer roots and powers. Fixed changes in these thresholds do not affect any estimate.

The sampler returns
\[
 T\le a\le5T/4,\qquad 2T\le b\le9T/4,\qquad c=b-a,
 \qquad A\mid a,\quad B\mid b,\quad C\mid c.
 \tag{5}
\]
In particular \(3T/4\le c\le5T/4\). Only their cofactors need new factorizations:
\[
 x=a/A,\qquad y=b/B,\qquad z=c/C.
\]
Writing \(X_A=T/A\), and similarly for \(B,C\), their scales satisfy
\[
 X_i\asymp H_iN^\epsilon,\qquad
 N^{\delta+\epsilon}\ll X_i\ll N^{1-\delta+\epsilon}.
 \tag{6}
\]
Consequently \(x,y,z\le N^{1-\delta/2}\) for all sufficiently large \(N\). If the factorizations of \(A,B,C\) are supplied, three full factorizations at this smaller scale factor all of \(a,b,c\). If they are not supplied, at most three additional smaller-input calls suffice by (3). These calls are explicitly conditional inputs to any recursive factoring application. The sampler itself does not require them.

For example, three supplied pairwise coprime factors \(A,B,C\asymp N^{1/2}\) have \(H_i\asymp N^{3/4}\). Any fixed \(\delta<1/4\) is admissible eventually. The raw integers in (5) have scale \(N^{5/4+\epsilon}\), while their newly factored cofactors have scale \(N^{3/4+\epsilon}\). A restriction \(P<N\) is unnecessary.

## 2. An unconditional public Haar conic

Let \(C_0,D_0\) be public units modulo \(N\), promised to be squares at every prime-power factor. The algorithm does not receive their square roots. It samples uniformly from
\[
 \mathcal C=\{(s,t)\bmod N:C_0s^2+D_0t^2=1,\quad s,t\text{ units}\}.
 \tag{7}
\]
This is a public operation. It need not inspect any protected root used elsewhere.

First put \(d=-D_0/C_0\) and \(m=1/C_0\). The unit case of the Adleman–Estes–McCurley algorithm produces a solution of \(s^2-dt^2=m\) in expected polynomial bit work, without factoring \(N\). Verify its congruence and repeat on failure. The nonsingular-conic formulation gives a polynomial bound for success probability \(1-\eta\), so a fixed success probability and independent restarts suffice. [Adleman, Estes and McCurley, *Solving bivariate quadratic congruences in random polynomial time*](https://doi.org/10.1090/S0025-5718-1987-0866095-8); [Yasuda and Sakurai, Proposition 3.1](https://link.springer.com/article/10.1186/s40736-014-0001-1). The workspace source *Starting orthogonal frames from bivariate norm congruences* gives the same unit invocation.

Uniformize the obtained point in the étale quadratic algebra
\[
 R=(\mathbb Z/N)[\theta]/(\theta^2-d).
\]
For a uniform pair of coefficients, reject unless \(v\in R^\times\), testing the gcd of its norm with \(N\). Replace the initial point \(\alpha_0=s_0+t_0\theta\) by
\[
                         \alpha_0\,v/\bar v.
 \tag{8}
\]
The image of \(v\mapsto v/\bar v\) is the full norm-one group. For a split local algebra this follows by taking the quotient of its two coordinates. For an unramified quadratic local algebra, the norm is onto on the residue field and then on principal units, since the trace is onto at each lift. The kernel of \(v\mapsto v/\bar v\) is exactly the base-ring unit group. Counting gives surjectivity and equal fibers at every prime power, hence over \(N\). Formula (8) is therefore uniform on the full norm-\(m\) conic, regardless of the initial verified point.

The probability of drawing a unit in the algebra is at least \((\phi(N)/N)^2\). Its reciprocal is polynomial in \(L\), and after the stated preprocessing it is \(1+o(1)\). Finally reject unless both coordinates are units. At an odd prime \(p\), the full conic has \(p-\chi_p(-1)\) points, and at most four have a zero coordinate. Each point lifts to \(p^{e-1}\) points modulo \(p^e\). Thus the final unit-coordinate acceptance is \(1-o(1)\) after preprocessing. This proves exact Haar sampling in (7), with expected polynomial bit work.

For probability statements we use rejection, rather than terminating on a gcd found during a rejected trial. An implementation may instead return such a proper factor as an earlier success. The asserted sampling law refers to the reference rejection algorithm.

Set
\[
              U=C_0s^2,\qquad 1-U=D_0t^2.
\]
The output \(U\) is uniform on
\[
 \mathcal U_N=\{U\bmod N:U,\ 1-U\text{ are unit squares}\}.
 \tag{9}
\]
Indeed, for each allowed \(U\), both square-root equations have exactly \(2^{\omega(N)}\) solutions. The resulting \(4^{\omega(N)}\) fibers are equal. In particular the distribution of \(U\) is independent of the two public square coefficients. Its size is
\[
 |\mathcal U_N|
 =\frac{N}{4^{\omega(N)}}
     \prod_{p\mid N}\left(1-\frac{4+\chi_p(-1)}p\right)
 \asymp \frac{N}{4^{\omega(N)}}.
 \tag{10}
\]
The final comparison is uniform after preprocessing.

There is also a useful private masking implementation when independent protected roots \(r^2=C_0\), \(w^2=D_0\) are already present. Sample the unit circle \(X^2+Y^2=1\) uniformly using
\[
 X=(1-v^2)/(1+v^2),\qquad Y=2v/(1+v^2),
\]
with uniform \(v\bmod N\), rejecting unless \(v,1-v^2,1+v^2\) are units. This parametrizes exactly the unit-coordinate circle. Publish \(s=X/r,\ t=Y/w\). Conditional on the published coefficients and \(s,t\), every pair of roots \(r,w\) is still equally likely: its corresponding \(X,Y\) is a unit-circle point of the same sampling weight. This variant preserves independent hidden sheets. The public construction (7) avoids using the roots altogether.

## 3. Exact positive lattice sampling

For a sampled \(U\), form
\[
 \Lambda_U=\{(a,b)\in\mathbb Z^2:
 a=Ub\bmod N,\ A\mid a,\ B\mid b,\ C\mid(b-a)\}.
 \tag{11}
\]
Its determinant is \(NP=D^2\). Explicitly choose \(r\bmod CN\) by
\[
 Ar=B\bmod C,\qquad Ar=UB\bmod N.
\]
Then \((ACN,0),(Ar,B)\) is a basis. Only ordinary CRT with known coprime moduli is used.

Compute a Gauss-reduced basis and reject \(U\) if the shortest nonzero length is less than \(S\). Almost every \(U\in\mathcal U_N\) survives, uniformly for (2). To prove this, a short vector with \(b=0\) would have \(ACN\mid a\), whereas
\[
 ACN=D H_B>S.
\]
Thus write \(b=Bgy\), with \(g=(b,N)\), \(y\ne0\), and then \(a=Agx\). Since \(g\) is a unit modulo \(C\),
\[
                       Ax=By\bmod C.
\]
For each \(g\mid N\) there are \(O(S/(Bg))\) possible nonzero \(y\), and \(O(1+S/(ACg))\) possible \(x\) per \(y\). A pair admits at most \(g\) residues \(U\bmod N\). Hence the number of bad addresses is at most
\[
 O\left(\frac{S^2}{P}\sum_{g\mid N}\frac1g+
                         \frac{S}{B}\tau(N)\right).
 \tag{12}
\]
This bound counts all residues and therefore also bounds the subset in (9). Now \(S^2/P\asymp N^{1-\epsilon}\) and \(S/B\ll N^{1-\delta-\epsilon/2}\). Using (10), \(4^{\omega(N)}=N^{o(1)}\), and \(\tau(N)=N^{o(1)}\), the rejected fraction is \(N^{-\epsilon+o(1)}\). No factorization is required to execute the test.

For a retained lattice let \(\lambda_1\) be its shortest length and \(h=D^2/\lambda_1\) the perpendicular height of a reduced basis. Both basis lengths are \(O(D^2/S)\), which is \(O(TN^{-\epsilon/2})\). The inverse image of the rectangle in (5) under this basis lies in an integer coordinate box containing at most
\[
                       K=\left\lceil100\,T^2/D^2\right\rceil
 \tag{13}
\]
integer positions, for all sufficiently large \(N\). For completeness, the dual basis lengths are at most \(2/\lambda_1\) and \(1/h\), while the physical rectangle has diameter less than \(T\). Its coordinate widths are at most \(2T/\lambda_1\) and \(T/h\). Both ratios grow at least as a fixed positive power of \(N\), so rounding contributes only a fixed factor and their product is \(O(T^2/D^2)\). The constant in (13) may be enlarged once to cover a finite initial range.

Map the actual coordinate box injectively into the first positions of \(\{0,\ldots,K-1\}\), padding the rest by dummy tickets. Draw one uniform ticket. Reject a dummy, a point outside (5), or a point with \(b\) nonunit modulo \(N\). On every rejection restart the entire trial, including the conic draw. A named lattice point is selected with probability exactly \(1/K\) in its trial. The numerical size of \(K\) is not a loop count: one ticket and its two coordinates use only \(O_\delta(L)\) bits.

The acceptance probability is bounded below by a positive constant. A rectangle of side lengths \(T/4\) contains
\[
 \frac{T^2}{16D^2}+O(T/\lambda_1+1)
       =\left(\frac1{16}+o(1)\right)\frac{T^2}{D^2}
 \tag{14}
\]
lattice points. The elementary lattice estimate follows by summing row lengths in reduced coordinates; the rounding and variation errors are \(O(T/\lambda_1+1)\). For every prime \(p\mid N\), the condition \(p\mid b\) defines an index-\(p\) sublattice. Its shortest length is at least \(S\), so its contribution is
\[
 O\left(\frac{T^2}{D^2p}+\frac TS+1\right).
\]
Summing over \(p\mid N\) removes \(o(T^2/D^2)\) points, because \(\sum_{p\mid N}1/p=o(1)\) and
\[
 \omega(N)(T/S+1)/(T^2/D^2)=N^{-\epsilon/2+o(1)}.
\]
Since \(U,1-U\) are units, retaining a unit \(b\) makes \(a\) and \(c\) units too.

Every eligible pair has one address \(U=a/b\bmod N\). Its unnormalized trial probability is exactly \(1/(|\mathcal U_N|K)\). Therefore the output is exactly uniform on the pairs satisfying (5), (11), the shortest-vector test, and the unit test. The work is expected polynomial in \(L\), without the smaller-input factorizations. On a balanced semiprime \(N=pq\), this gives the useful bound
\[
                    \Pr[(a,b)=(a_0,b_0)]\ll P/T^2.
 \tag{15}
\]
For general \(N\), the immediate bound has the additional factor \(4^{\omega(N)}\); we do not use (15) there.

## 4. The protected root interface and its cost

Suppose \(r^2=C_0,\ w^2=D_0\bmod N\) are protected roots whose joint law, conditional on the public record, has been retained. The public construction never accesses them. Since \(a/b=U\) and \(c/b=1-U\), the new ratio roots and product roots are
\[
 \sqrt{a/b}=rs,\quad \sqrt{c/b}=wt,\qquad
 \sqrt{ab}=rsb,\quad \sqrt{bc}=wtb\pmod N.
 \tag{16}
\]
All multipliers are public units. Independent original root fibers remain independent. More general previously established tag relations are transported unchanged; this step does not manufacture new independent sheets from repeated use of one root.

As a finite arithmetic illustration, \(N=1022117\), \((A,B,C)=(2,3,5)\), and \((a,b,c)=(69702,133077,63375)\) satisfy \(a+c=b\) and the three prescribed divisibilities. The residues \(142755\) and \(600676\) square to \(ab\) and \(bc\) modulo \(N\), respectively. These are directly checked identities, not an estimate of an asymptotic sampling rate.

Factoring \(x,y,z\) and, if needed, \(A,B,C\), fully factors the raw sites and their products. By (3) and (6), these are at most six full factorizations of integers below \(N^{1-\delta/2}\), for sufficiently large \(N\). All other work is expected polynomial in \(L\). Thus the construction is compatible with a shrinking-input reduction at the quarter scale. It is not itself a complete factoring reduction, because a successful terminal comparison or relation is still needed.

The statement also does not assert that every returned integer is the norm of an invertible ideal in a particular imaginary order. Additional local split-prime or norm restrictions require their own acquisition and probability analysis. An additive integer identity and native congruence square roots are the output proved here.

## 5. New odd primes in an adaptive balanced bank

Now assume \(N=pq\), with distinct primes \(p,q\asymp\sqrt N\). Consider fresh executions of the exact sampler. Before each row the public coefficients and prescribed factors may depend arbitrarily on all earlier public outputs, subject to (2) and the stated coprimalities. All probability bounds below are conditional on that history.

The three cofactor marginals satisfy
\[
 \sup_n\Pr[x=n]\ll X_A^{-1},\qquad
 \sup_n\Pr[y=n]\ll X_B^{-1},\qquad
 \sup_n\Pr[z=n]\ll X_C^{-1}.
 \tag{17}
\]
For example, fixing \(a=An\), the remaining \(b\)'s lie in one progression modulo \(BC\). There are \(O(1+T/(BC))\) of them. Apply (15) and note
\[
 \frac{BC}{T}\le\frac{H_A}{N^{1+\epsilon}}
       \ll N^{-\delta-\epsilon}.
 \tag{18}
\]
This proves the first bound. The other two follow in the same way.

Let \(Y\ge e^3\). The probability that a cofactor has no odd-valuation prime above \(Y\) is very small. Such an integer has \(Y\)-smooth squarefree kernel. For \(\sigma=1-1/\log Y\ge2/3\), its Dirichlet-series majorant is
\[
 \sum_{\substack{n\ge1\\\operatorname{sqf}(n)\text{ is }Y\text{-smooth}}}
 n^{-\sigma}
       =\zeta(2\sigma)\prod_{\ell\le Y}(1+\ell^{-\sigma}).
 \tag{19}
\]
The right side is \(\exp(O(\log Y))\), for \(Y\) sufficiently large. Rankin's bound and (17), using each cofactor's own scale \(X_i\), give
\[
 \Pr[\operatorname{sqf}(x)\text{ is }Y\text{-smooth}]
 \ll \exp\left(-\frac{c_\delta\log N}{\log Y}
                                      +O(\log Y)\right),
 \tag{20}
\]
and likewise for \(y,z\). The constants are uniform over all permitted histories.

Next, let \(\mathcal F\) be a known list of at most \(F\) forbidden primes above \(Y\). For a fixed such prime \(\ell\), (17) gives
\[
 \Pr[\ell\mid x]\ll1/\ell+1/X_A.
 \]
Consequently the probability that any cofactor contains a forbidden prime is
\[
                    O(F/Y+F N^{-\delta-\epsilon}).
 \tag{21}
\]
Include in \(\mathcal F\) all primes above \(Y\) occurring in earlier integer sites and in the current \(ABC\). Their full factorizations are already supplied or explicitly charged in Section 4.

It remains to separate the three new pivots within a row. For \(\ell\nmid P\), if \(\ell\mid x,y\), count \(a\) in a progression modulo \(A\ell\), and then \(b\) in one progression modulo \(BC\ell\). By (15),
\[
 \Pr[\ell\mid x,y]\ll
 \frac1{\ell^2}
 +\frac{A+BC}{T\ell}+\frac P{T^2}.
 \tag{22}
\]
The same estimate, with permuted factors, handles the other pairs. Only primes at most \(O(\min(X_i,X_j))\) can occur. Equations (6) and (18) imply
\[
 A/T,\ BC/T\ll N^{-\delta-\epsilon},\qquad
 (P/T^2)\min(X_i,X_j)\ll N^{-\delta-\epsilon}.
 \]
Summing (22) over \(\ell>Y\) bounds all within-row coincidences outside \(P\) by
\[
                       O(Y^{-1}+N^{-\delta-\epsilon}\log N).
 \tag{23}
\]
Primes in \(P\) have already been included in (21). This error estimate remains small when \(P>N\); replacing it by \(P/T\) would not suffice in that range.

Combining (20), (21), and (23), with high probability the row has three distinct primes \(\ell_a,\ell_b,\ell_c>Y\). Each occurs to odd valuation in its designated cofactor, does not divide either other cofactor, does not divide \(ABC\), and has never appeared in an earlier site. The same statements therefore hold for the three original sites \(a,b,c\).

More explicitly, let there be at most \(M\) rows, and at most \(F\) forbidden primes at each stage. The total failure probability is at most
\[
 O\left(
 \frac{M(F+1)}Y+
 M(F+\log N)N^{-\delta-\epsilon}
 +M\exp\left[-\frac{c_\delta\log N}{\log Y}
                                      +O(\log Y)\right]\right).
 \tag{24}
\]
If \(M,F\le\exp(C_1Q(L))\), choose \(Y=\exp(B_1Q(L))\) with any sufficiently large fixed \(B_1>2C_1\). Then (24) tends to zero. The relevant support lists have this length: a row has \(O(L)\) distinct prime factors, and all factored integers have \(O_\delta(L)\) bits.

On this event, no nonempty subset of the \(3M\) sites has a square product. To see this, take the latest row represented in the subset. Every selected site in that row has its own odd pivot, absent from the other two sites and from every earlier row. Its valuation in the selected product is odd. More generally, no product with at least one odd site exponent is a rational square. Later rows may use earlier pivots as prescribed factors, but they cannot defeat the latest-selected-row argument.

## 6. The remaining factoring operation

This gives an unconditional public source of short-cofactor positive affine relations, with exact probability accounting and preserved private square roots. It also prices arbitrary reuse of known factors that satisfies (2). Those are constructive inputs available before a multiplicative relation has been found.

For the balanced distribution proved here, collecting a quarter-sized bank and testing all parity combinations does not normally supply that relation. Conditioning after seeing a rare successful bank is a different operation and must be charged. To continue toward an all-input \(L_N[1/4,O(1)]\) algorithm, one needs an acquired correlated address source, a different relation or class operation, or another verified terminal readout. The present theorem neither supplies that remaining operation nor imposes a lower bound on it.
