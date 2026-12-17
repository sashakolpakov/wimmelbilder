# Distinct targets in the linked torsor search

On an eligible prime, the frozen \(128\times128\) rectangle has 26,462 distinct signed rational ratios. Replacing its right indices with \(1\) and the first 127 primes above 255 yields 32,768. This gives a 23.83% increase in the ideal active-fiber probability when the indices are invertible on the contracted group and the fixed left point has sufficiently large order. Both menus use 256 point entries and 16,384 abscissa comparisons. Their point-preparation times can differ. [Frozen campaign and clocks](linked-torsor-ten-hour.py) · [Two elliptic points and their charts](torsor-linked-twist.md)

## Conditional law of the actual conic proposal

Fix a smooth torsor quotient \(E\), a regular left point \(P=(X,Y)\) and the native prime \(r\) where the accepted twist parameter \(\lambda=z/b\) is a square. Write \(\delta:E(\mathbb F_r)\to\mathbb F_r^\times/\mathbb F_r^{\times2}\) for the usual abscissa descent homomorphism, \(H=\ker\delta\) and \(S=P+H\). The starting abscissa is \(X=4b x_0^2\), hence the eligible nonzero abscissas \(z\) belong to precisely this coset.

A uniform finite slope through \((X,w_0)\) meets \(w^2=b(z^2+Az+C)\) in the second conic point. The tangent yields the original point. The vertical line is the unique missing direction and its other point is \((X,-w_0)\). Poles give points at infinity. The routine also excludes \(z=0\) or \(w=0\). For regular \(P\), choose the sign of \(\sqrt\lambda\) fairly for analysis and map the conic point to \(V=(z,\sqrt\lambda\, w)\) on \(E\). Every \(V\) in \(S\setminus E[2]\) has weight one, except that \(P\) and \(-P\) have weight one half each. Indeed the two choices of \(w\) supply two half-weights at either sign of a generic elliptic ordinate, while exactly one choice of \(w\) remains at \(z=X\). The total weight is \(h-t_2-1\), where \(h=|H|\), \(t_2=|S\cap E[2]|\). Infinity is included in \(E[2]\). A nonregular starting point has its own guard.

For independent uniform composite slopes the two CRT coordinates are independent. Conditional on the chosen eligible prime, the Jacobi gate requires the square class at \(r\) and its opposite at the other prime. The two acceptance sets factor. Selecting the first accepted draw, conditional on obtaining one within the attempt cap, preserves that local law. The frozen SHAKE-derived list is deterministic; this probability describes randomized conic resampling or the random-oracle model conditional on the fixed torsor. The left point and curve need no Haar assumption.

Let \(e=2^{16}\operatorname{lcm}(\text{odd integers}\le B_1)\), \(R=[e]P\), \(K=[e]H\), \(k=|H[e]|\), \(G'=\langle R,K\rangle\). Thus \(G'/K\) has order at most two. The original right coset maps \(k\)-to-one onto \(R+K\). For a prospective set \(U\subset R+K\) of contracted right points, subtract the contributions of the deleted two-torsion and the two half-weights from \(k|U|\). In particular, if \(U\) contains both \(\pm R\) and excludes infinity, its exact active probability is
\[
             \frac{k|U|-1}{h-t_2-1}.
\]
Both menus below satisfy these conditions in their stated large-order regime. The opposite-prime unconditional law still matters for the relative rate of direct linked hits, self hits and chart guards. A regular active-side equality forces a proper split when the same cell is regular on the nonsquare side, where invariant and anti-invariant points can share an abscissa only at two-torsion. If that cell fails a chart guard on the opposite side while remaining regular at the active prime, its guard already gives a proper divisor.

## An exact count that includes residual torsion

Write \(d=\operatorname{ord}(R)\). A signed cell \((a,b,\sigma)\) requires \(bV'=\sigma aR\) for the contracted right point \(V'\in R+K\). If two cells share \(V'\), then \(d\) divides \(\sigma a b'-\sigma' a'b\). Thus when \(d>2a_{\max}b_{\max}\), different signed rational ratios give disjoint sets of right points.

For the frozen menu \(a,b\in\{1,3,\ldots,255\}\), direct counting gives \(13,231\) positive reduced ratios. One check is \(\sum_{a,b}\mathbf1_{\gcd(a,b)=1}\) over this same odd square: reduction leaves both entries in the square and every primitive pair appears there. If all indices are units on \(G'\) and \(d>130,050\), each signed reduced ratio contributes one point, giving \(|U|=26,462\).

With residual torsion, a nonprimitive cell can add a genuinely different point. For a primitive signed ratio \(\sigma u/v\) put \(J=\lfloor255/\max(u,v)\rfloor\). Its full contribution, assuming \(d>130,050\), is
\[
 |K[v]|\cdot\#\{T\in K:\ \operatorname{ord}(T)\ {\rm odd},\
       \operatorname{ord}(T)\le J,\ \sigma uR+T\in v(R+K)\}.
\]
Indeed the odd multiples \(g(u,v)\) impose precisely \([g](vV'-\sigma uR)=0\). Each feasible displacement \(T\) has \(|K[v]|\) preimages. This expression can be evaluated from invariant factors and native point coordinates after sealing. For \(K=C_m\times C_n\), the fiber size is \(\gcd(m,v)\gcd(n,v)\).

For the new right menu, the largest prime is 1,087 and every numerator is coprime to every denominator. If \(d>554,370\), all signed cells are disjoint, even for noninvertible denominators. For a right prime \(\ell\), \(\sigma aR\in\ell G'\) iff \(R\in\ell G'\) since \(\gcd(a,\ell)=1\). Every solution belongs to \(R+K\), since \(\ell,\sigma a\) are odd and \(G'/K\) has exponent at most two. The exact count is therefore
\[
 |U|=256\left(1+\sum_{\substack{\ell\ {\rm prime}\\257\le\ell\le1087}}
          |K[\ell]|\mathbf1_{\{R\in\ell G'\}}\right).
\]
The initial 1 in parentheses accounts for denominator 1. A residual \(\ell\)-component can eliminate the column or give \(\ell\) or \(\ell^2\) solutions per signed cell. All 127 primes occur in the two larger frozen clocks, \(B_1=2047,8191\); valuations beyond the clock still matter. All 32,768 targets are attained when the indices are units. Both active self searches miss these large-order targets in that unit regime: their positive finite self equality requires \(\operatorname{ord}(2R)\) or \(\operatorname{ord}(2V')\) to divide a positive integer at most 32,896, whereas \(\operatorname{ord}(V')=d>554,370\). The companion prime may still split on a self check.

## What the benchmark can measure

The archived paired pilot used the same 28 hard controls and the same actual linked marks for the two index menus, with 458,752 live comparisons apiece. Both gave 0/28. Total CPU was 3.076 seconds for the old menu and 3.209 seconds for the new menu. Thus the measured cost ratio was about 1.043. If a new batch satisfies the unit and order conditions on its eligible fibers, \(32,768/26,462\approx1.2383\) predicts their relative active-hit probability before the small finite-slope correction above. At these measured costs the predicted coverage gain per CPU second is about 19%. A factor-aware count for one seed can distinguish an index-density improvement from a contracted image that is far too large for either menu. The ten-hour search retains its original freeze. [Paired hard-control pilot](linked-torsor-prime-menu-pilot.json)

For a direct obstruction, let \(R_0\) be the part of \(|E(\mathbb F_r)|\) prime to the clock and every written index. It is odd, belongs to the descent kernel's order, and survives contraction. Project onto its primary components. Each signed reduced ratio gives at most one projected target, so the regular active probability is at most \(S\,|E|/[(|E|-10)R_0]\), with \(S=26,462\) or \(32,768\) as appropriate. This bound does not require the left point to have large order. The live worker's per-row fingerprints and cell counts identify the seed and actual work; those counts alone give neither the group order nor the Haar-resampling probability.

The 928-bit control at the committed ten-hour task 0 admits a modulus-only check of the needed order threshold. The additional diagnostic tested \(x(iR)\), \(1\le i<745\), against \(x(745jR)\), \(1\le j\le745\). All chart guards and the product of the 554,280 differences were units. If a local point order \(d\le554,370\) existed, write \(d=745j+i\) with \(0\le i<745\). A zero index gives a point at infinity in one table; two positive indices give the same abscissa. Thus the left order exceeds 554,370 at both primes. The diagnostic took 0.276 CPU seconds and yields no divisor credit. [Modulus-only replay](linked-torsor-prime-menu-public-order.py) · [Order certificate](linked-torsor-prime-menu-public-order.json)

## A curve-independent bound on the cost of the smallest clock

Write the group at the eligible prime as \(C_s\times C_t\), with \(s\mid t\). The Weil pairing on the full rational \(s\)-torsion gives \(s\mid r-1\). A signed cell fixes one value of \([eb]V\) and therefore has at most
\(\gcd(eb,s)\gcd(eb,t)\le eb\gcd(eb,r-1)\) preimages on the entire elliptic curve. The eligible conic denominator is at least \((|E|-10)/2\). Summing over 128 left entries and both signs, then applying Hasse's lower bound, gives
\[
  \Pr(\text{regular active relation})
  \le \min\left(1,\
    \frac{512\sum_{b} eb\,\gcd(eb,r-1)}
         {r+1-\lfloor 2\sqrt r\rfloor-10}\right).
\]
The probability is conditional on the accepted role for fresh admissible right slopes. It applies to every fixed smooth curve and regular left point. A setup or chart divisor and either self-comparison can succeed by separate mechanisms.

A public version substitutes \(L=\lfloor\lfloor\sqrt n\rfloor/2\rfloor\) for \(r\) in the denominator under the input promise \(r\ge L\), and uses \(\gcd(eb,r-1)\le eb\). The denominator is nondecreasing. The factor-aware version computes the bound for each prime and takes the **larger** probability, irrespective of which role is active. Independent grading checked the balance condition for all 28 inputs. The table gives the negative base-two logarithm of the capped bound. A zero means the argument gave probability one as its bound.

| \(B_1=255\) bound on 28 controls | Cap below one | Cap below \(2^{-50}\) | Minimum | Median | Maximum |
| --- | ---: | ---: | ---: | ---: | ---: |
| Decimal and balance, frozen menu | 6 | 3 | 0 | 0 | 250.443 |
| Decimal and balance, prime menu | 6 | 3 | 0 | 0 | 245.961 |
| Both native primes after sealing, frozen menu | 28 | 28 | 59.886 | 248.523 | 617.764 |
| Both native primes after sealing, prime menu | 28 | 28 | 55.180 | 246.172 | 616.458 |

At \(B_1=2047\) and 8191 every capped bound was one under both methods. At the accepted prime of the specific first seed, the \(B_1=255\) exponents are 60.924 and 58.572. The 28-input calculation requires no point counts. [Modulus-only panel](linked-torsor-prime-menu-hasse-panel-public.json) · [Both-role post-grade](linked-torsor-prime-menu-hasse-panel.json) · [Independent calculation](linked-torsor-prime-menu-hasse-panel.py)

## Screening before spending more right slopes

Let \(S_0=2|\mathcal A||\mathcal B|\) count signed cells, \(L=\operatorname{lcm}(\mathcal B)\), \(h=|H|\) and \(\Gamma=h/(h-t_2-1)\). A feasible signed cell occupies exactly \(1/|bK|\) of the uniform right coset. The true conic probability of any event is at most \(\Gamma\) times its coset probability. Since \(LK\subset bK\) for every written denominator, the regular linked probability is at most \(\Gamma S_0/|LK|\). An active rate at least \(\eta\) therefore requires \(|LK|\le\Gamma S_0/\eta\). Both \(2LR\) and \(2LV'\) belong to \(LK\). A certified order above that threshold rules out the desired rate on that role before the next slope. A small order on the left alone can occur on a small subgroup of a much larger image. A composite baby-step/giant-step screen can use both signed ordinates at any shared abscissa, then strip a common small annihilator to test whether the two native orders coincide.

There is also a certificate using just \(d=\operatorname{ord}(2R)\). If \(bV'=\pm aR\), both \(2aR\) and \(2bR\) belong to \(bK\), since \(2V'\) and \(2R\) lie in \(K\). Bézout gives \(2\gcd(a,b)R\in bK\). With \(g=\gcd(a,b)\), its order is \(d/\gcd(d,g)\). Consequently a regular linked read has probability at most
\[
       \frac{2\Gamma}{d}\sum_{a,b}\gcd(d,\gcd(a,b)).
\]
The sum is at most 53,048 for the old menu and equals 16,384 for the new one. At matched-hard-0, three independently verified decimal-only products prove \(d>2^{24}\) for the distinct seeds of tasks 0, 28 and 56, one per frozen clock. Since \(h\ge d\) and \(t_2\le4\), the regular probabilities on each of those curves are below .006323817 and .001953126, respectively. A common left point on a separate predeclared increasing clock ladder would allow one order certificate on the largest clock to cover all earlier clocks by divisibility. Each frozen task uses its own left point. [Three modulus-only order certificates](linked-torsor-three-clock-order.json)

The local point count is now available for task 0 after its blind row was committed. PARI completed the 464-bit point count in 486.972 elapsed seconds, within a single-process 600-second limit. The count passed Hasse and annihilated the actual left point in an independent implementation. Removing every prime divisor through 255 or through 1087 left a 460-bit component in both cases. The component bound above gives regular probabilities at most \(2^{-445.294918}\) and \(2^{-444.986552}\), up to the last displayed decimal rounding. This is a post-grade of one seed. [Pinned aggregate point-count grade](linked-torsor-prime-menu-seed0-grade.json)

## A CM test with both abscissa signs

The existing torsor compiler can impose \(A=0\), giving \(E:Y^2=X(X^2+C)\). Write \(B=ab\) in its parameters, so \(X_0=4Bx_0^2\) and \(w_0=Y_0/(2x_0)\) satisfies \(w_0^2=B(X_0^2+C)\). Use the conic \(w^2=B(z^2+C)\) and \(\lambda=z/B\) for the linked mark. At a good prime \(r\equiv3\bmod4\), the curve and all its quadratic twists have order \(r+1\). The cancellation of \(\chi(x^3+Cx)\) at opposite abscissas proves the claim for every unit \(C\). [Prior two-input CM tests](torsor-three-slot-hard.md)

Testing both \(x([a]R)=x([b]V')\) and \(x([a]R)=-x([b]V')\) lets the inert prime participate at either surviving twist orientation. When \(\lambda\) is nonsquare, Frobenius negates both the twist point and \(i=\sqrt{-1}\). Applying the elliptic automorphism \((x,y)\mapsto(-x,iy)\) gives an actual rational point at abscissa \(-z\). The conic is invariant under \(z\mapsto-z\). Since \(\chi(-z/B)=+1\), the mapped point belongs to the original left coset. Every regular signed point in that coset occurs with equal weight on this stratum. In particular \(z=X_0\), the location of the single missing vertical conic direction, has the wrong square class before the mapping. The original plus branch retains the two half-weights already described. For an inert role only one abscissa sign can yield a regular hit in each orientation. The other native prime may also participate in a crossed comparison, so the inert-side hit rate is an upper bound on divisors supplied by that role. A sorted square-abscissa comparison implements both signs; its small product factors must be distinguished if the aggregate gcd is the whole modulus.

Let \(o\) be the largest odd divisor of \(r+1\). The first invariant of \(E(\mathbb F_r)\) divides both \(r-1\) and \(r+1\), hence the odd component is cyclic of order \(o\) and belongs to \(H\). The \(b[e]H\) image has at least \(o/\gcd(o,eb)\) elements. Summing the 256 signs and left coefficients per right denominator gives the conditional bound
\[
   \Pr(\text{regular hit on this inert role})
      \le \frac{r+1}{r-9}\frac{256}{o}\sum_{b\in\mathcal B}\gcd(o,eb).
\]
It applies on each orientation even with the left point fixed. The 28 matched controls have 25 such primes on 20 inputs, five of which have two. For either menu the largest bound on those 25 roles is \(2^{-481.4493}\) at \(B_1=255\) and \(2^{-465.2605}\) at \(B_1=2047,8191\), rounded in the exponent. Even substituting \(r+1\) as a hypothetical order at either of the 56 native primes gives a maximum below \(2^{-431.77}\) across these clocks and menus. The additional abscissa sign recovers the other twist orientation at the inert role, while the surviving odd part of \(r+1\) makes that improvement too small to support regular-hit searches on this panel. The ordinary CM role, chart factors, and scalar comparators require separate bounds. [Aggregate matched-control post-grade](linked-torsor-cm-inert-menu-grade.json) · [Grader](linked-torsor-cm-inert-menu-grade.py)

## A genuine change of clock on one fixed hard control

On the larger prime of the predeclared first control, matched-hard-0, moving from \(B_1=255\) to \(2047\) shrank the image on the *same* curve by exactly **821**. The curve was \(E:y^2=x^3-531670544130^2x\) throughout. The specified mark can be its first archived rational generator \(P=(X_0,Y_0)\); choose \(B=X_0,w_0=Y_0\) in the conic. The new image size had base-two logarithm 452.2124, down from 461.8936. There was no further contraction at 8191 on that side, and the smaller prime's image was unchanged across all three clocks. The input, curve and points had already been fixed in a modulus-only search. [Fixed-curve benchmark](five-point-fixed-rank-results.md) · [Aggregate cross-clock grade](linked-torsor-fixed-cm-cross-clock-grade.json)

This changes a genuine regular incidence on a fresh conic slope. On the eligible native prime let \(h=|H|\), \(t_2=|(P+H)\cap E[2]|\), and \(k_e=|H[e]|\). The signless \(a=b=1\) cell has exact conditional probability \((2k_e-1)/(h-t_2-1)\) whenever \([e]P\) has order above two. The earlier point grades certify a prime divisor above \(2^{20}\) in each actual generator's order, so all three tested clocks satisfy this condition. The image ratios of the full group and \(H\) agree because the clock's two-part is fixed and the index-two subgroup contains the entire odd subgroup. The ratio of the two cell probabilities at the larger prime is therefore \((2\cdot821k_e-1)/(2k_e-1)\ge821\). Its probability after the increase is still at most \(4|E|/((|E|-10)|[e_{2047}]E|)<2^{-450.21}\).

On this fixed curve the complete \(255\) to \(8191\) increase gave more than a factor of 100 on 22 of 56 native roles, on 19 of 28 controls. The median contraction was one. The largest, identified retrospectively on the smaller prime of matched-hard-22, was exactly \(2{,}039{,}054{,}230{,}049\), leaving an image with base-two logarithm 735.6763. The final 56 image logarithms had minimum 452.2124 and median 643.5219. Changing the address on the same coset preserves its image size, whereas changing the clock can genuinely change the hit probability. No new division was credited. [Grader](linked-torsor-fixed-cm-cross-clock-grade.py)

A future modulus-only selection can certify substantial contraction on the actual point by comparing the orders of \(2[e_{\rm lo}]P\) and \(2[e_{\rm hi}]P\), with signed coordinate checks on any shared abscissa. For example a low-stage order exceeding \(100B_0\) and a high-stage order at most \(B_0\) force an image contraction greater than 100: both points belong to the respective images of \(H\), and the kernel of the intervening multiplication contains the lost part of the cyclic subgroup generated by the first point. For allocation of many new slopes the stronger requirement is a *small high-stage image*. A large post-clock order can rule this out; a small order of one point can coexist with other large components. This group-theoretic change and any wall-time speedup of the clock implementation measure different effects.

## Mounting a prescribed-torsion curve on the linked section

Any public curve \(E:Y^2=X(X^2+AX+C)\) with regular mark \(P=(X_0,Y_0)\) supplies the authentic linked conic using \(B=X_0,w_0=Y_0\). This includes Suyama's Montgomery family \(b_M y^2=x^3+a_Mx^2+x\) after the change \(X=b_Mx,\ Y=b_M^2y\). A typical member has rational torsion of order six; its good finite-field group orders are divisible by twelve. Parametrized curves with rational torsion \(\mathbb Z/12\) and \(\mathbb Z/2\times\mathbb Z/8\) and explicit non-torsion points are also available. The scalar comparator can use the same curve, public mark and clock. [Bernstein, Birkner, Lange and Peters, §7](https://eecm.cr.yp.to/eecm-20111008.pdf#page=26)

The original named-axis torsor imposes another constraint. Its coordinates give \(C=16abd,\ X_0=4abx_0^2\), so \(d=Cx_0^2/(4X_0)\). In Suyama's formula \(\alpha=\sigma^2-5,\ \beta=4\sigma,\ b_M=\alpha/\beta^3,\ x(P)=\alpha^3/\beta^3\). Thus \(X_0=(\alpha^2/\beta^3)^2\) and \(C=b_M^2\) are both squares, preventing the original requirement \(\operatorname{Jac}_n(d)=-1\) at this mark. The independent twist gate for the linked conic simply tests \(\operatorname{Jac}_n(z/B)=-1\) and remains available. [Suyama parametrization, Theorem 7.5](https://eecm.cr.yp.to/eecm-20111008.pdf#page=27)

One degree-\(d\) rational isogeny changes the size of the post-clock group by a factor between \(1/d\) and \(d\). Indeed the two native groups \(G,G'\) have equal cardinality. The kernel of \(\phi:[e]G\to[e]G'\) has size at most \(d\). Its cokernel is a quotient of \(G'/\phi G\), also of size at most \(d\). The change is exactly one whenever \(e\) kills all primary components supported on primes dividing \(d\) on both curves. On the fixed rank-five curve the maximum \(2\)-adic valuation of the 56 group orders is eight; for their group exponents it is seven. Thus \(2^{16}\) kills the full \(2\)-primary group on every member of an arbitrary chain of rational \(2\)-isogenies starting there, because the order remains fixed. All those curves have the same odd post-clock group, and every nonempty coset cut out by simultaneous \(2\)-primary descents still projects onto it. A tensor-specific gain on this matched panel must come from a different joint relation or sampling law if the curves stay in that isogeny class. [Source group grade](five-point-fixed-rank-results.md)
