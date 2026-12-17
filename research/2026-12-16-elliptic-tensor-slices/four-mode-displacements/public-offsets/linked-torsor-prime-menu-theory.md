# Distinct targets in the linked torsor search

On an eligible prime, the frozen \(128\times128\) rectangle has 26,462 distinct signed rational ratios. Replacing its right indices with \(1\) and the first 127 primes above 255 yields 32,768. This gives a 23.83% increase in the ideal active-fiber probability when the indices are invertible on the contracted group and the fixed left point has sufficiently large order. Both menus use 256 point entries and 16,384 abscissa comparisons. Their point-preparation times can differ. [Frozen campaign and clocks](linked-torsor-ten-hour/src/linked-torsor-ten-hour.py) · [Two elliptic points and their charts](linked-torsor-ten-hour/src/torsor-linked-twist.py)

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

The archived paired pilot used the same 28 hard controls and the same actual linked marks for the two index menus, with 458,752 live comparisons apiece. Both gave 0/28. Total CPU was 3.076 seconds for the old menu and 3.209 seconds for the new menu. Thus the measured cost ratio was about 1.043. If a new batch satisfies the unit and order conditions on its eligible fibers, \(32,768/26,462\approx1.2383\) predicts their relative active-hit probability before the small finite-slope correction above. At these measured costs the predicted coverage gain per CPU second is about 19%. A factor-aware count for one seed can distinguish an index-density improvement from a contracted image that is far too large for either menu. The ten-hour search retains its original freeze. [Paired hard-control pilot](matched-section-checkpoint.json)

For a direct obstruction, let \(R_0\) be the part of \(|E(\mathbb F_r)|\) prime to the clock and every written index. It is odd, belongs to the descent kernel's order, and survives contraction. Project onto its primary components. Each signed reduced ratio gives at most one projected target, so the regular active probability is at most \(S\,|E|/[(|E|-10)R_0]\), with \(S=26,462\) or \(32,768\) as appropriate. This bound does not require the left point to have large order. The live worker's per-row fingerprints and cell counts identify the seed and actual work; those counts alone give neither the group order nor the Haar-resampling probability.

The 928-bit control at the committed ten-hour task 0 admits a modulus-only check of the needed order threshold. The additional diagnostic tested \(x(iR)\), \(1\le i<745\), against \(x(745jR)\), \(1\le j\le745\). All chart guards and the product of the 554,280 differences were units. If a local point order \(d\le554,370\) existed, write \(d=745j+i\) with \(0\le i<745\). A zero index gives a point at infinity in one table; two positive indices give the same abscissa. Thus the left order exceeds 554,370 at both primes. The diagnostic took 0.276 CPU seconds and yields no divisor credit. [Modulus-only replay](linked-torsor-prime-menu-public-order.py) · [Order certificate](linked-torsor-prime-menu-public-order.json)

## A curve-independent bound on the cost of the smallest clock

Write the group at the eligible prime as \(C_s\times C_t\), with \(s\mid t\). The Weil pairing on the full rational \(s\)-torsion gives \(s\mid r-1\). A signed cell fixes one value of \([eb]V\) and therefore has at most
\(\gcd(eb,s)\gcd(eb,t)\le eb\gcd(eb,r-1)\) preimages on the entire elliptic curve. The eligible conic denominator is at least \((|E|-10)/2\). Summing over 128 left entries and both signs, then applying Hasse's lower bound, gives
\[
  \Pr(\text{regular active relation})
  \le \min\left(1,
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

At \(B_1=2047\) and 8191 every capped bound was one under both methods. The 28-input calculation requires no point counts. [Modulus-only panel](linked-torsor-prime-menu-hasse-panel-public.json) · [Both-role post-grade](linked-torsor-prime-menu-hasse-panel.json) · [Independent calculation](linked-torsor-prime-menu-hasse-panel.py)
