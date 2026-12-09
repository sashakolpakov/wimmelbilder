# Measurements at odd multiples of the same seed

Keep the Blum input, the unit \(u\), \(y=2+u^2\bmod N\), \(D(y)=V_N(y)-1\), and the balanced dyad \([Y,\sqrt2Y]\) of the [independent-reading calculation](independent-linear-folded-measurements.md). Here both filters use one seed. Put \(y'=y^3-3y\). The equality \(y'-2=(y-2)(y+1)^2\) certifies the new endpoint's square class. Test \(\gcd(y+1,N)\) and \(\gcd(D(y),N)\); return a proper divisor or discard an unusable denominator. Otherwise read
\[
                         x=D(y')/D(y)\pmod N .
\]
This costs polynomial work in \(\log N\). Below, probabilities of a slope match are joint with all required unit tests. We never assume independence of the two readings.

At \(p\) use \(n=p-1\) or \(p+1\), \(z+z^{-1}=y\), \(m=(q-1)/2\), \(U=z^m,\ v=zU\). The map \(z\mapsto z^3\) produces \(y'\). The discarded \(y=-1\) corresponds to \(z^2+z+1=0\). The denominator test removes the zeros of \(V_q(y)-1\). Using the earlier factorization first with \(z\) and then with \(z^3\) gives
\[
 x=\frac{(U+1+U^{-1})(v-1+v^{-1})}{z+1+z^{-1}}\pmod p .
\]
For \(x=0\) we must have \(U^3=1\) or \(v^6=1\). For \(x=1\), subtract the denominator from the numerator and multiply by \(Uv\); the result is \((U+1)(v-1)(Uv-1)\). Thus these two exceptional values require that the order of \(z\) divide one of \(3(q-1),3(q+1),q\). The possibility \(Uv=z^q=1\) is absent on the chosen dyad. In each torus the remaining counts are at most three times the corresponding gcds with \(q\pm1\). The exceptional mass at \(p\) is consequently \(O(e_p)\) using (2) of the independent-reading calculation. The direct gcd at \(y=-1\) contributes \(O(1/p+1/q)\) and the direct gcd at \(D(y)=0\) is already covered by the earlier calculation.

For each \(k\in\mathbb F_p\setminus\{0,1\}\) the raw probability that \(x=k\bmod p\) with the unit gates passed is \(O(1/\sqrt p)\). Here is a count that takes the dependence on \(z\) into account. Set \(L=\lceil\sqrt n\rceil\). Among \((L+1)^2\) pairs in \([0,L]^2\) two have the same value of \(im-a\bmod n\). On subtracting and orienting the difference we get \(1\le i\le L,\ |a|\le L,\ im=a\bmod n\), since \(L<n\). Write \(g=\gcd(i,n)\). Parametrize the torus by its \(g\) cosets \(z=z_0w^i\), where \(w\) ranges over the torus. Each point has exactly \(g\) preimages in its coset. On a coset \(U=cw^a\) and \(v=z_0c w^{i+a}\) with \(c=z_0^m\).

The numerator minus \(k\) times the denominator is a Laurent polynomial in \(w\) of width at most \(2(|a|+|i+a|)\le6L\). If \(a>0\) or \(a<-i\), its numerator has strictly larger highest exponent than the denominator with nonzero leading coefficient. If \(-i<a<0\), the numerator's highest power is \(w^i\), contributed uniquely by \(U^{-1}v=z\); cancellation requires \(k=1\). For \(a=0\), write the numerator as \(C(v-1+v^{-1})\) with \(C=c+1+c^{-1}\). An identity for nonzero \(k\) requires \(C\ne0\) and \(Cc=C/c=-C=k\), so \(c=-1\) and \(k=1\). For \(a=-i\), write \(v=h\) constant and \(U=h/z\). The coefficients of \(z,1,z^{-1}\) in the numerator are \(C/h,C,Ch\) for \(C=h-1+h^{-1}\). An identity for nonzero \(k\) requires \(h=1\) and \(k=1\). Thus for generic \(k\) each coset gives at most \(6L\) choices of \(w\). Dividing by the preimage multiplicity and summing all cosets leaves at most \(6L\) choices of \(z\) per torus. Passing from \(z\) to the original unit-draw law gives the stated atom bound.

For any fixed \(0<\alpha<1/8\), the dyad-averaged probability that \(x\) has a rational representative of height at most \(N^\alpha\) at either prime, together with the alternative of the listed proper gcd exits, is
\[
                         O_\alpha(Y^{4\alpha-1/2}+\log^3 Y/Y).
\]
Count the generic values using at most \((2\lfloor N^\alpha\rfloor+1)\lfloor N^\alpha\rfloor\) fractions per prime and charge \(0,1\) once; apply the earlier elementary sum of the gcds in \(e_p,e_q\). An optional numerator gcd is covered by the zero level. The same estimate times the number of trials applies to fresh repetitions. The rational-root decoder is guaranteed on the separating short-ratio event. It could find additional factors outside that event.

## A stronger average bound for all pairs of odd dilations

The preceding proof gave a pointwise generic-atom bound even at fixed \(p,q\). Averaging the exponent across the unknown second prime yields a stronger estimate. For odd \(1\le j\le R\), put \(y_j=z^j+z^{-j}\), computable modulo \(N\) from \(y\) by the recurrence for \(z^j+z^{-j}\). Define \(D_j=V_N(y_j)-1\). Write \(h=(j-1)/2\) and set
\[
 A_j(t)=\sum_{s=-h}^h t^s,\qquad
 B_j(t)=\sum_{s=-h}^h(-1)^{h-s}t^s .
\]
One has \(A_j(z)=V_j(y)\) and \(y_j-2=(y-2)A_j(z)^2\). Test the gcd of \(V_j(y)\) with \(N\), retaining a proper divisor and rejecting unusable endpoints. On legal records \(V_N(y_j)=V_q(y_j)\bmod p\). For distinct odd \(r,s\le R\), and unit \(D_s\), the measured ratio reduces at \(p\) to
\[
       \frac{D_r}{D_s}
       =\frac{A_r(U)B_r(zU) A_s(z)}
              {A_s(U)B_s(zU) A_r(z)} .                              \tag{3}
\]
To see this, factor \(V_q(y_j)-1=(U^j-1)(v^j+1)/(U^j(z^j-1))\). The expression for \(j=1\) divides all these expressions rationally. If \(D_s\ne0\) locally, \(U=1\) and \(v=-1\) are both impossible since \(s\) is odd. Thus cancellation in (3) is legitimate even if the base reading was never explicitly tested.

Fix \(p\) and an admissible \(z\) in one of the two tori of order \(n=p\pm1\), with \(A_r(z)A_s(z)\ne0\). As \(q\) varies, all its dependence in (3) is through \(U=z^{(q-1)/2}\). For every fixed \(k\in\mathbb F_p\) there are at most \(2\max(r,s)\) possible \(U\) giving \(k\). Indeed \(A_j(U)B_j(zU)\) has extremal powers \(j-1\) and \(1-j\) with nonzero coefficients. The two degrees differ when \(r\ne s\). The numerator minus \(k\) times the denominator is thus a nonzero Laurent polynomial with the claimed width bound, including when \(k=0\). This also covers \(s=1\) or \(r=1\). Each attained \(U\) places \((q-1)/2\) in one residue class modulo \(\operatorname{ord}(z)\). There are \(O(1+Y/\operatorname{ord}(z))\) corresponding integers \(q\) in the dyad.

Sum this bound over admissible \(z\) with the local unit-draw weight \(1/(p-1)\). In a cyclic group of order \(n\), \(\sum_z1/\operatorname{ord}(z)=\sum_{d\mid n}\varphi(d)/d\le\tau(n)\). There are \(\gg Y/\log Y\) choices of the other Blum prime, even after omitting \(p\). Consequently the average over \(q\) of the raw probability of one specified value \(k\) is at most \(R Y^{-1+o(1)}\), uniformly in \(p,r,s,k\). Here we used \(\tau(p\pm1)=Y^{o(1)}\). The target set of residues represented by fractions of height at most \(H_0\), for a fixed dyad cap \(H_0<p\), depends on \(p,H_0\) alone. Its size is \(O((1+H_0)^2)\). This independence from \(q\) is what licenses summing the bounds.

The probability of a local endpoint \(A_j(z)=0\) is \(O(j/p)\), since it requires \(z^j=1\). On the remaining endpoints the direct gcd at \(D_j=0\) requires \(U^j=1\) or \((zU)^j=-1\); for fixed \(z\) there are at most \(2j\) possible \(U\). Thus its mean is also \(jY^{-1+o(1)}\). These bounds cover every proper gcd just specified, including numerator tests and the raw unit draw. Summing over the two primes and over all \(O(R^2)\) distinct pairs gives the balanced-dyad bound
\[
                         R^3(1+H_0)^2Y^{-1+o(1)} .                    \tag{4}
\]
For \(r=s\) a legal ratio is one at both primes and supplies no separating fraction of height \(H_0\) when \(2H_0<\min(p,q)\). Choosing the dilations after inspecting \(N\), the seed and the available readings is covered by this union. Fresh starts can also be unioned up to their stated count; choosing a different form of second measurement is outside it.

In particular, for \(R\) and the number of fresh starts both at most \(\exp(O(Q_{2Y^2}))\), take \(H_0=(2Y^2)^{1/8}\). Even the full \(N^{1/8}\) height range for this same-seed family has balanced mean short-ratio-or-listed-gcd incidence at most \(Y^{-1/2+o(1)}\). This remains a power saving for every fixed height exponent below \(1/4\). It addresses the sufficient event of the [one-sided lattice reader](folded-resultants-and-short-local-ratios.md). Other factors incidentally found by that reader are outside the estimate.

The same \(Y^{-1/2+o(1)}\) estimate covers the reader's unequal numerator and denominator bounds. For \(T=(2Y^2)^{1/4}\), there are \(O(T\log(2T))\) signed fractions with \(\max(1,|A|)B\le T,\ B\ge1\): sum the allowed numerator count over \(B\le T\). Their common dyad list is independent of \(q\), so this count replaces \(O((1+H_0)^2)\) in (4). Equal dilation indices still cannot yield separation since \(|A-B|\le 2T<\min(p,q)\) for large \(Y\).

## Signed masks on the full readings

There is a direct proof for the spatial-mask analogy. Take a dyad-fixed library of \(M\) rows with entries in \(\{-1,0,1\}\) on the odd dilations \(1\le j\le R\). Drop the all-zero row. Measure
\[
                     W_b=\sum_j b_j D_j\bmod N .
\]
After checking the endpoint gcds, the list of masks may be inspected or scheduled in any order, including selection based on the observed values. On the legal local domain the uncombined reading has the simpler Laurent form
\[
                 D_j=\frac{z^j}{z^j-1}U^j-\frac{1}{z^j-1}U^{-j}-1.
\]
Hence these functions of \(U\), with \(z\) fixed, are linearly independent over \(\mathbb F_{p^2}\): the largest active index has a unique highest power with nonzero coefficient. Two mask rows \(b,c\) that are not rational multiples remain independent over every odd prime, since they have a nonzero minor from \(\{\pm1,\pm2\}\). For *every* local scalar \(k\), including zero, \(W_b-kW_c\) thus has at most \(2R\) possible nonzero roots \(U\). Each denominator-zero flag for a nonzero row has the same bound. If masks are proportional over the rationals, the ratio of their unit readings is \(1\) or \(-1\) globally; a reduced fraction with \(\max(1,|A|)B\le T\) and \(2T<\min(p,q)\) cannot separate it. These conclusions cover sign matrices irrespective of their real singular values.

For a common dyad list of \(J\) target fractions, the root count, order sum and prime average above bound the short-ratio event at either prime, including the listed endpoint, raw and mask gcd tests, by
\[
                 O\big((R^2+(M+M^2J)R)\,Y^{-1+o(1)}\big),
\]
where proportional pairs are omitted from the separating event as just explained. Taking all numerical dilations up to a fixed dyad cap and all rows from the predeclared library covers selection after the fact. One may include several matrix orders provided the total row-library bound is retained. With both \(M,R\le\exp(O(Q_{2Y^2}))\), \(T=(2Y^2)^{1/4}\), \(J=O(T\log(2T))\), even quarter-many fresh origins yield at most \(Y^{-1/2+o(1)}\) balanced mean incidence. A procedure using additional factor exits, designing rows outside the fixed library from the readings, or combining measurements from different origins is outside this statement.
