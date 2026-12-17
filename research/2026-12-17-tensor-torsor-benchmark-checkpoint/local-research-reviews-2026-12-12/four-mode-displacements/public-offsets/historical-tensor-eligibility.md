# Square classes and exact grading for the historical tensor sections

The published decimal is the only input to the curve generator. Each axis supplies a torsor point on \(E_i:Y^2=X(X^2+A_iX+C_i)\), a unit \(\lambda_i\) with Jacobi symbol \(-1\) modulo \(n\), and a point on the twist with coefficients \(\lambda_i A_i,\lambda_i^2 C_i\). The frozen program evaluates six odd multiples after the same even clock on both points. Let \(l_{ij}\) be the finite left abscissa and \(r_{ij}\) the finite right abscissa divided by \(\lambda_i\), as in the program. Its chart guard excludes zero and nonunits. [Frozen implementation](historical-tensor-sections-dec17.py)

## Which primes can give a product equality

At either native odd prime \(s\), the duplication formula is
\[
x([2]P)=\left(\frac{x(P)^2-C}{2y(P)}\right)^2.
\]
A retained finite nonzero abscissa on either monic model is therefore a square. For every depth \(j\), \(\chi_s(l_{ij})=1\) and \(\chi_s(r_{ij})=\chi_s(\lambda_i)\). In a product section let \(\Lambda=\prod_i\lambda_i^{a_i}\), with \(a_i\) the multiplicity of an axis. Every right product belongs to the one square class \(\chi_s(\Lambda)\). This entire curve batch is excluded at \(s\) exactly when that class is negative. A positive class permits equality but does not ensure an equal value.

| Section | Entries per side, width six and all charts regular | Eligible primes |
|---|---:|---|
| One axis | 6 | Exactly one |
| Symmetric square on one curve, with repeated indices | 21 | Both |
| Symmetric cube on one curve, with repeated indices | 56 | Exactly one |
| Product of two distinct axes | 36 | Both or neither |
| Product of four distinct axes | 1,296 | Both or neither |
| Product of six distinct axes | 46,656 | Both or neither |
| Product of eight distinct axes | 1,679,616 | Both or neither |

Every odd number of distinct axes has exactly one eligible prime. For an even number the two characters agree since the Jacobi symbol of \(\Lambda\) is positive. No assumption about the distribution of twist orientations across axes is needed. Same-curve powers differ: \(\lambda_1^2\) is square at both primes regardless of the orientation of the original axis. In the symmetric cube, the fully repeated depth pairs \(l_i^3=r_j^3\) include the one-axis equalities. Common factors in exponent vectors can make individual sections reducible. The permutation quotient used to construct the tables removes the universal index-reordering duplicates.

On the pure repeated-depth square-versus-square subtable, equality requires \(l_i/r_j=\pm1\). If \(s=1\bmod4\) and \(\chi_s(\lambda_1)=-1\) on the shared axis, neither sign is admissible. This finer obstruction concerns 36 of the 441 labelled symmetric-square pairs at width six. On the corresponding cube subtable a match outside the linear component requires \(3\mid(s-1)\). The table above describes the square classes of the complete section values.

One static normalization is to multiply each normalized right coordinate by its own \(\lambda_i\) before forming the table. For product tables this is just multiplication of every right entry by \(\Lambda\). It makes every unit pair square-class eligible at both primes; the exact value matches can change in both directions. On an additive lower section \(F_k=\prod_i(1+x_i)-\prod_i x_i\), the static map must be applied inside each factor. \(F_1\) is identically one, \(F_2=1+x_1+x_2\), and the product character does not give a general exclusion for \(F_k\) at \(k\ge2\).

## What to count on each frozen curve batch

Record the public coordinates, clock, multiplicities, guards and input fingerprint before grading. At each prime \(s\), define \(L_s(z)\) and \(R_s(z)\) as the multiplicities of \(z\) in the two actual reduced section tables. The exact number of equal coordinate pairs is \(I_s=\sum_z L_s(z)R_s(z)\). Form \(I_n\) in the public ring in exactly the same way. For \(n=pq\) squarefree, the exact number of proper-gcd pairs is \(I_p+I_q-2I_n\). This holds for all sections and includes multiplicities or deduplicated tables according to the input convention. For character eligibility, group the entries into \(-1,0,+1\) classes before taking the dot product. This produces an upper bound on eligible pairs that also handles lower-section zeros. An additional report of distinct native value counts separates local table collapse from raw Cartesian growth.

All three counts must use the same labelled pair domain. Deduplicating the public tables before reduction gives such a common domain. Local reduction then retains those labels and their multiplicities. For example, at \(n=15\), \(L=[1,6]\), \(R=[1]\), the proper-gcd pair count is one. Independently deduplicating the native tables would make the displayed expression return zero, since it changes the pair domain at the two primes.

Keep per-batch split/no-split, first verified divisor and elapsed solver time as the discovery metrics. A same-curve high-bound scalar comparator should receive the same end-to-end wall budget, including geometry and contractions. The class count measures how much of a table can participate before scalar comparisons. The exact local equality count measures what did participate on a solved modulus. Neither statistic, by itself, supplies a new divisor on a challenge.

## ARSE-250 replay selection

Use the first 1,024 consecutive completed ARSE-250 seeds from the sealed historical CPU ledger, in order, partitioned into 128 disjoint blocks of eight. Each external arity uses that block's prefix. Same-curve powers use its first axis. These groupings are a retrospective eligibility diagnostic. The historical ledger used one curve per seed and cycled through three even clocks; the class calculation is invariant to that choice. For the first eight blocks, regenerate the first two retained odd depths (1 and 3) and grade every lower-section value of their two-choice cubes. The public replay process reconstructs and checks all curve fingerprints before its parent opens the published grading key. [Replay and grader](historical-tensor-eligibility-grade.py) · [Input ledger](historical-dec17-remote-cpu/trials.sqlite3)

All 1,024 fingerprints matched. All 512 direct character checks on regenerated coordinates also agreed with the predicted orientation. The following counts are complete for this selection. [Aggregate grade](historical-tensor-eligibility-grade.json)

| Section | Smaller prime only | Larger prime only | Both | Neither | Blocks excluded at both |
|---|---:|---:|---:|---:|---:|
| One | 62 | 66 | 0 | 0 | 0% |
| Symmetric square | 0 | 0 | 128 | 0 | 0% |
| Symmetric cube | 62 | 66 | 0 | 0 | 0% |
| Two axes | 0 | 0 | 66 | 62 | 48.44% |
| Four axes | 0 | 0 | 59 | 69 | 53.91% |
| Six axes | 0 | 0 | 65 | 63 | 49.22% |
| Eight axes | 0 | 0 | 69 | 59 | 46.09% |

The two-depth additive check gives the following native class-compatible counts. At one axis all 32 pairs were equal in the public ring, as the polynomial is constant. At every larger arity in this table there were zero equalities at either prime. Restoring the native twist coordinates on products would remove the whole-batch exclusion; its effect on verified splits requires a modulus-only run. [Detailed counts and replay commitment](historical-tensor-eligibility-grade.json)

| Axes | Address pairs | Smaller prime compatible | Larger prime compatible |
|---|---:|---:|---:|
| 1 | 32 | 32 | 32 |
| 2 | 128 | 66 | 58 |
| 4 | 2,048 | 1,036 | 1,048 |
| 6 | 32,768 | 16,552 | 16,452 |
| 8 | 524,288 | 262,206 | 263,186 |

## What a high-bound stage-one point can supply

The next end-to-end check on the four frozen inputs completed 48 trials per input. It registered 80,621,568 four-curve comparisons per input for each normalization, with zero whole-modulus and zero proper equalities. A stage-one point \(R=[m]P\) offers a different conditional test when the same curve can supply another point. In the finite unit group, the probability mass function of a product of independent abscissas is the multiplicative convolution of their laws. Its largest atom is at most the smallest of the individual largest atoms. For independent left and right samples of the same law \(\mu\), the product collision rate at eight axes is \(|G|^{-1}\sum_\chi|\widehat{\mu}(\chi)|^{16}\le\sum_x\mu(x)^2\), where \(G=\mathbb F_s^\times\). These are conditional comparisons per address tuple. Tables with many tuples still need their measured union rate. The frozen pilot fixes different left and right marks per axis; its actual collisions are counted above without invoking identical laws.

On one curve, an abscissa equality between \([a]R\) and \([b]R\) forces \([a-b]R=O\) or \([a+b]R=O\) locally. Rational translations \(T_1,T_2\) of exponent \(h\) extend this condition only to an annihilator \(h(a\pm b)\). If the residual order is prime to \(h\), the translated equality forces the unshifted signed equality and equality of the corresponding translations. Thus repeated copies of the same point and small torsion translations often reduce to an ordinary stage-two order check. With two independent points on the same residual group, equality can occur even when neither point order is in the single-point range. [Same-curve conditional comparison](linked-torsor-many-origin-pairs.md)

### Two certified prime returns on a general curve

Suppose the program holds regular rational points \(R,S\) on the same smooth model, with \([\ell]R=[\ell]S=O\) globally for an odd prime \(\ell\nmid n\). Both local points must have order \(\ell\); a mixed infinity already gives a proper gcd. The Weil pairing \(w=e_\ell(R,S)\) equals one at a native prime exactly when \(S\) belongs to the line spanned by \(R\). Thus \(\gcd(w-1,n)\) splits when the independence tests disagree. Reversing either sign inverts \(w\), which preserves this test. A Miller evaluation with proper-gcd checks and regular divisor supports takes \(O(\log\ell)\) field operations per regular evaluation. A two-point baby-step/giant-step search can also detect dependence at one prime versus independence at the other, using \(O(\sqrt\ell)\) group operations. The ordinary scalar order test sees equal orders on the two native fibers. The frozen historical ECM worker records terminal global returns; it does not acquire two registered nonzero predecessors on one curve. [Weil pairing and Miller algorithm, Galbraith, chapter 26](https://www.math.auckland.ac.nz/~sgal018/crypto-book/ch26.pdf)

There is an exact acquisition price for a specific two-origin design. Choose two independent uniform unit pairs \((x_i,y_i)\), guard \(x_1-x_2\), set \(v_i=y_i^2/x_i-x_i^2\), \(A=(v_1-v_2)/(x_1-x_2)\), \(C=v_1-Ax_1\), and check the discriminant. Conditional on the resulting smooth curve, the ordered point pair is uniform on the regular pairs with distinct abscissas at each prime, independently over CRT. Write \(G=E(\mathbb F_s)\), \(m_s=|G|-|G[2]|\), \(k_s=|G[e]|\), and \(W_s=[e]G\cap G[\ell]\) for an even stage-one clock \(e\). Exactly \(a_s=k_s(|W_s|-1)\) eligible points give a nonzero \(\ell\)-return. Each point excludes itself and its negative as companion, so the probability of two such returns is \(b_s=a_s(a_s-2)/(m_s(m_s-2))\) when \(a_s\ge2\), and zero otherwise. Given both returns, the fraction of independent images is \(\theta_s=k_s(|W_s|-\ell)/(a_s-2)\) when the conditioning event has positive probability. The exclusive proper-pairing rate is
\[
b_p b_q(\theta_p+\theta_q-2\theta_p\theta_q).
\]
If a local two-return event is impossible, its contribution is zero. For a sparse local return, \(b_s\le(a_s/m_s)^2\). An order collision on the same initial curve with only one local return can instead be a cheaper ordinary split. The curve distribution of this design is weighted by its number of eligible point pairs.

### One returned point on a \(j=1728\) curve

For \(E:y^2=x^3+Cx\) with unit \(C\), let \(n=pq=3\bmod4\) for distinct odd primes. Suppose one regular point \(R\) has \([\ell]R=O\) globally for a prime \(\ell=1\bmod4\) coprime to \(n\) and \(\ell\nmid n+1\). Compute a square root \(t\) of \(-1\bmod\ell\). Then
\[
\gcd\bigl(n,x([t]R)+x(R)\bigr)
\]
is a proper divisor. At the prime \(r=3\bmod4\), pairing \(x\) with \(-x\) in the curve point count gives \(|E(\mathbb F_r)|=r+1\), hence \(r=-1\bmod\ell\). The geometric automorphism \(i(x,y)=(-x,iy)\) takes \(R\) out of the rational subgroup: Frobenius sends \(iR\) to \(-iR\), which is different at odd order. At the other prime \(s=1\bmod4\), \(s=-n\ne1\bmod\ell\); the rational \(\ell\)-torsion containing \(R\) is a line by the Weil pairing. The automorphism preserves that line and acts by one of \(\pm t\). Its abscissa equals \(x([t]R)\) precisely on this prime. This is a single public Kummer comparison at a multiplier determined by the returned order.

The dedicated worker draws uniform unit \(X,Y\) and computes \(C=(Y^2-X^3)/X\). Given a smooth \(C\), the origin is uniform among affine points with unit coordinates at both primes. At a particular ordinary step \(d\longmapsto d\ell\) with odd \(\ell\), the local nonzero-to-infinity incidence is exactly \((|G[d\ell]|-|G[d]|)/(|G|-|G[2]|)\). Multiply these two local probabilities to price the global return. Ordinary guards and a differing original native point order can take some discoveries earlier. The worker replays the prime factors of a globally returning chunk and audits all prime-primary components of the original order before classifying a CM-only split. The guarantee concerns the conditional test once the predecessor exists. The unit test uses two points of order five at 13 and 19, and separately checks earlier ordinary splits. [Runnable worker](historical-cm-prime-step.py)

Even for **equal original point orders**, the abscissa or ordinate guards can return a divisor before the CM test. For example, on \(y^2=x^3+x\bmod 247\) the point \((80,45)\) has order ten at both primes. Its two order-two reductions are \((8,0)\bmod13\) and \((0,0)\bmod19\). The ordinary abscissa gcd at the isolated two-primary component gives 19. Thus a correct CM-only incidence includes the indicator that the complete ordinary guard trace cleared, in addition to the global return and equal native orders. A count of equal-order returns alone is an upper bound.

### Degree-two CM maps for ARSE-280 and ARSE-250

Both historical moduli equal one modulo four. ARSE-280 is five modulo eight, hence \((-2/n)=-1\). ARSE-250 is five modulo seven, hence \((-7/n)=-1\). These public characters identify different degree-two models. For a unit scale \(h\), write \(E_h:Y^2=X(X^2+ahX+ch^2)\). The two coefficient pairs are \((a,c)=(4,2)\) and \((21,112)\). Their \(j\)-invariants, obtained from \(256(a^2-3c)^3/(c^2(a^2-4c))\), are 8000 and \(-3375\).

For the first model, quotient by \((0,0)\). Its coordinates become \((X+4h+2h^2/X,\;Y(1-2h^2/X^2))\), and the quotient coefficients are \(-8h,8h^2\). This is the \((-2)\)-twist of \(E_h\). Write \(\eta^2=-2\); dividing the quotient coordinates by \(\eta^2,\eta^3\) brings them back to \(E_h\). For \(X_t=X([t]R)\) the cleared comparison is \(2XX_t+X^2+4hX+2h^2\). [Degree-two quotient formula, Husemöller](https://people.math.rochester.edu/faculty/doug/otherpapers/Husemoller.pdf#page=119)

For the second model use short coordinate \(x=X+7h\), so \(Y^2=x^3-35h^2x-98h^3\). Set \(\eta=(1+\sqrt{-7})/2\), \(t_0=\eta-4\), and \(k=h^2(3t_0^2-35)=h^2(7-21\eta)\). Quotient by the two-torsion point \((ht_0,0)\) and remove the quadratic coefficient of the quotient cubic. Its short coefficients become \(-35h^2\eta^4,-98h^3\eta^6\). Dividing its short coordinates by \(\eta^2,\eta^3\) gives the endomorphism
\[
 (x,Y)\longmapsto
 \left(\frac{x+k/(x-ht_0)}{\eta^2},\;
       \frac{Y(1-k/(x-ht_0)^2)}{\eta^3}\right),\qquad \eta^2-\eta+2=0.
\]
In both models the normalized quotient preserves the invariant differential, and the final coordinate rescaling multiplies its pullback by \(\eta\). In characteristic zero the differential identifies the corresponding CM action; these explicit endomorphism identities persist under good reduction. For the second map the publicly computed element is the norm of \((\eta^2x_t-x)(x-ht_0)-k\), with \(x_t=X_t+7h\). On odd prime-order points the two-torsion kernel cannot cause a zero denominator.

Assume the model character of \(n\) is \(-1\), and one actual prime step gives a nonzero point \(R\) of order \(\ell\) at both primes. Require odd \(\ell\) coprime to the discriminant and \(n\), split in the CM field, with \(\ell\nmid n+1\). At the inert prime \(r\), Frobenius conjugates the endomorphism. Its difference from its conjugate is invertible on the \(\ell\)-torsion. Hence neither conjugate image of \(R\) is rational there. The difference also anticommutes with Frobenius; on a rational Tate module it conjugates Frobenius to its negative, so the Frobenius trace is zero. Thus \(r=-1\bmod\ell\). At the split prime \(s=-n\bmod\ell\) the rational \(\ell\)-torsion is a line. The two conjugates act by the roots of \(t^2+2=0\) or \(t^2-t+2=0\bmod\ell\). The abscissa comparison, using both conjugates when needed, therefore vanishes at \(s\) and cannot vanish at \(r\). Its gcd gives \(s\).

The origin generator samples units \(v,z\), sets \(k_0=v(v^2+av+c)\), and takes \(h=k_0z^2,\ X=hv,\ Y=hk_0z\), with ordinary gcd guards. Given \(h\), each regular affine point has a unique preimage \(v=X/h,\ z=Y/(hk_0)\). The exact conditional entry probability at a step is therefore the same group-kernel expression given above, with a separate debit for every ordinary guard. The endomorphism guarantee gives no unconditional return rate.

The independent verifier counts all points of the six fixed local curves. Their orders, grouped by fixture, are \((18,24),(22,110),(44,132)\). It checks the full coordinates of both conjugate maps and their endomorphism equations on all 44 nonzero retained prime-order points, reproduces proper divisors by three deterministic modulus-only unit replays, and checks ordinary-factor precedence. These are unit checks of the calculation. The existing \(j=1728\) worker remains independently runnable. [Degree-two worker](historical-cm-isogeny-step.py) · [Independent verifier](historical-cm-isogeny-step-check.py) · [Release receipt](historical-cm-isogeny-step-release.json)
