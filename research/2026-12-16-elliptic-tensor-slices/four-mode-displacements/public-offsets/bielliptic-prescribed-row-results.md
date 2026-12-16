# A prescribed four-versus-zero row on the bielliptic quotient

Let \(N=pq\) with distinct odd primes. Choose a unit \(D\) with Jacobi symbol \((D/N)=-1\), a unit \(x_0\), \(h=x_0^2\), and a unit \(k\). The marked genus-two curve and the two elliptic quotients are
\[
 f(u)=(u-h)^2(u-D)+k^2u^2=u^3+au^2+bu+c,\qquad
 C:y^2=f(x^2),\qquad E_1:y^2=f(u),\qquad E_2:W^2=F(T)
\]
where \(a=k^2-2h-D,\ b=h^2+2hD,\ c=-h^2D\) and \(F(T)=T^3+bT^2+acT+c^2\). Take the point \((x_0,kh)\) of \(C\). Its images are \(P=(h,kh)\) and \(Q_0=(-hD,ck/x_0)\). The second quotient uses \((T,W)=(c/x^2,cy/x^3)\).

The tangent slope at \(P\) on \(E_1\) is \(k\). Thus \(2P=(D,-kD)\), prescribing the left reciprocal abscissa \(V=c/D=-h^2\). Exactly on this row,
\[
 F(V)=k^2h^4D,\qquad
 \frac{F(T)-F(V)}{T-V}=(T+hD)^2-k^2h^2D .
\]
The quotient denotes polynomial division. Check \(D-h,\ D-k^2,\ F'(V)=h^2((h-D)^2-k^2D)\) and \(\operatorname{disc} f\) for units. These guards ensure that \(2P\) has a new abscissa, both residual abscissas are nonzero and differ from \(V\), and the curves have good reduction. Over the unique native field in which \(D\) is square, there are two distinct residual abscissas \(T=-hD\pm kh\sqrt D\); each admits the two ordinates \(\pm kh^2\sqrt D\). Over the other native field there are none. The scalar test on any numerical right point is exactly \(\gcd(N,((T+hD)/(kh))^2-D)\). The location of the favorable prime is unnecessary.

The Jacobi test can be supplied by independent uniform unit trials with success \(1/2\); a nonunit candidate itself reveals a factor. This finite panel scanned positive \(D=2,3,\ldots\) and charged every pilot. For general rough inputs the smoothness guard is a nonzero sextic in \(k\) with leading coefficient \(4h^2D\). Per native prime \(r\), at most three \(x_0\) violate \(x_0h(D-h)\ne0\), and for each eligible \(h\) at most eleven \(k\)'s violate any guard. Thus after fixed small-prime stripping the parameters can be drawn with constant expected trials. The finite data do not bound the size of the least Jacobi nonresidue on all inputs.

## An exact marked point and two eigenspaces

Over the quadratic algebra \(s^2=D\) take
\[
 Z=(-hD+khs,kh^2s),\quad \bar Z=(-hD-khs,-kh^2s).
\]
It follows directly that \(W^2-h^2(T+hD)^2=T((T+hD)^2-k^2h^2D)\) on \(E_2\). The line \(W=h(T+hD)\) meets \(E_2\) also at \((0,-c)\), so \(B=Z+\bar Z=(0,c)\). The horizontal line through \(Z,-\bar Z\) gives \(A=Z-\bar Z=(-h^2,-kh^2s)\). Its abscissa multiples can be computed on the quadratic twist. The four marked targets are \(\{\pm Z,\pm\bar Z\}\); they are zeros of rational lines although their numerical coordinates are not generally public residues.

For indices \(i,j\) of the same parity put \(u=(i-j)/2,\ v=(i+j)/2\). The equations \(iZ-j\bar Z=uB+vA\) and \(iZ+j\bar Z=vB+uA\), together with conjugation, show that the norm of \(x(iZ)-x(j\bar Z)\) vanishes exactly when one of
\[
 x(uB)=x(vA),\qquad x(vB)=x(uA)
\]
holds in the native field, on the affine regular chart. For opposite parities the doubled equations are necessary; independent nonzero two-torsion must be resolved before inferring an original equality. At an inert prime Frobenius fixes \(B\) and negates \(A\), so their rational-point subgroups intersect only at two-torsion. Distinct-index comparisons on that branch remain a separate experiment.

## Two right trajectories and a matched scalar search

The frozen one-row solver tested \(jQ_0\) and \(jB\) at consecutive indices, together with two independent scalar-square-root searches with the same number of trials. It computed the original ordinate section and the residual quadratic at each actual point. On the B trajectory a hit may recur at a neighbor because \(Z+\bar Z=B\).

| Panel | Inputs | Jacobi pilots | Indices per lane | Genuine elliptic residual splits | Independent scalar splits |
|---|---:|---:|---:|---:|---:|
| Independent 23–32-bit-prime holdout | 160 | 401 | 2,048 | 0 | 0 |
| Historical RSA | 28 | 67 | 512 | 0 | 0 |
| Corrected hard RSA | 28 | 74 | 512 | 0 | 0 |
| Independent balanced hard-size | 28 | 81 | 512 | 0 | 0 |

Every input accepted its first \(h,k\) pair, and every trajectory completed its full depth. No factor appeared at a setup, addition or diagonal guard. Across the four panels, setup used 0.051 CPU seconds, and each right trajectory used 0.44–1.86 CPU seconds per panel. Each independent scalar lane used 0.14–0.97 seconds per panel. The disclosed factor keys verified the four actual points over the favorable native field on all 216 known or generated inputs; the 28 corrected challenges carry the algebraic Jacobi certificate.

After freezing the search, the independent native grader measured both subgroup orders on all 160 small inputs, tested target membership, computed the successful discrete logarithms and verified them by multiplication. For an origin \(G\) of order \(m\) coprime to \(r\), a point \(R\) belongs to \(\langle G\rangle\) iff \(mR=0\) and \(e_m(G,R)=1\). This uses the perfect Weil pairing on the full \(m\)-torsion and primitivity of \(G\) there. In the possible anomalous case \(r\mid m\), the small native elliptic group is cyclic of order \(r\).

| Origin | No target in subgroup | Two targets | Four targets | First index, min / median / max among accessible inputs |
|---|---:|---:|---:|---:|
| \(Q_0\) | 47 | 38 | 75 | 17,311 / 4,836,235 / 1,000,870,667 |
| \(B\) | 63 | 0 | 97 | 97,188 / 5,968,391 / 1,955,847,217 |

The first-index numbers are retrospective, measured with factors to determine why the blind sweep missed. The benchmark shows that all the short sweeps missed an accessible index or searched a subgroup that contains no target. A later baby-step giant-step test applies the marked quadratic point directly to a much longer numerical index interval and carries its own equal-range scalar comparator.
