# Recovering an elliptic half-point and sampling dual isogeny lifts

Let \(n>1\) be odd, \(R=\mathbb Z/n\), and \(x_0,x_0+1,x_0+2\) units in \(R\). Write \(t=x_0+1,\ d=t^3-t,\ E:y^2=f_d(x)=x^3-d^2x,\ P=(dt,d^2)\), and \(G=E(R)\). A rooted address consists of \(x,z_0,z_1,z_2\) with the \(z_j\) units and \(z_j^2=(x+j)/(x_0+j)\). We give a deterministic inverse from every such tuple to the half-point that produces its signed roots. One uniform draw from the **full rooted law at this seed** then suffices to sample a uniform point of all of \(G\) in expected polynomial bit work beyond the draw. Consequently we can return a uniform \(U\in 2G\) and a uniform lift of \(U\) through a dual 2-isogeny. With two distinct quotient kernels the two lifts at the same random target are conditionally independent.

The three-section construction supplies the rooted law on its full-generation seeds. The inverse below works for an individual valid tuple irrespective of how it was obtained. The sampling conclusion requires the stated joint distribution of the address and the three roots. [Three simultaneous square roots on a mixed-prime witness](three-simultaneous-square-roots-on-a-mixed-prime-witness.md)

## An inverse using the three signed roots

Call a point good if it reduces to a finite point of nonzero ordinate at every prime of \(n\). For each \(e\in\{d,0,-d\}\), let \(T_e=(e,0)\) and set \(w_e=(X(P)-e)z_j\) with \(e=(1-j)d\). The point \(Q=P+2T\) has abscissa \(d(x+1)\) and ordinate \(-Y(P)\prod_jz_j\). The forward bijection identifies rooted tuples with the points \(T\in G\) for which \(Q\) is good. Locally each such ordinate has four halves of \(Q-P\), and adding local two-torsion gives the four even root-sign changes; the other ordinate gives the other four sign choices. These bijections hold over full odd prime powers. [Local choices and chart characters](three-simultaneous-square-roots-on-a-mixed-prime-witness.md#the-eight-local-choices)

Use the four written two-torsion points \(S\in\{O,T_0,T_d,T_{-d}\}\). Put \(\epsilon_e(S)=1\) for \(S=O,T_e\) and \(-1\) otherwise, and \(w'_e=\epsilon_e(S)w_e\). In an affine chart let \(u,v\) denote the abscissas of \(P+T+S,T+S\), respectively. Their difference is a unit wherever both are finite, since equality modulo a prime would make \(P\) or \(Q\) reduce to infinity. The signed differential formula gives
\[
       w'_e(u-v)=(u-e)(v-e)-(3e^2-d^2)
                    = uv-e(u+v)-2e^2+d^2 .
\]
Combining the three equations yields
\[
 D_S=2w'_0-w'_d-w'_{-d},\qquad
 u-v=\frac{4d^2}{D_S}=\Delta,\qquad
 u+v=\frac{\Delta(w'_{-d}-w'_d)}{2d}=\Sigma .
\]
Thus \(u=(\Sigma+\Delta)/2\) and \(v=(\Sigma-\Delta)/2\). Recover the signed ordinate of \(T+S\) by
\[
         y_V=\frac{f_d(v)+f_d(X(P))-(u+v+X(P))(v-X(P))^2}{2Y(P)}.
\]
This is the chord identity for \(P+(T+S)\) after squaring the slope and clearing its denominator. It remains valid at equal abscissas on the affine chart by the polynomial identity, including when \(T+S=P\). Its displayed denominator is a unit. Subtract \(S\) from \((v,y_V)\) to obtain \(T\).

The test for this chart is exactly that \(D_S\) be a unit. In a finite chart the first displayed identity implies this. If \(T+S\) reduces to infinity, the regular differential expression \(w'_e\) reduces to \(-(X(P)-e)\), as its second abscissa tends to infinity while the first tends to \(X(P)\). If \(P+T+S\) reduces to infinity it instead reduces to \(X(P)-e\), by exchanging the arguments. In either case \(D_S=0\) in the residue field. These limits are evaluations of the regular function on the curve at the corresponding point: divide numerator and denominator of the differential quotient by the abscissa with a pole. The other abscissa is finite there. At most one \(S\) is forbidden at any base, because \(P\) does not reduce to two-torsion. On a working component \(m\mid n\), the gcd \(\gcd(m,D_S^L\bmod m)\), \(L=\lceil\log_2(2n)\rceil\), separates all full prime powers where the chart fails. Process the complementary component, try the remaining choices on the failures and join by CRT. This uses polynomial bit work at all input exponents. [Point arithmetic over the composite ring](gaussian-elliptic-orbits-of-a-three-square-class-witness.md)

## Restoring a uniform half-point

Take the inverse of one full uniform rooted draw. At each \(p^a\parallel n\) this gives a uniform point conditioned on \(\bar P+2\bar T\notin\bar G[2]\), independently across primes, where bars denote reduction into \(\bar G=E(\mathbb F_p)\). Put \(A=2\bar G,\ b=|A|=|\bar G|/4,\ B=(\bar P+A)\cap\bar G[2],\ c=|B|\). Under the unconditioned uniform law the missing reductions of \(T\) are
\[
                 M_p=\{t'\in\bar G:\bar P+2t'\in B\}.
\]
There are \(4c\) of them. Their probability is \(c/b\). Every reduction has the same number of lifts, and the conditioning depends only on the reduction.

Independently mark each prime with probability \(c/b\). At marked sites replace \(T\) by a uniform lift of a uniform point of \(M_p\). Keep its value at the other sites. The resulting point \(V\) is uniform in \(G\). The implementation uses the following sparse-prime procedure. Strip \(p\le257\) and sample the unconditioned point directly there. For the remainder take 32 independent uniform residues modulo the remaining modulus and factor their gcds with it by trial division. A prime \(p\) appears with probability \(\rho_p=1-(1-1/p)^{32}\), independently across primes by CRT. For \(p>257\), Hasse's bound gives \(c/b\le16/(\sqrt p-1)^2\le20/p\le\rho_p\). Thin each proposed prime by \((c/b)/\rho_p\). At a proposed prime list all field points and \(M_p\) in \(O(p\,\mathrm{poly}(L))\) bit work by tabulating squares and their roots, then testing \(\bar P+2t'\) for each point. Trial division of a gcd \(g\) costs \(O((1+\sum_{p\mid g}p)\mathrm{poly}(L))\) by removing powers as each prime divisor is reached. Since \(\rho_p\le32/p\), all discovery and tabulation together have polynomial expected cost.

For a named power lift a finite point with nonzero ordinate by choosing its abscissa lift uniformly and solving for the ordinate by Hensel. At a finite point with zero ordinate choose the ordinate lift and solve for the abscissa. The cubic has simple roots. At infinity use \((S:1:Z)\) with \(S\) uniform in \(p\mathbb Z/p^a\) and solve \(Z=S^3-d^2SZ^2\) for \(Z\equiv0\bmod p\). These give exactly the full uniform lifts. The public ticket work bound applies to every valid input tuple, including outputs of a source whose group generation is incomplete. [Prime discovery and uniform lifting](restoring-unconditioned-elliptic-images-from-normalized-addresses.md#naming-the-marked-primes)

## Uniform dual lifts above the same random point

Fix \(e=0,d\), or \(-d\). With \(u=X-e,\ a=3e,\ b=3e^2-d^2\), the original curve has equation \(y^2=u^3+a u^2+bu\). The quotient by \(T_e\) is the curve \(E'_e:y'^2=u'^3-2a u'^2+(a^2-4b)u'\), with map
\[
          \phi_e(u,y)=(u+a+b/u,\ y(1-b/u^2)).
\]
Both \(b\) and \(a^2-4b\) are units. The dual \(\widehat\phi_e\) satisfies \(\widehat\phi_e\phi_e=[2]\). Each of the two other nonidentity points of \(E[2]\) maps to \(T'_e=(0,0)\), which with the identity is the full dual kernel at each prime power. Indeed these sections remain distinct modulo each odd prime, and the degree-two kernel is étale. [Husemöller, *Elliptic Curves*, §5.2](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/Husemoller.pdf#page=119)

For clarity the map can be evaluated on a written point at all prime powers without knowing their bases. At an affine point with unit \(u\) use the displayed formula. At a finite point reducing to \((0,0)\) use the target chart
\[
       (u'/y':1:1/y')=
       \left(\frac{y}{u^2-b}:1:\frac{uy}{(u^2+a u+b)(u^2-b)}\right).
\]
At the identity reduction let \((S:1:Z)\) be the input in the shifted \(u\)-coordinate, and \(D=S^2+aSZ+bZ^2\). Then \(Z=SD\), and the target coordinates are
\[
       \left(\frac{S(1+aD+bD^2)}{1-bD^2}:1:\frac{Z}{1-bD^2}\right).
\]
These projective formulas follow by clearing the affine formulas using the curve equation. The denominators are units on their respective residue classes. On a primitive projective representative first separate identity reductions using its last coordinate, then separate kernel reductions among the finite components using \(u\). The saturated gcd test used for \(D_S\) makes both partitions into coprime full-primary components. Thus all quotient computations take polynomial bit work, even if some images reduce to infinity.

Return \(U=2V\) together with \(W_e=\phi_e(V)\). Conditional on any value of \(U\) in this joint law, \(V\) is uniform among its halves. Translation by \(E[2]\) acts freely and transitively on those halves, and its local image under \(\phi_e\) is the entire dual kernel. Consequently \(W_e\) is uniform among **all** lifts of \(U\) through \(\widehat\phi_e\), with \(2^{\omega(n)}\) choices. For two distinct kernels \(e,f\), return both \(W_e,W_f\) from the same \(V\). At every prime power the map from \(E[2]\) to \(\ker\widehat\phi_e\times\ker\widehat\phi_f\) is an isomorphism, since its two order-two kernels are distinct. This proves conditional independence of the two lifts given \(U\). With all three quotients the three local deck bits, measured from the images of any one reference half, sum to zero. They are the three distinct nonzero linear functionals on the two-dimensional binary torsion group.

The distinction between covers is observable. If a second independent uniform lift through the **same** dual map were supplied at this very \(U\), then at each base it would agree with \(W_e\) with probability \(1/2\), independently. Its deck difference is locally either the identity or \(T'_e\), with distinct reductions. The gcd of \(n\) and all projective comparison minors of the two lifts gives a proper factor with probability \(1-2^{1-\omega(n)}\). This joint sampler instead pairs lifts through the indicated distinct dual maps. A fresh call samples a fresh target.
