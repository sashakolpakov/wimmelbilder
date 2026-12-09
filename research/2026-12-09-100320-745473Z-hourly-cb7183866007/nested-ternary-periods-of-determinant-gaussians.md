# Nested ternary periods of determinant Gaussians

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with \(R\) fixed and \(3\nmid n\). Put \(H=n^{1/4}\), \(L=\lceil\log_2(n+1)\rceil\). The determinant-Gaussian laws at all periods \(1,3,\ldots,3^b\le H\) admit a single exact coupling that is maximal for **every pair of periods**. Its expected bit cost is polynomial in \(L\) when \(3^b\le\sqrt H\). At each step the probability of changing the physical sample equals the relative mass of centers appearing for the first time. We also give an exact sampler for the new centers with at least one endpoint label zero modulo \(n\), even when this event has exponentially small mass. For the entire new-center law a separate algorithm returns either a failure flag or an exact sample, with success \(\asymp_R1/\lambda\) in polynomial expected bit time.

## A common space and a simultaneous maximal coupling

Use \(M=4\lceil\sqrt n/4\rceil\), \(\ell(v)=v_1+Mv_2\), and
\[
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 B=\frac{I+T^{\mathsf T}T/n}{\sqrt{\det(I+T^{\mathsf T}T/n)}} .
\]
Write \(B[x]=x^{\mathsf T}Bx\), \(\Lambda_d=\{x\in\mathbb Z^2:d\mid\ell(x)\}\), and let \(\lambda\) be the smaller Euclidean minimum of \(\Lambda_p,\Lambda_q\). It lies in \([1,C_RH]\). Our common sample space has triples \((\xi,v,w)\), where \(\xi\in(\mathbb Q/\mathbb Z)^2\) has representative \(\xi_0\in[0,1)^2\), and \(v,w\in\mathbb Z^2\) satisfy \(n\mid\det(Tv,w)\). On any such triple put
\[
       g(\xi,v,w)=\exp\!\left(-\pi\{B[v-T\xi_0]+B[w-nJ\xi_0]\}/H^2\right).
\]
Write \(\Omega_m\) for the triples with \(m\xi=0\), \(Z_m=\sum_{\Omega_m}g\), and \(\mu_m=g/Z_m\) there. All are defined using the same representatives and the same two physical vectors. If \(m=3m'\), \(\Omega_{m'}\) is exactly the part of \(\Omega_m\) with \(u=m\xi_0\equiv(0,0)\bmod3\). In scaled coordinates \(X=mv-Tu,\ Y=mw-nJu\), this condition is \(3\mid X,Y\) coordinatewise. Both scaled vectors divide by three in passing to \(m'\), while the physical triple stays unchanged. The remaining centers have exact additive order \(m\). Their raw mass is \(\Delta_m=Z_m-Z_{m'}\), and their normalized law is denoted \(\nu_m\) for \(m\ge3\). [Scaled graph and complete-period sampling cost](correlated-ternary-shifts-of-gaussian-determinant-pairs.md)

Start with \(V_1\sim\mu_1\). At each higher period \(m\), draw a fresh independent \(U_m\sim\mu_m\). If its center has exact order \(m\), put \(V_m=U_m\). Otherwise put \(V_m=V_{m'}\). Indeed the restriction of \(\mu_m\) to the old support is exactly \((Z_{m'}/Z_m)\mu_{m'}\). Induction gives every required marginal. For any two levels \(i<j\), the triples at \(3^i,3^j\) coincide exactly when no intervening replacement occurs, since each replacement strictly increases the order of the center. The independent tests give probability \(Z_{3^i}/Z_{3^j}\) of coincidence. On the smaller support the pointwise smaller density is that of the larger period. Thus the sum of the pointwise minima is precisely this coincidence probability, proving simultaneous pairwise maximality. Starting with a fine sample one can also take a single downward step by keeping it on the old support and drawing an independent coarse sample otherwise.

No partition function is needed for these transitions. The expected bit cost for the whole sequence through \(m\) is \(O_R((1+m^2\lambda/H^2)\operatorname{poly}(L))\), by summing the complete-period bounds over \(O(L)\) levels. At one step the change flag has probability exactly \(\Delta_m/Z_m\). Given a change, the fine triple has law \(\nu_m\) and the previous triple has its independent coarse law.

## Mixing affine Gaussian pieces at arbitrarily small raw mass

For any fixed period the sample can be represented by
\[
      Y\equiv JTX\pmod m,\qquad n\mid\ell(X)\ell(Y),\qquad
      E(X,Y)=\{B[X]+B[Y]\}/(mH)^2 .
\]
The weight is \(e^{-\pi E}\). The inverse map recovers \(u=-T^{-1}X\bmod m\), then \(v,w\) by exact division. A new center means \(X\bmod3\ne(0,0)\). Call a pair an endpoint when \(X\in\Lambda_n\) or \(Y\in\Lambda_n\). To sample **only endpoints at new centers**, use the two known rectangles \(\Lambda_n\times\mathbb Z^2,\ \mathbb Z^2\times\Lambda_n\), the graph congruence, and each of the eight nonzero residues of \(X\bmod3\). For **all pairs at new centers** given the factors, also use \(\Lambda_p\times\Lambda_q,\ \Lambda_q\times\Lambda_p\). These four rectangles cover the entire modular event. On either scaled axis, \(X=0\) or \(Y=0\) forces \(X\equiv0\bmod3\). These axes contribute zero to the new-center law. Nonzero endpoints remain.

Each listed system of linear congruences gives either an empty set, detected exactly by integer normal form, or a full-rank affine lattice in four coordinates. Discard empty pieces before forming probabilities. If the entire union is empty, report that fact. For \(m\ge3\), invertibility of \(T\bmod 3\) lets \(X=Tk\) attain each new residue. An integral lift of \(Y\) on the graph then witnesses nonemptiness. At period one there is no new-center step.

Index the remaining pieces by \(i\). In integer coefficient coordinates \(x\in\mathbb Z^4\) of piece \(i\) its energy is \(E_i(x)=Q_i[x-a_i]\). The physical Gram has a common positive scalar times a rational matrix, so all these Grams have the same scalar. Compute \(d_i=\min_x E_i(x)\), a nearest site in each parity coset, and \(d_*=\min_i d_i\) using fixed-rank closest-vector search. Write \(\Theta_i=\sum_z e^{-\pi Q_i[z]}\). Choose \(i\) with weights
\[
                     \Theta_i\exp[-\pi(d_i-d_*)].
\]
The sum is at least one and at most \(2^{\operatorname{poly}(L)}\) in this family. The differences of minima are obtained by subtracting exact rationals before applying the common scalar. Thus the categorical draw uses absolute approximations to the displayed weights and a lazy uniform binary number. Precision polynomial in \(L\) and the additional comparison bits suffices even when \(e^{-\pi d_*}\) is extremely small.

Within the chosen piece select a parity coset uniformly, take its nearest site \(a_0\in\mathbb Z^4\), draw \(z\) from the centered \(Q_i\)-Gaussian, and set \(x=a_0+2z\). Retain with probability \(e^{-\pi(E_i(x)-d_i-Q_i[z])}\). The bound follows because \(E_i(x)\ge E_i(a_0)\) and their average is \(E_i(a_0+z)+Q_i[z]\ge d_i+Q_i[z]\). Each accepted site in this piece receives mass \(e^{-\pi(E_i(x)-d_i)}/(16\Theta_i)\) per attempt in the piece. Its total is at least \(1/16\) by pairing opposite \(z\)'s about a global nearest site, using \(\cosh t\ge1\). Including the categorical weights now gives every site in every piece the same multiple of \(e^{-\pi(E_i(x)-d_*)}\). Finally retain with reciprocal of the number of covering pieces, computed by testing the rectangles and the residue. This multiplicity is at most four. Restart the entire attempt on rejection. The resulting union draw is exact and has polynomial expected bit cost, including tiny-mass cases. All comparisons use absolute precision after the indicated common rescaling. [Parity proposals, centered theta evaluation and fixed-rank closest vectors](paired-period-centers-of-the-semiprime-determinant-gaussian.md)

## A flag with input-dependent success probability

Without factors one can still draw \(\nu_m\) on a flagged branch. Give each dyadic \(D=1,2,4,\ldots\le C_RH\) probability \(1/(2D)\), with a sufficiently large effective upper cutoff covering \(\lambda\). Return failure on the leftover probability. In a chosen bin run the translated horizontal-row search in the box of radius \(2D\). It costs \(O_R((1+D)\operatorname{poly}(L))\) and finds a factor whenever \(D\le\lambda<2D\). Return failure on a miss. On a split compute both prime-lattice minima by Gauss reduction and return failure unless the bin is correct. Only the correct bin runs the factored union sampler above. Bounded small inputs can be split directly. [Row search, exact bin check and bit cost](primitive-direction-lengths-in-a-gaussian-determinant-sampler.md)

For \(D_*=2^{\lfloor\log_2\lambda\rfloor}\) the success probability is exactly \(1/(2D_*)\). Conditional on this flag the returned triple has law \(\nu_m\). Before conditioning, the expected search cost is polynomial since each bin contributes \(O_R(\operatorname{poly}(L))\). Repeating to obtain the first success costs \(O_R((1+\lambda)\operatorname{poly}(L))\) in expectation. This flag and the maximal-coupling change flag have different probabilities.

## How much mass has a new center?

Write \(h=H/\lambda\gg_R1\). The endpoint mass at new centers is at most
\[
                     C_R H^2\exp[-c_R H^2/m^2].                    \tag{1}
\]
Indeed a nonzero site in \(\Lambda_n=T\mathbb Z^2\) has length \(\gg\sqrt n\). Extract half the exponent from its Gaussian at width \(mH\le\sqrt n\), and bound its remaining Gaussian sum by a constant. For fixed endpoint the unrestricted partner lies in a coset of \(m\mathbb Z^2\), of mass \(O(H^2)\), also in reverse since \(JT\bmod m\) is invertible.

For each proper orientation \(r,s\), where \(\{r,s\}=\{p,q\}\), use \(Z=TX/r,\ Y\in\Lambda_s\) and a reduced basis \(P=[e,f]\) of \(\Lambda_s\) with \(|e|=\lambda_s\asymp_R\lambda\). Write \(Z=Pz,\ Y=Py\). Here \(y\equiv rP^{-1}JPz\bmod m\), whose lower-left coefficient is a unit by primitivity of \(e\) and anisotropy of the sum of two squares modulo three. It follows that \(X\equiv0\bmod3\) exactly when \(z_2\equiv y_2\equiv0\bmod3\). For fixed \(z_2,y_2\), each first coordinate has a single residue modulo \(m\). Its Gaussian sum has upper bound \(C_R h\). There are also \(\gg_R h\) lifts within \(C_RmH/|e|\) of the shear-adjusted center after the endpoint exclusion. Take the fixed constant large enough to allow at least two extra consecutive lifts. The exclusion \(X\in\Lambda_n\) amounts to \(Z\in s\mathbb Z^2\), testing at most one lift since \(e\ne0\bmod s\). Likewise \(Y\in\Lambda_n\) excludes at most one since \(\ell(e)\) is a unit modulo \(r\). The number of consecutive lifts tested is \(O_R(1+h)\), smaller than both primes for sufficiently large \(n\).

The transverse Gaussian width in both second coordinates is \(\asymp_R a\) for \(a=m/h\), since successive basis lines are spaced \(s/\lambda_s\). If \(a\ge1\), choose \(|z_2|,|y_2|\le C_R a\) with at least one coordinate nonzero modulo three. There are \(\gg_R a^2\) choices with Gaussian loss bounded by a constant. Together with the ordinary Gaussian upper bound this gives proper mass \(\asymp_R m^2\) at new centers. If \(a<1\), use \(z_2=1,y_2=0\) for the lower bound. For the upper sum the transverse Gaussian over all nonzero pairs, bounded by \(C_R e^{-c_R/a^2}\). The new-center proper mass in that case lies between
\[
              c_R h^2 e^{-C_R(h/m)^2}
                     \quad\hbox{and}\quad C_R h^2 e^{-c_R(h/m)^2}.   \tag{2}
\]
In particular \(\Delta_m=O_R(m^2)\) in both regimes. A miss in a sufficiently large fixed-radius search certifies \(\lambda>K_R\), with \(K_R\) large enough that \(C_R/K_R^2\) in the lower exponent of (2) is below half the decay constant of (1). Equations (1) and (2), and the lower bound for \(a\ge1\), give endpoint probability under \(\nu_m\) at most \(C_R H^2\exp(-c'_R H^2/m^2)\). For \(m\le\sqrt H\) a draw from this normalized law then exposes a proper gcd with probability \(1-\exp(-\Omega_R(H))\). The exact endpoint-only draw remains available even in this regime.

## A nonzero affine center with constant acceptance

For the affine graph \(Y\equiv JTX+c\bmod m\), the complete-period sampler also has normalizer \(\asymp_R H^2\) uniformly in \(c\). The slice \(Y=0\) fixes \(X\equiv-(JT)^{-1}c\bmod m\), hence fixes the single center \(u_*=(nJ)^{-1}c\bmod m\). All \(X\)'s in that residue qualify and their Gaussian mass is \(\asymp H^2\). Thus conditioning this sampler on the single named center \(u_*\) costs a constant expected number of draws. If \(c\ne0\bmod3\), the named center is primitive. One may realize any specified primitive \(u_*\) by choosing \(c=nJu_*\) and translating the second center numerator by \(Tf=-nJu_*\), with \(f=-TJu_*\). At the selected center the physical centers are exactly \((Tu_*/m,0)\). The full sampler's expected cost, polynomial throughout \(m\le\sqrt H\), applies. Here it is the centered second operand that supplies the lower bound for the selected center.
