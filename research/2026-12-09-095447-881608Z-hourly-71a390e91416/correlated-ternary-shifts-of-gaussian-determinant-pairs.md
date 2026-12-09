# Correlated ternary shifts of Gaussian determinant pairs

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with \(R\) fixed. Put \(H=n^{1/4}\) and let \(m=3^b\le H\) be a supplied positive power of three, allowing \(m=1\). Assume \(3\nmid n\); otherwise gcd with 3 gives a factor. We give an exact sampler for a joint law on \(m^2\) paired shifts and their two vectors. The expected bit cost on the given input is
\[
                  O_R\bigl((1+m^2\lambda/H^2)\operatorname{poly}(L)\bigr),
\]
where \(L\) is the input bit length and \(\lambda\le C_R H\) is a shortest-vector length defined below. In particular \(m\le n^{1/8}\) gives polynomial expected time for every input in the stated class. The probability of a pair giving complementary proper gcds is bounded above and below by positive \(R\)-dependent constants times \(\lambda^{-2}+m^2/H^2\). This is the joint law weighted by the raw Gaussian masses at the shifts. [The unshifted determinant sampler](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

## The paired shifts and their integer representation

Set \(M=4\lceil\sqrt n/4\rceil,\ \ell(x,y)=x+My\), and
\[
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\qquad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 B=\frac{I+T^{\mathsf T}T/n}{\sqrt{\det(I+T^{\mathsf T}T/n)}}.
\]
The positive metric \(B\) is uniformly comparable to the Euclidean metric, \(\det B=1\), \(T^2=nI\), and \(B[Tv]=nB[v]\) for \(B[v]=v^{\mathsf T}Bv\). For \(u\in\{0,\ldots,m-1\}^2\), use centers \(Tu/m,\ nJu/m\) at width \(H\). Give each \((u,v,w)\), \(v,w\in\mathbb Z^2,\ n\mid\det(Tv,w)\), weight
\[
       \exp\bigl(-\pi(B[v-Tu/m]+B[w-nJu/m])/H^2\bigr).
\]
The choice of the quarter-turn \(J\) will control the weights uniformly even on skew prime lattices.

Put \(X=mv-Tu,\ Y=mw-nJu,\ W=mH\). This is a bijection to the centered integer pairs satisfying
\[
     Y\equiv JT X\pmod m,\qquad n\mid\ell(X)\ell(Y).                \tag{1}
\]
The new weight is \(\exp(-\pi(B[X]+B[Y])/W^2)\). Indeed \(JT^2=nJ\), and \(T\) has determinant \(-n\), a unit modulo \(m\), so \(X\) determines the unique \(u\) and then the two original vectors are obtained by division. Also \(\det(Tv,w)=nv_2w_2-\ell(v)\ell(w)\) and \(\ell(Tu)=nu_2\). Both shift numerators have labels zero modulo \(n\). Thus \(\gcd(\ell(X),n)=\gcd(\ell(v),n)\) and likewise for \(Y,w\).

For \(d\mid n\) let \(\Lambda_d=\{X:d\mid\ell(X)\}\). It has index \(d\), and \(\Lambda_n=T\mathbb Z^2\). For \(r=p,q\) let \(\lambda_r\) be the shortest nonzero Euclidean length in \(\Lambda_r\), and write \(\lambda=\min(\lambda_p,\lambda_q)\). Gauss reduction gives \(\lambda_r^2\le2r\). With \(s=n/r\), \(T\Lambda_r/r=\Lambda_s\) by inclusion and equal covolumes: \(TX/r\) is integral when \(X\in\Lambda_r\), and its label is \(sX_2\). The singular values of \(T\) are comparable to \(\sqrt n\), so \(\lambda_p\asymp_R\lambda_q\). The minimum of \(\Lambda_n\) is \(\gg\sqrt n\). For sufficiently large \(n\) at fixed \(R\), a shortest vector of either prime lattice has proper gcd and is primitive in \(\mathbb Z^2\): its length is less than \(r\), so dividing out its coordinate gcd stays in \(\Lambda_r\). Small inputs below an effective threshold may be split directly.

## A transverse coefficient that is a unit

Consider the ordered lattice of pairs \(X\in\Lambda_r,\ Y\in\Lambda_s,\ Y\equiv JT X\bmod m\), allowing both endpoint classes. Replace \(X\) by \(Z=TX/r\) and write \(Z=Pz,\ Y=Py\), where \(P=[u_1,u_2]\) is a Euclidean reduced basis of \(\Lambda_s\) with determinant \(s>0\). Here \(|u_1|=\lambda_s\), the perpendicular spacing of \(u_2\) from the first line is \(s/\lambda_s\), and the parallel shear has magnitude at most \(1/2\) in first-vector units. Modulo \(m\), the matrix \(P\) is invertible and the pair constraint becomes \(y=rCz\) with \(C=P^{-1}JP\). When \(m>1\),
\[
               C_{21}=\det(u_1,Ju_1)/s=|u_1|^2/s\pmod m
\]
is a unit. In fact \(u_1\) is primitive, and over \(\mathbb F_3\) a sum of two squares vanishes only if both coordinates vanish. Consequently for each fixed \(z_2,y_2\) there is just one residue for \(z_1\) and then one for \(y_1\). For \(m=1\) the same residue count is immediate.

The squared length of \(Pa\) is bounded below by an absolute constant times \(\lambda_s^2 a_1^2+(s/\lambda_s)^2 a_2^2\), by the shear bound and \(s/\lambda_s^2\ge\sqrt3/2\) for a Gauss-reduced basis. Also \(B[X]=(r^2/n)B[Z]\). For each \(z_2,y_2\), sum the two first coordinates on their progressions of step \(m\), bounding each shifted Gaussian sum by \(C_R(1+W/(m\lambda_s))\). Then sum the second coordinates over all integers, obtaining two factors \(C_R(1+W\lambda_s/s)\). The full ordered mass, before excluding either endpoint, is therefore bounded by
\[
       C_R(1+H/\lambda)^2(1+m\lambda/H)^2
                       \le C'_R\bigl((H/\lambda)^2+m^2\bigr).       \tag{2}
\]
This proof counts residues without computing the unknown prime basis. Only a branch that has actually found the factors will use that basis for sampling.

## Affine offsets and proper mass

The same sampler and probability bound hold for \(Y\equiv JT X+c\bmod m\) with any supplied offset \(c\). Replace the second center numerator \(nJu\) by \(nJu+Tf\), where \(Tf\equiv-c\bmod m\). Its label is still zero modulo \(n\). The basis proof just adds \(P^{-1}c\) to \(rCz\); the progression bounds are uniform in these shifts.

For a lower bound put \(h=H/\lambda\gg_R1\). Choose \(z_2,y_2\) independently of absolute value at most \(W|u_1|/s\), giving \(\asymp_R(1+m/h)\) choices each. Solve for the first-coordinate residues. In each take all lifts satisfying \(|z_1+\mu z_2|,\ |y_1+\mu y_2|\le C_R W/|u_1|\), with \(\mu\) the parallel shear. A fixed sufficiently large constant gives at least \(2+c_R h\) lifts and at most \(C'_R(1+h)\) per interval, fewer than either prime for large \(n\).

The exclusion \(X\in\Lambda_n\) is equivalent to \(Z\in s\mathbb Z^2\), since \(X=TZ/s\) and \(\Lambda_n=T\mathbb Z^2\). As \(z_1\) advances by \(m\), the nonzero vector \(u_1\bmod s\) excludes at most one lift. Similarly \(Y\in\Lambda_n\) requires \(r\mid\ell(Y)\). The shortest vector \(u_1\in\Lambda_s\) has proper label \(s\), so \(\ell(u_1)\) is a unit modulo \(r\) and at most one \(y_1\) lift is excluded. These exclusions act independently once the first-coordinate residues and second coordinates have been fixed. All remaining pairs have both lengths \(O_R(W)\), hence weight \(\gg_R1\). Together with (2) this gives mass in each proper orientation
\[
         \asymp_R(1+h)^2(1+m/h)^2\asymp_R h^2+m^2.                 \tag{3}
\]
The endpoint part consists of \(X\in\Lambda_n\) or \(Y\in\Lambda_n\), subject to the affine graph congruence. Its mass is \(O_R(H^2)\). At width \(W\le\sqrt n\) the mass of \(\Lambda_n\) is \(O(1)\), and the partner vector in a coset of \(m\mathbb Z^2\) has mass \(O(H^2)\). The reverse congruence uses invertibility of \(JT\bmod m\). The slice \(X=0,\ Y\equiv c\bmod m\) has mass \(\gg H^2\) uniformly in \(c\), by counting points of length \(O(W)\) in the coset. Thus the full normalizer is \(\asymp_R H^2\); division in (3) proves the probability bound.

## Sampling the whole affine graph

Use a finite mixture as in the unshifted proof. Give each program a public upper bound on mass, choose proportionally to the bounds, and allocate its raw weights divided by its own bound. Restart on rejection. For the two endpoint programs choose bounds \(C_R H^2\), use their respective affine graph lattices, and split the overlap by a fair coin. For powers of two \(D\le H/m\) allocate \(C_R H^2/D^2\) per orientation to the domain \(D\le\lambda<2D,\ \lambda\le H/m\). To test this domain, search for a factor in \(O_R((1+D)\operatorname{poly}(L))\) bit time. Each horizontal row of the box \(|x|,|y|<2D\) needs only \(O_R(1)\) monic approximate-divisor tests to find the contacts of \(x+My\) with the primes. A shortest vector in the bin guarantees a proper contact. With a split, compute the two squared shortest lengths by Gauss reduction and test the domain. Without a split, reject. [Horizontal-row search and its uniform bit bound](primitive-direction-lengths-in-a-gaussian-determinant-sampler.md)

For \(\lambda>H/m\) allocate \(C_Rm^2\) per orientation. Search with doubling radii until a factor is obtained, at total cost \(O_R((1+\lambda)\operatorname{poly}(L))\). Check the domain. On a correct proper branch construct the rank-four affine lattice of that orientation using the factors and linear congruences. Bound its mass by (2) and reject any point in either endpoint class. On each correct branch, including endpoint branches, draw a Gaussian on the known rank-four affine lattice. An independent coin of probability equal to its mass divided by the program bound supplies the raw weights. All constants are effective from the reduced-basis inequalities and the one-dimensional Gaussian integral and tail bounds. The bounds may be rounded upwards to dyadics within a factor two.

Known-lattice calculations on a shifted coset take polynomial written time for fine absolute approximation and polynomial expected written time for an exact draw in fixed rank. For absolute evaluation the short-direction Poisson estimate is uniform in the shift, and sparse-leaf enumeration uses a shifted ball. For an exact draw find a closest site to the center in each parity coset, propose from that site plus twice a centered lattice Gaussian, and use the parallelogram identity to obtain a lower acceptance bound of \(2^{-4}\). Normal forms give bases and representatives of polynomial bit length. The Gram is rational up to a common scale whose square is rational. Computing coset masses to successive absolute precision and comparing to lazy uniform bits implements the retention coins in polynomial expected work. [Fixed-rank Gaussian and parity-coset algorithms](paired-period-centers-of-the-semiprime-determinant-gaussian.md)

The bounds sum to \(O_R(H^2)\), so the endpoint slice ensures constant success. A \(D\)-program costs \(O_R(D\operatorname{poly}(L))\) when entered with probability \(O_R(D^{-2})\). The large-length programs cost \(O_R((1+\lambda)\operatorname{poly}(L))\) with probability \(O_R(m^2/H^2)\). This proves the expected-work bound, including trials which find a factor and reject.

## Which centers give integer collinearity

For zero offset, if \(\det(TX,Y)=0\) and both vectors are nonzero, write \(TX=i u,\ Y=j u\) on a primitive integer direction. The graph congruence gives \(ju\equiv iJu\bmod m\). Since \(\det(u,Ju)=|u|^2\) is a ternary unit, \(m\mid i,j\), hence \(m\mid X,Y\) coordinatewise. If either vector is zero the same conclusion follows directly from the congruence. Conversely \(X=mv,\ Y=mw\) satisfies the graph automatically, and \(\det(TX,Y)=0\) precisely when \(\det(Tv,w)=0\). Thus requiring integer equality in the scaled coordinates selects the single center \(u=0\) and recovers the original equality law there. Other centers contribute through nonzero multiples of \(n\). At \(m\le n^{1/8}\) the pooled modular law is acquired in polynomial expected time. Normalization on a particular useful subset of its centers requires a separate operation.

## Conditioning on a nonzero center digit

Assume \(3\le m\le H\), zero offset, and use the modular constraint. After a gcd search in a fixed-radius box depending only on \(R\), a normalized draw conditional on \(u\ne0\bmod3\) gives a factor with probability at least \(c_R>0\), uniformly over these periods. This also holds for one prescribed nonzero class modulo 3, or for the larger event \(u\ne0\bmod m\).

In an ordered proper lattice put \(h=H/\lambda,\ U=H/m,\ t=m/h=\lambda/U\). The map from \(z\bmod3\) to \((z_2,y_2)\bmod3\) is invertible since \(rC_{21}\) is a unit. Also \(z\bmod3\) and the center \(u\bmod3\) are related by an invertible map. Thus prescribing one nonzero center digit specifies just one pair of residues for the transverse coordinates. If \(t\ge1\), intervals of radius \(C_R t\) contain \(\gg_R t\) integers of each prescribed residue. Use those \(\gg_R t^2\) pairs in the lower-bound proof of (3). The lengths remain \(O_R(W)\) and the two longitudinal choices give \(\gg_R h^2\) proper pairs per transverse pair. The raw proper mass on that center digit is therefore \(\gg_R m^2\).

If \(t<1\), take bounded representatives for the two transverse residues in \(\{-1,0,1\}\). The longitudinal choices in (3) still give \(\gg_R h^2\) proper pairs after endpoint exclusions. Each transverse contribution to squared length divided by \(W^2\) is now \(O_R(t^{-2})\), giving proper mass at least \(c_R h^2 e^{-C_R/t^2}\).

For a nonzero center modulo \(m\), neither \(X\) nor \(Y\) is zero. On the union of all these centers, endpoint mass is \(O_R(H^2 e^{-c U^2})\): a nonzero vector in \(\Lambda_n=T\mathbb Z^2\) at width \(W\) has total Gaussian weight \(O(e^{-c n/W^2})\), while its graph partner contributes at most \(CH^2\). When \(t\ge1\) the ratio of endpoint to proper mass on each of the specified menus is \(O_R(U^2e^{-cU^2})\). When \(t<1\), a fixed-radius pretest can ensure that a miss gives \(\lambda^2>2C_R/c\). The ratio is then \(O_R(\lambda^2e^{-cU^2/2})=O_R(U^2e^{-cU^2/2})\) since \(\lambda<U\). Both bounds are finite uniformly for \(U\ge1\) and tend to zero as \(H/m\) grows. This proves the factor probability for the restricted laws. The polynomial expected sampler at \(m\le n^{1/8}\) produces the full menu. Its cost after conditioning depends on the mass retained.
