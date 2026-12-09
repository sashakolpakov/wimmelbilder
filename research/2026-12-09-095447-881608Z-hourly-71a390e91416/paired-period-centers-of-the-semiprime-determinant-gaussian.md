# Paired period centers of a determinant Gaussian at a semiprime

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\) and fixed \(R\). Write \(H=n^{1/4}\), \(L=\lceil\log_2(2n)\rceil\). Summing over three public pairs of half-period centers gives Gaussian mass at least \(c_R>0\). In their pooled modular law a draw gives a proper factor with probability \(1-\exp(-\Omega_R(\sqrt n))\). The half-period restriction is an ordinary parity condition on the centered law at twice the width. At higher periods there are two constructive operations. One samples the full paired menu at the stated quarter-scale periods, including its zero class. The other gives an exact coin for an entire residue class of centers at periods given in binary and samples their coarse residue marginal. The latter coin can have polynomial expected bit cost even when a fine deterministic reading of its probability would give the factors. The paired half-period construction arose in joint discussion.

Use the matrices and linear form
\[
 M=4\lceil\sqrt n/4\rceil,\qquad T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},
 \quad B_0=I+T^{\mathsf T}T/n,\quad B=B_0/\sqrt{\det B_0},\quad \ell(x,y)=x+My .
\]
Thus \(T^2=nI\), \(\det B=1\), \(B[Tx]=nB[x]\), where \(B[x]=x^{\mathsf T}Bx\). Both singular values of \(T\) are comparable to \(\sqrt n\), and \(B\) and its inverse have bounded eigenvalues. For \(d\mid n\) put \(\Lambda_d=\{x\in\mathbb Z^2:d\mid\ell(x)\}\). Its index is \(d\), and \(T\mathbb Z^2=\Lambda_n\). Write \(W_s(x)=\exp(-\pi B[x]/s^2)\). The modular condition \(n\mid\det(Tv,w)\) is exactly \(n\mid\ell(v)\ell(w)\). We call a pair an endpoint if \(v\in\Lambda_n\) or \(w\in\Lambda_n\). Every other modular survivor gives complementary proper gcds. [The centered law and its sampler](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

## The center change and three half-periods

For any positive integer \(m\) coprime to \(n\), take \(u\in(\mathbb Z/m)^2\) with canonical representatives. The two centers are \(Tu/m,T^2u/m\). Sum \(W_H(v-Tu/m)W_H(w-T^2u/m)\) over the modular survivors and then over the requested values of \(u\). All classes have the same raw coefficient. Changing representatives translates the two physical sites by vectors of \(\Lambda_n\). The integral change
\[
                  X=mv-Tu,\qquad Y=mw-T^2u
\]
is a bijection from the full menu onto
\[
       n\mid\ell(X)\ell(Y),\qquad Y\equiv TX\pmod m.                  \tag{1}
\]
Indeed \(u=-T^{-1}X\bmod m\), the two inverse divisions are exact, and the two linear labels are multiplied by the unit \(m\bmod n\). The resulting weight is \(W_{mH}(X)W_{mH}(Y)\). In particular, when \(m=2\) and the zero center is deleted, the ordinary residues are exactly \((X,Y)\equiv(e,Te)\bmod2\) for the three nonzero \(e\in\mathbb F_2^2\).

A shortest nonzero \(v_0\in\Lambda_p\) has length \(O_R(H)\) by planar reduction. For large \(n\) it is shorter than \(p\) and than any nonzero vector of \(\Lambda_n\). It is primitive in \(\mathbb Z^2\), since its coordinate gcd is less than \(p\) and could otherwise be divided out in \(\Lambda_p\). The vector \(w_0=Tv_0/p\) is integral with length \(O_R(H)\). Its label is \(q(v_0)_2\), with \(0<|(v_0)_2|<p\) since every nonzero horizontal vector of \(\Lambda_p\) has length at least \(p\). Thus the gcds of the two labels with \(n\) are \(p,q\). At \(m=2\), \(X=v_0,Y=w_0\) is in a nonzero parity class in (1), giving weight at least \(c_R\). More generally at any \(m\ge2\) take \(X=v_0,Y=jw_0\), where \(1\le j\le m\) and \(j\equiv p\pmod m\). The weight is still at least \(c_R\), and \(u\bmod m\) is primitive, meaning its two coordinates and \(m\) have gcd one. In the subpower range below \(j<p<q\) for large \(n\), so these two labels remain proper there.

For \(u\ne0\) both centers are at Euclidean distance at least \(c\sqrt n/m\) from \(\Lambda_n\). For the first center use \(Tu/m=T(u/m)\), and for the second use \(T(Tu/m)\) with \(Tu\ne0\bmod m\). The \(\Lambda_n\) mass for either center is a sum over \(z\in\mathbb Z^2\) of \(\exp(-\pi H^2 B[z-r/m])\) with nonzero \(r\bmod m\). Extracting half the exponent gives an upper bound \(C\exp(-cH^2/m^2)\) uniformly in the shift. The remaining half-Gaussian sum is bounded since \(H\ge1\). The unrestricted operand has shifted mass at most \(CH^2\). The total endpoint contribution from any set of nonzero centers is consequently at most
\[
                      C m^2 H^2\exp(-cH^2/m^2).                         \tag{2}
\]
Together with the witness this proves the asserted success for the three half-periods. For \(m=n^{o(1)}\), the same argument gives failure at most \(\exp(-n^{1/2-o(1)})\) upon conditioning on primitive centers. All statements about factor recovery are for the stated balanced semiprimes. Bounded exceptions depending on \(R\) can be handled by trial division.

Even a single supplied nonzero half-period suffices if its normalized law can be sampled even when its raw mass is small. First test all nonzero vectors of norm at most a sufficiently large constant \(K_R\) by gcd. If these tests miss, each proper lattice has shortest length \(\lambda_r>K_R\) for large \(n\). A Gauss-reduced basis of \(\Lambda_r\) has second length at most \(r/\lambda_r+\lambda_r\), and \(\lambda_r^2\le2r\). Its covering radius is at most \(C_R\sqrt n/K_R\). Select nearest sites in \(\Lambda_p,\Lambda_q\) to the two given centers. Their pair contributes at least \(\exp(-C_R' H^2/K_R^2)\). The single-center endpoint bound is \(CH^2\exp(-cH^2/4)\). Taking \(K_R\) sufficiently large shows that a draw from this normalized law splits with probability \(1-\exp(-\Omega_R(H^2))\). The three-class pooled result also supplies the constant lower bound on the raw mass.

## Supplied factors and the full pooled sampler

With the factors, the modular survivors are the union of the four Cartesian products with indices
\[
                       (n,1),\ (1,n),\ (p,q),\ (q,p).                  \tag{3}
\]
For the three half-periods use (1) and each of the three residues \(X=e\bmod 2\). For a fixed rectangle in (3), these conditions are affine linear congruences in four integer coordinates. A basis and translate follow by integer linear algebra. Compute the mass of each of the twelve affine lattices, choose proportionally, draw from its Gaussian, and accept the reciprocal of the number of covering rectangles at that point. Multiplicity is at most four, giving the normalized law in constant expected attempts. Inclusion and exclusion of the four rectangles with their intersections similarly evaluates the actual raw mass to additive \(2^{-b}\) in polynomial bit work. The same procedure uses one lattice per rectangle for the full menu at period \(m\), and at most \(t^2-1\) per rectangle for a primitive-center menu of prime-power period \(m=t^a\) by prescribing nonzero \(X\bmod t\). Thus the latter inventory is constant for binary powers and fixed odd prime bases.

For the pooled half-periods and the primitive prime-power menus, the total raw mass is at least \(c_R\) by the primitive witness. All masses are bounded by \(C(1+mH)^4\) by dropping the congruences in (1). Absolute fixed-rank Gaussian evaluation extends to a supplied affine center. Apply short-direction Poisson with uniform relative fiber error, then enumerate in the reduced projected lattice within radius \(O(\sqrt{b+\operatorname{poly}(L+\log m)})\) of the given center at a sparse leaf. Determinant and eigenvalue bounds and a product Gaussian bound at half the Gram give the absolute tail guard just as in the centered computation. Interval approximations of the finite categorical CDF compared to lazy uniform bits give exact choices. Charge the written inventory and \(O(\log(2+t))\) extra bits for its boundaries. [Fixed-rank Gaussian evaluation and centered sampling](gaussian-determinant-frequencies-and-the-semiprime-projection.md)

An exact draw from each shifted Gaussian also has polynomial expected bit cost uniformly in its shift. In coefficient coordinates let \(E(x)=Q[x-a]\) for the supplied positive definite Gram \(Q\), and compute the nearest site \(m_r\) to \(a\) in every parity coset of the coefficient lattice, with \(\rho^2=\min_r E(m_r)\). These are fixed-rank closest-vector computations in rational quadratic geometry up to a common scalar. Propose \(r\) uniformly and \(x=m_r+2z\) with \(z\) a centered Gaussian of Gram \(Q\). For fixed-rank closest-vector search in an LLL basis, nearest-plane rounding gives a radius at most a rank-dependent constant times the last Gram–Schmidt length, because all earlier lengths are at most a rank-dependent multiple of the last. Enumerate the bounded number of admissible last coefficients and compute the closest prefix recursively. The common Gram scale does not affect the minimizer. The midpoint used in the acceptance inequality belongs to the coefficient lattice, so
\[
          E(x)\ge\tfrac12(E(x)+E(m_r))
             = E((x+m_r)/2)+Q[z]\ge\rho^2+Q[z].
\]
Accept with probability \(\exp(-\pi(E(x)-\rho^2-Q[z]))\). Pairing \(m_*+z,m_*-z\) about a global nearest site gives \(\sum_x e^{-\pi(E(x)-\rho^2)}\ge\sum_z e^{-\pi Q[z]}\) by \(\cosh t\ge1\). Acceptance is at least \(2^{-\operatorname{rank} Q}\). Subtract the rational squared lengths before applying the common scale, then use a lazy exponential coin. This argument only requires a centered Gaussian supplier and fixed-rank CVP.

Without the factors, the full pooled menu has a direct exact draw for \(1\le m\le H\). Use the centered native modular sampler at width \(mH\le\sqrt n\) and retain (1). The unrestricted native mass is \(O_R((mH)^2)\), whereas \(X=0,Y=mz\) alone contributes \(\asymp H^2\). With an available verified factoring routine of expected cost \(F(n)\), the expected bit cost is
\[
             O_R\!\left(m^2(1+m^2 F(n)/\sqrt n)\operatorname{poly}(L)\right). \tag{4}
\]
This jointly samples both sites and their center by the exact inverse change. Taking \(F(n)=n^{1/4}\operatorname{poly}(L)\) gives polynomial expected work at fixed \(m\) and subexponential quarter work for \(m=\exp(O(L^{1/4}(\log L)^{3/4}))\). This source includes the zero center.

## An exact aggregate coin and center marginal at large periods given in binary

Let \(k\mid m\), \(a\in(\mathbb Z/k)^2\), \(J=m/k\). Let \(A_a\) be the full raw modular weight at centers \(u=a\bmod k\), with \(J^2\) centers. Whenever
\[
                 H\min(1,J/n)\ge C\sqrt{b+L},                         \tag{5}
\]
the following approximation holds uniformly in \(a,k,m\), for a sufficiently large absolute \(C\):
\[
              A_a/J^2=4-2/p-2/q+1/n+O(2^{-b}).                         \tag{6}
\]
The fixed-rank proof also gives effective constants. For one rectangle \(\Lambda_r\times\Lambda_s\), expand the shifted Gaussian sums by Poisson. Upon division by \(J^2\) their contribution is \(H^4/(rs)\) times a dual Gaussian sum over
\[
 \xi\in\Lambda_r^*,\quad\eta\in\Lambda_s^*,\qquad T^{\mathsf T}\xi+n\eta\in J\mathbb Z^2 .
\]
The phase from the starting residue \(a\) has modulus one. Both terms in the congruence are integral vectors because \(\Lambda_n=T\mathbb Z^2\subset\Lambda_r,\Lambda_s\) and \(n\mathbb Z^2\subset\Lambda_s\). At a nonzero multiple of \(J\) the pair length is at least \(cJ/n\). At equality to zero, \(\xi=-T^{\mathsf T}\eta\) is a nonzero integer vector unless the pair is zero. Thus all nonzero dual pairs have length at least \(c\min(1,J/n)\). Packing disjoint balls of half this radius in real dimension four bounds the nonzero sum by \(C'\exp(-c'H^2\min(1,J/n)^2)\) when the scaled radius is at least one, using bounded eigenvalues of \(B^{-1}\). The zero mode corresponds to uniform linear labels modulo \(n\). Applying inclusion-exclusion over (3) and their intersections, each with prefactor at most \(H^4=n\), leaves \(H^4(2p-1)(2q-1)/n^2\) since the local pair count at a prime \(r\) is \(2r-1\). This proves (6). The bound on \(b\) in (5) also controls the nonzero dual points with exact equality.

In particular, take \(b=3L\) in (5). The probability \(A_a/(8J^2)\) lies in a public interval about \(1/2\) of radius \(C_R/\sqrt n\), by (6) and balance. For sufficiently large \(n\) this is a valid probability bounded below by a positive constant. To draw its exact Bernoulli coin, compare a uniform random binary real to an outward-rounded dyadic interval of that width. Decide directly outside the interval. Inside, factor \(n\) and use the rectangles to evaluate the true threshold to lazy absolute precision. For each rectangle and intersection impose \(X=-Ta\bmod k\) together with (1); these affine congruences give its whole contribution via a single Gaussian at width \(mH\). Dividing by \(8J^2\) needs only polynomial bit guards. Even conditional on the initial comparison landing inside, the number of extra comparison bits beyond \(O(L)\) has a geometric tail. The resulting expected cost is
\[
        (1+O_R(F(n)/\sqrt n))\operatorname{poly}(L+\log m).
\]
This is polynomial for the deterministic fourth-root factoring bound. Propose \(a\) uniformly and retain with this coin to obtain the exact normalized coarse residue of the center. The same rejection samples its restriction to any supplied set with an exact uniform proposal at its stated cost, since each individual acceptance probability is bounded below. Neither procedure lists its \(J^2\) underlying centers.

For \(b\ge L+5\) in (5), a deterministic evaluation of \(A_a/J^2\) sufficiently accurate to \(1/(8n)\) instead allows recovery of \(p+q\) by rounding \((4n+1-nA_a/J^2)/2\), increasing the absolute constant in (5) if needed. The exact aggregate coin and the exact coarse center sample have different precision contracts from this scalar evaluation and from a draw of the two operands on the primitive-center menu.
