# Exact Gaussian sampling with a determinant constraint at a semiprime modulus

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), with fixed \(R\). Set \(H_0=n^{1/4}\), and supply \(H_0\le H\le\sqrt n\) by its positive rational fourth power. At \(H=H_0\) one can draw an exact Gaussian pair of integer vectors conditioned on \(n\mid\det(Tv,w)\) in polynomial expected bit time, without the factorization of \(n\). One can also draw the law conditioned on the integer equality \(\det(Tv,w)=0\) at that cost. Both distributions include pairs with \(v=0\) or \(w=0\). After deleting those two axes from the equality law, a draw at \(H_0\) would give a factor with probability \(1-\exp(-\Omega_R(\sqrt n))\).

The two full laws at any of the stated widths take
\[
           O_R\bigl((1+H^2/n^{3/4})\operatorname{poly}(L)\bigr)
\]
expected bit operations, where \(L\) is the input bit length. For example the modular law costs polynomial expected time at \(H=\lceil n^{3/8}\rceil\), and a draw there gives a factor with probability at least \(c_R n^{-1/4}\). The algorithm controls the cost of finding a factor on every branch on which it needs one. These constructions were developed in joint discussion of the determinant projections. [Finite Fourier identities and fixed-rank Gaussian algorithms](gaussian-determinant-frequencies-and-the-semiprime-projection.md)

## Geometry and positive weights

Use \(M=4\lceil\sqrt n/4\rceil\), \(\ell(x,y)=x+My\), and
\[
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\quad
 B_0=I+T^{\mathsf T}T/n,\quad B=B_0/\sqrt{\det B_0}.
\]
Write \(B[v]=v^{\mathsf T}Bv,\ W(v)=\exp(-\pi B[v]/H^2)\), and give \((v,w)\) weight \(W(v)W(w)\). The eigenvalues of \(B\) and \(B^{-1}\) are bounded by absolute constants. Indeed \(T^2=nI\) and \(\|T\|=O(\sqrt n)\). Also \(B[Tv]=nB[v]\). For \(d\mid n\) let \(\Lambda_d=\{v:d\mid\ell(v)\}\) and \(E_d=\sum_{\Lambda_d}W(v)\). The determinant of \(\Lambda_d\) is \(d\). The identity \(\det(Tv,w)=nv_2w_2-\ell(v)\ell(w)\) gives the exact mass of the modular law
\[
     Z=2E_nE_1-E_n^2+2(E_p-E_n)(E_q-E_n).                       \tag{1}
\]
The last term consists of the pairs with complementary proper gcds with \(n\). All other pairs have at least one vector in \(\Lambda_n\). Since \(T\mathbb Z^2=\Lambda_n\) by inclusion and index, \(E_n\) is the ordinary lattice sum for \(B\) at width \(H/\sqrt n\), between 1 and an absolute constant. Also \(E_1\asymp H^2\).

For \(r=p,q\), let \(\lambda_r\) denote the shortest nonzero Euclidean length in \(\Lambda_r\), and put \(\lambda=\min(\lambda_p,\lambda_q)\). Planar lattice reduction gives \(\lambda_r\le C\sqrt r\le C_R H_0\). The shortest nonzero vector in \(\Lambda_n\) has length at least \(c\sqrt n\) by the inverse bound for \(T\). Thus, for sufficiently large \(n\) in terms of \(R\), a shortest vector of either proper lattice gives a factor by gcd. Bounded exceptions can be factored directly.

A reduced basis of \(\Lambda_r\) has first length \(\lambda_r\), with parallel lines spaced \(r/\lambda_r\). Summing along each line and then over lines gives
\[
 E_r\le C(1+H/\lambda_r)(1+H\lambda_r/r)
          \le C_R(H/\lambda_r+H^2/\sqrt n).
\]
The first inequality follows from \(B[v]\ge c|v|^2\) and the uniform bound \(C(1+H/d)\) for a shifted one-dimensional Gaussian on a progression of spacing \(d\). In the second use \(\lambda_r^2=O(r)\) and \(H\ge H_0\). Consequently
\[
       E_pE_q/H^2\le C_R(\lambda^{-2}+H^2/n),\qquad
                      cH^2\le Z\le C_R H^2.                       \tag{2}
\]
The lower bound includes the two physical axes, of weight \(2E_1-1\). For the upper use \(\lambda\ge1\) and \(H^2\le n\). Effective constants follow, for example, by bounding \(\|T\|/\sqrt n\) by 20 for \(n\ge9\), using the planar reduced-basis bound \(\lambda_r^2\le2r\), and using integral bounds for the one-dimensional Gaussian sums.

## Exact sampling with rare searches

Use a finite mixture of attempts. Give each program a public rational upper bound on its raw mass, choose it in proportion to that bound, and perform its acceptance test. Upward powers of two can replace the bounds involving \(H\), within a factor two. If the total of the bounds is \(A\), the successful output measure before normalization gives each eligible pair probability \(W(v)W(w)/A\).

* Use two programs of bound \(C_R H^2\) each for \(\Lambda_n\times\mathbb Z^2\) and its reversal. Draw the two known lattice Gaussians and retain with probability \(E_nE_1\) divided by the program bound. If both vectors belong to \(\Lambda_n\), use an additional fair coin. This counts the overlap exactly once.
* For powers of two \(D\ge1\) with \(D\le\sqrt n/H\), use a program of bound \(C_R H^2/D^2\). Its domain is \(D\le\lambda<2D\) and \(\lambda\le\sqrt n/H\). Once selected, list the \(O(D^2)\) integer vectors with \(0<|v|<2D\), testing \(\gcd(\ell(v),n)\). If the domain holds this reveals a factor. An empty search rejects. When a split is found, compute both shortest lengths by Gauss reduction and reject unless the domain holds.
* Use one more program of bound \(C_R H^4/n\) for \(\lambda>\sqrt n/H\). On this branch factor \(n\) by deterministic factorial-block search through \(\sqrt n\), at cost \(O(n^{1/4}\operatorname{poly}(L))\), then check the domain. [The block product and its bit cost](sampling-product-congruences-by-prime-size.md)

In either proper branch, given the factors and a valid domain, retain with probability \(2E_pE_q\) divided by its bound, valid by (2) with a sufficiently large \(C_R\). Pick one of the two orientations uniformly, draw independent Gaussians in the corresponding lattices, and reject if either vector is in \(\Lambda_n\). This contributes exactly the last term of (1). The searches and domain comparisons use squared lengths or rational powers.

For each known lattice the exact draw and the evaluation of \(E_d\) to absolute error \(2^{-b}\) take expected \(\operatorname{poly}(L)\) and deterministic \(\operatorname{poly}(b+L)\) bit time, respectively, by the companion's fixed-rank Gaussian algorithms. The rank is two here, with rational Gram up to a common scale whose square is rational. The masses, products and reciprocals of positive program bounds have \(O(L)\) bits before the binary point. Compare certified approximations of retention probabilities to a lazy uniform binary number. The chance of needing \(j\) additional bits is \(O(2^{-j})\), giving exact coins in polynomial expected work.

The sum of the bounds is \(O_R(H^2)\) by the geometric sum over \(D\), while (2) guarantees constant success. A \(D\)-program is entered with probability \(O_R(D^{-2})\); its \(O(D^2)\) gcd tests therefore cost only polynomial expected work per dyadic scale. The last program is entered with probability \(O_R(H^2/n)\). This proves the claimed total including its factorization. More generally, substituting a verified factoring routine of expected cost \(F(n)\) there costs \(O_R((H^2/n)F(n))\) in expectation. For the integer equality check \(\det(Tv,w)=0\) on each candidate. The physical axes still contribute \(2E_1-1\asymp H^2\), so acceptance remains bounded below. Neither full mass has to be supplied.

## Chance of a factor and the cost of deleting the axes

For the modular law, \(E_r-E_n\ge c_R H^2/r\) for both \(r=p,q\). Indeed Poisson summation on \(\Lambda_r\), with \(\det B=1\), gives \(E_r\ge H^2/r\) from the positive dual zero mode. If this last lower bound exceeds twice the absolute bound on \(E_n\), subtraction proves the estimate. Otherwise a shortest nonzero \(\Lambda_r\) vector is outside \(\Lambda_n\) and has weight at least \(\exp(-C_R H_0^2/H^2)\ge c_R\). Equations (1) and (2) give proper complementary labels with probability at least \(c_R H^2/n\).

At \(H=H_0\) the modular and integer-equality laws both give proper complementary labels with probability \(\asymp_R\lambda^{-2}\). The upper bound follows from (2), the axis mass and \(\lambda\le C_RH_0\). For a lower bound use a shortest vector \(v_0\) from the proper lattice attaining \(\lambda\), say \(\Lambda_r\), and write \(s=n/r\). It is primitive in \(\mathbb Z^2\): its length is less than \(r\), so its coordinate gcd is a unit modulo \(r\) and can be divided out in \(\Lambda_r\). Its label satisfies \(\gcd(\ell(v_0),n)=r\). Now \(w_0=Tv_0/r\) is an integer vector of length \(O_R(\lambda)\), with \(\gcd(\ell(w_0),n)=s\). Indeed \(\ell(w_0)=s(v_0)_2\); the second coordinate is nonzero and has absolute value less than \(r\), since a nonzero horizontal vector of \(\Lambda_r\) has length at least \(r\). Multiplying \(v_0,w_0\) independently by integers from 1 through \(\max(1,\lfloor H_0/\lambda\rfloor)\) gives \(\gg_R H_0^2/\lambda^2\) distinct proper pairs with exact determinant zero. For all sufficiently large \(n\) these multipliers are below both primes, and every pair has weight at least \(c_R\).

After deleting both physical axes at this width, a surviving pair outside the proper term of (1) must have a nonzero vector in \(\Lambda_n\). Its total mass is at most \(2(E_n-1)E_1=O(H_0^2e^{-c\sqrt n})\) by \(T\mathbb Z^2=\Lambda_n\) and Gaussian tails. The proper collinear mass just proved is at least \(c_R\). Thus even after requiring exact integer equality, almost every draw from the normalized law with both vectors nonzero would split \(n\). In the acquired full law the probability of reaching that restricted set is \(\asymp_R\lambda^{-2}\). A target-cost algorithm for its normalized distribution on all comparable semiprimes is still missing.
