# Three-coordinate projections of complementary determinant pairs

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), for fixed \(R\), and \(L=\lceil\log_2(2n)\rceil\). Set \(M=4\lceil\sqrt n/4\rceil\) and \(\ell(v)=v_1+Mv_2\) for \(v\in\mathbb Z^2\). In the modular determinant law \(n\mid\ell(v)\ell(w)\), call a pair complementary when the two label gcds with \(n\) are \(p,q\) in either order. A public primitive vector \(k=(k_v,k_w)\in\mathbb Z^4\) specifies the hidden direction. Complete it by integral column operations to a unimodular basis \([C\ k]\). Every integer pair is uniquely \(Cz+kt\) with \(z\in\mathbb Z^3,t\in\mathbb Z\). The three coordinates \(z\) are the quotient retained by the projection. [The modular determinant law](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

Write \(A=\ell(k_v), B=\ell(k_w)\), and assume \(\gcd(AB,n)=1\). At \(Cz=(v_0,w_0)\) write \(\alpha=\ell(v_0),\beta=\ell(w_0)\), and put
\[
 \Delta=B\alpha-A\beta,\qquad a=-\alpha/A,\quad b=-\beta/B\pmod n .
\]
The integer \(\Delta\) is independent of the representative on the fiber. There is a complementary pair on this fiber exactly when \(\gcd(\Delta,n)=1\). Indeed, at either input prime the affine labels vanish at \(a,b\) respectively. If the roots coincide there, complementarity is impossible. Otherwise let \(r\) satisfy \(r=a\bmod p,\ r=b\bmod q\). The other orientation has root \(s=a+b-r\bmod n\). These two classes are distinct, with \(\gcd(r-s,n)=1\). An actual \(t\) in either class exposes a factor by \(\gcd(t-a,n)\). In what follows use the unit fibers.

## Ordinary broad fibers

Give \((z,t)\) raw weight \(\mu(z)\exp(-\pi(t-\tau_z)^2/W^2)\) on the two classes, where \(W>0\) is fixed and \(\mu\) has a supplied normalized sampler supported on unit fibers. Use written rational centers and positive widths whose squares are rational, with their evaluation costs and the prior’s output bit lengths charged. Write \(S_z\) for the total of the one-dimensional Gaussian over the two roots. For \(W\ge n\sqrt L\), Poisson summation gives
\[
 \left|\frac{S_z}{2W/n}-1\right|
 \le 2\sum_{\nu\ge1}\exp(-\pi\nu^2 W^2/n^2)
 \le 2^{-2L}=\delta .
\]
Propose \(z\) from \(\mu\) and accept with probability \(S_z/[(2W/n)(1+\delta)]\). A uniform binary real below \((1-\delta)/(1+\delta)\) is always accepted. Only the remaining \(O(\delta)\) branch needs the factors of \(n\). There construct both CRT roots and evaluate the normalized Poisson series to lazy comparison precision. The factorization is charged even if this branch rejects. The additional expected bit work is polynomial in the input lengths, plus \(O(\delta F(n))\) for a verified routine of expected factoring cost \(F(n)\). Indeed acceptance is bounded below, and beyond \(O(L)\) bits the conditional comparison precision has a geometric tail. The deterministic fourth-root bound suffices. [Factoring cost used in the Gaussian sampler](sampling-gaussian-pairs-with-vanishing-determinant-on-a-semiprime.md)

For a physical Gaussian of Gram \(G>0\), center \(c\) and width \(H\), completing the square gives
\[
 \tau_z=\frac{k^{\mathsf T}G(c-Cz)}{k^{\mathsf T}Gk},\qquad
 W=\frac{H}{\sqrt{k^{\mathsf T}Gk}},\qquad
 E_\perp(z)=G[Cz-c]-\frac{(k^{\mathsf T}G(Cz-c))^2}{k^{\mathsf T}Gk}.
\]
Its public quotient weight is \(\exp(-\pi E_\perp(z)/H^2)\). In the usual physical metric \(G\) and \(G^{-1}\) have bounded eigenvalues. The unit-fiber proposal here is also paid at the stated broad widths. In Euclidean coordinates after applying \(G^{1/2}\), the quotient is the orthogonal projection of \(G^{1/2}\mathbb Z^4\) perpendicular to \(G^{1/2}k\). Its dual is \(G^{-1/2}\mathbb Z^4\) intersected with that perpendicular space, with minimum bounded below. Poisson on each coset modulo \(n\) in the quotient gives mass equal to its common zero mode times \(1+O(\exp(-cH^2/n^2))\) by fixed-rank packing. When \(W\ge n\sqrt L\), \(H/n\gg\sqrt L\). The linear form \(\Delta\) surjects modulo \(n\) on the quotient, since in the full lattice changing \((v_0)_1\) by one adds the unit \(B\). The unit fraction equals \(\varphi(n)/n\) up to the stated error and is bounded below. Draw the public rank-three shifted quotient Gaussian and reject nonunits. Rational Grams up to a single positive scale with rational square allow the fixed-rank algorithm. [Shifted Gaussian sampling](paired-period-centers-of-the-semiprime-determinant-gaussian.md)

## A shift prefix and the centered scalar

Take a positive written integer \(K\) and include all \(j=0,\ldots,K-1\) with raw weight \(\exp(-\pi(d-\tau_z)^2/W^2)\) on \(d=t-nj/K\). Retain \(j_0=j\bmod h\) for \(h\mid K\), and put \(J=K/h\). For a fixed root \(r\) and retained \(j_0\), the observable \(d\) visits every site of
\[
                 r-\frac{nj_0}{K}+\frac nJ\mathbb Z                  \tag{1}
\]
once. In fact write \(t=r+n l,\ j=j_0+h v\), \(0\le v<J\). Then \(Jl-v\) covers all integers once. The same holds for root \(s\).

If \(n\mid J\), the two cosets in (1) coincide with \(-nj_0/K+(n/J)\mathbb Z\), independently of the hidden roots. This gives a multiplicity of exactly two at every observable site. Over all prefixes the law at fixed \(z\) is just the shifted Gaussian on \(d=(n/K)b'\), \(b'\in\mathbb Z\), with \(j_0=-b'\bmod h\). Indeed \(K/n\) is an integer multiple of \(h\). This samples the exact triple \((z,j_0,d)\) given the normalized marginal for \(z\), at arbitrary positive width and with no enumeration of \(K\) or \(h\). For a fixed prescribed \(j_0\), use the single coset (1) and its corresponding marginal. The one-dimensional mass itself is finely computable by the ordinary shifted Gaussian sum. Neither physical operand is required for this projection.

The raw joint law for variable \(z\) weights its public prior by the corresponding theta mass in \(d\). This mass is constant, for example, when \(\tau_z\) is fixed or varies by periods of the relevant lattice. More generally a supplied sampler for the tilted marginal, or a proposal with priced normalization and retention, gives the joint draw at that additional cost. For the completed physical quadratic above and all prefixes, the public projected joint weight is simply the Gaussian at \(Cz+k(n/K)b'\) restricted to \(\gcd(\Delta(z),n)=1\). At very narrow widths one must price that restriction or otherwise acquire the marginal.

There is a converse for this exact observable. Since \(r-s\) is a unit modulo \(n\), the two cosets coincide only if \(n\mid J\). If \(\gcd(J,n)=1\), observing \(d,j_0\) reveals the selected root as
\[
                J^{-1}\bigl[J(d+nj_0/K)\bigr]\pmod n.
\]
A proper intermediate \(\gcd(J,n)\) itself splits the input. Thus this boundary for the shift-prefix calculation holds even at very small widths.

## Fine mass of a single ordinary fiber

Take \(k_v=k_w=(1,0)\), \(v_0=0,\ w_0=(-1,0)\), giving \(a=0,b=1\). Set \(K=1,\ \tau=1/2,\ W=n\lceil\sqrt L\rceil\). With \(\eta=\exp(-\pi W^2/n^2)\) and \(\theta=2\pi(r-1/2)/n\), the two roots \(r,1-r\) give
\[
          \frac{nS}{2W}
            =1+2\eta\cos\theta+2\sum_{\nu\ge2}\eta^{\nu^2}\cos(\nu\theta).
\]
After subtracting 1 and dividing by \(2\eta\), the remaining error in the first cosine is at most \(2\eta^3\). Here \(e^{-4\pi L}\le\eta\le e^{-\pi L}\). For example an absolute error \(2^{-40L}\) in the raw scalar \(S\) suffices to recover the first cosine to less than \(1/n^2\), including the higher modes. The distinct candidate cosines are \(\cos(2\pi(j+1/2)/n)\), \(j=0,\ldots,(n-1)/2\), in decreasing order. Adjacent gaps are at least \(2\sin^2(\pi/n)\ge8/n^2\), by the cosine difference identity. Binary search against the midpoints, evaluating to sufficiently small \(O(1/n^2)\) error, identifies the candidate in polynomial bit work. The two reflected residue labels \(r,1-r\) each give a proper gcd with \(n\). Thus a fine raw mass of this one ordinary fiber carries the factor even at the broad width where the exact three-coordinate marginal sampler is available.
