# Gaussian determinant frequencies and the semiprime projection

Let \(n=pq\) for distinct odd primes \(p<q\le Rp\), at fixed \(R\). Put \(M=4\lceil\sqrt n/4\rceil\), \(\ell(x,y)=x+My\), and
\[
 T=\begin{pmatrix}-M&n-M^2\\1&M\end{pmatrix},\quad
 J=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 B_0=I+T^{\mathsf T}T/n,\quad B=B_0/\sqrt{\det B_0}.
\]
Write \(B[v]=v^{\mathsf T}Bv\), \(D(v,w)=\det(Tv,w)\), \(e(z)=\exp(2\pi i z)\). Then \(T^2=nI,\ \det B=1,\ B[Tv]=nB[v]\). The eigenvalues of \(B\) and \(B^{-1}\) are bounded above by absolute constants, since \(\|T\|=O(\sqrt n)\) and \(B_0\ge I\). We give fine scalar evaluations at one frequency and on certain complete modular grids. A positive coupled sampler is available at each fixed multiplier of the full grid. At the full modulus a separate positive contribution is supported entirely on factor-revealing pairs. The determinant and projection tests arose in joint research discussion. [Primitive directions of the involution](primitive-directions-and-farey-enumeration-for-a-semiprime-involution.md)

## Fine evaluation at one frequency

For \(t>0\) with written rational \(t^2\), and a written rational \(\alpha\), let
\[
 F_t(\alpha)=\sum_{v,w\in\mathbb Z^2}e^{-\pi t(B[v]+B[w])}e(\alpha D(v,w)).
\]
Gaussian decay gives absolute convergence. Poisson summation in \(w\) gives the positive formula
\[
 F_t(\alpha)=t^{-1}\!\sum_{v,k\in\mathbb Z^2}
 \exp\!\left(-\pi\left\{tB[v]+t^{-1}B^{-1}[k-\alpha JTv]\right\}\right).
 \tag{1}
\]
This centered Gaussian in rank four has Gram matrix equal to \(t/\sqrt{\det B_0}\) times a positive rational matrix. After extracting the scalar, the relative multiplier of the second block is \(\det B_0/t^2\). No residue list for the denominator of \(\alpha\) is needed.

For clarity, a fixed-rank real Gaussian with a positive rational Gram matrix scaled by a positive constant whose square is rational is evaluable to absolute error \(2^{-b}\) in \(\operatorname{poly}(b+L)\) bit work, for total input length \(L\). The determinant and a row-sum bound put the least eigenvalue above \(2^{-\operatorname{poly}(L)}\). Comparison with a product of one-dimensional sums bounds the mass even at half the Gram matrix by \(2^{\operatorname{poly}(L)}\). LLL on the rational Gram gives a reduced basis; let \(\lambda_i\) be its Gram–Schmidt lengths after including the scalar.

Use \(P=b+\operatorname{poly}(L)\). If \(1/\lambda_1^2\ge P\), sum along the first basis direction by one-dimensional Poisson summation. On every fiber, the shifted sum \(\sum_j e^{-\pi\lambda_1^2(j+a)^2}\) differs from \(1/\lambda_1\) by at most \(2\lambda_1^{-1}\sum_{k\ge1}e^{-\pi k^2/\lambda_1^2}\). This is relative error \(O(e^{-\pi P})\) against the zero mode, uniformly in \(a\). Recurse on the projected lattice, multiplying by \(1/\lambda_1\); its Gram is a rational Schur complement with the same scalar. Otherwise all Gram–Schmidt lengths are \(\ge 2^{-(d-1)/2}/\sqrt P\) by LLL in rank \(d\). Enumerate in the ball of radius \(\sqrt{4P}\) by the basis coefficients, using \(O_d((1+P)^d)\) nodes. The omitted tail is at most \(e^{-2\pi P}\) times the mass at half the Gram matrix. At most \(d\) projections occur. The reduced bases, projection Grams, and logarithms of positive scale factors have polynomial bit bounds by LLL and rational arithmetic in fixed rank. Determinant and row-sum bounds at these stages give effective polynomial guards in \(P\), including \(t^{-1}\) in (1). Use \(O_d(\log(2+P))\) extra bits for summing polynomially many exponentials.

## A positive coupled law at a fixed multiplier

Set \(\Lambda_d=\{v:d\mid\ell(v)\}\subset\mathbb Z^2\) for \(d\mid n\), and put
\[
 E_d(t)=\sum_{v\in\Lambda_d}e^{-\pi tB[v]},\qquad
 V_t(a)=\sum_{\ell(v)\equiv a\bmod n}e^{-\pi tB[v]}.
\]
The negative-sign unitary finite Fourier transform of \(V_t\) equals \((t\sqrt n)^{-1}V_{1/(nt)}\). Poisson summation for its \(k\)-th entry gives \(1/(t\sqrt n)\) times the sum of \(\exp(-\pi B^{-1}[b-k(1,M)^{\mathsf T}/n]/t)\) over \(b\in\mathbb Z^2\). We have \(J^{\mathsf T}BJ=B^{-1}\), \(\Lambda_n=T\mathbb Z^2\) by index, and
\[
 J(nb-k(1,M)^{\mathsf T})=T v',\qquad v'=TJb-k(1,0)^{\mathsf T}.
\]
Thus \(v'\) runs over the coset \(\ell(v')=-k\bmod n\) once and the exponent is \(-\pi B[v']/(nt)\). Evenness handles the sign of the coset.

At \(t_*=1/\sqrt n\), \(V_{t_*}\) is its own unitary Fourier transform. Also \(D(v,w)=nv_2w_2-\ell(v)\ell(w)\). For every integer \(h\), including nonunits,
\[
            F_{t_*}(h/n)=\sqrt n\sum_{a\bmod n}V_{t_*}(a)V_{t_*}(ha).
 \tag{2}
\]
The correlation on the right after removing \(\sqrt n\) is the Gaussian mass of a known rank-four lattice. Choose \(v,w_2,j\) freely and set \(w_1=h\ell(v)-Mw_2+nj\). Its normalized centered Gaussian gives the label law proportional to \(V_{t_*}(a)V_{t_*}(ha)\).

This draw is exact in polynomial expected bit work. In a reduced basis in fixed rank, propose coefficients backwards, proportional to \(e^{-\pi\lambda_i^2(k-a_i)^2}\), where the center \(a_i\) is determined by the later coefficients. Let \(Z_i(a)\) be the corresponding one-dimensional sum. Accept with probability \(\prod_i Z_i(a_i)/Z_i(0)\). Each factor is at most one by Poisson summation; multiplying the proposal by the acceptance weight gives a constant times the required law.

Let \(j\) be the last index with \(\lambda_j\le1\). For all \(i>j\), proposing zero whenever later coordinates are zero costs a fixed positive probability, since \(Z_i(0)\le\sum_k e^{-\pi k^2}\); the acceptance factors there equal one. For \(i\le j\), LLL gives \(\lambda_i\le2^{d/2}\). The shift ratios here are bounded below by a positive rank-dependent constant: for \(\lambda_i\le1\) use the zero mode and tail of the Poisson series, and for \(1\le\lambda_i\le2^{d/2}\) use the nearest integer in the shifted sum. If there is no such \(j\), use the all-zero proposal event. This proves uniform positive acceptance at fixed rank.

To implement a one-dimensional proposal, center at a nearest integer \(k_0\) to \(a\) and set \(s=\lceil\max(1,1/\lambda)\rceil\). Subtract the nearest squared distance in the exponent. At \(k_0+m\) the resulting weight is bounded by \(2\cdot2^{-\lfloor |m|/s\rfloor}\), since the squared-distance increase is at least \(m^2-|m|\). The envelope has mass \(O(s)\) and can be drawn using geometric blocks and uniform offsets, counting the origin once. For \(\lambda\le1\) the target mass is \(\Omega(s)\) by the first \(s/4\) offsets and \(\lambda s\le2\); otherwise it is at least one. The ratios \(Z_i(a)/Z_i(0)\) are finely computable by the Poisson series for \(\lambda_i\le1\) and direct summation about a nearest integer otherwise. The square roots and rational Gram–Schmidt centers require guards polynomial in their bit lengths and the requested absolute precision. Geometric proposal tails give polynomial moments of the coefficient bit lengths at fixed rank. Lazy comparisons with uniform random bits give exact coins, with exponentially decreasing probability of needing further bits. This proves the claimed sampling cost. When \(h\) is a unit, multiplication by \(h\) preserves the content of each residue; (2) alone gives no uniform proper-content probability.

## Exact integer zero and uniform phase variance

The integral of \(F_t(\alpha)\) over \([0,1]\) keeps exactly \(D(v,w)=0\). The two physical axes \(v=0\) or \(w=0\) contribute \(2E_1(t)-1\). Off both axes take each primitive projective direction \(u\) once up to sign. With \(c(u)=\gcd((Tu)_1,(Tu)_2)=\gcd(\ell(u),n)\), write \(f(u)=Tu/c(u)\) and \(W_t(u)=\sum_{j\ne0}e^{-\pi t j^2B[u]}\). All nonzero pairs on this direction are \((j u,k f(u))\) with \(j,k\ne0\). Their total mass over directions is
\[
                         Z_0(t)=\sum_{u} W_t(u)W_t(f(u)).
\]

Write \(H=n^{1/4}\) from now on and take \(t=t_*=H^{-2}\) unless indicated. At fixed \(R\),
\[
                     c_R\le Z_0(t_*)\le C_R H^2 .
 \tag{3}
\]
For the lower bound use the short proper-content direction from the linked involution proof: both representatives have norm \(O_R(H)\). For the upper bound the one-dimensional Gaussian gives \(W_{t_*}(u)\ll H\|u\|^{-1}\exp(-c\|u\|^2/H^2)\) in Euclidean norm, by comparison to an integral when \(\|u\|\le H\) and to a geometric tail otherwise. At \(c(u)=1\), \(B[f(u)]=n B[u]\); the entire contribution from these nonzero directions is \(O(e^{-c'\sqrt n})\) by Gaussian decay. The involution pairs it with the \(c(u)=n\) contribution. For \(c(u)=r\in\{p,q\}\), \(\|f(u)\|\asymp_R\|u\|\). There are \(O(1+A^2/r)\) primitive directions of \(\Lambda_r\) of norm at most \(2A\): distinct directions have determinant at least \(r\), so projective angle separation is at least \(r/(4A^2)\) when there are two. Summing the bound on \(W(u)W(f(u))\) over dyadic annuli \(A\le\|u\|<2A\) gives \(O_R(H^2)\), since \(r\asymp_R H^2\). In particular the lower bound uses proper contents, while unbounded Gaussian tails can also contain directions of content \(1,n\).

Independent uniform real frequencies do not give a fine mean-square estimate cheaply by direct averaging. Write \(F_{t_*}(\alpha)=\sum_j a_j e(j\alpha)\), with \(a_j\ge0\) and \(a_{-j}=a_j\). In a central cube of side comparable to \(H\) in each of the four coordinates, every pair has weight bounded below. Only \(O(H^3)\) pairs there have \(D=0\): for a nonzero \(v\) the possible \(w\)'s lie on one integer line, and the \(v=0\) contribution has \(O(H^2)\) sites. The nonzero values of \(D\) on the cube are of absolute value \(O(\sqrt n H^2)=O(n)\). Cauchy–Schwarz therefore gives \(\sum_{j\ne0}a_j^2\gg (H^4)^2/n\gg n\). By Parseval the arithmetic mean of \(s\) independent uniform evaluations has mean-square error at least \(c n/s\). Subtracting a known constant such as the axis mass leaves this variance unchanged. The calculation is specific to this estimator.

## Fine positive modular means on smaller grids

For any positive integer \(m\), the mean of \(F_t(h/m)\), \(0\le h<m\), keeps \(m\mid D(v,w)\). At the critical scale and for \((m,n)=1\), this entire positive sum is computable to absolute error \(2^{-b}\) in polynomial bit time if the factorization of \(m\) is supplied and
\[
                     H/m\ \ge\ C\sqrt{b+\log(2n)}
 \tag{4}
\]
for a sufficiently large absolute \(C\). On each fixed two-coordinate residue modulo \(m\), Poisson gives mass \((H^2/m^2)(1+O(e^{-cH^2/m^2}))\) uniformly, using the bounded eigenvalues. Since \(T\bmod m\) is invertible, the number of residue pairs with zero determinant modulo \(m\) is
\[
         m\sum_{a,b\bmod m}\gcd(a,b,m)
             =m^3\sum_{d\mid m}\frac{\varphi(d)}{d^2}.
\]
The first equality for the count follows from the size of the kernel of the determinant linear form in the second vector. The divisor sum equals \(\prod_{r^e\parallel m}(1+(1-r^{-e})/r)\). Thus \(H^4/m\) times that product is the mean up to absolute error \(O(H^4e^{-cH^2/m^2})\), using the bound \(m^4\) on the total number of pairs. This proves (4) without enumerating any grid values or prime-power residues. For sufficiently large \(n\) in this range, deleting both physical axes leaves mass \(\gg H^4/m\), since \(E_1(t_*)=O(H^2)\). By (3) at most \(O_R(m/H^2)\) of this residual positive weight has exact integer determinant zero.

## The full modulus and complementary contents

At \(m=n\) the modular projector is \(n\mid\ell(v)\ell(w)\). Its exact positive mass at any \(t>0\) is
\[
  2E_n(t)E_1(t)-E_n(t)^2
                    +2(E_p(t)-E_n(t))(E_q(t)-E_n(t)).
 \tag{5}
\]
The first part is the union in which at least one linear label vanishes modulo \(n\), including both physical axes. Here \(E_n(t)=E_1(nt)\) by the change of lattice \(T\mathbb Z^2=\Lambda_n\). All pairs in the last term have complementary proper gcds of their labels with \(n\). Every draw from that term exposes a factor, without any short-box cutoff. Its mass at \(t_*\) is at least \(c_R>0\) because the short primitive witness with content \(q\) has a short image of content \(p\). For nonzero \(v,w\) in a centered box with \(\max(\|v\|_\infty,\|w\|_\infty)\le C_R H\), the labels are nonzero integers of magnitude less than \(n\) for sufficiently large \(n\): \(\ell(v)=0\) would require \(v=0\) since \(C_RH<M\). Thus every modular survivor in this restricted box gives a factor, even when \(D(v,w)\) is a nonzero multiple of \(n\).

There is a further exact calibration. The index-\(p\) lattice has dual \(J\Lambda_p/p\) by the determinant pairing and covolume, and \(T\Lambda_p/p=\Lambda_q\) by inclusion and covolume. Poisson and \(B[Tv]=nB[v]\) give
\[
        E_p(t)=(pt)^{-1}E_p(1/(p^2t))
               =(pt)^{-1}E_q(1/(nt)).
\]
At \(t_*\) the ratio \(E_p(t_*)/E_q(t_*)=\sqrt n/p\) is fixed. The positive residual in (5) still depends on their individual masses. The fine single-frequency computation (1), the law at a fixed multiplier (2), and the small-modulus estimate (4) do not evaluate that residual at the full modulus.
