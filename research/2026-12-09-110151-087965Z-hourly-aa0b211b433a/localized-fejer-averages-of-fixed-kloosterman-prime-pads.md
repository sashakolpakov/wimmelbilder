# Localized Fejér averages of fixed-entry Kloosterman sums

For \(n>1\) coprime to \(210\), put \(L=\lceil\log_2(2n)\rceil\), \(e_d(x)=\exp(2\pi i x/d)\), and
\[
 H(m)=m^{-1}\mathrm{Kl}_{m^2}(1,1),\qquad
 F(j)=\sum_{z^2=1\ (n^2)}e_{n^2}((2+nj)z),\qquad j\in\mathbb Z/n.
\]
The sum uses each root residue once. Given a center \(J\bmod n\) and an integer \(2\le D\le\sqrt n\), there is an exact randomized algorithm producing a multiple \(m\) of \(n\) with
\[
                    \mathbb E H(m)=(1-1/D)\cos(2\pi(2+nJ)/n^2).                 \tag{1}
\]
It uses expected \(\operatorname{poly}(L)\) bit operations, and every output has \(O(L)\) bits. This is an ordinary expectation of the signed fixed-entry value at the returned modulus. The algorithm samples the modulus without querying that value. The proof also gives a version with a supplied Fourier frequency and a count of the information lost under this averaging.

## An exact law on padded moduli

Write \(K_D(x)=D^{-1}|\sum_{s=0}^{D-1}e_1(sx)|^2\). Throughout the construction allow \(2\le D\le(n-1)/2\). Choose \(j\bmod n\) with probability \(p_j=K_D((j-J)/n)/n\). Orthogonality gives \(\sum_j p_j=1\). Let \(r=\|j-J\|_n\) be the least absolute residue distance. The finite geometric sum and \(|\sin(\pi r/n)|\ge 2r/n\) for \(0<r\le n/2\) give
\[
 p_J=D/n,\qquad p_j\le \min\{D/n,\ n/(4D r^2)\}\quad (r>0).
\]
In particular the mass outside \(r<A n/D\) is \(O(1/A)\) for \(A\ge1\).

Here is an explicit sampler. Put \(B=\lceil n/D\rceil\). On \(r\le B\) use the per-site envelope \(h_j=D/n\). On \(2^kB<r\le 2^{k+1}B\), \(k\ge0\), use \(h_j=D/(n4^k)\), truncating at \((n-1)/2\). These rational upper bounds have total mass \(Z\) between 1 and an absolute constant. The central mass is at most \((2B+1)D/n\), and each outer mass is at most \(2BD\,2^{-k}/n\). Choose a bin in proportion to its length times its envelope, choose a uniform site there, and accept with probability \(p_j/h_j\). Bin counts, their common rational denominator, and uniform integer draws use \(O(L)\)-bit integers and expected polynomial work. The expected number of proposals is \(Z\).

For a noncentral site the exact acceptance probability uses \(p_j=\sin^2(\pi D r/n)/(nD\sin^2(\pi r/n))\). The sine denominator before squaring is at least \(2/n\), and every occupied envelope is at least \(2^{-O(L)}\). Thus \(O(L+b)\) absolute working bits with a sufficiently large constant give a certified interval of width \(2^{-b}\) for the acceptance probability. Reduce rational angles modulo their periods first. Evaluate elementary functions on bounded arguments by standard power series with guard bits. Compare to one uniform binary fraction, extending both intervals until disjoint. Conditional on the proposed site, ambiguity after \(b\) bits has probability \(O(2^{-b})\). This pays the polynomial bit cost even at exact zeros or ones. At \(r=0\) the probability is rational directly.

For this \(j\), put \(a=2+nj\bmod n^2\). Solve \(4t=-j\bmod n\) and use \(W=1+nt\), so \(2W^{-2}=a\bmod n^2\). Independently generate one positive and one negative prime pad from the fixed-entry construction with tolerance \(1/4\). They give actual moduli \(m_+,m_-\) and public real multipliers \(B_+,B_-\) with
\[
 H(m_\pm)=F(j)B_\pm,\qquad |B_+-1|\le1/4,\qquad |B_-+1|\le1/4.
\]
That construction supplies the terminal prime and all auxiliary pad factors in expected polynomial work even at a prescribed \(j\). Each multiplier is a product of at most four doubled cosines of known rational angles of \(O(L)\) bits. [Pointwise prime padding and effective prime search](fixed-kloosterman-entry-and-one-signed-cubic-comparison.md)

Let \(T(j)\in[-1/2,1/2]\) be computable to \(b\) bits in polynomial time in \(L,b\) and any written parameters. Return \(m_+\) with probability \((T(j)-B_-)/(B_+-B_-)\), and otherwise return \(m_-\). The ratio lies in \([0,1]\), its denominator is at least \(3/2\), and a fresh uniform binary fraction gives an exact decision with the same geometric precision bound as above. Fresh pads and coins are used on each draw. Conditional on \(j\) and both completed pads, the expected returned value is exactly \(F(j)T(j)\). Consequently its unconditional mean is \(\sum_j p_j F(j)T(j)\). This calculation uses no prime-count normalizer and no evaluation of \(H\) on the sampled moduli.

## Computing the signed mean

Put \(w_D(k)=(1-\|k\|_n/D)_+\), where \(t_+=\max(t,0)\). The finite Fourier expansion of \(K_D\) gives \(\sum_j p_j e_n(kj)=e_n(kJ)w_D(k)\). With \(T=1/2\), only roots with \(\|z\|_n<D\) occur in the expectation. For \(D\le\sqrt n\), the least representative \(k\) of such a root satisfies \(k^2<n\), hence \(k^2=1\) as an integer. The residues \(\pm1\bmod n\) lift uniquely to \(\pm1\bmod n^2\) since \(2k\) is a unit. Adding their contributions proves (1), including the factor \(1/2\) from the pad choice. Its numerical value to absolute error \(2^{-b}\) costs \(\operatorname{poly}(L,b)\).

For a supplied carrier \(c\bmod n\) and rational phase \(\phi\) in turns, take \(T(j)=\tfrac12\cos(2\pi(cj/n+\phi))\). The mean is exactly
\[
  \frac14\sum_{\sigma=\pm1}e_1(\sigma\phi)
      \sum_{z^2=1\ (n^2)} e_{n^2}(2z)\,e_n(J(z+\sigma c))\,w_D(z+\sigma c).       \tag{2}
\]
The two sums retain their separate weights when the bands overlap. To evaluate (2), list the roots \(k^2=1\bmod n\) in the two circular intervals \(\|k+\sigma c\|_n<D\). The translated monic lattice construction covers each block of \(\lceil\sqrt n\rceil\) sites by a constant number of intervals and produces a nonzero integer polynomial of degree \(O(L)\) and polynomial coefficient bit length vanishing at every modular root there. Factor the polynomial over \(\mathbb Q\), test its integer roots against the interval and congruence, and deduplicate within each band. Each surviving \(k\) gives its unique lift \(z=k+n h\) by \(2k h=(1-k^2)/n\bmod n\). This uses \(O((1+D/\sqrt n)\operatorname{poly}(L))\) bit operations through the listing, with the same bound on the number of retained terms. Their total numerical error can be held below \(2^{-b}\) with \(b+O(L)\) working bits after exact rational angle reduction, also charging the length of \(\phi\). Thus the full evaluation costs \((1+D/\sqrt n)\operatorname{poly}(L,b,\operatorname{bits}(\phi))\). Any listed root other than \(\pm1\bmod n\) gives a proper factor \(\gcd(k-1,n)\), since it has both signs among the odd prime-power components. [Translated monic construction](a-univariate-cubic-for-square-modulus-kloosterman-sums.md) · [Lenstra, Lenstra and Lovász, rational polynomial factorization](https://doi.org/10.1007/BF01457454)

## Pointwise information and nested pads

For \(n=pq\) with distinct primes, the Fourier expansion of \(F\) on the high digit has four distinct frequencies, one per root modulo \(n\), each with coefficient of modulus one. Write \(F_D(J)=\sum_j p_j F(j)\), twice the raw mean in (1). For \(2\le D\le\sqrt n\), its Fourier multipliers are \(1-1/D\) at the public pair \(\pm1\) and zero at the other pair. Parseval gives the exact normalized mean-square error
\[
                   \frac1n\sum_J |F(J)-F_D(J)|^2=2+2/D^2.
\]
Every trigonometric polynomial supported on \(\|k\|_n<D\) has mean-square error at least 2 against \(F\), even if its coefficients depend on \(n\). These statements concern this frequency band and linear Fourier approximation. Formula (2) gives a way to test a supplied shifted band.

Finally write \(\mathcal F_d(v)=\sum_{z^2=1\ (d^2)}e_{d^2}(vz)\). At a modulus \(m=nh\) with \((h,n)=1\) the address of the factor belonging to \(n\) is \(v h^{-2}\bmod n^2\). In a coprime lift by \(s\), CRT writes \(\mathcal F_{ms}(v)=\mathcal F_m(vs^{-2})\mathcal F_s(vm^{-2})\). The address from the first factor is \(vs^{-2}h^{-2}=v(hs)^{-2}\bmod n^2\), exactly the address at the larger modulus. Along any sequence of these lifts and their reversals with known other factors, all rescalings therefore involve the same core value. Replacing the address by its product with a supplied root of unity of order dividing two also preserves the value by reindexing. A root different from \(\pm1\bmod n^2\) again yields a proper gcd. The cross-address expectation (1) uses an explicitly chosen distribution over high digits. A pointwise evaluation at its center would require the omitted frequencies.
