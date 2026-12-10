# Sampling a reciprocal polynomial with an exact square at −1

At the square radix \(m=s^2\), let \(M=m+1\) and use the original multiplier \(\kappa=M^2Kz\), with \(T=\kappa N\). The algorithm below samples uniformly from the entire coefficient-height box of monic reciprocal \(F\in\mathbb Z[X]\) of degree \(2k\) satisfying
\[
 F\bmod 2=h,\qquad F(m)=T,\qquad \|F\|_\infty\le B,\qquad F(-1)\text{ is an integer square}.
\]
Here \(h\) is the prescribed irreducible reciprocal binary polynomial. The sampler takes expected polynomial bit work and can return the positive square root. It also permits simultaneous ordinary reciprocal square identities at written odd primes away from \(M\). The construction was developed with ROOT and the independent quadratic auditor. [Original multiplier and witness](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md#one-multiplier-in-the-reciprocal-coefficient-family) · [Integral coordinates and native height bound](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#integral-coordinates-and-an-exact-height-cutoff)

## One integer root replaces one coefficient

Use the native assumptions \(k\ge4\), \(m\ge100k\), \(s\) a power of two, and the computable feasible point \(F_0\) of height \(A\) in the linked construction. Every polynomial with the required parity and evaluation is represented exactly once by
\[
 F=F_0+2XQ_m E,\qquad Q_m=(X-m)(mX-1),\qquad X^{2k-4}E(1/X)=E(X).
\]
Write \(j_*=k-2\) and \(e_j=[X^j]E\) for \(0\le j\le j_*\). The other coefficients are their reflections. Every height-eligible point lies in the coordinate cube of radius \(U\), and the entire cube of radius \(V\) is height-eligible, where
\[
 U=\left\lfloor\frac{B+A}{2(m-1)^2}\right\rfloor,\qquad
 V=\left\lfloor\frac{B-A}{2M^2}\right\rfloor.
\]
These inclusions follow from \((m-1)^2\|E\|_\infty\le\|Q_mE\|_\infty\le M^2\|E\|_\infty\). Use \(B\ge100k\max(A,m^2)\). For the elementary population estimates below take \(V\ge4096kP^2\), where \(P=1\) for the integer square alone and otherwise is the product of the supplied primes. At \(P=1\) the native witness height guard already includes \(B\ge m^6\), which implies this bound for large inputs. For general \(P\), increasing \(B\) to at least \(A+2M^2(4096kP^2+1)\) suffices. The resulting required height is still \(N^{o(1)}\) when \(\log P=o(\log N)\) and the native parameters are used.

Reciprocity gives \(F'(-1)=-kF(-1)\). Taylor expansion at \(-1\) yields \(T\equiv(1-kM)F(-1)\pmod{M^2}\), so \(M^2\mid F(-1)\). The quotient \(\nu=F(-1)/M^2\) is odd because \(h(1)=1\) and \(M\) is odd. With \(\nu_0=F_0(-1)/M^2\), \(\sigma=-(-1)^{j_*}\), and the noncentral coefficients fixed, one has
\[
 \nu=c+2\sigma e_{j_*},\qquad
 c=\nu_0-4\sum_{j<j_*}(-1)^j e_j .
\]
Thus a positive odd integer \(t\) with \(t^2\in[c-2U,c+2U]\) determines exactly one integer middle coefficient. It gives \(\sqrt{F(-1)}=Mt\).

For \(P=1\), draw all noncentral coordinates uniformly in \([-U,U]\). The candidates \(t\) are the positive odd integers between the exact square-root endpoints, clipping the lower endpoint to zero and using an empty list when the upper endpoint is negative. Their enclosing real interval has length at most \(2\sqrt U\), even for a large positive \(c\). Draw a uniform slot from \(1,\ldots,2+\lceil\sqrt U\rceil\). If the slot exceeds the number of roots, restart. Otherwise take the root of that rank, recover the middle coefficient and check the actual height. An accepted field has exactly one root, one rank and one coordinate tuple, so the resulting law is uniform. Integer square roots, ceiling division and integer interval ranks cost polynomially many bit operations.

## Local identities on the same polynomial

For each supplied \(\ell\nmid 2M\), draw a uniform eligible \(F_\ell\) using the finite-field sampler for \(F_\ell(X^2)=G_\ell(X)G_\ell(-X)\) with monic reciprocal \(G_\ell\) and \(F_\ell(m)=T\). Write \(G_\ell(X)=X^k g(X+X^{-1})\). Evaluation at a square root of \(-1\), in a quadratic extension if needed, gives \(F_\ell(-1)=g(0)^2\). The possible residues of \(t\) are precisely \(\pm g(0)/M\). Let \(a_\ell\) be their number. Accept this local draw with probability \(a_\ell/2\), and then choose one of the distinct roots uniformly. Repeat only this prime's draw until it succeeds. Each eligible pair \((F_\ell,t_\ell)\) now has the same probability, including the case \(g(0)=0\). The extra mean work is at most two local draws per prime, and the independent draws give the uniform product law. [Complete ordinary finite-field identities and expected cost](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#complete-local-identities-in-expected-polynomial-work)

Invert the affine coordinate map modulo each prime and combine by CRT to get the residues of all \(e_j\bmod P\). Combine the chosen root residues and odd parity to obtain one class \(t\bmod 2P\). Put \(S=P\lceil(2U+1)/P\rceil\). Draw each noncentral coordinate uniformly in its required class in \([-U,-U+S-1]\), which has exactly \(S/P\) lifts per class. Use the same squared interval \([c-2U,c+2U]\), now ranking just the positive roots in the specified class modulo \(2P\). Draw a uniform slot from \(1,\ldots,2+\lceil\sqrt U/P\rceil\) and reject a missing slot. The middle coefficient recovered from a successful slot already has its required residue because \(2\sigma\) is invertible modulo \(P\). Check the height and restart the entire proposal, including all primes, on rejection. Every eligible integer polynomial has just one positive root and therefore determines the local root choices and all the ranks. The local-pair probabilities and all rank denominators are constant across these possibilities. This proves exact uniformity in the intersection of all the written conditions.

## Expected number of proposals

Fix any product of local pairs, with the empty product allowed. The probability all noncentral coordinates land in \([-V,V]\) is at least \(((2V+1-P)/S)^{k-2}\), bounded below by an absolute positive constant. Indeed \(2V+1\) and \(2U+1\) have ratio \(1-O(1/k)\) by the height guards and \(m\ge100k\), and \(P/V=O(1/k)\). Conditional on landing inside, the coordinates are independent uniforms on finite progressions symmetric about midpoints of absolute value at most \(P/2\). Thus \(c\) is symmetric about its mean \(\mu\), and
\[
 |\mu|\le (2k+1)A/M^2+2kP\le V/4,\qquad \operatorname{Var}(c)\le16kV^2 .
\]
The first inequality uses \(|F_0(-1)|\le(2k+1)A\). The stated bounds on \(B\) and \(V\) give the second. Symmetry and Chebyshev's inequality imply that \(\mu\le c\le\mu+8\sqrt k\,V\) with probability at least \(1/4\).

On this event the interval of squared values \([\max(0,c-2V),c+2V]\) has length at least \(7V/4\), and its upper endpoint is at most \(11\sqrt{k}\,V\). Its square-root interval has length at least \(\sqrt V/(4k^{1/4})\). Consequently there are \(\gg\sqrt V/(Pk^{1/4})\) positive roots in the required class modulo \(2P\), with rounding losses absorbed by \(V\ge4096kP^2\). Every such rank gives a middle coefficient in the inner cube and passes the height check. Dividing by the common slot count gives acceptance \(\gg k^{-1/4}\), uniformly even after fixing the local pairs. Hence \(O(k^{1/4})\) entire proposals suffice on average. Each uses expected polynomial bit work in the degree and total written input length.

Every global witness with ordinary reciprocal \(G\) and \(F(X^2)=G(X)G(-X)\) satisfies the endpoint test by evaluation at \(i\). It also passes every local test by reduction. In particular the original multiplier's planted witness belongs to this law on its cover event at the cited witness height. The construction samples an exact necessary condition. Its bound on sampling work gives no lower bound on the probability of a global square in the resulting law.

## How many of the sampled polynomials have a global square?

At the native radix and degree, suppose \(B\ge m^6\) and retain the height guards above. For every fixed multiplier and binary target covered by the sampler, the probability that its draw \(F\) has a root \(\alpha\) that is a square in \(\mathbb Q(\alpha)\) is at most \(N^{-1/2+o(1)}\). This bound also holds with all the written local conditions whenever \(\log P=o(\log N)\).

To count the denominator, let \(J_\ell\) be the number of admissible local pairs \((F_\ell,t_\ell)\). Each eligible \(F_\ell\) has at least one root residue. The finite-field count cited above gives \(J_\ell\ge\ell^{k-1}/(Ck)\) for an absolute \(C\), including zero evaluation values and repeated polynomial factors. The list of moduli consists of distinct odd primes away from \(M\). For \(P=1\), use an empty product. The unnormalized probability assigned to each admissible integer field in one proposal is
\[
 \left[\prod_{\ell\mid P}J_\ell\ (S/P)^{k-2}
                 \left(2+\lceil\sqrt U/P\rceil\right)\right]^{-1}.
\]
Indeed the field fixes its unique positive integer root \(t\), all local pairs, each noncentral rank and the root slot. The number of admissible fields equals the acceptance probability divided by this atom. Using \(S\ge2U+1\), the slot count at least \(\sqrt U/P\), and the preceding acceptance bound, the count is at least
\[
 c\,k^{-1/4}(Ck)^{-\omega(P)}U^{\,k-3/2}
\]
for an absolute \(c>0\). The \(P^{k-1}\) from the local pairs cancels all powers of \(P\) in the rank counts.

For the numerator, \(h\) irreducible implies \(F\) irreducible. If \(\beta^2=\alpha\) in \(\mathbb Q(\alpha)\), its monic integral minimal polynomial \(G\) has degree \(2k\) and satisfies \(F(X^2)=G(X)G(-X)\). The involution taking \(\alpha\) to \(1/\alpha\) takes \(\beta\) to \(\epsilon/\beta\) for one of two signs. In each case the leading and constant coefficients of \(G\) are fixed and its \(k\) coefficients in positions 1 through \(k\) determine all others. With \(\mathcal M\) denoting Mahler measure, \(\mathcal M(G)^2=\mathcal M(F)\le\|F\|_2\le\sqrt{2k+1}\,B\). The elementary symmetric functions of the roots therefore give \(\|G\|_\infty\le 2^{2k}(2k+1)^{1/4}\sqrt B\). Counting both signs and allowing every such coefficient tuple yields at most \(\exp(O(k^2))B^{k/2}\) polynomials \(G\). Each determines just one \(F\). [Square-root symmetry and Mahler coefficient bound](coefficient-height-census-for-reciprocal-global-squares.md#2-a-square-root-has-only-k-free-coefficients)

The guards imply \(U\ge c_1 B/m^2\) for an absolute \(c_1>0\), including the floor in its definition. Dividing the counts gives the upper bound
\[
 \exp(O(k^2))(Ck)^{\omega(P)}m^{2k-3}B^{-(k-3)/2}
 \ \le\ \exp(O(k^2))(Ck)^{\omega(P)}m^{-k+6}.
\]
Primes at most \(k\) contribute at most \(k\log(Ck)\) to \(\omega(P)\log(Ck)\), and the larger primes contribute \(O(\log P)\). At the native parameters \(2k\log m=\log N+O(k)\), \(k\to\infty\) and \(k^2=o(\log N)\). These estimates give the claimed exponent, even on multiplier draws known to admit a global witness. Thus even \( (\log N)^{O(1)} \) independent draws from this uniform law have vanishing probability of finding a global square.

Keeping the fixed integer evaluation improves the last bound to **\(N^{-3/2+o(1)}\) at \(B\ge m^6\)**. Indeed the ordered pair \((G(s),G(-s))\) has product \(T>0\), giving at most \(2\tau(T)\) pairs. Fix a pair and a sign \(\epsilon\), and choose one representative \(G_0\) among the counted candidates if any exist. The difference \(G-G_0\) vanishes at \(s,-s,1/s,-1/s\) by the signed reciprocal identity. It vanishes at zero since the constant coefficient is fixed. Gauss's lemma gives \(G-G_0=D C_0\) in \(\mathbb Z[X]\), where \(D=XQ_m(X^2)\) is primitive. The leading coefficients also cancel. Since \(X^6D(\epsilon/X)=\epsilon D(X)\), the quotient has formal degree \(2k-6\) and obeys \(X^{2k-6}C_0(\epsilon/X)=\epsilon^{k-1}C_0(X)\). At most \(k-2\) integer coefficients determine it. At a coefficient of maximal magnitude in \(C_0\), the middle term of the convolution dominates the terms two indices away, giving \((m-1)^2\|C_0\|_\infty\le\|D C_0\|_\infty\le2H\), where \(H=2^{2k}(2k+1)^{1/4}\sqrt B\). Thus the numerator is at most
\[
 4\tau(T)\left(1+4H/(m-1)^2\right)^{k-2}.
\]
Here \(T=\kappa N=N^{1+o(1)}\), so \(\tau(T)=N^{o(1)}\) by the elementary divisor bound. At \(B\ge m^6\), division by the same denominator gives \(N^{o(1)}mB^{-(k-1)/2}\le N^{-3/2+o(1)}\). More generally, at \(B=\lceil m^{2+\delta}\rceil\) with fixed \(\delta>0\), the same calculation gives \(N^{-\min(\delta/2,(2+\delta)/4)+o(1)}\) whenever the sampler's population guards hold. For \(\delta\le2\) the parenthesized term raised to the \((k-2)\)-th power is \(\exp(O(k^2))\). For \(\delta\ge2\) the term \(\sqrt B/m^2\) is at least one and gives the displayed \(mB^{-(k-1)/2}\) bound. The separate witness-height requirement still governs the guaranteed presence of a useful field.
