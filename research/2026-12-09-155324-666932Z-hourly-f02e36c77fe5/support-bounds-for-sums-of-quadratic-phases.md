# A support bound and a uniform sampler for sums of quadratic phases

Let \(H(x)=\sum_{j=1}^S c_j e_n(P_j(x))\) on \((\mathbb Z/n)^r\), where \(e_n(t)=\exp(2\pi i t/n)\) and each \(P_j\) is an affine quadratic polynomial. With expectation taken under the uniform distribution, we have
\[
              \|H\|_\infty^2\le (S!)^2\,\mathbb E|H(x)|^2.                  \tag{1}
\]
The inequality allows arbitrary complex coefficients, every rank and every modulus. If \(H\not\equiv0\), its support therefore occupies at least \(1/(S!)^2\) of the domain. For Gaussian-rational coefficients and an odd binary modulus, this gives an exact uniform sampler on the support in \((S!)^2\operatorname{poly}(\text{input length})\) expected bit work without a supplied factorization. A single quadratic level in two variables can already occupy only \(1/S^2\) of the domain when represented by \(S\) phases.

## The inequality on subgroups and their cosets

Work on a finite abelian group \(G\). A quadratic phase is a function \(\psi:G\to\mathbb C\) with values of modulus one such that
\[
            B(x,h)=\frac{\psi(x+h)\psi(0)}{\psi(x)\psi(h)}
\]
is a bicharacter, meaning a character in each variable separately. Affine quadratic polynomial phases have this property. It is preserved by taking ratios and by restricting a translate \(\psi(z+x)\) to a subgroup. Write \(K=\{h:B(x,h)=1\ \forall x\in G\}\), the radical of \(B\).

If \(\mu=\mathbb E_x\psi(x)\ne0\), then for \(h\in K\), translation by \(h\) gives \(\mu=\mu\psi(h)/\psi(0)\). Thus \(\psi(h)=\psi(0)\) and \(\psi\) is constant on every \(K\)-coset. Orthogonality of characters gives the exact index
\[
   |\mu|^2=\mathbb E_{h,x}\psi(x+h)\overline{\psi(x)}
           =\mathbb E_h\frac{\psi(h)}{\psi(0)}\,{\bf1}_{h\in K}
           =\frac1{[G:K]} .                                                \tag{2}
\]

Prove (1) simultaneously on all finite abelian groups by induction on the number \(s\) of nonzero terms. A single term has constant magnitude. The zero function satisfies the inequality. For \(s\ge2\), first suppose the absolute inner product of the phases at every pair of indices \(i\ne j\) is at most \(1/s\), where the inner product uses uniform probability. The Gram matrix has unit diagonal and off-diagonal absolute row sums at most \((s-1)/s\), giving
\[
       \mathbb E|H|^2\ge s^{-1}\sum_j|c_j|^2,\qquad
       \|H\|_\infty^2\le\left(\sum_j|c_j|\right)^2\le s\sum_j|c_j|^2.
\]
This proves (1), since \(s^2\le(s!)^2\).

Otherwise apply (2) to the ratio of a pair with absolute inner product greater than \(1/s\). Its radical \(K\) has index less than \(s^2\). Choose the coset \(C\) containing a point where \(|H|\) is maximal. On \(C\) the ratio is constant, so its two terms merge into at most one. Translating \(C\) to \(K\) yields a sum of at most \(s-1\) quadratic phases on \(K\), with possibly different complex coefficients. Induction on this group gives
\[
   \|H\|_\infty^2\le ((s-1)!)^2\,\mathbb E[|H|^2\mid x\in C]
          \le ((s-1)!)^2 [G:K]\,\mathbb E|H|^2
          \le (s!)^2\,\mathbb E|H|^2 .
\]
Finally \(\mathbb E|H|^2\le\|H\|_\infty^2\Pr(H\ne0)\), yielding the support bound for every nonzero \(H\).

## Exact sampling

For odd \(n\) and written Gaussian-rational coefficients, first decide whether the support is empty by deterministic affine phase identity testing. On a nonempty instance draw independent uniform vectors \(x\), retaining the first with \(H(x)\ne0\). For each drawn \(x\), reduce the exponents \(P_j(x)\bmod n\) and apply the same test to a list of constant phases. Each trial costs polynomial bit work. The accepted vector is exactly uniform on the support, and (1) bounds the expected number of trials. The algorithm uses exact zero comparisons even when nonzero values at the written embedding have very small magnitude. [Identity testing and witnesses for affine quadratic phase sums](identity-testing-and-witnesses-for-affine-quadratic-phase-sums.md)

The same work bound in the written data holds on a prescribed affine coset supplied as \(x=z+At\bmod n\), \(t\in(\mathbb Z/n)^k\). Substitute in the phase list and test and sample in \(t\). Each point of the coset has the same number of preimages, so projecting the accepted \(t\) gives the uniform law on the nonzero points of that coset.

## An improvement for rough moduli

Suppose \(n>1\) is odd and its least prime divisor \(p_0\) exceeds \(4S^2\). Collect identical full polynomials modulo \(n\), including their constants, and discard zero coefficient sums. Write \(s\le S\) for the remaining number of distinct polynomials. For Gaussian-rational coefficients and \(s>0\),
\[
                      \Pr(H(x)\ne0)\ \ge\ 1-\frac{s(s-1)}{p_0}.
\]
Indeed, for any two different polynomials, divide the coefficients of their difference and \(n\) by their common gcd. At any prime dividing the reduced modulus the reduced polynomial is nonzero of total degree at most two. Equality of the original values modulo \(n\) implies vanishing over this prime field. The finite-field polynomial zero bound gives probability at most \(2/p_0\) under uniform \(x\), by reducing the uniform coordinates modulo that prime. For the field bound, expand in one variable of degree \(d\). Its leading coefficient has total degree at most \(2-d\), so induction in the number of variables bounds the contribution from a vanishing leading coefficient by \((2-d)/p\) over \(\mathbb F_p\). On the remaining fibers there are at most \(d\) roots. A union bound over pairs gives the stated lower bound for all phase values being distinct.

At such an \(x\), the distinct roots \(\xi_j=e_n(P_j(x))\) are linearly independent over \(\mathbb Q(i)\) for this list. In fact each \(t=1,\dots,s\) is a unit modulo \(n\) and induces a cyclotomic automorphism sending \(\xi_j\) to \(\xi_j^t\) and fixing \(i\) by CRT. Applying these automorphisms to a relation gives an invertible Vandermonde system. The coefficients left after collection are nonzero, so \(H(x)\ne0\). Trial division through \(4S^2\) certifies the roughness hypothesis. The resulting support sampler takes at most \(4/3\) trials in expectation.

## A sharp example for a single quadratic level

Over an odd prime field, the indicator of a level \(Q(x)=t\) of an affine quadratic form has the \(p\)-term representation \(p^{-1}\sum_{j\bmod p}e_p(j(Q(x)-t))\). Every nonempty such level has density at least \(p^{-2}\). A linear term nonzero on the radical gives density \(1/p\). Otherwise diagonalize and complete squares in the \(k\) active coordinates. For \(k\le2\) a single represented tuple suffices for the bound. For \(k\ge3\) each of the \(p-1\) nontrivial harmonic means has magnitude \(p^{-k/2}\) by (2), and the level density is at least \((1-(p-1)p^{-k/2})/p\ge p^{-2}\).

Take \(Q(x,y)=x^2-dy^2\) with \(d\) a quadratic nonresidue and \(t=0\). The zero level consists of \((0,0)\), so its density is \(p^{-2}=S^{-2}\) for \(S=p\). Even at a fixed odd prime the product of \(k\) such indicators in disjoint coordinate pairs has \(S=p^k\) terms and support density \(S^{-2}\). These examples give a quadratic expected-trial cost for uniform rejection. Inequality (1) and the sampler on general inputs were developed in discussion with ROOT.
