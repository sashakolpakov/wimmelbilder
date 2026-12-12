# Prescribing local squareclasses for a two-row grid

Alexander Kolpakov — Thanksgiving 2026

Let \(N>1\) be odd and let \(c\) be a supplied square unit modulo \(N\). In expected polynomial bit cost in \(\log(2N)\) we can construct six mutually coprime positive integers \(C_{ij}\equiv c\bmod N\), \(i=0,1\), \(j=0,1,2\), and a common sign \(\tau\), with the following property. The surface
\[
 C_{ij}x_{ij}^2=t+2j s^2+i\delta w^2,\qquad \delta=\tau N,
\]
has a point at every completion of \(\mathbb Q\) with all \(x_{ij},s,w\) nonzero. The constructor knows both distinct prime factors of each coefficient and uses no root of \(c\). Each of the horizontal three-term progression conics, the individual vertical ordinary conics and the crossed ordinary conic has a computable rational point. These assertions address prescribed coefficient residues. A rational point on the full surface would impose five simultaneous quadratic equations after eliminating \(t\).

## Choosing the residue symbols

Use primes greater than \(P=32768\), all 3 modulo 8. Each group consists of two primes. At a prime \(\ell\) of \(C_{ij}\) assign the symbol of every other coefficient by this rule:

| Index of the other coefficient | Its required symbol at \(\ell\) |
|---|---|
| \((i,j')\) with \(j'\ne j\) | \((2(j'-j)/\ell)\) |
| \((i',j)\) with \(i'\ne i\) | \(((i'-i)/\ell)\) |
| \((i',j')\) with both indices different | \(+1\) |

Here the symbols are mathematical Legendre symbols of the displayed signed integers. Their values are constant on primes 3 modulo 8. In addition require \((\delta/\ell)=1\) at every helper. Fix the whole product \(C_{ij}=1\bmod p\) for all odd \(p\le P\) outside \(N\).

For clarity, the signed pair construction in the companion prime-sampling theorem permits an arbitrary directed table of this kind. When extending a list with a new pair, prescribe sign \(\sigma\) for its target product at each of the two atoms of each earlier group \(G\). Independently, prescribe the same desired symbol \((G/b)\) on each of the two new atoms by imposing it on the first residue class \(b\). If \(a\) is the specified target product residue, then \((G/a)=1\): at the two old atoms the target signs have product \(\sigma^2=1\), and \(G=1\bmod4\). Thus the second class \(a/b\) has the same required symbol as the first. CRT makes the coset of eligible \(b\)'s nonempty with the density in the companion theorem. On the fixed small primes put \(a=1\), allowing \(b\) to range over all units there. This increases the moduli only by a fixed constant. New atoms are sampled beyond those primes. A very close exceptional character involving a private old group still affects at most one of the disjoint candidate lists. A shared character nontrivial at a fixed extra small prime is nontrivial on the allowed subgroup, and takes value \(+1\) on the common part of the target. The existing favorable-class argument applies. The native target \(c\) is a square, allowing the two sign families for \(\delta\), or the one positive sign when \(N\) is square. There are six stages. [Construction, cost and exceptional character argument](https://github.com/sashakolpakov/wimmelbilder/blob/6dde5a2e07cdc11c31bd6c490e91f01933ee109d/research/2026-12-12-032109-864042Z-hourly-b46dcff5074e/compatible-conic-coefficients-in-prescribed-residue-classes.md)

## Local points with nonzero gaps

At a helper \(\ell\mid C_{ij}\), take \(s=1\). Choose a nonzero \(g\in\mathbb F_\ell\) making the two values
\[
                 2(k-j)+(1-2i)g^2,\qquad k\ne j,
\]
nonzero squares. For the two quadratics their constant terms are distinct and nonzero modulo \(\ell\); both are squarefree and their roots over the algebraic closure are disjoint. Expanding the product of \((1+\chi(f))/2\), the two single sums each have absolute value at most one and the product sum at most \(3\sqrt\ell\). Removing zero arguments and \(g=0\) leaves at least \((\ell-2-3\sqrt\ell)/4-5>0\). Choose a unit \(w\) with \(\sqrt\delta\,w\equiv g\bmod\ell\) and set \(t=C_{ij}-2j-i\delta w^2\). The chosen coordinate is exactly 1. All five remaining right sides are units with the required symbols by the table, so their ratios to the coefficients have nonzero square roots over \(\mathbb Q_\ell\). [Weil's multiplicative character-sum bound, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14)

At any odd \(p\mid N\), take \(t=c,w=1,s=p\), using an integer representative of \(c\). Every ratio is a unit congruent to 1 modulo \(p\). The same argument with \(t=1,s=w=p\) works at the other odd primes up to \(P\). At 2 take \(t=1,s=w=4\); all coefficients and right sides are 1 modulo 8. For a remaining prime \(p>P\), take \(s=1\) and choose a unit \(w\) such that \(\delta w^2\) avoids \(0,\pm2,\pm4\). The six linear polynomials in \(t\) then have distinct roots. Expanding six prescribed sign conditions and removing those roots gives at least
\[
             (p-129\sqrt p)/64-6>0
\]
choices of \(t\), since \(\sum_{k=1}^6\binom6k(k-1)=129\). This gives six nonzero square roots by Hensel lifting. Over the reals take \(s=w=1\) and \(t\) sufficiently large.

Each row now has an everywhere locally soluble ordinary conic \(C_{i0}u^2-2C_{i1}v^2+C_{i2}z^2=0\). For an outside column \(j=0,2\), the ordinary conic \(C_{1j}x^2-C_{0j}y^2=z^2\) has the same local certificates at the helper primes as its signed version, since \(\delta\) is square there. For the crossed coefficients \(A=C_{00}C_{12}, B=C_{02}C_{10}\), the table gives \((B/\ell)=1\) at \(\ell\mid A\) and \((A/\ell)=-1\) at \(\ell\mid B\), hence \(Ax^2-By^2=-z^2\) is locally soluble at the odd coefficient primes. The edge and crossed ratios are 1 modulo 8. All these conics have real points. The ternary local-global theorem and the known coefficient factorizations give rational points in expected polynomial time. [Cremona and Rusin](https://johncremona.github.io/papers/conics.pdf)

The local proof does not provide a rational point satisfying both independent rows and the same two gaps. Sampling six actual prime labels in the rectangle is a different way to achieve the global equations, at the cost of allowing the coefficient residues to be chosen by that sampling law.
