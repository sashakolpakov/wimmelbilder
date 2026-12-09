# Short offset lists for powered projections on strided cells

Let \(n=pq\) for distinct odd primes \(p<q\). For \(1\le k<n\) and a unit \(c\bmod n\), take a uniform pair on \(y\prod_{j=1}^k(x-j)=0\bmod n\) and project to \(w=x+cy\bmod n\). For \(b\ge1\) independent records, condition on equality of their projected words, and then on the common word lying in a supplied cell \(E\). A cell is the conjunction of a fixed number \(D\) of tests \([a_iw+c_i]_n\in I_i\) or their complements, with binary coefficients and intervals in the canonical residue grid. A written path through a depth-\(D\) adaptive tree supplies such a cell. The strides may be nonunits. Wrapped intervals can be split at zero.

**Theorem.** Given \(q/p\le R\), the exact common word on any nonempty such cell can be sampled, for every binary \(b\), in expected bit work
\[
              O\!\left((1+k\sqrt R/n^{1/4})\,\operatorname{poly}_D(B)\right),
\]
where \(B\) is the total written bit length, including \(\log(2b)\). Empty cells can be recognized. In particular every \(k=O(n^{1/4})\) has polynomial cost at fixed \(R,D\), with no lower bound on the cell mass. Unrestricted words use \(D=0\). The necessary branch after one rejection is supplied by a factor revealed on that very proposal.

## A complete divisor test on the offsets

Write \(C=[1,k]\) in the canonical grid, \(s=\#\{r\in\{p,q\}:r>k\}\), and
\[
 d(w)=\#\{r\in\{p,q\}:r>k,\ [w]_r\in[1,k]\},\qquad
 t=(k/(k+1))^b.
\]
The weight on \(E\) is \(t^{d(w)}\): the permitted choices of \(x\bmod r\) consist of the offset residues together with \(w\bmod r\). A prime \(r\le k\) contributes constant fiber size. This is also the saturated modular-lines law on this squarefree modulus. [Fiber calculation](saturated-modular-lines-and-recorded-prime-thresholds.md#removing-the-higher-prime-power-digits)

At a written \(w\), search the full offset interval for divisibility \(r\mid j-w\). Set \(L=\lceil\log_2(n+1)\rceil\), cap \(R\) by \(n\), and use tiles of radius \(V=\lfloor n^{1/4}/(32\sqrt R)\rfloor\), with singletons if \(V=0\). At a tile center \(j_0\), take \(a=[j_0-w]_n\), \(u=L+2\) and dimension \(2u\). In order of degree use
\[
      n^{u-i}(X+a)^i\quad(0\le i<u),\qquad
      X^i(X+a)^u\quad(0\le i<u).
\]
After substituting \(VX\), the determinant of the coefficient lattice is \(n^{u(u+1)/2}V^{u(2u-1)}\). LLL and unscaling give a nonzero integer polynomial \(G\). At every \(|z|\le V\) where \(r\mid z+a\), one has \(r^u\mid G(z)\). Since \(r\ge\sqrt{n/R}\),
\[
 \frac{|G(z)|}{r^u}
 \le\frac{\sqrt{2u}\,2^{(2u-1)/4}n^{(u+1)/4}V^{u-1/2}}{r^u}
 \le\sqrt{2u}\,2^{(2u-1)/4}32^{-u+1/2}n^{1/8}R^{1/4}<1.
\]
The last inequality follows from \(R\le n<2^{u-2}\) and \(\sqrt{2u}\le2^{u/2}\). Thus rational polynomial factorization lists every eligible \(z\) as an integer root; test bounds and the actual gcd of \(j_0+z-w\) with \(n\). Using both endpoints of each tile takes \(O(1+k\sqrt R/n^{1/4})\) tiles or singleton gcds. All per-tile arithmetic has polynomial bit cost. [Translated list and explicit radius](translated-progressions-of-reflected-binomial-product-failures.md#finding-a-prime-contact-anywhere-in-a-tile)

The gcd may equal \(n\). Its offset must be the canonical \(j=w\), since \(1\le j\le k<n\). On \(C\) every active prime contributes and \(d(w)=s\). Outside \(C\), each active contact supplies a proper gcd; in the absence of one, the complete list certifies \(d(w)=0\). A proper gcd gives both primes and hence \(d(w)\) directly. If \(s\) is not initially known, first do the same search at \(w=0\). An input prime \(\le k\) occurs at its own offset and gives a proper gcd there. A search without a split proves \(s=2\). This preliminary test is valid because the radius bound covers both primes.

For \(b\le C_0 k\) pointwise evaluation alone gives a useful simpler conclusion. From **any** supplied sampleable prior on \(w\), rejection with probability of acceptance \(t^{d(w)}\) implements the corresponding relative weighting using at most \(e^{2C_0}\) proposals in expectation. Stronger amplification on strided cells uses the following construction.

## Conditioning with arbitrary binary amplification

Within \(E\), first draw a word with public weight \(\beta(w)=t^s\) on \(C\) and \(1\) outside \(C\). If a preliminary test already split \(n\), go straight to the factored sampler below. On \(C\) return the proposed word. Outside \(C\) do the complete offset test. If no proper gcd is found, return the proposal. Otherwise accept this very proposal with probability \(t^{d(w)}\). Only if it is rejected, use fresh tapes and the revealed factors to draw the desired law on all of \(E\).

Indeed the first proposal has acceptance \(t^{d(w)}/\beta(w)\) everywhere. Its accepted part is proportional to the true weight, and every rejection has supplied the factors. Restarting after rejection with the exact factored law therefore gives the true distribution, irrespective of the mean acceptance or which word revealed the split.

For the public proposal, count and unrank \(E\cap C\) and \(E\setminus C\); for the factored sampler, count and unrank the strata in \(E\) with \(d(w)=j\), \(0\le j\le s\). Each stratum is a disjoint union of constantly many cells after specifying separately whether the canonical residues modulo the active primes fall in \([1,k]\) and expanding interval complements. For an ordinary interval predicate at modulus \(N\), use an integer quotient \(v\) and impose \(\ell\le a w+c-Nv\le h\) with \(0\le\ell\le h<N\). Each eligible \(w\) has a unique such \(v\). Together with \(0\le w<n\), this gives bounded rational polytopes in at most \(1+D+2\) variables, even when a stride shares a factor with its modulus. Fixed-dimensional lattice counting computes the counts in polynomial bit time. Adding an upper bound on \(w\) permits uniform integer-rank selection by binary search. [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)

For counts \(N_j\) at exponents \(j\), remove empty strata and divide by the common factor \(t^{j_0}\) for the least occupied exponent \(j_0\). The remaining normalization \(\sum N_j t^{j-j_0}\) is at least one. The same rule handles a public proposal supported entirely inside \(C\). On \([0,1]\), clipped binary powering of \(k/(k+1)\) to exponent \(b(j-j_0)\) needs only \(O(L+\log(2b))\) extra bits for absolute accuracy after multiplication by counts and normalization. Independent uniform tapes and successively refined enclosures give exact categorical draws and acceptance coins in polynomial expected bit work. No tiny positive stratum weight has to be inverted.

## Unbalanced promises

* If \(p\le k<\sqrt n\) is promised, only \(q\) is active and \(s=1\) is known. Apply the tile proof for \(r=q\ge\sqrt n\) with \(R=1\), without the preliminary test at zero. All contacts needed outside \(C\) are listed, and any proper gcd found, including a contact with \(p\), supplies the split. The work is \(O((1+k/n^{1/4})\operatorname{poly}_D(B))\).
* A written lower bound \(p\ge2^h\) for \(1\le h<L\) gives work \(O((1+k\,2^{-h^2/L})\operatorname{poly}_D(B))\). In the preceding lattice use dimension \(d=8L\), vanishing power \(u=8h\), and degree \(i\) rows \(n^{u-i}(X+a)^i\) for \(i<u\), then \(X^{i-u}(X+a)^u\) for \(u\le i<d\). Use \(V=2^{\lfloor h^2/L\rfloor-5}\) when at least one, and singleton gcds otherwise. For this radius the base-two logarithm of the LLL evaluation bound divided by \(r^u\) is at most
\[
 \tfrac12\log_2 d+\tfrac{d-1}{4}
  +\tfrac{L u(u+1)}{2d}+\tfrac{d-1}{2}(h^2/L-5)-hu
 =\tfrac12\log_2 d-\tfrac94(d-1)+\tfrac h2-\tfrac{h^2}{2L}<0 .
\]
This gives complete coverage at both primes and permits the preliminary count test. In particular a fixed promise \(p\ge n^\alpha\) prices \(k=O(n^{\alpha^2})\) in polynomial work by rounding the lower logarithmic bound down. [Degree-tuned lattice radius](divisor-windows-for-polynomial-residue-rows.md#a-uniform-mixed-radius)

Without such promises the larger-prime list can miss an active contact at the smaller prime alone. The two-point cell \(E=\{0,1\}\) quantifies the missing information. For \(k<\sqrt n\), \(q\) is always active. At \(b=k\), the probability of zero is \(1/(1+t^s)\), where \(s=1\) if \(p\le k\) and \(s=2\) otherwise. As \(e^{-1}\le t\le1/2\), these two probabilities have a uniform positive gap \(t(1-t)/((1+t)(1+t^2))\). An all-ratio sampler for these restricted cells through \(k\le K<\sqrt n\) would therefore locate a promised \(p\le K\) by binary search with \(O(\log(2K)\log(2L))\) independent calls and constant success probability. This conclusion uses addressed cells and thresholds.

The synchronized-offset correction and conditional restart were developed in joint discussion.
