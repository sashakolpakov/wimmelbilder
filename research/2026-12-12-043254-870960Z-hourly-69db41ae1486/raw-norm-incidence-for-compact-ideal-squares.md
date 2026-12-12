# Raw-norm incidence for short witnesses in compact ideal squares

Let \(N=pq\) with distinct odd primes and \(p,q\asymp\sqrt N\), with fixed balance constants. Put \(\theta^2=-N\), \(O=\mathbb Z[\theta]\), and write \(s(a+b\theta)=a\pmod N\). Let \(B\) be an invertible integral \(O\)-ideal of norm \(A\) prime to \(N\). A mixed witness of height \(D\) for the square word \(B^2\) is a pair

\[
  x\in B^2,\qquad \mathrm{Nm}(x)=A^2d^2,\qquad 1\le d\le D,\qquad (d,N)=1
\]

for which \(s(x)/(Ad)\) is \(+1\) at one native prime and \(-1\) at the other. This is the comparison with the half-word norm reference in the [small-denominator reader](small-denominator-native-roots-for-compact-imaginary-ideal-products.md). We count norms that can work with any orientation of the ideals. All estimates below concern this square-word comparison at height \(D\le N^{1/4}\exp(CQ)\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\) and \(C\) is fixed.

## A necessary norm equation

Every mixed witness implies the existence of integers \(u,v\), not both zero, and a positive integer \(d'\le2D\) such that

\[
               p u^2+q v^2=c A d',\qquad c\in\{1,4\}.             \tag{1}
\]

Here is a proof that also accounts for even denominators. Work in the maximal order \(O_K\) of \(K=\mathbb Q(\theta)\). Extension of an invertible ideal from \(O\) preserves its norm: locally at every rational prime it is an invertible rank-one module over a semilocal ring, hence a principal ideal, and multiplication by a local generator has the same norm determinant in both orders. The two native residue maps also agree on \(O\). Write \(\widehat B=BO_K\) and \(J=(x)\widehat B^{-2}\). This is integral of norm \(d^2\) and is a unit at both native primes. At a split rational prime remove the two common exponents as a rational ideal, leaving one even exponent because their sum was even. An inert prime ideal is rational, and an exponent at a remaining ramified prime is even because its residue degree is one. This gives \(J=(h)C_0^2\), where \(h\) divides \(d\) and \(C_0\) is integral of norm \(d/h\). In particular \(x/h\) generates \((\widehat B C_0)^2\), with unchanged normalized native marks.

Write \(F=\widehat B C_0\). Its class is of order dividing two, so it has a conjugation-stable fractional ideal representative. Indeed \(\overline F=(g)F\) with \(g\bar g=1\). Choose \(\beta\) with \(\bar\beta/\beta=g\), using \(1+\bar g\) if \(g\ne-1\) and \(\theta\) otherwise. Then \(F/\beta\) is stable. Removing rational fractional factors leaves a product \(R\) of distinct ramified prime ideals and gives \(F=(\beta')R\). The generator of \(F^2\) is \(\pm\mathrm{Nm}(R)(\beta')^2\), since the only units of \(O_K\) are \(\pm1\). Dividing by \(\mathrm{Nm}(F)\) gives \(\pm\beta'/\overline{\beta'}\). At a native prime, conjugation is trivial on the residue field and sends the uniformizer \(\theta\) to its negative. The local mark is therefore \(\pm(-1)^{v_{\mathfrak p}(\beta')}\) with the same initial unit sign at both primes. Since \(F\) is a unit there, the mixed mark means that \(R\) contains exactly one of the two native primes. Their classes agree because their product is \((\theta)\).

Let \(P\) be the ramified prime over \(p\). If \(2\) is ramified in the maximal order, write \(T_2\) for its prime ideal of norm two and square \((2)\). The argument gives \([C_0]=[\widehat B]^{-1}[P]\) or \([\widehat B]^{-1}[PT_2]\), with the second option available only in the dyadic ramified case. In the second option multiply \(C_0\) by \(T_2\). Thus an integral ideal of norm \(d'\le2D\) has class \([\widehat B]^{-1}[P]\). Its product with \(P\widehat B\) is principal with a generator \(w\in P\) of norm \(pAd'\). If \(O_K=O\), write \(w=pu+v\theta\). Otherwise \(w=(pu+v\theta)/2\), because the rational numerator must be divisible by \(p\). These give (1). All use of a ramified prime or hidden factor in this argument is for the proof.

## Integer and prime inventories

Equation (1) first requires \(8AD\ge\min(p,q)\). Thus neither a single auxiliary norm \(\exp(O(Q))\) nor a whole raw norm of that size can work at this height. The same conclusion holds for an integral representative of small norm in the half-word class as far as the short-class condition is concerned.

Fix an integer \(X\ge1\). For \(A\le 2X\) the nonzero pairs in (1) satisfy

\[
              p u^2+q v^2\le16 X D.
\]

Their count is \(O(XD/\sqrt N)\), uniformly even when this expression is small. If there are any pairs then \(XD/\sqrt N\) is bounded below by a positive constant. The two coordinate bounds are then \(O(\sqrt{XD/\sqrt N})\), and the usual integer rectangle count has the stated order. Each pair permits only divisors \(A\) of its nonzero form value. For \(X\le N^M\) with fixed \(M\), every value is of polynomial numerical size and has \(N^{o(1)}\) divisors uniformly. The elementary estimate follows from \(e+1\le \ell^{\varepsilon e}\) for all sufficiently large primes \(\ell\), with a bounded multiplicative factor for each of the finitely many smaller primes. Therefore uniform sampling of integer norms in \((X,2X]\) gives a mixed-witness probability at most

\[
                    \frac{D}{\sqrt N}N^{o(1)}.                      \tag{2}
\]

If \(N^\epsilon\le X\le N^M\) with fixed \(\epsilon>0\), each value has \(O_{\epsilon,M}(1)\) prime divisors in that interval, by taking logarithms. The number of prime norms that can work is \(O_{\epsilon,M}(XD/\sqrt N)\). Uniform sampling among all primes in the interval thus has hit probability \(O_{\epsilon,M}(D\log X/\sqrt N)\) by the prime number theorem. These statements permit the choice of an orientation using the sampled norm. They make no prime-density assumption for a splitting restriction. Conditioning either law on a further event of probability \(\pi>0\) multiplies the upper bound by at most \(1/\pi\); rejection costs must be included.

## The actual dense prime-triple bank

Use the bank in [Dense graphs of prime rectangles at the quarter budget](dense-graphs-of-prime-rectangles-at-the-quarter-budget.md). Its exact block law is enough here, so the graph minimum-degree bound is unnecessary. Put \(T=N^2\), take the public integer \(j_0\asymp Q\) from that construction, and set \(t=\lceil j_0^{1/3}\rceil\), \(S=2^t\), \(M_0=2^{j_0}\), \(\delta=2^{-2t}\). A valid row is a ticket \((b,s)\), \(1\le s\le S\), whose labels \(b+2j s^2\) for \(j=-1,0,1\) are primes in \((T/2,T]\), all \(3\bmod8\), with the same symbol \((N/\ell)\). Split the centers in each residue modulo \(4N\), separately for each \(s\), into blocks of \(M_0\) positions. A block is accepted when it has at least \(\delta M_0\) valid rows.

The row population before the block test is \(\gg T/\log T\). In detail, primes \(3\bmod8\) in the band have fixed positive relative density among primes through \(T\). The larger of the two symbol classes retains fixed density, and successive applications of the short polynomial progression theorem to \(0,2s^2,4s^2\), deleting three primes each time, give \(\gg T/\log T\) distinct row tickets for \(s\le(\log T)^a\) for a fixed \(a\). The public \(S\) eventually exceeds this cap. Sparse blocks discard at most \(S(T+4NM_0)\delta=o(T/\log T)\) valid tickets. Write \(D_{\rm bank}\gg T/\log T\) for the surviving population. Uniform proposals of \((b,s)\), exact row tests, and the block test give uniform accepted tickets. This has expected \(\exp(O(Q))\) bit work since one block costs \(M_0\operatorname{poly}(\log N)\) and success probability is \(\gg1/(S\log T)\). [Tao and Ziegler, Theorem 5](https://arxiv.org/pdf/1409.1327#page=5)

The probability of an accepted block with \(V\) valid rows is \(V/D_{\rm bank}\). If one then chooses a uniform vertex in the full accepted block, the chosen ticket is again exactly uniform over the accepted population. More generally the entire block contains a specified prime \(\ell\) with probability at most

\[
             \frac{3 S M_0}{D_{\rm bank}}=\frac{\alpha}{T},
             \qquad \alpha=\exp(O(Q)).                             \tag{3}
\]

For each \(s\) and label index \(j\), the identity \(b=\ell-2j s^2\) identifies at most one ticket and hence at most one block. This bound therefore allows any choice of a vertex after seeing that block, including retention of a graph component or examining all available labels. If one tests the ideal with norm \(\ell\) as the base of a square word, only split \(\ell\) are usable. The incidence bound counts both symbols and continues to hold for every orientation of the split ideals. Combining (3) with the prime inventory bounds the probability of any successful such single-label square comparison in the accepted block by \(N^{-1/4+o(1)}\).

## Products across independent banks

Take \(k\le C_1Q\) independent accepted blocks for a fixed \(C_1\). The choice of labels and orientations may depend jointly on the blocks. Consider one prime from each block and an integral ideal \(B\) of raw norm \(A=\ell_1\cdots\ell_k\), used through its square word. A mixed witness implies (1), with \(A\le T^k\) and \(cd'\le8D<T/2\) for large \(N\). The nonzero form value in (1) now determines \(A\) uniquely: take all its prime factors in the bank interval \((T/2,T]\), with multiplicity. The multiplier \(cd'\) has none of them. This argument does not use a bound on the number of factorizations of integers of size \(T^k D\).

At most \(O(T^k D/\sqrt N)\) nonzero integer pairs can occur as above. For each of their possible products there are at most \(k!\) assignments of its prime factors to the ordered blocks. Independence of blocks and (3) bound the probability for each ordered tuple by \((\alpha/T)^k\), regardless of how the labels are subsequently chosen. The probability that any choice works is at most

\[
        O\!\left(k!\,\alpha^k\frac{D}{\sqrt N}\right)
          =N^{-1/4+o(1)}.                                         \tag{4}
\]

The last bound uses \(Q^2=o(\log N)\), and is uniform in the stated range of \(k\). A union bound gives the same exponent when any nonempty subset of \(O(Q)\) independent blocks may be used. This calculation is for a half word built by taking one label per independent block, with one factor in its raw norm per chosen label. Products taking several related labels from the same block, numerical powers of a label, and nonuniform auxiliary norm laws require different incidence estimates. It says nothing about the ordinary vertical conic product or about factor returns through a separate gcd in ideal arithmetic. It also does not supply the input-only bias needed to find short mixed witnesses at the target cost.
