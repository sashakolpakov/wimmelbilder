# Lifting specified ideal halves through quadratic conductors

Let \(N=pq\) with distinct primes \(p,q>3\), let \(s=2\) or \(6\), and put \(O=\mathbb Z[\sqrt{-sN}]\). This is the maximal order, with fundamental discriminant \(\Delta=-4sN\). Given a proper invertible ideal class \(H'\) in \(O_f=\mathbb Z+fO\) and **one specified square root** \(P\) of its extension to \(O\), one can decide whether \(H'\) is a square and sample uniformly among all its square roots extending to \(P\). The cost is expected polynomial in the written input for the conductors below. In particular \(P\) may be a supplied split-prime ideal, with downstairs target \(P^2\), or a half recorded while producing a public class word. The operation also works for a numerical conductor \(f=N^j\) supplied as an integer, with no factorization of \(N\).

Any square \(H'\) has the same number of halves over **every** downstairs half of its extension. Two independently chosen halves lying over the same specified \(P\) induce the same downstairs native root up to global sign. These facts distinguish a computable lift over a known half from the additional task of obtaining a different native sign.

## Conductors, classes and the exact size of a fiber

Take a positive odd conductor in the form
\[
                  f=f_0\prod_{i=1}^r l_i^{e_i},\qquad
                  M=\prod_{i=1}^r l_i ,
\]
where the distinct odd primes \(l_i\nmid 6N\) and positive exponents are supplied, and every prime of \(f_0\) divides \(sN\). The factorization of \(f_0\) is optional. Its support promise can be tested by gcd with \((sN)^{\operatorname{bitlength}(f_0)}\). All complexity bounds include \(\log(2f)\), hence charge for the written conductor even when powers are used. Ideals can be supplied by lattice bases or forms. Extension and comparison of proper ideal classes, inversion, multiplication, and binary powering with form reduction take polynomial written bit work in these imaginary quadratic orders. A mismatch between \(\pi(H')\) and \(P^2\) can be detected before attempting any lift.

Write \(G=\mathrm{Pic}(O)\), \(G_f=\mathrm{Pic}(O_f)\), and \(C_f=\ker(\pi:G_f\to G)\), where \(\pi\) is extension of ideals. The extension is surjective and the ring-class exact sequence identifies \(C_f\) with
\[
                    (O/fO)^\times/(\mathbb Z/f)^\times .
\]
The units of both orders are \(\{\pm1\}\). At an unramified prime conductor \(l=l_i\), the local quotient is cyclic of order \(l-\chi_\Delta(l)\), by the split or inert finite-field descriptions below. Higher powers of \(l\) multiply that order by \(l^{e_i-1}\). At an odd ramified prime \(v^k\parallel f_0\) the local order is \(v^k\), which is odd. These counts follow by reducing units from \(v^k\) to \(v\): the numerator gains a factor \(v^{2(k-1)}\) and the rational units gain \(v^{k-1}\). At a ramified first power the residue algebra is the ring of dual numbers. Thus \(|C_f[2]|=2^r\). The local calculations are for the proof and require no native splitting data in the algorithm. [Conrad, ring-class exact sequence (5.7) and Theorem 5.3](https://kconrad.math.uconn.edu/blurbs/gradnumthy/conductor.pdf#page=16).

The discriminants \(\Delta\) and \(f^2\Delta\) both have 2-adic valuation three and the same residue modulo 32. The number of distinct odd prime divisors increases by exactly \(r\). The genus-number formula in this dyadic case and \(|A/A^2|=|A[2]|\) for a finite abelian group give \(|G_f[2]|=2^r |G[2]|\). Since the kernel on two-torsion already has size \(2^r\), extension maps \(G_f[2]\) **onto** \(G[2]\). [Ibukiyama, Proposition 3.4](https://arxiv.org/pdf/2303.14983#page=12).

Consequently
\[
                  C_f\cap G_f^2=C_f^2.                         \tag{1}
\]
Indeed if \(x^2\in C_f\) then \(\pi(x)\in G[2]\). Divide \(x\) by a two-torsion lift of \(\pi(x)\) to put its square root in \(C_f\). For \(H'\) a square, multiply any one of its halves by the upstairs two-torsion. Surjectivity and the kernel count show that there are exactly \(2^r\) halves over each individual downstairs half. If a chosen lift \(P'\) of \(P\) is available, then \(U=H'/(P')^2\) belongs to \(C_f\), and (1) gives the exact square test \(U\in C_f^2\). This equivalence is independent of which downstairs half was specified.

## An explicit solver that preserves the prescribed half

One can lift a supplied ideal class from any intermediate order by contraction of an integral representative coprime to \(f\). Such a representative is easily found even when the originally supplied ideal has norm divisible by the new conductor. For a primitive norm form \(F\), sample \(t\bmod fN\) and try \(F(1,t)\), testing its gcd with \(fN\). Modulo each odd prime dividing \(fN\), the nonzero polynomial \(F(1,t)\) has at most two roots. CRT gives success probability at least \(\prod_{v\mid fN}(1-2/v)\), with the product over distinct primes. Ordering them increasingly bounds the product below by \(2/((k+1)(k+2))\) for \(k=\omega(fN)\), since the \(i\)-th odd prime is at least \(i+2\). A unimodular variable substitution with first column \((1,t)\) supplies the equivalent ideal. Repeating within the same class preserves it. If \(fN\) has been given without its factorization, all executed tests are still ordinary gcds. The stated probability applies wherever the intermediate order is nonmaximal as well.

First take \(f=M\), so the nonnative conductor is squarefree. Contract a representative of \(P\) to get \(P'\), and form a fractional ideal \(Q\) in the kernel class \(H'/(P')^2\). Choose a generator \(\delta\) of the principal ideal \(QO\) by clearing denominators and Gauss reduction in the positive norm metric, checking equality of ideal norms. Since \(Q\subseteq QO\), the rescaled ideal \(A=\delta^{-1}Q\) is contained in \(O\); also \(MAO=MO\subseteq A\), since \(MO\subset O_M\) and \(AO=O\). At each \(l\mid M\), the image of \(A\) in \(O/lO\) is a line of the form \(u_l\mathbb F_l\) for a unit \(u_l\). This follows from local invertibility over \(O_M\), whose reduction at \(l\) is the scalar subfield, and \(AO=O\). Ordinary reduction of a lattice basis gives the line and a nonzero generator. Conversely, the inverse image in \(O\) of a tuple of unit lines is a fractional invertible \(O_M\)-ideal extending to \(O\). Multiplication of their classes multiplies the corresponding lines, by checking the local principal generators. Rational rescaling modulo each \(l\) leaves its line unchanged.

If \(O/lO=\mathbb F_l\times\mathbb F_l\), encode the line by the quotient of the two coordinates of its unit. Square testing and extraction are ordinary finite-field operations on this quotient. A chosen square root \(v\) gives the line represented by \((v,1)\). If \(O/lO=\mathbb F_{l^2}\), send \(u_l\) to \(u_l/\bar u_l\) in the norm-one group. This is an isomorphism on unit lines. Test squareness in that cyclic group of order \(l+1\). If the test passes, a finite-field square root \(w\) and its opposite are both in the norm-one group. For \(w\ne-1\), the element \(1+w\) divided by its conjugate gives \(w\); for \(w=-1\), use a nonzero trace-zero element. This recovers a line for each desired square root. The split/inert test and identification of the finite algebras use the known discriminant and the supplied prime. Standard randomized finite-field square-root extraction costs expected polynomial time in \(\log l\); no discrete logarithm is required. [Menezes, van Oorschot and Vanstone, Handbook of Applied Cryptography, §3.5](https://cacr.uwaterloo.ca/hac/about/chap3.pdf).

Any failed local test certifies that the supplied \(H'\) has no square root anywhere in \(G_M\), by (1). Otherwise choose one of the two roots independently and uniformly at every prime. Recover the ideal \(V\) of those lines by CRT and HNF. Then \(P'V\) is the requested uniform half above \(P\). An explicitly supplied tuple of signs selects its particular answer. Writing all answers costs their number; sampling one uses only \(r\) independent bits besides the arithmetic randomness.

For general \(f\), first solve in \(O_M\) on the extension of \(H'\) to that order. The kernel of \(G_f\to G_M\) has the known **odd** order \(b=f/M\), by the local counts. Lift the chosen middle half by conductor-coprime contraction to any class \(Y\in G_f\). Now \(Q'=H'/Y^2\) belongs to this odd kernel. Its unique square root there is \((Q')^{(b+1)/2}\), so return \(Y(Q')^{(b+1)/2}\). This gives exactly one top half per middle half. For \(f=N^j\) the last step is the entire correction. At \(f=N\) in particular, \(O/NO=(\mathbb Z/N)[z]/(z^2)\), and quotienting by its scalar units identifies the kernel with the additive group \(\mathbb Z/N\). This use of a conductor supported at ramified native primes differs from a conductor \(N\) in an auxiliary field unramified there.

## Separating the two-primary component over a published odd key

There is a second operation when the downstairs class is an odd key produced with a retained odd-half ladder. Compute the full kernel order
\[
                    c=f_0\prod_i l_i^{e_i-1}(l_i-\chi_\Delta(l_i)),
                    \qquad d=v_2(c).
\]
It has polynomially many bits in the input. At acquisition prescribe a ladder of depth at least \(d\) for the downstairs key \(h\), or use an already available ladder of that depth. In the former case publish \(h=g^{2^{b+d}}\) with \(2^b>|G|\), retaining \(k=g^{2^b}\), so that \(k\) has odd order and \(k^{2^d}=h\). This costs \(d\) extra squarings. It makes no request to invert a previously published shallow key. [Construction and privacy of the retained odd halves](https://github.com/sashakolpakov/wimmelbilder/blob/d66f2421345c1a73267136f7bb793b53ad563760/research/2026-12-12-053048-138728Z-hourly-162747d1310a/public-odd-halves-and-oriented-conic-returns.md).

For any supplied lift \(X\in G_f\) of \(h\), lift \(k\) arbitrarily to \(Y\in G_f\) as above. Since the two-primary component of \(Y\) projects trivially, it lies in \(C_f\) and is killed by \(2^d\). Thus \(U=X/Y^{2^d}\) belongs to \(C_f\) and has exactly the two-primary component of \(X\). Choose an exponent \(e\) congruent to one modulo \(2^d\) and zero modulo the odd part of \(c\). Then \(X_2=U^e\) and \(X_{\rm odd}=X/U^e\) are both acquired. For \(d=0\), take \(e=0\) and \(k=h\). This uses no factorization of the odd part of the kernel order and no class-number estimate beyond the original ladder bound. The removed component lies in the conductor kernel, so this decomposition preserves the specified downstairs odd class.

## Genus refinements and the native return

At a single odd unramified prime \(l\), write \(n=l-\chi_\Delta(l)\). The two halves above a specified downstairs half differ by the unique involution in the cyclic kernel. If \(n\equiv2\bmod4\), that involution is outside the upstairs square subgroup by (1). The two answers therefore occupy different genera. If \(4\mid n\), the involution is already a square in the kernel, and both answers are in the same genus. This concerns the paired lifts above a *given* downstairs half. A further demand for a specified upstairs genus can distinguish downstairs candidates; the equal-fiber statement for ordinary square roots does not assert independence after arbitrary additional filtering.

The native tag of an ideal square is defined in the base field using \(\sigma(\sqrt{-sN})=0\bmod N\). For fixed downstairs target \(H\), halves \(I,J\) have tag ratio modulo global sign equal to the native sign of the two-torsion class \([J/I]\). If \(I,J\) extend to the same base half class after an upstairs construction, their downstairs quotient is principal, hence their tags agree after transporting to the same oriented target. If one projects two upstairs halves that are in different base classes, a mixed return still requires their downstairs quotient to have mixed native sign. The procedures above access any **specified** fiber, including the two separate branches at every unramified prime, without generating this unknown quotient. [Native-root tags and change of half, equation (2)](https://github.com/sashakolpakov/wimmelbilder/blob/d66f2421345c1a73267136f7bb793b53ad563760/research/2026-12-12-053048-138728Z-hourly-162747d1310a/public-odd-halves-and-oriented-conic-returns.md).

For a finite check, take \(N=35\). Enumerating all reduced primitive forms, testing their squares by PARI, and extending their classes gives the following counts over the identity target. The last entry is the number computed over **each** individual downstairs involution, including the identity.

| Base discriminant | Conductor | Base class number | Upstairs class number | Downstairs halves | Upstairs halves | Per downstairs half |
|---:|---:|---:|---:|---:|---:|---:|
| −280 | 11 | 4 | 48 | 4 | 8 | 2 |
| −280 | 13 | 4 | 56 | 4 | 8 | 2 |
| −280 | 35 | 4 | 140 | 4 | 4 | 1 |
| −840 | 11 | 8 | 96 | 8 | 16 | 2 |
| −840 | 13 | 8 | 112 | 8 | 16 | 2 |
| −840 | 35 | 8 | 280 | 8 | 8 | 1 |

The finite check illustrates the classical exact sequence and genus counts used in the argument. The constructive conclusion is the ability to decide an arbitrary lifted square instance with a supplied downstairs half, and to realize its requested local choice in polynomial bit work. There is no proved target-cost method here for supplying a second, mixed downstairs half.
