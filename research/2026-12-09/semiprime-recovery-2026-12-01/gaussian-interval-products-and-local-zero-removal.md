# Gaussian interval products and local zero removal

For odd squarefree \(N\), write \(s(N)=\#\{p\mid N:p\equiv5\pmod8\}\bmod2\). An interval product of \(x+i\) detects split primes whenever the interval meets a local root of minus one. Its symmetric unit version has a public quartic symbol. A different product that removes zeros separately at each Gaussian prime has the complementary sign needed for \(s(N)\). Computing that local removal remains the missing operation. [Full Gaussian quartic symbols](full-gaussian-quartic-symbols-on-rational-moduli.md)

## Interval products and the cost of a root hit

For an integer interval \(I\), put \(P_I=\prod_{x\in I}(x+i)\) and \(W_I=\operatorname{Nm}P_I=\prod_{x\in I}(x^2+1)\). Since \(N\) is squarefree,
\[
 \gcd(N,W_I)=\prod_{\substack{p\mid N,\ p\equiv1\pmod4\\
                         x^2\equiv-1\pmod p\text{ for some }x\in I}}p.     \tag{1}
\]
At inert primes every factor has nonzero norm. At split primes there are two roots of minus one, giving exactly the condition in (1). The gcd is thus a direct observable when the product has been evaluated modulo \(N\).

For a distinct-prime semiprime \(N\equiv5\pmod8\), take the positive prefix of length \(\lfloor\sqrt N/2\rfloor\). If both primes are inert the gcd is one. If both split, the smaller prime is at most \(\sqrt N\), and one of its two roots lies in that prefix. The two possibilities are exactly the prime-residue pairs \(\{3,7\}\) and \(\{1,5\}\) modulo eight, so this gcd determines \(s(N)\) on that branch.

The ordinary written norm has \(\Theta(L\log(L+1))\) bits on the positive prefix of length \(L\ge2\). That length is avoided by working in \((\mathbb Z/N\mathbb Z)[i]\). The straightforward modular product uses \(L\) factors. A faster upper bound uses blocks of size \(b=\lceil\sqrt L\rceil\): build the polynomial \(\prod_{j=0}^{b-1}(T+j+i)\) by a product tree, evaluate it at all complete block starts by a monic product and remainder tree, and multiply the block values and at most \(b-1\) remaining factors. Monic remaindering needs no inversion of differences of evaluation points over the composite coefficient ring. Fast polynomial arithmetic gives \(\widetilde O(\sqrt L\operatorname{poly}(\log N+\log(L+2)))\) bit work. At the displayed semiprime prefix this is an \(N^{1/4}\) bound up to polylogarithmic factors, above the quarter-exponential target. If the modular product is a unit, its two written coordinates also suffice for the factor-free quartic Jacobi computation.

For a uniformly translated length-\(L\) interval modulo \(N\), the chance of a hit at a given split prime \(p\) is at most \(\min(1,2L/p)\). There are at most \(2L\) possible starting residues modulo \(p\). Thus independently shifted intervals of total length \(N^{o(1)}\) have vanishing hit probability on balanced semiprimes. This estimate concerns those interval probes and does not bound arithmetic choices of starts correlated with the roots.

## Symmetric units and primewise zero removal

Pairing opposite integers gives the exact identity
\[
 \prod_{x=-L}^{L}(x+i)=i(-1)^L\prod_{x=1}^{L}(x^2+1).                    \tag{2}
\]
The quartic symbol of its rational factor is one when the product is a unit. Hence the symbol is \([i/N]_4=(2/N)\), which counts prime classes three and five together. The same argument applies if the product uses only indices for which \(\gcd(x^2+1,N)=1\). That global deletion rule is symmetric, and the central term \(i\) is always retained.

A different deletion gives an exact complementary identity. At each Gaussian prime \(\pi\mid(N)\) over the rational prime \(p\), form the product of \(x+i\) for \(0\le x<N\), omitting the factors that vanish modulo \(\pi\) only at that component. If \(p\) splits, one term vanishes in each length-\(p\) block at that component. The retained terms are all the nonzero elements of \(\mathbb F_p\), whose product is \(-1\). The block count \(N/p\) is odd, so the component product is \(-1\) at both conjugate primes. Their two quartic symbols multiply to one. If \(p\) is inert, the complete length-\(p\) block has product
\[
                         \prod_{x\bmod p}(i+x)=i^p-i=-2i.
\]
The rational factor \(2\) and the sign have trivial quartic symbol at an inert denominator, while \([i/p]_4=(-1)^{(p^2-1)/8}=(2/p)\). Again the odd block count does not affect this sign. Therefore, if \(J_{\rm loc}\) denotes the product of the quartic symbols of the locally retained products, then
\[
    J_{\rm loc}=(-1)^{\#\{p\mid N:p\equiv3\pmod8\}},\qquad
                       (2/N)J_{\rm loc}=(-1)^{s(N)}.                   \tag{3}
\]
Unlike (2), this product omits a factor at the component where it vanishes and retains it at all other components where it is nonzero.

Equivalently, the retained product is the first nonzero coefficient of \(\prod_{x=0}^{N-1}(i+Y+x)\) at each component. Modulo \(\pi\) that polynomial is \(((i+Y)^p-(i+Y))^{N/p}\). The local leading order at \(Y=0\) is \(N/p\) in split components and zero in inert components. If all the first nonzero coefficients were returned as one Gaussian residue \(A+Bi\bmod N\), then \(A\equiv-1\pmod p\) at split primes and \(A\equiv0\pmod p\) at inert primes. In the latter case \((-2i)^{N/p}\) is purely imaginary because \(N/p\) is odd. Thus \(\gcd(N,A+1)\) would also return the product of the split primes. Formula (3) only needs the aggregate scalar symbol, and does not prove that computing the scalar requires returning these component data.

## What a written norm relation supplies

Let \(\alpha\in\mathbb Z[i]\) be given with \(\operatorname{Nm}\alpha=dN\) and \(\gcd(d,N)=1\). An inert prime has even valuation in every Gaussian norm. Since \(N\) is squarefree, this relation certifies that all its primes are split, and then \(s(N)\) is computed from \((2/N)\). This use of the relation pays for the needed support distinction by the relation's own norm constraint.

For a unit relation \(\operatorname{Nm}\alpha=aN+d\) with \(\gcd(d,N)=1\), the Jacobi square is already \((d/N)\). To track the full phase, write \(\alpha=i^j(1+i)^e\gamma\) with \(\gamma\) primary, and write \(N^*=\sigma N\) for the signed primary associate. Since \(\gamma\mid\operatorname{Nm}\alpha\), when \(\gcd(a,\operatorname{Nm}\gamma)=1\) its reciprocal symbol satisfies
\[
                 [N^*/\gamma]_4=[-\sigma d/\gamma]_4/[a/\gamma]_4.     \tag{4}
\]
Both numerator constants in (4) are now the written integers of the norm relation, and the remaining phase is the dyadic factor from the full Gaussian reciprocity formula. For fixed nonzero \(a,d\) and supplied sign \(\sigma\), the symbols on the right depend only on the coordinates of \(\gamma\) modulo \(16a_0d_0\), where \(a_0,d_0\) are the positive odd parts. The sign \(\sigma\) is determined by \(N\bmod4\). To see the coordinate dependence, flip the signed primary associates of those odd parts by reciprocity and apply the unit and \(1+i\) supplements to the powers of two. For instance, a representation of \(N-1\) makes \([N^*/\gamma]_4=[\sigma/\gamma]_4\) since \(N\equiv1\pmod\gamma\). These are paid evaluations for a supplied relation. They give no acquisition of a relation whose angular data or support singles out the unknown bit for all \(N\).
