# Spatial frequency updates beyond the central angular band

For arbitrary integer \(k\) and a supplied factorization of \(m=|N-k|>0\), the exact law of \(h\mid k\) in the primitive Fourier experiment can be sampled in expected bit work polynomial in the input bit lengths and the **numerical value** \(R=1+\lceil|k|/H\rceil\). The output includes the factorization of \(h\). In particular \(|k|/H\le L_N[1/4,O(1)]\) stays within quarter-exponent cost when the other data have polynomial bit length. This extends the [central-band sampler](spatial-fourier-sampling-from-a-factored-angular-offset.md), which defines \(W,z(a,j),v=a/H\), and the positive expansion over \(a\mid m\) and \(j\ge1\). The proof below pays for small acceptance probabilities near zeros of the sine.

The central theorem handles \(r=|k|/H\le1/2\). Assume now \(r>1/2\). Put \(n=\lceil\log_2(2mH(1+|k|))\rceil+2\), \(P=n+R\), and \(U=100P^2\). The following weak bound will suffice for the very far tail:
\[
                         Z=\sum_{a,j}z(a,j)\ge 2^{-O(P)}.
\tag{1}
\]
Indeed take \(a=1\) and an even squarefree \(j\in[J,16J]\) with \(J=\max(H,2|k|)\). Such a \(j\) exists by the integer count in the central proof. Then \(\rho_1(j)=1\), \(|k|/j\le1/2\), and \(1\le j/H\le32R\). This one term, including the \(H^{-2}\) scaling, gives (1).

Use the same parity and rounded-log divisor groups as in the central proof with a finer score scale \(D\). For representative \(a_*\), let \(w=a_*/H\). Choose \(D\) to be a sufficiently large fixed constant times \(\lceil n(U+R^2)\rceil\). Then every \(v\) in its group differs relatively from \(w\) by at most \(2n/D\). The fixed constant is chosen after the fixed threshold below. There are polynomially many states and transitions in \(n,R\).

### Groups of very small divisors

When \(w\le1/(10^6R)\), put \(J=H/a=1/v\ge 5\cdot10^5R\). A positive fraction of the integers \(j\in[J,2J]\) are even squarefree and satisfy \(\|k/(aj)\|\ge10^{-6}\), where the norm denotes distance to the nearest integer. To verify the squarefree count, write \(j=2u\). There are at least \(J/4-1\) odd integers \(u\in[J/2,J]\), and at most \(J(1/9+1/8)=17J/72\) positive integers up to \(J\) are divisible by an odd prime square. For this last bound, keep \(1/9\) and use \((2i+1)^{-2}\le1/(4i(i+1))\) for \(i\ge2\). The absolute phase \(|k|/(aj)\) ranges over \([r/2,r]\) and its inverse map has derivative at most \(4J/r\) in magnitude. For distance less than \(\delta\) from an integer, at most \((r+3)(8\delta J/r+1)\) integer \(j\)'s are lost. With \(\delta=10^{-6}\) and the stated \(J\), this is less than \(J/300\). On the retained indices \(W(vj)\) is bounded below and the squared sinc is \(\gg R^{-2}\). The even-squarefree product bound consequently gives
\[
                z_a\gg v/[R^2(1+\log(2m))^2].
\]
For these divisors retain the old geometric blocks of length \(\lceil1/v\rceil\), with bin envelope \(Cw/R^2\) for a fixed absolute \(C\). This is valid because \(\operatorname{sinc}^2(k/(aj))\ll(vj)^2/R^2\), and \(x^2 W(x)^2\ll e^{-x}\). The same block calculation as in the central sampler bounds the weight divided by its proposal probability. The integer interval for \(j\) is sampled with its factorization.

### Tracking sinc zeros in the remaining groups

For \(w>1/(10^6R)\) enumerate \(1\le j\le \lfloor U/w\rfloor\), which takes \(O(UR)\) values up to an absolute constant. Skip nonsquarefree \(j\) and the case of even \(a\) and odd \(j\), determined by group parity. In every remaining case the product \(\rho_a(j)\) is at least \(c/(1+\log(2m))^2\). For this group and \(j\) put \(t=\operatorname{round}(k/(a_*j))\). The refined mesh ensures
\[
        |k/(aj)-t|\le5/8 .
\]
Indeed \(|k/(a_*j)|\le10^6 R^2\) and the relative change in \(a\) is at most \(2n/D\) up to an absolute factor. Hence \(\operatorname{sinc}^2(k/(aj))\) is between two constant multiples of \((k-taj)^2/k^2\), with exact zeros preserved. This uses \(|\sin(\pi x)|=|\sin(\pi(x-t))|\) on \(|x-t|\le5/8\), including its removable quotient at zero.

The positive factors \(v^2 W(vj)^2\) are also uniformly comparable within this group. The logarithmic derivative of \(W(x)^2\) with respect to \(\log x\) is \(O(1+x+1/x)\). Here \(1/(2\cdot10^6R)\le vj\le2U\), so the chosen mesh gives a bounded change in its logarithm. We may compute a common positive rational upper bound \(E_{*,j}\) on \(v^2 W(vj)^2\) which is within a fixed factor of every such value. For example take a certified factor-two upper estimate at \(w\) and multiply by a sufficiently large fixed constant. Absolute precision \(O(U+R+n)\) bits, with a suitable fixed multiplier, suffices even for the smallest \(wj\). Give each divisor in the group the proposal weight
\[
                    E_{*,j}(k-tja)^2/k^2 .
\tag{2}
\]
This bounds \(z(a,j)\) and its sum on this part costs at most \(O((1+\log(2m))^2)\) times the corresponding true mass. Exact zero weights are omitted.

Three integer moments implement (2) without listing the divisors. Alongside the counts in the divisor dynamic program maintain the sums of \(a\) and \(a^2\) in each state. A prime-exponent transition multiplies those moments by the prime power and its square, respectively. A branch total for \((k-tja)^2\) is the linear combination of the three moments given by expanding that square. During backward sampling the already chosen product \(a_0\) replaces \(tj\) by \(tja_0\) in this calculation on each predecessor state. The resulting integers are nonnegative and are computed exactly, including when large terms cancel. The moment totals are at most \(m^2\tau(m)\); the remaining factors have polynomial bit length. This gives both the total group weight and an exact conditional divisor draw. Factoring each enumerated \(j\) by trial division is within the stated numerical cost.

### Preserving the infinite tail

For each divisor in a remaining group also assign the positive proposal weight \(2^{-P^2}\) to \(j>J_*=\lfloor U/w\rfloor\). Choose \(a\) uniformly within the group for this component. With \(B=\lceil1/v\rceil\), choose a geometric \(s\ge0\) of probability \(2^{-s-1}\) and sample a uniform factored integer \(J_*+sB<j\le J_*+(s+1)B\). The expected prefix-rejection cost is at most \(1+s+J_*/B=O(1+s+U)\) calls. For these \(j\) we have \(vj>U/2+s\). The true weight divided by the conditional \(j\)-proposal is at most
\[
          C\,B v^2\, 2^s e^{-vj}\ll e^{-U/4}.
\]
For example absorb the factor \(Bv^2\le v+v^2\le vj+(vj)^2\) into \(e^{vj/4}\); \(2^se^{-3s/4}\le1\). The resulting bound is at most \(2^{-P^2}\), increasing the fixed numerical multiplier in \(U\) if necessary. The sum of all tail proposal weights is at most \(m\,2^{-P^2}=O(Z)\) by (1); the implied absolute constant absorbs finitely many small \(P\).

Normalize the combined proposal totals of the very-small groups, finite group-and-\(j\) pairs, and far tails. After proposing \((a,j)\) accept with its true weight divided by its unnormalized proposal weight. On (2) one may cancel the integer-square factor before the real comparison, using the squared sinc of \(k/(aj)-t\). The remaining acceptance comparisons and factored interval draws have polynomial expected bit work as in the central sampler. Rational totals involve polynomially many terms of polynomial bit length. The overall proposal-to-target mass ratio is \(O((1+\log(2m))^2)\). This proves exact sampling of the full infinite conditional law with the claimed cost. The factorization input remains necessary for this construction. Applying it to successive factored offsets does not by itself sample an angular congruence with its correct spatial marginal.
