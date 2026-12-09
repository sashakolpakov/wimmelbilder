# Sharp divisor heat sums in a supplied operand residue

Let \(N\ge2,\ M\ge1,\ (N,M)=1,\ J\mid M\), and supply \(r\bmod J\) and a nonnegative integer \(A_0\). Write \(L=\operatorname{bitlen}(N)\). The cutoff \(A_0\) is independent of the order \(E\). For integer \(b\ge0\) put \(P=b+4L+16\). For every binary integer \(E\ge64P\), the positive sum
\[
 Z_{J,r}=\sum_{\substack{x,y>A_0\\xy\equiv N\bmod M\\x\equiv r\bmod J}}
 x\,\big[4\,2^{-xy/N}(1-2^{-xy/N})\big]^E
\]
over integer pairs can be computed to absolute error \(2^{-b}\) in deterministic bit work
\[
 \left(1+\frac NM\sqrt{\frac{P}{E}}\right)
 \left(1+\frac{N^{1/4}}{J}\right)
 \operatorname{poly}\big(L,b+1,\operatorname{bitlen}(E,M,J,r,A_0)\big).
 \tag{1}
\]
Here the last bit length denotes the total written length. The powers need no upper bound. A nonunit \(r\bmod J\) gives zero. The result applies in particular to the hard cutoff of the [residue sampler](binary-operand-strides-and-sampling-of-balanced-divisor-pairs.md).

## Truncating the product indices

Write \(n=xy=N+jM\) and \(W(n)=1-(2^{1-n/N}-1)^2\). For \(1\le n\le 2N\), the derivative of \(t\mapsto 2^{1-t}\) has absolute value at least \(1/4\) on \([0,2]\). Hence
\[
 W(n)^E\le\exp\!\left[-\frac{E(n-N)^2}{16N^2}\right].
\]
Keep all positive \(n=N+jM\) with \(|n-N|\le R\), where \(R=\lfloor\sqrt{\lfloor64N^2 P/E\rfloor}\rfloor\). Integer division and integer square root determine \(R\) even when it is zero. Since \(R\le N\), the retained integers are at most \(2N\). For each omitted integer in this range the weight is at most \(e^{-4P}\), because an integer larger than the rounded radius is larger than the unrounded radius. At fixed \(n\), the unrestricted sum of the marks \(x\) is at most \(n^2\), giving omitted mass at most \(8N^3e^{-4P}\) here.

For \(2N<n<4N\), \(W(n)\le3/4\) and the omitted mass is at most \(64N^3(3/4)^E\). For \(n\ge4N\), \(W(n)\le 4\,2^{-n/N}\le 2^{-n/(2N)}\). Grouping \(kN\le n<(k+1)N\) for \(k\ge4\) gives at most \(100N^3 2^{-2E}\), since \(\sum_{k\ge4}(k+1)^2 2^{-(k-4)E/2}<100\) for \(E\ge4\). Together these tails cost less than \(2^{-b-2}\). The retained progression contains at most \(1+2R/M\) products.

## Listing the marked divisors of a retained product

Every retained \(n\) is coprime to \(J\). For \(n=1\) check its unique pair directly. For \(n>1\) we list every divisor \(x\equiv r\bmod J\) in \(1\le x\le n\) and check both physical lower endpoints. The following detail gives the full list for even and odd \(n\). It uses the integer polynomial and its root list from the [exact-length divisor-window proof](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md). The [affine-lattice divisor search](divisor-search-in-an-affine-lattice-with-unfactored-period.md) gives the same block count for this progression.

Put \(L_n=\operatorname{bitlen}(n)\). In a band \(2^h\le x<2^{h+1}\), partition the progression into blocks of \(2^w\) indices with \(w=\lfloor h^2/L_n\rfloor\), shortening the final block as needed. When \(w<3\) test the indices directly. Otherwise partition the block into at most eight **consecutive intervals** of length at most \(X=2^{w-3}\). Within each such interval \(x=x_0+Ju,\ 0\le u<X\). The only modular inverse used is \(J^{-1}\bmod n\). At any divisor \(x\) the monic \(F(u)=u+x_0J^{-1}\bmod n\) vanishes modulo \(x\). Taking the dimension \(4L_n\), multiplicity \(4h\) and bound \(X\) in the cited lattice proof gives a nonzero integer polynomial of degree less than \(4L_n\) that vanishes over the integers at **all** such \(u\). Its determinant and norm estimates use only the monic linear polynomial, \(x\ge2^h\) and \(u<X\). Taking consecutive intervals leaves the slope \(J\) unchanged, so the construction also works for even \(n\). Extract all integer roots, retain the actual interval, and verify each divisor by division. Length bands can be clipped at \(n\); this includes \(1,n\) exactly once.

The number of blocks per band is \(O(1+2^{h-w}/J)=O(1+n^{1/4}/J)\), since \(h-h^2/L_n\le L_n/4\). Each polynomial and its root list cost polynomial bit work. For each retained \(n\) sum its verified eligible divisors to obtain its integer mark. The total of these integer marks is at most \(8N^3\). Thus each retained weight needs only \(b+O(L+1)\) fractional bits. Compute \(2^{-n/N}\) to that precision plus \(O(\log E+1)\) guards, clamp the resulting base to \([0,1]\), and use repeated squaring with the same order of guard bits. On this interval a perturbation of the base by \(\epsilon\) perturbs its \(E\)-th power by at most \(E\epsilon\); rounding at each multiplication contributes at most a further \(O(E\epsilon)\) for binary powering with fixed absolute rounding. This and the tail bound prove (1).

If \(E\ge128P\max(1,N^2/M^2)\), the retained progression consists solely of \(n=N\). Its weight is exactly one. The integer sum of the eligible divisors in the supplied class then gives the requested absolute accuracy. At \(J\ge N^{1/4}\) this costs polynomial bit work. At \(M\asymp\sqrt N\), the isolating order has \(O(\log N+\log(b+1))\) bits. For an empty central class the tail estimate still gives absolute accuracy. Fine relative precision on such a class and selecting a successful residue without testing all the candidates are separate operations.
