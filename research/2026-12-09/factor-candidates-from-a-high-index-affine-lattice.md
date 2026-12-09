# Factor candidates from a supplied affine lattice of high index

Suppose \(N>1\) and a full-rank affine integer lattice in the operand plane are written in the form
\[
           x=x_0+a z,\qquad y=y_0+s z+B w,\qquad
           a,B>0,\quad z,w\in\mathbb Z .
\]
The index is \(\Delta=aB\). Supply the prime-power factorization of the vertical period \(B\). There is a verified divisor search taking
\[
           2^j(1+N^{1/4}/A)\operatorname{poly}(\text{input bits})
                                                               \tag{1}
\]
expected bit operations if the lattice contains a proper pair \(xy=N\). Here \(j\le\omega(B)\) is the number of local quadratic conditions with two surviving residue classes, and the algorithm computes \(A\ge\Delta^{1/3}\). The invoice covers all branches and exact operand lengths, with independent expected-polynomial preprocessing for the supplied odd prime moduli. An insoluble local equation, a nontrivial gcd, or a branch with no proper coordinate may terminate earlier. The search needs the lattice and \(N\) alone after the factorization of \(B\) is supplied; it has no profile or visibility parameter.

## Exact projection on the divisor set

Check even inputs, \(\gcd(a,N)\), and the supplied prime divisors of \(B\) as in the lattice normalization. A proper gcd suffices. If \(N\mid a\), at most one proper \(x\) meets \(x\equiv x_0\bmod a\), so test it. Assume thereafter that \(aB\) is coprime to \(N\). An integer divisor \(1<x<N\) in the row progression has \(z=(x-x_0)/a\). Since \(x\) is a unit modulo \(B\),
\[
    (x,N/x)\text{ belongs to the lattice}
        \quad\Longleftrightarrow\quad
     (x_0+az)(y_0+sz)-N=0\pmod B .                           \tag{2}
\]
The forward implication follows by multiplication, and the reverse by cancellation of the unit \(x\). Thus the row reduction characterizes the true set in both directions.

The quadratic root algorithm gives precisely the solutions of (2) as \(2^j\) disjoint classes \(z=z_* \bmod M\), using the same period \(M\mid B\) for each. Its period estimate is \(B\mid(aM)^2\). Briefly, at a prime \(\ell\mid B\), positive coefficient content forces \(x_0,y_0\) to be units. If the valuations of \(a,s\) differ, the linear coefficient \(a y_0+s x_0\) has the smaller valuation; otherwise the leading coefficient \(as\) has valuation \(2\operatorname{ord}_\ell(a)\). The removed content therefore costs at most that latter valuation. A primitive quadratic modulo \(\ell^n\) has at most two classes with a common chosen period at least \(\ell^{n/2}\), using the stated two classes also at singular dyadic roots. Combining prime powers proves the bound. Put \(A=aM\). Since \(A\ge a\) and \(A^2\ge B\), \(A^3\ge aB=\Delta\). [Normalization, complete local root list and bit costs](normalizing-lattice-periods-for-coherent-divisor-windows.md)

For each residue \(x=x_*+At\), independently handle every bit length \(h+1\) between 2 and \(\operatorname{bitlen}(N)=L\). Clip to \(2^h\le x<\min(2^{h+1},N)\). At most \(1+2^h/A\) consecutive integer indices survive. Partition this interval into blocks of at most \(2^{\lfloor h^2/L\rfloor}\) consecutive indices, translate each to begin at zero, and apply the monic small-root construction \(t+x_{\rm start}A^{-1}\pmod N\). The proof works with either operand as \(x\); it uses only the lower bound \(x\ge2^h\). The number of blocks per length is \(O(1+N^{1/4}/A)\) since \(h-h^2/L\le L/4\) and \(2^L\le2N\). Test proper divisibility and, to return an actual lattice pair, check the lattice congruences on the recovered pair. This proves (1), including unsuccessful blocks. [Exact-length univariate construction](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md) · [Window search on progressions](divisor-windows-from-periodic-rows.md)

In particular \(\Delta\ge N^{3/4}\) gives polynomial cost per residue class. A lattice with dyadic vertical period has at most two classes. More generally, for \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), \(\Delta\ge N^{3/4}\exp(-O(Q))\) and \(j=O(Q)\) give expected cost \(\exp(O(Q))\) on a supplied factor-containing lattice of affordable written length. The determinant threshold is sufficient; the computed \(A\) can be larger than its guaranteed lower bound.

## A family attaining the row step

Fix \(m\ge2\), \(\gcd(m,N)=1\), and a unit \(c\bmod m\). Use any integer lift of \(c\) and compute
\[
 b=Nc^{-1}\bmod m^2,\quad s=-m b c^{-1}\bmod m^2,\qquad
 x=c+m z,\quad y=b+s z+m^2 w .
\]
The index is \(m^3\). The constant \(cb-N\), linear coefficient \(cs+mb\), and quadratic coefficient \(ms\) all vanish modulo \(m^2\). As a result (2) retains the entire progression \(x=c\bmod m\), with \(A=m=\Delta^{1/3}\) and \(j=0\). Every true pair with this \(x\)-residue satisfies the lattice condition. The equality \(A=\Delta^{1/3}\) is therefore attained for a single retained class. This is sharpness of the guaranteed row modulus; it supplies no time lower bound for other searches. The additional vertical precision in this example encodes information already forced by the known low residue at a true pair.

The unresolved source question is how to produce such factor-containing lattices, their required modulus factorizations, and a useful bound on \(j\) at the desired per-input cost. An arbitrarily chosen high-index lattice can miss every proper pair.
