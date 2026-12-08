# Canonical idempotent bits by CRT padding

One fixed output bit of the normalized quadratic fold, evaluated on polynomially larger moduli, suffices for complete factorization. The reduction uses only public modular inverses and Chinese remaindering. It requires the bit of the canonical residue, whose acquisition remains open.

## Same-idempotent scaling from an unscaled query

For odd \(N>1\) and a unit \(\alpha\bmod N\), write

\[
e_N(\alpha)=[2^{-N}W_\alpha]_N,
\]

where \([z]_N\) is the least nonnegative residue modulo \(N\) and \(W_\alpha\) is the [quadratic fold](quadratic-folds-of-the-complete-slope-product.md). At each prime power \(p^e\Vert N\), this canonical idempotent has residue zero if \((\alpha/p)=1\) and one if \((\alpha/p)=-1\).

Fix \(\alpha\) and write \(e=e_N(\alpha)\). For a nonnegative integer \(j\), compute the least positive representative of \(2^{-j}\bmod N\), and add \(N\) if needed to make it odd. Call the result \(d_j\). Then

\[
1\le d_j<2N,\qquad \gcd(d_j,N)=1,\qquad d_j^{-1}\equiv 2^j\pmod N.
\]

Use the enlarged odd modulus \(M_j=d_jN\) and the canonical lift \(A_j\) given by

\[
A_j\equiv\alpha\pmod N,\qquad A_j\equiv1\pmod{d_j}.
\]

This lift is a unit modulo \(M_j\). Its local signs at prime powers dividing \(N\) agree with those of \(\alpha\), and at every prime dividing \(d_j\) it is a square. Consequently the idempotent at the enlarged modulus is zero modulo \(d_j\) and equals \(e\) modulo \(N\). Its canonical representative is therefore exactly

\[
e_{M_j}(A_j)=d_j[2^j e]_N.
\tag{1}
\]

The representative on the right lies in \([0,M_j)\), which fixes the integer equality. Constructing \(d_j,M_j,A_j\) uses polynomial bit work in \(\log N\) and the written index \(j\), with no factorization of \(d_j\). The interpretation when \(d_j=1\) is the original query.

## Recover the idempotent from one-bit replies

Suppose the source returns \(e_M(A)\bmod2\) at each odd modulus and unit parameter. Let \(r_j=[2^j e]_N\), so \(r_0=e\), and write

\[
r_j=2r_{j-1}-N b_j,\qquad b_j\in\{0,1\}.
\]

The reply at \((M_j,A_j)\) gives \(r_j\bmod2=b_j\), using oddness of \(d_j\) in (1) and of \(N\) in the recurrence. For \(k=\lceil\log_2N\rceil\), the \(k\) replies at \(j=1,\ldots,k\) give

\[
B=\sum_{j=1}^k b_j2^{k-j}
=\left\lfloor\frac{2^k e}{N}\right\rfloor .
\]

Thus \(e\) is the unique integer in

\[
\left[\frac{NB}{2^k},\frac{N(B+1)}{2^k}\right),
\]

whose length is less than one. Recover it by one integer ceiling and verify the range and idempotent condition \(e(e-1)\equiv0\pmod N\). All query inputs are determined before any reply is received. Another one-bit source can return the comparison \(2e_M(A)\ge M\). By (1), \(e_{M_j}(A_j)/M_j=r_j/N\), so the comparisons at \(j=0,\ldots,k-1\) directly give \(b_1,\ldots,b_k\).

The same construction permits a fixed auxiliary radix \(b\ge2\) coprime to \(N\). Choose positive \(d_j\equiv b^{-j}\bmod N\) and \(d_j\equiv1\bmod\operatorname{lcm}(2,b)\) by CRT. The canonical residue \(e_{M_j}(A_j)\bmod b\) then gives \(r_j\bmod b\) for \(r_j=[b^j e]_N\). Writing \(r_j=br_{j-1}-N a_j\) gives the base-\(b\) digit \(a_j\equiv-N^{-1}r_j\bmod b\) in \([0,b)\). The first \(\lceil\log_b N\rceil\) digits recover \(e\) by the same interval argument. For fixed \(b\), the modulus increase still has \(\log M_j=O(\log N)\).

## Verification and expected cost

At a node with at least two distinct odd prime divisors, choose \(\alpha\) uniformly from \(1,\ldots,N-1\) and take its gcd with \(N\). A nonunit immediately supplies a proper divisor. Conditional on being a unit, the local Legendre signs are independent fair signs, so with probability at least one half they include both signs. In that case \(1<\gcd(e,N)<N\). Return a divisor only after a proper gcd test. A trivial or invalid reconstruction starts a fresh trial. Primality tests and exact perfect-power tests handle the cases with a single distinct prime, and ordinary division handles powers of two.

The queried \(M_j\) for the binary source satisfy \(M_j<2N^2\). Hence \(\log M_j\le2\log N+O(1)\), and a uniform expected \(L_M[1/4,O(1)]\) cost per canonical-bit query would give expected \(L_N[1/4,O(1)]\) cost for the full factorization, including \(O(\log N)\) binary queries per trial, a constant expected number of trials per split, and \(O(\log N)\) recursion nodes.

The same conclusion holds if a reply is correct with probability at least \(1/2+\epsilon_M\) for every individual input \((M,A)\), including the padded queries. Assume a supplied uniform lower bound \(\epsilon_M\ge\exp(-O(Q_M))\), with \(Q_M=(\log M)^{1/4}(\log\log M)^{3/4}\). Repeat each query with fresh independent randomness and take a majority of \(O(\epsilon_*^{-2}\log(k+1))\) samples, where \(\epsilon_*\) lower bounds the advantages for the queried sizes. The probability of all \(k\) recovered bits being correct is then at least \(7/8\) for each chosen unit \(\alpha\). The mixed-sign success probability remains at least \(7/16\) on that branch. Verification prevents errors in the returned factors, and the amplification stays within the target exponent.

These sources concern \(e_M(A)\) as a canonical integer after the modular normalization. A bit of the literal large product, or a residue of that product at an auxiliary modulus, need not be the bit requested here. For any written integer lift \(V\) of a normalized product, \([V]_M\bmod2\) depends on both \(V\bmod2\) and \(\lfloor V/M\rfloor\bmod2\) because \(M\) is odd. A quadratic-residuosity query about \(A\bmod M\) has a different output condition. The reduction pays for recovery once the canonical bit is supplied and leaves that bit's acquisition unresolved.
