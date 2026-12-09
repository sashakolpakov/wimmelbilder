# Exact reflected binomial sums modulo an auxiliary prime power

Put \(C_j=\binom{2j}{j}\) and \(A_n(u)=C_uC_{n-u}\) for \(0\le u\le n\). Given a prime \(\ell\), \(a\ge1\), and integers \(0\le A\le B\le n\), \(d\ge1\), \(k\ge0\), one can compute
\[
  \sum_{\substack{A\le u\le B\\u\equiv c\bmod d\ell^k}}
          A_n(u)\,\gamma^u \pmod{\ell^a}
\]
in deterministic bit time polynomial in \(\ell,a,d\) and the written input lengths, for any integer \(\gamma\). A long interval and a large power-of-\(\ell\) stride can both be handled without enumerating their sites or residues. More generally a supplied finite automaton can select the base-\(\ell\) digits of \(u\), at polynomial cost in its transition table and the bit lengths of any transition weights.

The computation takes the true central coefficient in an auxiliary variable. Its modulus is specified independently of \(n\), which may have arbitrary unknown factors. The method uses Cartier operators, which select terms in a single residue class of exponents. Rowland and Yassawi use these operators for rational diagonals, and Straub treats congruence schemes for constant terms. The proof below gives the dependence on \(a\) for this query and sums many selected index paths together. [Rowland and Yassawi](https://doi.org/10.5802/jtnb.901) [Straub](https://doi.org/10.1007/s40993-022-00337-6)

## A rational coefficient with three indices

Set \(F_n(z)=\sum_{u=0}^n A_n(u)z^u\). Its generating series in \(T\) is \((1-4T)^{-1/2}(1-4zT)^{-1/2}\). Equivalently
\[
 F_n(z)=[X^0]\big[2(1+z)+(1-z)(X+X^{-1})\big]^n .
\]
Indeed the constant term in \(X\) of \(1/(1-T(c+b(X+X^{-1})))\) is \(((1-cT)^2-4b^2T^2)^{-1/2}\), by the central binomial series. Use \(c=2(1+z)\), \(b=1-z\) and factor the radicand. In ordinary nonnegative exponents this gives
\[
 A_n(u)=[T^nX^nz^u]\,Q(T,X,z)^{-1},\qquad
 Q=1-T[2(1+z)X+(1-z)(X^2+1)] .
\]
No reduction of the \(X\)-exponents occurs before coefficient extraction.

## A bounded denominator through every digit

Work over \(R=\mathbb Z/\ell^a\mathbb Z\). For a vector \(e\) with entries in \(\{0,\ldots,\ell-1\}\), put
\(\Lambda_e(\sum_v f_v x^v)=\sum_{v\ge0}f_{\ell v+e}x^v\), using coordinatewise arithmetic. Hence \(\Lambda_e(H(x)G(x^\ell))=\Lambda_e(H(x))G(x)\) for formal power series with nonnegative exponents. Use \(K=2a\), \(t=\lceil K/\ell\rceil\), and \(\Delta=Q(x)^\ell-Q(x^\ell)\). The integral coefficients of \(Q\) give \(\Delta\equiv0\pmod\ell\). Since \(Q(0)=1\), negative powers are well-defined. Write a state as \(P/Q^K\), initially with \(P=Q^{K-1}\). Expanding \((Q(x^\ell)+\Delta)^{-t}\) gives the exact next numerator over \(R\),
\[
 P_e=\sum_{j=0}^{a-1}\binom{-t}{j}\,
       Q^{K-t-j}\,
       \Lambda_e\!\left(P Q^{\ell t-K}\Delta^j\right).
\]
All omitted terms are multiples of \(\ell^a\). Both outside and inside polynomial powers are nonnegative because \(t\le a\) and \(\ell t\ge K\). No inversion of a nonunit of \(R\) occurs.

Put \(D_i=\deg_i Q\) for each variable. The invariant \(\deg_i P\le K D_i\) holds initially. Before the section, the degree in coordinate \(i\) is at most \(\ell(t+j)D_i\). After the section it is at most \((t+j)D_i\), and the outer multiplication restores the invariant. With three variables of fixed degrees, all these coefficient arrays have polynomial size in \(\ell,a\). Integer binomial multipliers are computed before reduction. Ordinary polynomial arithmetic modulo \(\ell^a\) suffices. The update is linear in \(P\), so a sum of states sharing the same denominator can be updated as one numerator.

## Summation over an accepted set of indices

Write \(n\ge1\) in base \(\ell\) with \(s\) digits, least significant first, and write every \(0\le u<\ell^s\) with exactly \(s\) digits. Fix a deterministic, possibly position-dependent finite automaton that reads these digits in this order. Maintain one numerator per automaton state. Start the initial state at \(Q^{K-1}\) and the rest at zero. At position \(i\), for each incoming state and possible \(u\)-digit \(f\), use \(e=(n_i,n_i,f)\) to take the section, multiply by the supplied transition weight, and add the resulting numerator to the designated next automaton state. Missing or forbidden transitions have zero weight. Induction on the digit position gives the sum over all accepted low-digit paths. After the \(s\) positions, take the constant coefficient of each accepting numerator and sum. Since \(Q(0)=1\), this gives the weighted sum of \([T^nX^nz^u]Q^{-1}\) over the selected \(s\)-digit words. Terms at \(u>n\) have zero coefficient. For the mark \(\gamma^u\), give digit \(f\) at position \(i\) weight \((\gamma^{\ell^i})^f\) in \(R\); these powers cost polynomial bit work by successive powering, including for nonunits. The case \(n=0\) is direct.

For the progression choose the canonical residue \(c\) in \([0,d\ell^k)\). If the stride exceeds \(n\), at most one site can contribute. This test can use capped powering of \(\ell^k\) and elementary comparisons with the written integers, even if \(k\) is given in binary. Equivalently one may give the stride and residue explicitly in binary. Otherwise test the first \(k\) digits against \(c\bmod\ell^k\), and from that point track the high part of \(u\) modulo \(d\). At digit \(i\ge k\) add \(f\ell^{i-k}\bmod d\), accepting residue \(\lfloor c/\ell^k\rfloor\bmod d\). This uses \(d\) states and works also when \(\ell\mid d\). Two one-bit borrows, for \(u-A\) and \(B-u\), enforce the interval at the final position. A singleton can be tested by fixing the digits directly. All state counts and arithmetic per transition are polynomial in the stated parameters. The same construction works with any given weighted automaton of this kind by adding its transition weights linearly across coincident paths.

## Two neighborhoods with identical auxiliary residues

Write \(n=pq\) for distinct odd primes \(p<q\), let \(M>1\) be any integer coprime to \(n\), and fix a nonnegative integer radius \(H\). For each \(\ell^a\parallel M\), let \(P_\ell\) be the least nonnegative power of \(\ell\) exceeding \(4H\). Put
\[
 D=M^2\prod_{\ell\mid M}P_\ell,\qquad W=\min(p-1,q-p).
\]
If \(D\le W\) and \(D\le p-2H-1\), there are interior sites \(u_0,u_1\) congruent modulo \(D\) such that, for every \(|j|\le H\),
\[
 C_{u_0+j}\equiv C_{n-u_0-j}\equiv
 C_{u_1+j}\equiv C_{n-u_1-j}\equiv0\pmod M .
\]
Nevertheless \(n\mid A_n(u_0)\) and \(n\nmid A_n(u_1)\). The integer \(M\) can depend on \(n\). This extends the single-site residue comparison suggested during joint review.

For a fixed \(\ell^a\parallel M\) abbreviate \(P=P_\ell\). Choose \(c\) modulo \(P\) such that both \(c\) and \((n-c)\bmod P\), as least residues, are in \([H,P-1-H]\). The two conditions exclude at most \(4H<P\) residues in total. Set \(b=\lfloor(n-c)/P\rfloor\). For \(u=c+Px\) the high quotients of \(u+j\) and \(n-u-j\) on this neighborhood are \(x\) and \(b-x\) respectively. Impose \(x\equiv-1\bmod\ell^a\). This fixes the low \(a\) digits of \(b-x\). Choose the next \(a\) digits of \(b-x\) all equal to \(\ell-1\), which specifies a consistent \(x\bmod\ell^{2a}\). For either high quotient a block of \(a\) maximal digits forces at least \(a\) carries when the integer is doubled, regardless of incoming carries. Kummer's theorem gives the required zero coefficients at all offsets whenever the indices are nonnegative. The condition on \(u\) is one residue modulo \(P\ell^{2a}\). Combine these residues for all prime powers of \(M\) by the Chinese remainder theorem. [Carry formula for binomial coefficients](https://www.cecm.sfu.ca/organics/papers/granville/paper/binomial/html/node3.html)

Choose \(u_0\) in this class inside \([H+1,p-H-1]\), possible since the interval has at least \(D\) sites. Every index in that neighborhood is coprime to \(n\). Thus \(n\mid A_n(u_0)\) by low-digit complementarity under reflection. For the other site put \(u_1=qv\). The allowed multipliers \(1\le v<p\) with \(v,p-v\le(q-1)/2\) form an interval of \(W\) sites. Since \(\gcd(q,D)=1\), this interval contains a \(v\) giving the same class \(u_1\bmod D\). Doubling either \(qv\) or \(q(p-v)\) then has zero carries in base \(q\), so \(q\nmid A_n(u_1)\). These indices and their neighborhoods are interior since \(q>p>2H\). [Complementarity and the product divisibility test](factoring-from-failures-of-a-reflected-binomial-product.md)

Thus even the individual auxiliary residues on a whole neighborhood, with its central address modulo \(D\), can agree at opposite answers to the native divisibility test. The statement concerns these local observations. Long weighted sums, queries using the full address, and methods of recovering a small integer by a separate height bound require their own analyses.
