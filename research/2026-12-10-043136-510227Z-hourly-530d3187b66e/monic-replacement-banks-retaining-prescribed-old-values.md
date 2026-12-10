# Monic replacement banks retaining prescribed old values

This note gives a value-preserving continuation of [the monic replacement-field constructor](monic-radix-replacement-fields-with-two-prescribed-values.md). It is not a same-field descent claim. General integral evaluation kernels are prior work in [the exact two-point source](https://github.com/sashakolpakov/wimmelbilder/blob/88d313813c0761e7130b72c64f8c4c4f5fd9a0fc/notes/planted-two-smooth-values.md). No numerical experiment was used.

## Exact fiber and its acquired target progression

Let d>=3 and m>=2 be integers, and let N>1 be odd. Let F_old be monic of degree d, irreducible modulo 2, with F_old(m)=N. Retain R distinct primitive rows (A_i,B_i), B_i>0, none of slope m. Put
\[
 P(X)=\prod_{i=1}^R(B_iX-A_i),\quad K(X)=2(X-m)P(X),\quad e=d-R-2.
\]
Assume e>=0. The ENTIRE monic degree-d integer fiber with the same reduction modulo 2, the same value at m, and all the same degree-d homogeneous row values is
\[
 F_{\rm new}=F_{\rm old}+K H,\qquad H\in\mathbb Z[X],\quad\deg H\le e. \tag{1}
\]
Indeed the half-difference vanishes at all the distinct rational sites. Their primitive product divides it integrally by Gauss's lemma. Monicity supplies the degree loss.

For a written integer a>=2 with D=K(a) nonzero, a prescribed qt is attainable if and only if
\[
 qt\equiv F_{\rm old}(a)\pmod {|D|}. \tag{2}
\]
This is not a heuristic compatibility gate: a constant H already proves sufficiency. For prime q, it is solvable exactly when gcd(q,D) divides F_old(a), and t lies in one progression modulo |D|/gcd(q,D). Once t is chosen, set z=(qt-F_old(a))/D and expand z in radix a through degree e, with a signed final quotient. This gives (1) in polynomial written-bit work. Every output remains irreducible because its mod-2 polynomial is unchanged. There is no fresh independent irreducible-polynomial choice.

## One simple inherited q-root: exact completion, without a new local search

Assume q is odd, q does not divide N, and precisely row 1 among the retained rows has slope r modulo q. Require q not dividing B_1, v_q(F_old(A_1,B_1))=1, and the old root r to be simple. Choose a congruent to r modulo q with v_q(A_1-B_1 a)=1 and a>=2m. In the intended small-row/q=O(m) regime this costs at most one extra step q (or 2q if a parity is prescribed), so a=O(m). Then r differs from m modulo q, every other P factor is a q-unit, and v_q(D)=1.

Orient the rows and take a above their slopes so D>0. Write
\[
 M=D/q,\quad k=(A_1-B_1a)/q,\quad c=F_{\rm old}(A_1,B_1)/q.
\]
M is even and a q-unit. The progression is t=t_0+jM, where t_0 is the canonical residue of F_old(a)/q modulo M. Since F_old(a) is odd, t_0 is odd. Among j=1,2,3, choose t avoiding the two distinct residues
\[
 t=0,\qquad t=c B_1^{-d}\pmod q. \tag{3}
\]
This is possible even at q=3. Thus M<t<4M, t is odd and q does not divide t. For ANY form from (1) with this target, Taylor expansion gives
\[
 c\equiv B_1^{d-1}\bigl(B_1t+kF_{\rm new}'(a)\bigr)\pmod q. \tag{4}
\]
Consequently the second exclusion in (3) forces F_new'(a) to be a unit. The old q-valuation is preserved literally, and F_new(a)=qt also has valuation one. The same new-field HNF identity Q J=q O from the published constructor therefore gives its actual integral cofactor ideals and principal ratio.

Unlike the earlier unconstrained constructor, a perturbation K(X)(X-a)T(X) cannot tune this derivative modulo q: q divides K(a). Its value is already fixed by the two exact values through (4). The target progression, not an unpriced final perturbation, supplies the gate.

If several retained rows share r, the general congruence (2) still applies, but M may be divisible by q and the two-residue argument cannot be imported. One must check the actual valuation/derivative constraints separately.

## Explicit coefficient and norm invoice

Let C bound every coefficient of F_old, a>=2, and
\[
 S=\prod_i(|A_i|+B_i),\qquad \kappa=2(m+1)S.
\]
With qt<4D, radix expansion yields
\[
 \|H\|_\infty\le
 \max\!\left(a,\ 5+\frac{|F_{\rm old}(a)|}{D a^e}\right),\qquad
 C_{\rm new}\le C+\kappa\|H\|_\infty. \tag{5}
\]
These are actual integer-algorithm bounds, including e=0. If a>=2m and a>=2|A_i|/B_i, then
\[
 D\ge 2^{-R}a^{R+1}\prod_i B_i,\quad
 |F_{\rm old}(a)|\le a^d\left(1+\frac C{a-1}\right).
\]
Hence the last term inside (5) is at most
\[
 5+\frac{2^R a}{\prod_iB_i}\left(1+\frac C{a-1}\right). \tag{6}
\]
For a=Theta(m), C=O(m), fixed R and bounded old rows, this gives O(m^2) coefficients. For polynomial-height old rows the explicit multiplier S must be retained. Starting instead with C=O(m^2), this general bound is O(m^3) times the displayed row factors; no unchanged O(m^2) assertion is made.

The new cofactor obeys t=Theta(M), where
\[
 M=\frac{2(a-m)\prod_i(B_i a-A_i)}q. \tag{7}
\]
For q=Theta(m), a=Theta(m), and small old slopes, log t=R log m+O(R+sum log B_i). Thus a fixed number of retained values still gives log t=O(log m), and the conditional inner L_X[1/3] invoice remains quarter-sized at the published small degree. Growing R has an explicit new-target cost. There could be a much smaller compatible positive t, but neither (2) nor radix interpolation supplies such a rate. Old integer values and their already-acquired factorizations are preserved exactly.

## The precise relation-transfer test

Equal integer norms preserve neither the old field nor its ideal/unit squareclass coordinates. Even local simplicity at the other old primes need not persist, since (1) preserves values but not derivatives.

For an explicit old square identity, clear denominators and write its polynomial representative as
\[
 C_j(X)=U_j(X)^2-V_j(X)=F_{\rm old}(X)T_j(X).
\]
Retaining the SAME written identity in the new field requires F_new dividing C_j. Vanishing of F_new-F_old at the planted sites does not imply that divisibility. It can be checked exactly. Ignore identically zero C_j; if all are zero, these literal identities impose no constraint. Otherwise all simultaneously retained identities require a degree-d irreducible factor of the gcd of the nonzero C_j. If F_old is its unique degree-d irreducible factor, this literal transport permits no new polynomial. A square root with a different expression would require a fresh actual square test; norm equality does not supply it.

There is a genuine same-field operation when its input is supplied: for an integral norm-one unit u, put beta=m+(alpha-m)u. Then Norm(m-beta)=N. If beta has degree d, its monic minimal polynomial and the inverse field-coordinate map are computable by finite linear algebra. This transports every old relation, but old linear elements become A_i-B_i h(beta), where h(beta)=alpha, generally of degree greater than one. Requiring the literal new linear element A_i-B_i beta to retain its old squareclass adds the condition
\[
 (A_i-B_i\beta)/(A_i-B_i\alpha)\in K^{\times2}.
\]
The norm-one condition alone does not give it. Selecting u to produce a new prescribed small norm and the required linear-element classes remains unacquired.

Thus (1)--(7) are a positive value-preserving replacement constructor with exact compatibility and costs. They retain integer norm factorizations and acquire new-field q-cancellation. They do not yet retain the old ideal/unit relations needed for an all-input quarter-cost descent.

## A finite binary bank with every retained value unchanged

Let e>=1, and fix one completed base form F_bar from (1)--(4). For each binary vector epsilon in {0,1}^e, put
\[
 J_\epsilon(X)=\sum_{j=0}^{e-1}\epsilon_jX^j,\qquad
 F_\epsilon=F_{\rm bar}+K(X)(X-a)J_\epsilon(X). \tag{8}
\]
All 2^e forms are distinct: multiplication by the nonzero integer polynomial K(X)(X-a) is injective. Its degree is at most d-1, so every form remains monic of degree d. Every old row value, F(m)=N, and F(a)=qt is unchanged; the irreducible mod-2 reduction is unchanged as well. Moreover
\[
 F_\epsilon'(a)-F_{\rm bar}'(a)=K(a)J_\epsilon(a)\equiv0\pmod q,
\]
so the already acquired simple q-root and both exact q-valuations persist. This is a literal retention statement, not an independence assertion between fields.

The coefficient perturbation has the explicit bound
\[
 \|K(X)(X-a)J_\epsilon(X)\|_\infty
                  \le\kappa(a+1), \tag{9}
\]
because the coefficients of (X-a)J_epsilon have absolute value at most a+1. There is no 2^e coefficient-size factor. Enumerating the bank costs 2^e times a polynomial in the written data. At the stated small degree, d=O((log N/log log N)^(1/4)), this is within exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4). Every old factorization and any separately acquired factorization of the one common new target may be reused across the bank; no free integer factorization is claimed. Any additional number-field ideal construction or test is still charged at its actual cost. For e=0 the bank has the single base form.

Drawing epsilon uniformly defines an explicit, acquired finite source. For any fully specified public predicate whose per-form decision cost is paid, enumerate the bank, return EMPTY if none pass, or sample uniformly among the passing vectors. This is exactly THIS binary-bank law conditioned on that predicate, even if only one form passes. It is not the original coefficient-window law or the h-random replacement law. The predicate may test literal old identities by polynomial remainders; neither nonempty useful support nor cross-field squareclass transport is inferred.


