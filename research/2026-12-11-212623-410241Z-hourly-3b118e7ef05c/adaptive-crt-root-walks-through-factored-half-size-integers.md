# Adaptive CRT-root walks through factored half-size integers

December 11, 2026. Local research note; no numerical experiments.

The operation in this note is acquired relative to a precise smaller-input factoring interface. It permits an adaptive family of square-root transports, including choices of unrelated local signs at the known auxiliary primes. It does not assert that the resulting family contains a useful collision on every input. A repeated signed squarefree kernel among two children of the same state is, however, an unconditional success certificate at the stated sizes.

Write $L=\lceil\log_2(2N)\rceil$ and $Q=L^{1/4}(\log(2+L))^{3/4}$. All constants in $\exp(O(Q))$ are fixed. Remove factors of two, test primality and recognize perfect powers in polynomial time. The discussion below concerns an odd nonsquare composite $N$; a perfect-power test can provide an immediate proper split before this discussion.

## 1. The actual input and the smaller-input interface

A state is a triple $(R,z,w)$ with

\[
 0<|R|<N,\qquad (R,N)=1,\qquad
 z^2\equiv R\pmod N,\qquad w^2\equiv N\pmod {|R|}.
 \tag{1}
\]

The modular residue $z$ is a unit. A complete factorization of $|R|$ is supplied when that state is processed. The congruence at modulus one is vacuous. A seed is obtained from any written integer $x$ with $R_0=x^2-N\ne0$: take $z_0=x\bmod N$ and $w_0=x\bmod |R_0|$. First test $(x,N)$. A proper gcd already supplies a split. We assume the seed is a unit and $|R_0|\le N^{1/2}\exp(C_0Q)$.

The established source `factoring-with-factored-neighbors-in-a-short-window.md`, final 9816 bytes, SHA-256 `26e9a90f8aa7deb24d78c346c68565b0c6f8bca74fc79b5b2d49ad501ba65878`, permits target-budget adaptive requests to factor any integer at most $N^\alpha$, for any fixed $\alpha<1$. Its proof recursively supplies those answers in the conditional all-input reduction; it does not unconditionally factor all smaller numbers for free. The source is preserved at [the published checkpoint](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/factoring-with-factored-neighbors-in-a-short-window.md).

Our claim is that every auxiliary factorization used in any written $\exp(O(Q))$-edge walk fits that interface, with a single fixed $\alpha>1/2$. A claim that the walk solves factoring on every input would still require a success theorem, as well as the complete-factorization or controlled-split output contract in that source.

## 2. Every CRT branch is computable

Because $(N,R)=1$, the known $w$ is a unit modulo $|R|$. Every root of $N$ at that modulus is $w\epsilon$, where $\epsilon^2=1\bmod |R|$. For an odd prime power there are exactly two choices, $\epsilon=\pm1$. At $2^e$ there are one, two, or four choices according as $e=1$, $e=2$, or $e\ge3$; for $e\ge3$ they are $1,-1,1+2^{e-1},-1+2^{e-1}$. At modulus one there is one residue class. Thus the complete factorization and the already supplied root suffice; no additional square-root oracle is needed.

One may select any written local sign vector or sample a uniform root by independent uniform choices at the prime powers and CRT. This has polynomial bit cost in $L$ and the factorization's encoding. Enumerating every vector costs its actual cardinality, at most $4\cdot2^{\omega(|R|)}$. This cardinality is not uniformly bounded by $\exp(O(Q))$. The theorem prices only the explicitly visited edges, or a complete enumeration whose size is separately bounded. Independent choices at auxiliary prime powers do not imply independent signs at the unknown prime divisors of $N$.

For a selected root class, take its unique integer representative

\[
 u\in[\sqrt N,\sqrt N+|R|),\qquad
 R'={u^2-N\over R},\qquad z'=u z^{-1}\pmod N,
 \qquad w'=u\pmod {|R'|}.
 \tag{2}
\]

The interval is implemented exactly as the $|R|$ consecutive integers starting at $\lceil\sqrt N\rceil$. Since $N$ is nonsquare, $u>\sqrt N$, $R'\ne0$, and

\[
 \operatorname{sgn}(R')=\operatorname{sgn}(R),\qquad
 0<|R'|<|R|+2\sqrt N.
 \tag{3}
\]

The identities $RR'=u^2-N$ and $z^2\equiv R\pmod N$ prove $z'^2\equiv R'\pmod N$ and $w'^2\equiv N\pmod {|R'|}$. Test $(u,N)$ before proceeding. If it is proper, return it. Under the height bound $|R'|<N$, the outcome $(u,N)=N$ is impossible: it would imply $N\mid R'$, contradicting $0<|R'|<N$. Thus, unless a factor has already been found, the new state again satisfies (1). This also proves $(w',R')=1$ and justifies all local unit guards at the next step.

The sign in (3) matters. A negative seed gives negative successor integers, whose absolute values are factored. We do not incorrectly require $R'>0$ on that branch. Their signed squarefree kernels remain negative.

## 3. Uniform height, work, and bookkeeping

Suppose a forest contains at most $T\le\exp(C_1Q)$ visited edges and at most $\exp(C_1Q)$ seeds, each with the stated initial bound. The depth of every vertex is at most $T$. Induction in (3) gives

\[
 |R|\le M:=N^{1/2}\exp(C_0Q)+2T\sqrt N
       =N^{1/2+o(1)}.
 \tag{4}
\]

Consequently all states and edge labels have $O(L)$ bits, and $|R|\le N^\alpha$ for any fixed $\alpha>1/2$ once $N$ exceeds a fixed threshold. Small remaining inputs can be handled directly. There are at most $T$ new complete factorization requests, plus the seeds; repeated requests can be memoized. Exact CRT operations, modular inverses, gcds, integer square roots, reading the factorizations, and storing the forest cost $(T+\text{number of seeds})\operatorname{poly}(L)$. Any pairwise comparison of visited states also fits the target, since $T^2=\exp(O(Q))$.

This is an affirmative closure statement for arbitrary adaptive branching. It does not require the factors of $N-1$ or $N+1$, and does not assume that a future branch was known before the earlier answers were returned. Its factorization requests all belong to one invocation's smaller-input budget, rather than to a recursively growing uncontrolled family of numbers near $N$.

## 4. A kernel collision is a verified square-root comparison

From a factored state write uniquely

\[
 R=\delta a^2,\qquad a>0,
 \quad \delta\text{ signed squarefree}.
 \tag{5}
\]

Here $(a,N)=1$ and $r=z/a\bmod N$ is a known square root of $\delta$. At two visited states with the same $\delta$, compare their normalized roots $r_1,r_2$ using

\[
                 (r_1-r_2,N),\qquad(r_1+r_2,N).
 \tag{6}
\]

For odd $N$, the ratio is a root of unity of order dividing two. It is globally $1$ or $-1$, or has different signs at different full prime-power factors of $N$. In the latter case (6) supplies a proper factor. One stored representative for each $\delta$ suffices to detect whether any pair in that kernel class has mixed signs: if every root equals that representative up to a global sign, no pair is mixed.

There is a stronger local certificate, supplied in the joint discussion by the peer's same-$R$ collision argument. Let two distinct positive edge labels $u_1,u_2$ leave one state $R$, with children

\[
 R'_1=\delta a_1^2,\qquad R'_2=\delta a_2^2.
 \tag{7}
\]

Then $u_i^2=N+R\delta a_i^2$. The positive integers $A=u_1a_2$ and $B=u_2a_1$ have equal squares modulo $N$. They cannot be equal: equality and the two norm equations would give $N(a_2^2-a_1^2)=0$, hence $a_1=a_2$ and then $u_1=u_2$. Moreover

\[
 0<A+B\le2(\sqrt N+M)\sqrt M=N^{3/4+o(1)}<N.
 \tag{8}
\]

Thus neither $A-B$ nor $A+B$ is zero modulo $N$. Since $N\mid(A-B)(A+B)$, each has a proper gcd with $N$, and (6) necessarily succeeds. This argument works for either sign of $R$ and $\delta$; by (3), $R\delta>0$. It is a genuine sufficient positive condition, without a random-sign premise. It does not prove that such siblings occur at target cost.

In particular, at a seed with $x>\sqrt N$ and $R=x^2-N$ satisfying the height bound, the planted class $u=x$ has child $1$; indeed $x<\sqrt N+R$. Any other child that is a positive integer square produces such a collision with the planted child. This is stronger than merely knowing a modular square root of a new number.

There is also a paid cross-parent search requiring no root-class enumeration at the tested parent. Given a bank of states $(S,z_S)$ and known signed kernels $\delta$ with their modular roots, choose a written $Z\le\exp(C_2Q)$. For every triple $(S,\delta,h)$, $1\le h\le Z$, test whether

\[
                         N+S\delta h^2=u^2>0
 \tag{8a}
\]

is an exact integer square. Test $(h,N)$ and $(u,N)$ first. Unless a proper factor is returned, $u/(h z_S)$ is a newly acquired square root of $\delta$, and (6) compares it to the stored one. This is complete for all such representations with squarepart $h\le Z$ in the written bank. Its cost is the bank-size product times $Z\operatorname{poly}(L)$, hence at target scale. It may simply return no new representation.

This extra probe need not lie in the canonical interval (2), and $S\delta$ need not be positive. Its candidate successor is $\delta h^2$, of absolute size at most $MZ^2=N^{1/2+o(1)}$ for a single batch. One can use it as a root comparison without making a new state. If it is incorporated into repeated adaptive batches, impose and check a fixed public cap $N^{1/2}\exp(C_3Q)$ on all accepted states; the additive bound (3) alone does not cover arbitrary repeated multiplications by $Z^2$. Factoring $h$ when a new factored state is wanted is also paid within the smaller-input interface (or by trial division at this numerical bound).

## 5. What short cycles and sign changes actually do

An edge is the exact equation $RR'=u^2-N$. Algebraically reversing the same edge with the same $u$ sends $z'$ back to $z$. A two-edge return to exactly the same $R$, with positive labels $u,v$, has $u^2=v^2$, so $u=v$ and is this trivial reversal. A stored reverse edge may be reused even when its label is not the newly prescribed canonical representative; it returns to an already bounded state. This optional operation gives no additional root.

A one-edge loop has $R'=R$, so $N=(u-|R|)(u+|R|)$. Under (4), both factors are positive and less than $N$ for large $N$; it therefore gives a direct proper split. Longer cycles give computable roots of unity through (6), but no argument here forces those roots to be mixed. For a path of $t$ edges with labels $u_0,\ldots,u_{t-1}$, the propagated residue is exactly

\[
 z_t=z_0^{(-1)^t}
       \prod_{j=0}^{t-1}u_j^{(-1)^{t-1-j}}\pmod N.
 \tag{9}
\]

This keeps every sign and inverse explicit. Changing the integer label $u$ to $-u$ on the same algebraic edge only changes $z'$ by a global sign. In contrast, replacing a CRT class by its negative and then taking its positive canonical lift usually changes the magnitude of $u$ and the next state. That genuine branch is already priced by (2); it is not dismissed as a global sign change.

For a single fixed $R$, canonical positive labels give distinct successor integers. When $M+2\sqrt N<N$, these successors all have the same sign and magnitude below $N$. Hence an equality of their successors modulo $N$ is an exact equality, which forces the same $u$. A same-value collision cannot be conjured by forgetting the quotient's integer value. The squarefree-kernel collision (7) is a different, stronger test.

## 6. Pell units preserve the orientation they start with

For clarity distinguish the fixed auxiliary field $\mathbb Q(\sqrt R)$ from $\mathbb Q(\sqrt N)$. At the seed, a square successor $v^2$ is an integral solution

\[
                        u^2-Rv^2=N.
 \tag{10}
\]

Starting with $x+\sqrt R$, multiply by any integral norm-one unit $A+B\sqrt R$. The new coordinates are $u=Ax+BR$, $v=A+Bx$. Since $R=x^2\bmod N$,

\[
 u\equiv xv\pmod N,\qquad
 (A+Bx)(A-Bx)\equiv1\pmod N.
 \tag{11}
\]

Thus $v$ is a unit and $u/(xv)=1\bmod N$. Starting from the conjugate seed gives only the global opposite orientation. Repeated multiplication by known norm-one units therefore does not by itself construct a mixed root in (10).

More generally, for any already known solution $(u,v)$ of (10), multiplication by this unit sends $u\pm xv$ to $(A\pm Bx)(u\pm xv)$ modulo $N$. These multipliers are units. The prime-power divisibility pattern, and hence the orientation, is preserved. This statement does not require enumerating the primes of $N$. Norm-minus-one multiplication changes the norm from $N$ to $-N$ and is not a move inside (10). If $R<0$, the same displayed algebra is valid for norm-one integral elements, without asserting an infinite Pell group.

This fixed-field invariance does not prove that the adaptive walk is trapped in one orbit: the walk changes $R$ and is permitted to choose a different auxiliary CRT orientation. It identifies precisely why merely expanding the original planted Pell orbit fails to supply a second root.

## 7. Scope and the next unpaid step

Every finite walk described here, all its local CRT choices, and every reported split are explicit and verified. It can succeed by a gcd encountered during transport, a self-loop, a repeated signed child kernel, or another mixed comparison between visited kernels. What remains unproved is a uniform rule that reaches one of these events on every composite in $\exp(O(Q))$ total work. A uniform local-root sample is available; a lower bound on its useful global yield is not.

Very small auxiliary moduli do not repair that logical gap. Moduli one and two have a single CRT root class. Their transitions are still acquired and can enter larger states, but there is no independent sign choice at such a state. Conversely a highly composite state can have more than target-many root classes, so a complete inventory must be paid rather than presumed. No claim is made that the completed nonadaptive parity-pool exclusion covers these adaptive states.

The quotient transition is related to classical continued-fraction and quadratic-form recurrences, rather than a new general factoring identity. Gower and Wagstaff's [Square Form Factorization](https://homes.cerias.purdue.edu/~ssw/squfof.pdf), Section 2.2, displays the adjacent-norm identity and discusses the connection with continued-fraction factoring. Their stated random-walk complexity analysis uses additional assumptions; it does not establish the all-input quarter-scale yield required here. The contribution of this note is the explicit adaptive smaller-input invoice, the transported-root bookkeeping, and the exact success and invariance tests above.

The peer's separate complete translated-root catalogue prices enumeration on average and its ensuing full parity reader. The separate norm-$R$ catalogue in $\mathbb Q(\sqrt N)$ tests integral solutions $a^2-Nb^2=R$ against a propagated root. Neither result is silently imported as a guarantee that this walk has a useful collision.
