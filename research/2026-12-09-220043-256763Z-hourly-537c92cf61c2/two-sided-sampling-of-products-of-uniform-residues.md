# Sampling a product of uniform residues by searching primes and their cofactors

Given an integer \(n\ge2\) and a positive binary integer \(t\), consider \(X=X_1\cdots X_t\bmod n\) for independent uniform residues \(X_i\bmod n\). We give two exact samplers for \(X\) without the input factorization. The first searches for primes hit by a factor. The second searches for cofactors \(n/p\) at sites where the product has yet to vanish modulo the whole prime power. The latter returns the entire product in polynomial expected work whenever \(n/t\) is polynomial in the input length. The question arose from the [first-hit experiment for elliptic root flags](elliptic-root-flags-and-first-hits-of-uniform-residues.md); the product here has its ordinary unconditioned law.

Put \(L=\lceil\log_2(2n)\rceil\), \(B=L+\lceil\log_2(t+1)\rceil\), and write
\[
 {\cal E}(x)=\exp\!\left(c(1+\log(2x))^{2/3}
                         (1+\log\log(3x))^{1/3}\right)
\]
with a sufficiently large absolute constant \(c\). For any written integer \(1\le U\le t\), the forward expected bit bound is \((1+\sqrt U+\lceil t/U\rceil{\cal E}(U+2))\operatorname{poly}(B)\). In particular \(U=\lceil t^{2/3}\rceil\) gives \(t^{1/3+o(1)}\operatorname{poly}(B)\) as \(t\) grows. The reverse bound is \({\cal E}(2+\lceil n/t\rceil)\operatorname{poly}(B)\). Either algorithm handles prime powers with arbitrary exponents. The choice of method can be made from these public bounds before drawing.

## Local values and precision

Fix \(p^a\parallel n\). For computing a valuation capped at \(a\), one uniform operand may be represented by a geometric valuation \(V\) with \(\Pr(V\ge j)=p^{-j}\). Conditional on an exact valuation below \(a\), its unit part is uniform. For \(S\) the sum of \(t\) independent such unbounded valuations, the local valuation of \(X\) is \(\min(a,S)\). Stars and bars gives
\[
  \Pr(S=j)=q\,w_j,\qquad q=(1-1/p)^t,\qquad
  w_j=\binom{t+j-1}{j}p^{-j},\quad 0\le j<a .
\]
Conditional on \(S=j<a\), the local product is uniform among the elements of exact valuation \(j\). Multiplication of one operand by any unit preserves the whole input law and acts transitively on that stratum. Distinct prime-power components are independent by CRT.

At a named \(p\) the \(a\le L\) rational coefficients \(w_j\) have \(O(L(B+\log(2L)))\) bits each. Their finite sums can be computed exactly with polynomial bit work. To evaluate probabilities to absolute precision \(2^{-h}\), compute \(q\) by binary repeated squaring on \([0,1]\) with \(h+O(L(B+\log(2L)))\) fractional bits before multiplying. This covers both the accumulation over \(t\) conceptual factors and multiplication by the written weights. Comparing refining enclosures with one fresh uniform binary fraction per categorical draw incurs polynomial expected bit work, including when a table endpoint is extremely close to zero or one.

## Searching the prime bases in blocks

Find all prime bases through \(U\), including their entire powers in \(n\), by deterministic factorial-block range search in \(O((1+\sqrt U)\operatorname{poly}(B))\) bit work. If \(U\ge\sqrt n\), complete factorization through \(\sqrt n\) suffices. At each found site sample the local value directly using the preceding table, with the remaining mass assigned to zero. [Complete small-prime search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

On the remaining modulus all bases exceed \(U\). Split the \(t\) slots into \(\lceil t/U\rceil\) deterministic blocks of lengths \(u\le U\). In one block the set of primes that divide some operand has independent inclusion probabilities \(a_p=1-(1-1/p)^u\). They satisfy
\[
                  a_p\le U/p,\qquad
                  1-a_p\ge(1-1/p)^{p-1}\ge e^{-1}.
\]
The exact independent prime selector lists this block's hit bases in \({\cal E}(U+2)\operatorname{poly}(B)\) expected work. Use independent lists for different blocks and keep their union. [Prime selection from interval occupancy coins](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#two-envelopes)

At each listed \(p\), draw \(\min(a,S)\) conditional on \(S\ge1\) for the full \(t\) operands. This means taking masses \(q w_j/(1-q)\) for \(1\le j<a\), with the remaining mass at \(a\). Here \(1-q\ge1/p\); \(O(L)\) further precision bits suffice. Use zero at \(a\), otherwise multiply \(p^j\) by a uniform unit modulo \(p^{a-j}\). In the remaining modulus, remove the full powers of all union primes and draw one uniform unit on the unfactored complement. Unit rejection takes polynomial expected time: for \(s\) distinct bases, the \(i\)-th smallest is at least \(i+1\), so the acceptance is at least \(1/(s+1)\). Omit modulus one. The union has exactly the all-slot hit law, and only this union is retained in drawing the conditional values. CRT gives \(X\).

For an explicitly promised lower bound \(p\ge t/\operatorname{poly}(B)\) on every remaining prime, one can instead use a single forward list at cost \({\cal E}(\min(t,n)+2)\operatorname{poly}(B)\), with the promised polynomial fixed. Indeed \(-\log(1-a_p)=-t\log(1-1/p)\le t/(p-1)\). For arbitrary inputs the all-slot nonhit probability can have a negative logarithm of numerical order \(t\). This is precisely the complement-probability guard used by the occupancy selector and the reason for blocking the forward computation.

## Searching the cofactor of an incomplete site

Use the integer address \(d=n/p\), once per distinct base \(p\), including when \(p^2\mid n\). Mark this address with probability
\[
              b_p=\Pr(S<a)=q\sum_{j=0}^{a-1} w_j .
\]
These independent marks specify all nonzero prime-power components of \(X\). Let \(H_a\) be the waiting time for \(a\) separate operands divisible by \(p\) in an infinite sequence. Its mean is \(ap\). If \(H_a\le t\), then \(S\ge a\); Markov's inequality gives
\[
                  b_p\le\min(1,ap/t)\le\min(1,Ln/(td)).
\]
The complementary probability is at least \(p^{-a}\), since even the first operand can vanish modulo \(p^a\). In particular the probability of no marks in any set of addresses is at least \(\prod_{p^a\parallel n}p^{-a}=1/n\). This guard holds for all binary \(t\).

Here are the details needed to use interval occupancy on the cofactor addresses. Use integer bands \([P,2P)\), \(P=1,2,4,\ldots\), clipped at the last possible address. For each written subinterval \(I\) in a band, the following bounded-time finder produces a verified partial list of its sites. Run the Lenstra–Pila–Pomerance small-prime finder through \(2P\) on \(n\), verifying primality and divisibility for every retained prime. An upper argument \(2P+1\) covers either endpoint convention, and finitely many small arguments can be handled directly. Keep a prime as a site only if \(n/p\in I\). Also strip all powers of **every** verified small prime from a temporary copy of \(n\). If its remainder is prime, test that prime as another candidate by the same criterion. Deduplicate the list. [Lenstra, Pila and Pomerance, *A hyperelliptic smoothness test I*, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

With probability at least \(1/2\) the finder found all bases through \(2P\). On that event the partial list is complete. In fact a relevant \(p\le2P\) is already among the small bases. If \(p>2P\) and \(d=n/p<2P\), then \(p\nmid d\) and every prime divisor of \(d\) is small. The remainder after stripping is exactly \(p\). In particular a repeated large base cannot be lost in this second case: it would imply \(d\ge p>2P\). The argument includes \(d=1\). Every site reported is genuine even when the small-prime finder misses factors. Its cost per run is \({\cal E}(2P+2)\operatorname{poly}(B)\).

A deterministic complete fallback on \(I\) tests each of its \(O(P)\) integer addresses \(d\) for \(d\mid n\) and primality of \(n/d\). For a prime so verified, repeated division determines its exponent in the original \(n\). This costs \(O(P\operatorname{poly}(B))\). It does not require testing integers through the possibly much larger prime \(n/d\).

For completeness, put \(K=\lceil n/t\rceil\ge1\). The band occupancy is at most \(L^2K/P\). Take a public dyadic upper scale \(R_P\) within a constant factor of \(\min(1,2L^2 K/P)\), rounding up and capping at one. In a subinterval write \(v_I=1-\prod_{p:\ n/p\in I}(1-b_p)\). When \(R_P<1\), \(v_I/R_P\le1/2\); at \(R_P=1\) its complement is at least \(1/n\). The verified partial products give lower estimates of \(v_I/R_P\). For the exact occupancy correction amplify the list finder \(O(L+\log(2P))\) times to put the miss probability below \((2P)^{-1}\min(1/2,1/n)/16\). These independent repetitions multiply the cost of the bounded-time finder itself. The complete fallback costs numerical \(O(P)\) times a polynomial only on a branch of probability \(1/(2P)\). These are the inputs to the [exact coin correction for verified partial lists](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list), yielding the exact scaled coin at expected cost \({\cal E}(2P+2)\operatorname{poly}(B)\). The deterministic test, verification and bounds apply to integer cofactor addresses exactly as they do to the prime addresses of that construction.

An independent \(R_P\)-gate opens the band's search. Inside an occupied subinterval the binary occupancy tree chooses between a nonempty left child and a nonempty right child with empty left, using fresh scaled coins. The conditional number of trials is \(2R_P/v_I\); the node is reached with probability \(v_I\). At most \(L\) nodes at any depth can contain actual sites, and there are \(O(L)\) depths. This gives the exact list of independently marked sites in expected bit work
\[
                  \operatorname{poly}(B)\Big(1+\sum_P R_P{\cal E}(2P+2)\Big).
\]
[Conditional tree and cost per occupied subinterval](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#identifying-every-occupied-site)

For \(P\le(K+2)^2\), absorb \({\cal E}(2P+2)\) into \({\cal E}(K+2)\) with a larger absolute constant. For the remaining bands \({\cal E}(2P+2)\ll\sqrt P\) and \(R_P{\cal E}(2P+2)\ll L^2 K/\sqrt P\ll L^2\). There are \(O(L)\) bands. At a marked site draw \(j<a\) with relative weights \(w_j\), whose sum is at least one. The potentially tiny common factor \(q\) cancels. Sample the corresponding uniform valuation stratum as above. Set all unlisted components to zero and combine by CRT. This proves the reverse bound for the full product probability law.

## Reading the support

Either sampler also gives the idempotent that equals one at every whole prime power whose base divided some operand. Take \(g=\gcd(n,X)\) and \(g_\infty=\gcd(n,g^L\bmod n)\). Set the idempotent to one modulo \(g_\infty\) and zero modulo \(n/g_\infty\), which are coprime. Thus any written bit of its affine transform has the same sampling cost. For \(t=0\) the empty product is one and the support is empty.

At \(n=pq\) with distinct primes of bounded ratio and \(t\asymp\sqrt n\), each local hit and miss has probability bounded below by a positive constant. The independent hits then give a proper gcd with constant probability. At this central scale \(n/t\) still has order \(\sqrt n\); the hot-regime bound supplies no quarter-scale algorithm there. In contrast, for \(n/t\le L_n[3/8,O(1)]\) and polynomial written parameters it gives \(L_n[1/4,O(1)]\) expected work, where \(L_n[\gamma,c]=\exp(c(\log n)^\gamma(\log\log n)^{1-\gamma})\).
