# Quadratic folds of the complete slope product

The complete slope product has an exact prime-power formula. A fold in just two dimensions, at a public unit parameter, returns a scalar that separates the prime powers according to their quadratic characters. One supplied exact fold gives a verified split with constant success probability. The explicit modular product that supplies the fold remains too costly for the all-input \(L_N[1/4,O(1)]\) bound.

## The complete product modulo a prime power

For \(N>1\) odd, write

\[
E_N(T)=\prod_{a=0}^{N-1}(1+aT).
\]

This is the [complete slope product](normalized-carry-family-product-jets.md#the-complete-slope-product-and-its-first-informative-coefficient) of the normalized carry family. For \(p^e\Vert N\), the exact coefficient congruence is

\[
E_N(T)\equiv(1-T^{p-1})^{N/p}\pmod{p^e}.
\tag{1}
\]

The base case is \(E_p(T)\equiv1-T^{p-1}\bmod p\), since the nonzero residues form the roots of \(X^{p-1}-1\). For \(f\ge2\), group the residues modulo \(p^f\) into groups \(a=b+c p^{f-1}\) with \(0\le c<p\). At fixed \(b\) the product of the \(p\) factors is \((1+bT)^p\bmod p^f\). Its linear correction is divisible by \(p^f\), since \(p\) is odd and \(\sum_{c=0}^{p-1}c\) is a multiple of \(p\). Every higher correction contains \(p^{2f-2}\). Hence \(E_{p^f}\equiv E_{p^{f-1}}^p\bmod p^f\). Raising polynomials congruent modulo \(p^{f-1}\) to the \(p\)-th power preserves their congruence modulo \(p^f\) by the binomial theorem. Induction gives \((1-T^{p-1})^{p^{e-1}}\) for a block of length \(p^e\). There are \(N/p^e\) such blocks, proving (1).

In particular, the isolated coefficient of degree \(j\) vanishes modulo \(p^e\) unless \(j=k(p-1)\), in which case it is \((-1)^k\binom{N/p}{k}\bmod p^e\). This describes every local coefficient but uses the unknown prime.

## One quadratic fold gives a splitter

For a public unit \(\alpha\bmod N\), fold \(E_N(T)\) in \((\mathbb Z/N\mathbb Z)[T]/(T^2-\alpha)\). Pairing the addresses \(a,N-a\) shows that the output is the scalar

\[
W_\alpha=\prod_{a=1}^{(N-1)/2}(1-\alpha a^2)\pmod N.
\tag{2}
\]

Modulo \(p^e\), (1) instead gives \((1-\alpha^{(p-1)/2})^{N/p}\). If \((\alpha/p)=1\), its base is divisible by \(p\), and \(N/p\ge p^{e-1}\ge e\) makes the result zero modulo \(p^e\). If \((\alpha/p)=-1\), the base is a unit of the form \(2(1+pc)\). The principal-unit factor disappears after raising to \(N/p\), which is a multiple of \(p^{e-1}\). Euler's theorem gives \(2^{N/p}\equiv2^N\bmod p^e\), since \((p-1)N/p\) is a multiple of \(p^{e-1}(p-1)\). Therefore

\[
W_\alpha\equiv
\begin{cases}
0&\text{if }(\alpha/p)=1,\\
2^N&\text{if }(\alpha/p)=-1
\end{cases}
\pmod{p^e}.
\tag{3}
\]

Thus \(2^{-N}W_\alpha\bmod N\) is exactly the idempotent marking the nonsquare components. There is no cancellation between components in \(\gcd(W_\alpha,N)\), which returns the product of all full prime powers with the positive sign.

For an odd input with at least two distinct primes, sample \(\alpha\) uniformly from \(1,\ldots,N-1\). A nonunit \(\alpha\) already gives a proper gcd. Conditional on a unit, the local Legendre signs are independent fair signs by the Chinese remainder theorem. The mixed event has probability \(1-2^{1-\omega(N)}\ge1/2\). Thus an exact evaluator for (2) supplies a verified splitter in at most two trials on average. Polynomial-time primality and exact perfect-power tests handle the other odd inputs, and initial division handles powers of two. Recursing after proper splits has \(O(\log N)\) nodes. A uniform expected \(L_N[1/4,O(1)]\)-cost evaluator for (2) would therefore give the full target.

## Cost of the product and the translation recurrence

The explicit product (2) has \(L=(N-1)/2\) terms. A paid block evaluation chooses \(b=\lceil\sqrt L\rceil\), constructs \(\prod_{j=0}^{b-1}(1-\alpha(X+j)^2)\bmod N\), and evaluates it at the starts of the complete blocks using monic remaindering. Multiply those values and the last shorter block. With fast polynomial arithmetic this costs \(\widetilde O(\sqrt N\,\operatorname{poly}(\log N))\) bit operations. The block polynomials and evaluation sets have \(O(\sqrt N)\) entries. Monic remainder trees avoid inverses of differences in the composite ring. [The corresponding interval-product construction](gaussian-interval-products-and-local-zero-removal.md#interval-products-and-the-cost-of-a-root-hit).

There is a precise issue with using binary doubling to improve this invoice in one fixed quotient. In reciprocal coordinates put \(F_\ell(X)=\prod_{a=0}^{\ell-1}(X+a)\), so \(F_{2\ell}(X)=F_\ell(X)F_\ell(X+\ell)\). Computing the shifted factor from a stored class modulo a monic polynomial \(G(X)\), independently of the representative, requires translation by \(\ell\) to preserve the ideal \((G)\). Over a prime component \(\mathbb F_p\) where \(\ell\) is a unit, this forces \(G(X+\ell)=G(X)\), since the polynomials are monic of the same degree. Any root over the algebraic closure then has all its \(p\) distinct translates as roots, so a nonconstant such quotient has degree at least \(p\).

The quadratic fold has invertible \(T\) and reciprocal quotient \(X^2-\alpha^{-1}\). Thus the displayed recurrence cannot use only a single stored class in that quotient when \(\ell\) is a unit. This concerns a fixed quotient with a well-defined translation on its classes. It leaves open changing quotients, special values of the product, and other aggregation methods.

## A deterministic receiver from small cyclotomic folds

There is also an exact public menu for a supplied fold modulo \(\Phi_m(T)\) when \(\gcd(m,N)=1\). At \(p^e\Vert N\), the substitution \(\sigma_p:T\mapsto T^p\) is an automorphism of the cyclotomic quotient with inverse \(T\mapsto T^{p^{-1}\bmod m}\). It agrees with the \(p\)-th power operation on reduction modulo \(p\). For \(f=1-T^{p-1}\), raising \(\sigma_p(f)\equiv f^p\bmod p\) to \(N/p\), divisible by \(p^{e-1}\), lifts the congruence modulo \(p^e\). By (1), \(\sigma_p(E_N)\equiv f^N\bmod p^e\). Applying the inverse shows that the fold is the public menu value

\[
V_u(T)=(1-T^{\,1-u^{-1}})^N\bmod\Phi_m(T),\qquad u=p\bmod m.
\tag{4}
\]

Distinct menu entries differ even modulo \(p\). To see this, use exponents \(\gamma=1-u^{-1}\bmod m\). For \(\gamma=0\) the entry is zero, and for every other \(\gamma\) it is a unit because the roots of \(\Phi_m\) modulo \(p\) are primitive \(m\)-th roots. Let two nonzero entries with exponents \(\gamma,\eta\) be equal modulo \(p\). Apply \(T\mapsto T^{-1}\), using

\[
(1-T^{-\gamma})^N=(-1)^N T^{-\gamma N}(1-T^\gamma)^N.
\]

Canceling their common unit gives \(T^{N(\gamma-\eta)}=1\), hence \(m\mid N(\gamma-\eta)\). Coprimality forces \(\gamma=\eta\bmod m\) and the labels are equal.

For a supplied fold, taking the gcd with \(N\) of all coefficient differences from a menu entry recovers exactly the product of prime powers with its label. A list of auxiliary primes \(m\) with product exceeding \(N\) must separate any two distinct prime divisors. Such a list uses primes of size \(O(\log N)\) by the prime number theorem and is constructible by sieving. A detected nontrivial \(\gcd(m,N)\) is already a split. For these prime indices \(\Phi_m\) and all its menu values have polynomial-size computations by modular polynomial powering, and a polynomial number of folds suffices. The folds themselves still need an evaluator. The quadratic fold (2) has the smaller output dimension and permits randomization in the public parameter.
