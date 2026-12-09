# A primitive three-square representation with one of two small multipliers

**Theorem.** Given \(N\), the product of two distinct odd primes, there is an unconditional randomized algorithm with expected bit cost polynomial in \(\log N\) that returns \(c\in\{2,6\}\) and a primitive \(W\in\mathbf Z^3\) with \(W\cdot W=cN\). The algorithm verifies this equality. Its output law on representations can be biased.

The final lattice step uses Case I and Proposition 2 of [Pollack and Schorn, *Dirichlet’s proof of the three-square theorem: an algorithmic perspective*](https://www.pollack-math.net/finding3squares-6.pdf). Their polynomial expected bound for a prescribed admissible target in Theorem 3 assumes ERH. Here we allow two targets and a factored product of two auxiliary primes. This permits a lower bound from the unconditional prime number theorem with its exceptional term retained. No primality test or character evaluation requires the factors of \(N\).

If \(3\mid N\), division gives both factors. Apply Pollack–Schorn Theorem 4, with the known factorization, to \(2N\), which is squarefree and \(2\bmod4\). Its representation is automatically primitive. Below \(3\nmid N\).

## Prime supply at polynomial bit length

Use the same integer cutoff \(X=2^{\lceil\log_2(24N)\rceil^3}\) for both moduli \(q=8N,24N\). For all sufficiently large \(N\), simultaneously for these moduli, there is at most one primitive real nonprincipal \(X\)-exceptional character \(\chi_*\). If its conductor divides \(q\), write \(\chi\) for its induced character modulo \(q\). For any reduced class \(b\bmod q\), if there is no such induced character or if \(\chi(b)=-1\), then
\[
 \#\{P\le X: P\text{ prime},\ P\equiv b\bmod q\}\ \ge\
 \frac{X}{2\varphi(q)\log X}.                                      \tag{1}
\]
Indeed, the classical uniform estimate for the von Mangoldt sum is
\[
 \psi(X;q,b)=\frac{X}{\varphi(q)}
 -{\bf1}_{\operatorname{cond}(\chi_*)\mid q}
   \frac{\chi_*(b)X^{\beta}}{\beta\varphi(q)}
 +O(Xe^{-\kappa\sqrt{\log X}}).
\]
The exceptional term is omitted if it does not exist. At the indicated classes it is nonnegative after including its minus sign. Here \(\log q=O((\log X)^{1/3})\); the error and the global proper-prime-power contribution \(O(\sqrt X(\log X)^2)\) are both \(o(X/\varphi(q))\). Dividing by \(\log X\) gives (1). This application is inside the classical \(q\le e^{c_0\sqrt{\log X}}\) range. See [Drappeau and Fiorilli, Theorem 1.2 and equation (1.4)](https://doi.org/10.1112/tlm3.12030). No estimate of \(1-\beta\) is needed.

## Trials

Choose \(c\) fairly from \(\{2,6\}\), set \(n=cN,\ q=4n,\ a=2n-1\). The integer \(n\) is squarefree and \(2\bmod4\), so \(-4n\) is a fundamental discriminant. Let \(\xi\) be the associated primitive quadratic character modulo \(q\). It tests whether \(-n\) is a square at odd primes outside \(q\).

The class \(a\) is a unit modulo \(q\) and \(\xi(a)=1\). In fact \(n=2m\) with \(m\) odd, and \(a=4m-1\equiv3\bmod8\). In Jacobi notation \((-2/a)=1\), and reciprocity gives \((m/a)=(a/m)(-1)^{(m-1)/2}=1\). Thus \((-n/a)=1\).

1. With probability \(1/2\) set \(l=1\). Otherwise make **one** uniform draw \(l\in\{2,\ldots,X\}\), and restart the whole trial unless \(l\) is a prime coprime to \(q\) and \(\xi(l)=1\).
2. Make **one** uniform draw \(P\) from the positive integers at most \(X\) in class \(a l^{-1}\bmod q\). Restart unless \(P\) is prime, distinct from \(l\), and \(\xi(P)=1\). All classes here are units. The character condition follows from the valid choice of \(l\) but may be checked directly.
3. Put \(S=lP,\ D=(S+1)/n\). Since \(S\equiv 2n-1\bmod 4n\), \(D\) is a positive integer congruent to \(2\bmod4\). At every prime \(r\mid S\) we have \(-D\equiv-n^{-1}\bmod r\), with \(\xi(r)=1\). Hence a square root exists and is computable in expected polynomial bit time by prime-field square-root extraction. Combine the roots by CRT to get \(u\) with \(u^2\equiv-D\bmod S\); when \(l=1\) use just the root at \(P\). The factorization of \(S\) is supplied by its construction.

No step waits for a prime in a fixed unsuccessful branch. Primality can be certified by deterministic polynomial-time primality testing. Uniform sampling of integers, including the index in the progression, has expected polynomial bit cost.

## Why the trials finish quickly

The two possible characters \(\xi\) are distinct and primitive, of conductors \(8N\) and \(24N\). If an exceptional character exists, at least one choice of \(n\) has \(\xi\ne\chi_*\) as primitive characters. Fix such a choice; if there is no exceptional character either choice works.

If no exceptional character induces one modulo \(q\), or if it does and \(\chi(a)=-1\), use the \(l=1\) branch in the probability analysis. By (1) the progression draw has prime probability \(\gg1/\log X\), since its size is at most \(X/q+1\).

In the remaining case \(\chi(a)=+1\) and \(\xi,\chi\) are distinct nontrivial quadratic characters on \((\mathbf Z/q)^\times\). Exactly one fourth of this group satisfies \(\xi(b)=+1,\ \chi(b)=-1\). Summing (1) over those classes shows that the unconditioned draw of \(l\) is a prime with these signs with probability \(\gg1/\log X\). At every such \(l\), the class \(a/l\) also has sign \(-1\) for \(\chi\) and \(+1\) for \(\xi\). By (1) the second draw is a suitable prime with probability \(\gg1/\log X\); deleting \(P=l\) removes at most one candidate. The two fair choices therefore leave success probability \(\gg(\log X)^{-2}\) per trial for all sufficiently large \(N\). The algorithm never needs to know which choice or which signs gave this proof.

## The primitive vector and full cost

Given \(u\), choose its representative in \([0,S)\) and form the integer matrix
\[
 B=\begin{pmatrix}
 (D+u^2)/S & u & 1\\
 u & S & 0\\
 1 & 0 & n
 \end{pmatrix}.
\]
Its first two leading minors are \((D+u^2)/S>0\) and \(D>0\), and its determinant is \(nD-S=1\). Positive definite integral ternary forms of determinant one have a single class. Pollack–Schorn's reduction produces \(C\in \mathrm{GL}_3(\mathbf Z)\) with \(C^{\mathsf T}BC=I_3\), in polynomial time in the bit length of \(B\). Output \(W=C^{-1}e_3\). It is primitive by unimodularity and its squared norm is \(B_{33}=n\).

Every intermediate integer before reduction has \(O(\log X)\) bits. Thus the rejection bound and the reduction give polynomial expected bit cost in \(\log N\). To avoid needing a numerical threshold for (1), interleave the procedure with exhaustive enumeration of representations of \(2N\), one step of each computation in alternation. The latter eventually terminates by the three-square theorem, and \(2N\) is squarefree. For all sufficiently large \(N\) the former already has polynomial expected cost; the finitely many remaining inputs change the absolute bound. This gives a single algorithm on the entire stated input family.

The construction acquires one primitive ternary vector with a known bounded multiplier. Distributional assertions about its local directions and incidence of a factor-revealing partner require separate arguments. It does not establish an \(L_N[1/4]\) factoring bound.
