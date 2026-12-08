# Partial quadratic folds and small-root recovery

The canonical normalized quadratic fold need not be supplied to every bit. An interval of width on the order of \(\sqrt N\), or its canonical residue modulo a known integer on that scale, suffices for deterministic polynomial-time recovery of a nontrivial idempotent. Wider intervals give an explicit covering cost. This is a receiver theorem: none of the auxiliary-modulus product algorithms currently supplies the required partial information about the canonical representative.

## A uniform quadratic small-root bound

Let \(N\ge256\), and let \(f\in\mathbb Z[Z]\) be monic of degree two, with its other coefficients reduced modulo \(N\). Put

\[
X=\lfloor\sqrt N/16\rfloor,\qquad
m=\lceil\log_2(2N)\rceil,\qquad d=2m+1.
\tag{1}
\]

All integers \(z\) satisfying \(|z|\le X\) and \(f(z)=0\bmod N\) can be listed in deterministic polynomial bit time in \(\log N\). The following proof keeps a fixed constant at the endpoint and uses only lattice reduction and rational polynomial factorization.

Use the coefficient vectors after the substitution \(Z\mapsto XZ\) of

\[
N^{m-i}Z^j f(Z)^i\quad(0\le i<m,\ j=0,1),
\qquad f(Z)^m.
\tag{2}
\]

Their degrees run once through \(0,1,\ldots,2m\). The resulting rank-\(d\) integer lattice has triangular determinant

\[
\det\mathcal L=N^{m(m+1)}X^{m(2m+1)}.
\tag{3}
\]

Every unscaled polynomial in (2) evaluates to a multiple of \(N^m\) at any target root. An LLL-reduced first vector is a nonzero integral combination, corresponding to an integer polynomial \(g\) of degree at most \(2m\), and has Euclidean length at most \(2^{(d-1)/4}(\det\mathcal L)^{1/d}\). The determinant bound and polynomial running time are the usual reduced-basis statements. [Lenstra–Lenstra–Lovász, Proposition 1.6, equation (1.9), and §1](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=3)

For every target \(z\), Cauchy–Schwarz applied to the scaled coefficient vector gives

\[
\begin{aligned}
\frac{|g(z)|}{N^m}
&\le \sqrt{2m+1}\,2^{m/2}
  N^{m(m+1)/(2m+1)-m}X^m\\
&\le \sqrt{2m+1}\,2^{-7m/2}
  N^{m/(2(2m+1))}<1.
\end{aligned}
\tag{4}
\]

For the last strict inequality, the exponent on \(N\) is less than \(1/4\), while \(N<2^m\) and \(\sqrt{2m+1}\le2^m\). Thus the right side is at most \(2^{-9m/4}<1\). Since \(N^m\mid g(z)\), every target is an ordinary integer root of \(g\). Factor its primitive part over the rationals, retain its integer roots in \([-X,X]\), and check \(f(z)=0\bmod N\). The content need only be divided out by gcd; its integer prime factorization is unnecessary. If \(g\) is constant there are no target roots. [Polynomial factorization algorithm, §3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=18)

The lattice has dimension \(O(\log N)\) and entries with \(O((\log N)^2)\) bits. Lattice reduction, the output polynomial and rational factorization consequently have polynomial bit cost. This proof applies to composite moduli with arbitrary prime-power multiplicities; no factorization of \(N\) is used. The finite range \(N<256\) can be handled directly. It is the degree-two, full-modulus version of the small-root argument used in the [window-mass receiver](factor-recovery-from-one-unmodulated-window-mass.md).

## Intervals and arithmetic progressions

Let \(e\in[0,N)\cap\mathbb Z\) satisfy \(e(e-1)=0\bmod N\). If an integer center \(c\) obeys \(|e-c|\le X\), apply the lemma to the monic reduction of

\[
f_c(Z)=(c+Z)(c+Z-1)\pmod N.
\tag{5}
\]

For every returned root, form \([c+z]_N\), check idempotence, and compute its gcd with \(N\). Every nontrivial idempotent gives a proper divisor: if its gcd with \(N\) were one, idempotence would force \(e=1\); if the gcd were \(N\), the canonical representative would be zero. This argument does not assume squarefreeness.

More generally, a supplied interval of integer length \(H\), containing a nontrivial canonical idempotent, can be intersected with \([0,N)\) and covered by

\[
O(1+H/\sqrt N)
\tag{6}
\]

windows of radius \(X\). Run (5) on every window and verify all proposed divisors. This is a deterministic receiver with the cost in (6) times a polynomial in the written input size. The lemma lists every idempotent in each window, so neither its orientation nor the distribution of its prime-power components is required.

There is a corresponding residue receiver. Suppose the canonical residue \(r=e\bmod M\), \(0\le r<M\), is supplied for a positive known integer \(M\). A proper \(\gcd(M,N)\) already splits the input. If that gcd is \(N\), then \(M\ge N\) and a truthful residue is the exact value \(r=e\). Otherwise \(M\) is a unit modulo \(N\). For \(r<N\), write

\[
e=r+Mt,\qquad 0\le t\le\left\lfloor\frac{N-1-r}{M}\right\rfloor.
\]

Multiplying \((r+MT)(r+MT-1)\) by \(M^{-2}\bmod N\) gives the monic quadratic

\[
T^2+M^{-1}(2r-1)T+M^{-2}r(r-1)\pmod N.
\tag{7}
\]

Cover the displayed interval for \(t\) by radius-\(X\) windows, translate (7) at their centers, and use the lemma. Check the bounds on \(e=r+Mt\), idempotence, and the proposed gcds. If \(r\ge N\), the supplied residue is inconsistent with a canonical \(e\) and may be rejected. The resulting sufficient cost is

\[
O(1+\sqrt N/M)\,\operatorname{poly}(\log N,\log(M+1)).
\tag{8}
\]

In particular \(M\ge16\sqrt N\) gives polynomial work after a fixed number of windows. This is information about the canonical integer \(e\), not just its class in an unrelated ring.

## The source requirement at the quarter-exponent scale

For the [quadratic-fold receiver](quadratic-folds-of-the-complete-slope-product.md), let

\[
e_\alpha=[2^{-N}W_\alpha]_N\in[0,N).
\]

On an odd input having at least two distinct prime divisors, a uniform public unit \(\alpha\) gives a nontrivial \(e_\alpha\) with probability at least one half. The saved gcd, primality, perfect-power and recursive splitting steps cover all other branches. Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Either of the following partial-information sources would suffice, with its construction, evaluation and output costs charged:

* an interval containing \(e_\alpha\) of length at most \(\sqrt N\exp(O(Q_N))\);
* its canonical residue modulo a known \(M\ge\sqrt N\exp(-O(Q_N))\).

If the source costs \(\exp(O(Q_N))\), equations (6) and (8) keep the same target. A randomized source whose outputs satisfy the stated size bounds needs a correctness probability bounded below by a positive absolute constant for each requested \((N,\alpha)\), or another proved joint guarantee with the nontrivial-idempotent event. Marginal accuracy averaged over \(\alpha\) alone need not suffice: it could hold only when the idempotent is trivial. Verified divisors permit independent retries under the stated uniform guarantee. One known high-bit prefix leaving at most \(\tfrac12\log_2N+O(Q_N)\) unknown trailing bits is a particular interval source.

The [nilpotent-stride algorithm](nilpotent-stride-interval-products-and-modulus-transfer.md) does not supply either item. It computes residues of the literal integer product \(V=\prod_{a=1}^{(N-1)/2}(1-\alpha a^2)\). With the publicly computable \(u=[2^{-N}]_N\), the canonical idempotent is

\[
e_\alpha=uV-Nq,\qquad q=\lfloor uV/N\rfloor.
\tag{9}
\]

Thus a residue of \(V\) modulo a coprime auxiliary \(M\) still leaves the term \(Nq\bmod M\) in (9). The known small-modulus computation contains no proved acquisition of that quotient residue or of an interval for \(e_\alpha\). This is an accounting identity, not a claim that every alternative cross-modulus method must reconstruct the whole integer product. The classical all-input \(L_N[1/4,O(1)]\) source remains open. No numerical fixtures were used.
