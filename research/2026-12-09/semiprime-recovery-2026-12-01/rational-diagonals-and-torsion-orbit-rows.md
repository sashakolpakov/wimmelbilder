# Rational diagonals and the torsion orbit row

Exact addressed coefficient algorithms give a useful positive interface for a supplied rational or algebraic series. Their dependence on the index can be logarithmic. Constructing an appropriate series from the compact torsion action remains a separate operation. For its natural periodic orbit row, a degree-volume bound holds even when the series is represented as a rational diagonal in several variables. It does not apply to a different, input-dependent encoding of only the scalar \(\sigma(N)\).

Throughout \(N>1\) is odd, \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and the required cost is \(\exp(O(Q_N))\). [The torsion quotient](torsion-quotient-and-burnside-divisor-sum.md) has geometric degree \(\sigma(N)\); this note neither constructs its invariant algebra at that cost nor replaces the cost target.

## Paid coefficient interfaces

Bostan–Mori, Theorem 1 and Algorithm 1, take a specified recurrence with its initial values, or specified polynomials \(P,Q\) with \(\deg P<\deg Q=d\) and \(Q(0)=1\). The coefficient \([z^M]P/Q\) costs \(O(\mathsf M(d)\log(M+1))\) ring operations. Here \(\mathsf M(d)\) is polynomial multiplication cost; the degree is numerical, not its binary length. Working modulo a prescribed integer charges modular bit arithmetic and avoids large exact intermediate coefficients. [Primary paper, §§1.4–2.1](https://mathexp.eu/bostan/publications/BoMo20.pdf)

Adamczewski–Bostan–Caruso, Theorem 7.2, takes an algebraic series over a perfect field of characteristic \(p\), encoded by its normalized minimal polynomial \(E(\mathbf z,y)\), a permitted derivative-support index \(\rho\), and the initial coefficient box through \(\rho\). Put \(d=\deg_y E\), \(h_i=\deg_{z_i}E\), \(H=\prod_{i=1}^t(h_i+1)\), and \(M=\max_i m_i\). Its cost for \([\mathbf z^{\mathbf m}]f\) is
\[
 \widetilde O\!\left(
   2^t d p^{t+1}H\log(M+2)
      +2^t\prod_i(\rho_i+1)\right)
 \tag{1}
\]
field operations, including Frobenius and inverse Frobenius. Remark 7.4 bounds the second term by \(4^t d^tH\) for a suitable \(\rho\). Section 7.2 extracts a diagonal coefficient directly, without first constructing its annihilating polynomial or a complete automaton. For reduced \(P/Q\) with \(Q(0)\ne0\), use \(E=Qy-P\), \(d=1\), \(\rho=0\), and \(f(0)=P(0)/Q(0)\). On \(\mathbb F_p\), Frobenius is the identity. [Primary paper, §7](https://adamczewski.perso.math.cnrs.fr/Effective_Christol.pdf)

These are algorithms on supplied coefficient descriptions. A short circuit computing a polynomial of enormous degree does not by itself supply the bounded-degree polynomial input or the intermediate section products at the stated cost. Neither theorem is a general lower bound for circuit-based coefficient extraction.

Here is a precise sufficient scalar interface. For each of polynomially many known primes \(p=O(\log N)\), suppose a construction supplies reduced \(P_{N,p},Q_{N,p}\) over \(\mathbb F_p\), with \(Q_{N,p}(0)\ne0\), and an index \(M_{N,p}\), such that
\[
 [z_1^{M_{N,p}}\cdots z_t^{M_{N,p}}]\,
             \frac{P_{N,p}}{Q_{N,p}}
             =\sigma(N)\pmod p.                              \tag{2}
\]
The construction, coefficient representation, index writing, and field arithmetic are charged. Formula (1), specialized to \(d=1,\rho=0\), then evaluates (2). In particular it meets the target if the total construction cost is \(\exp(O(Q_N))\), \(\log(M_{N,p}+2)=\operatorname{poly}(\log N)\), and, uniformly over the primes,
\[
          t\log(2p)+\log H=O(Q_N).
 \tag{3}
\]
Polynomial factors in \(\log N\) fit inside the target. For more general algebraic encodings, both \(d\), the supplied branch data, and both terms of (1) must be charged. Merely knowing that a series is algebraic is insufficient.

## Exact recovery with small prime fields

Choose distinct small primes not dividing \(N\) until their product \(R>N^2\). This can be done in bit work polynomial in \(\log N\), with largest prime \(O(\log N)\), without factoring \(N\). One elementary justification of the size bound is as follows. Write
\[
 L_m=\operatorname{lcm}(1,\ldots,m),\qquad
 \vartheta(m)=\sum_{p\le m}\log p.
\]
For every \(k\), Legendre's formula shows that \(v_p\binom mk\le\lfloor\log_p m\rfloor\): each floor difference at a power of \(p\) is zero or one. Hence \(\binom mk\mid L_m\), and \(L_m\ge2^m/(m+1)\). The prime-power terms beyond the first contribute at most \(\sqrt m\log m\), so
\[
 \vartheta(m)\ge m\log2-\log(m+1)-\sqrt m\log m.
\]
Deleting primes dividing \(N\) loses at most \(\log N\) from this sum. Thus a sufficiently large absolute multiple of \(\log N\) makes the remaining prime product exceed \(N^2\). A sieve with a doubled cutoff and the explicit product stopping test finds it; the finitely many small inputs do not affect the bound.

Since \(0<\sigma(N)\le N(N+1)/2<N^2\), the residues (2) determine \(\sigma(N)\) uniquely by CRT. Arithmetic on these primes and their product is polynomial in \(\log N\). This avoids importing a finite-field coefficient theorem into a prime-power coefficient ring. It does not manufacture the encodings in (2). An exact divisor-sum value connects to the existing [all-input divisor-sum receiver](weighted-divisor-coefficients-and-singleton-primes.md), whose extraction costs remain charged.

## The natural orbit-row rational function

The monomial orbit calculation for the torsion quotient gives the periodic row
\[
             c_N(j)=\tau(\gcd(j,N)),\qquad j\ge0.
\]
Here \(\gcd(0,N)=N\). Indeed \(c_N(j)=\sum_{d\mid N}1_{d\mid j}\). Its ordinary series and its one-period total are
\[
 C_N(z)=\sum_{j\ge0}c_N(j)z^j
       =\sum_{d\mid N}\frac1{1-z^d},\qquad
 [z^{N-1}]\frac{C_N(z)}{1-z}
       =\sum_{j=0}^{N-1}c_N(j)
       =\sum_{d\mid N}\frac Nd=\sigma(N).                    \tag{4}
\]
The divisor sum in (4) is an identity, not a supplied divisor-list algorithm.

Over characteristic zero the reduced denominator of \(C_N\), normalized to constant term one, is exactly \(1-z^N\). To prove this without listing its coefficients, let \(\zeta\) have order \(e\mid N\). The terms with a pole at \(\zeta\) are precisely those with \(e\mid d\mid N\). Their total residue is
\[
                    -\zeta\sum_{\substack{d\mid N\\e\mid d}}\frac1d,
\]
which is nonzero. All poles are simple and lie among the \(N\)-th roots of unity. Every such root is a pole, establishing the claim. Consequently \(C_N/(1-z)\) has reduced denominator \((1-z^N)(1-z)\), of degree \(N+1\). Thus the logarithmic index dependence of the univariate coefficient algorithm does not supply a small degree for this representation.

Over \(\mathbb F_p\), with \(p\nmid N\), some of these residues may cancel. A primitive \(N\)-th root remains a pole, because only the term \(d=N\) contributes and its residue is \(-\zeta/N\ne0\). The reduced denominator therefore has degree at least \(\varphi(N)\). This finite-field statement does not assert that the denominator always has degree \(N\).

## A degree-volume bound for any rational diagonal of the whole row

Fix a prime \(p\nmid N\), and view \(c_N(j)\) in \(\mathbb F_p\). Over an algebraic closure choose a primitive \(N\)-th root \(\zeta\). Its cyclic Fourier coefficient at a frequency \(r\) coprime to \(N\) is
\[
 \sum_{j=0}^{N-1}c_N(j)\zeta^{rj}
   =\sum_{d\mid N}\sum_{a=0}^{N/d-1}\zeta^{rda}=1.           \tag{5}
\]
For \(d<N\) the inner geometric sum vanishes; \(d=N\) contributes one. Since \(p\nmid N\), Fourier diagonalization is invertible. The cyclic matrix \((c_N(a+b))_{0\le a,b<N}\) thus has rank at least \(\varphi(N)\). For any \(k\) with \(p^k\ge N\), multiplication by \(p^k\) permutes residues modulo \(N\), giving the same lower bound for
\[
                 \bigl(c_N(p^k a+b)\bigr)_{0\le a,b<N}.     \tag{6}
\]

Now suppose the entire sequence \(c_N(j)\), for all \(j\ge0\), is the diagonal coefficient sequence of \(P/Q\in\mathbb F_p(\mathbf z)\), where \(Q(0)\ne0\). Set
\[
 h_i=\max(0,\deg_{z_i}P,\deg_{z_i}Q),\qquad H=\prod_i(h_i+1).
\]
For a multivariate digit vector \(\mathbf r\), let \(\Lambda_{\mathbf r}\) select exponents congruent to \(\mathbf r\) modulo \(p\) and divide the resulting exponents by \(p\). Frobenius gives
\[
 \Lambda_{\mathbf r}(A/Q)
              =\frac{\Lambda_{\mathbf r}(A Q^{p-1})}{Q}.
 \tag{7}
\]
If \(\deg_{z_i}A\le h_i\), the new numerator also has degree at most \(h_i\) in each variable. Thus all repeated common-digit sections of the diagonal row lie in the linear image of a numerator space of dimension \(H\). For each \(0\le b<N\), its \(k\) low base-\(p\) digits select the column sequence \(a\mapsto c_N(p^k a+b)\). Evaluating these sequences at \(0\le a<N\) shows that (6) has rank at most \(H\). Together with (5),
\[
                         H\ge\varphi(N)\ge\sqrt N.          \tag{8}
\]
The last inequality holds for odd \(N\), since each odd prime power satisfies \(r^{e-1}(r-1)\ge r^{e/2}\).

The argument also bounds the dimension of any exact linear digit-state representation of this whole row. It concerns the natural row, not just its total in (4). A scalar-only diagonal such as (2), a nonlinear succinct representation, an algorithm that never constructs all row sections, or a specially aggregated coefficient method is outside (8). The compact group action has not yet supplied one of these alternatives with the construction and evaluation costs required by (3).

All claims here were checked symbolically against the stated primary interfaces. No numerical fixture was run.
