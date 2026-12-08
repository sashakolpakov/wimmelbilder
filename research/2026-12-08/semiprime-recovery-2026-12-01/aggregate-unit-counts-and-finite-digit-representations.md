# Aggregate unit counts and finite digit representations

For every fixed odd output prime \(\ell\), the residues \(K_1(n)\bmod\ell\) are nonautomatic in every fixed integer base. Even finite prefixes require \(\exp(\Omega_{b,\ell}(\log X/\log\log X))\) states or linear dimensions in the digit-cut representations below. This concerns the aggregate as the modulus \(n\le X\) varies. The earlier address-mask rank concerns the summands at one fixed modulus. [Modulo-three identities](modulo-three-unit-counts-and-selected-residuosity.md) · [Address-mask rank](quadratic-address-masks-and-binary-state-size.md)

## The aggregate support

Define \(K_1(n)=\#\{x\bmod n:\gcd(x^2-1,n)=1\}\), with \(K_1(1)=1\). The Chinese remainder theorem makes \(K_1\) multiplicative. The local factor at an odd prime power \(p^e\) is \(p^{e-1}(p-2)\), since the only excluded classes modulo \(p\) are \(1,-1\). The local factor at \(2^e\) is \(2^{e-1}\), since the accepted \(x\) are even.

Let \(S_\ell\) be the positive integers all of whose prime divisors lie in the \(\ell-2\) reduced classes modulo \(\ell\) other than \(2\bmod\ell\). On odd inputs coprime to \(\ell\), the support of \(K_1(n)\bmod\ell\) is \(S_\ell\). On all positive inputs it is
\[
 \{2^j\ell^\epsilon m:j\ge0,\ \epsilon\in\{0,1\},\ m\in S_\ell\}.       \tag{1}
\]
Thus arbitrary powers of two are allowed on the full domain. The local factor at \(\ell\) is nonzero at exponent one and zero at every higher exponent.

Put \(\beta=(\ell-2)/(\ell-1)\), \(F_\ell(s)=\prod_{p\ {\rm in\ allowed\ classes}}(1-p^{-s})^{-1}\), and \(G_\ell(s)=\zeta(s)^{-\beta}F_\ell(s)\). The fixed-modulus case of Chang and Martin's theorem yields
\[
 \#(S_\ell\cap[1,x])\sim C_\ell\,\frac{x}{(\log x)^{1/(\ell-1)}},
 \qquad C_\ell=G_\ell(1)/\Gamma(\beta)>0.                             \tag{2}
\]
The modulus is \(q=\ell\ge3\), with exactly \(\ell-2\) reduced classes, and the size condition on \(\log x\) holds eventually. For positivity, expand the allowed-class indicator into Dirichlet characters in the prime terms of \(\log F_\ell(s)\). The principal term cancels \(\beta\log\zeta(s)\) up to a term with a finite limit. The nonprincipal terms have finite limits by nonvanishing at \(s=1\), and the prime-power terms of exponent at least two converge absolutely. The real \(\log G_\ell(s)\) therefore has a finite limit as \(s\downarrow1\). [Chang and Martin, Theorem 3.4](https://arxiv.org/pdf/1908.00035#page=7)

At \(\ell=3\), the Euler factors give \(F_3(s)^2=\zeta(s)L(s,\chi)(1-3^{-s})\prod_{p\equiv2\bmod3}(1-p^{-2s})\), with \(\chi\) the nonprincipal character modulo three. Thus \(C_3\) is the positive square root of \((1-1/3)L(1,\chi)\prod_{p\equiv2\bmod3}(1-p^{-2})/\pi\). On the full domain (1), the constant \(C_\ell\) is multiplied by \(2(1+1/\ell)\). For each fixed \(j,\epsilon\) the contribution relative to (2) is \(2^{-j}\ell^{-\epsilon}\). Up to \(j\le(\log x)/(2\log2)\), these normalized contributions are bounded by a uniform constant times \(2^{-j}\), since the inner counting argument has logarithm at least \(\frac12\log x-\log\ell\). The rest is \(O(\sqrt{x})\) by summing the trivial bounds \(x/(2^j\ell^\epsilon)\).

## Fixed automata and generating functions

If a finite base-\(b\) automaton returns the residues, mark its nonzero outputs as accepting. Add an initial state that skips leading zeros and gives the required output at zero. The \(b^k\) padded words of length \(k\) then represent \([0,b^k)\) once each. If \(A\) counts one-digit transitions, \(u\) is the initial row and \(v\) marks accepting states, the accepted fraction is \(a_k=u(A/b)^kv\). Its generating function \(\sum_{k\ge0}a_k t^k\) is rational by the matrix geometric-series formula.

By (2) and (1), \(a_k\sim c k^{-1/(\ell-1)}\) for \(c>0\). The integer endpoint convention changes at most two terms in the count. Thus \(a_k\to0\) and \(\sum_k a_k=\infty\). Nonnegativity gives \(\sum_k a_k t^k\to+\infty\) as \(t\uparrow1\), while \((1-t)\sum_k a_k t^k\to0\) by bounding the tail coefficients by an arbitrary positive constant. A rational function unbounded at \(t=1\) has a pole of positive integer order, incompatible with these limits. This proves nonautomaticity for both the residues and the support. For the odd, \(\ell\)-free domain apply (2) directly, extending by zero elsewhere. Even if an automaton is only specified on that domain, intersect its accepting language with the regular congruence test \(\gcd(n,2\ell)=1\).

By Christol's theorem the ordinary generating series over \(\mathbb F_\ell\) of each of these sequences is transcendental over \(\mathbb F_\ell(z)\). Furstenberg–Deligne excludes a principal diagonal of a fixed finite-variable algebraic formal power series over \(\mathbb F_\ell\), including rational ones. The same exclusion applies to a multivariate integral formal power series algebraic in characteristic zero whose diagonal reduces to the required sequence. These statements concern one series across all coefficient indices. [Christol, Kamae, Mendès France and Rauzy, Theorem 1](https://www.numdam.org/item/10.24033/bsmf.1926.pdf#page=7) · [Adamczewski and Bell, Theorems 1.1 and 1.2](https://arxiv.org/pdf/1205.4090#page=4)

## The dyadic residue and composite output moduli

For odd \(n\), \(K_1(n)\equiv n(-1)^{\omega(n)}\pmod4\) because \(p^{e-1}(p-2)\equiv-p^e\pmod4\) at every odd \(p^e\). If \(K_1(n)\bmod4\) were automatic in any base, multiplication by the periodic inverse of \(n\bmod4\) on odd inputs, followed by output zero at even inputs, would make the complex-valued multiplicative sequence \(f(n)=(-1)^{\omega(n)}\) for odd \(n\) and \(f(n)=0\) for even \(n\) automatic. Both operations are fixed finite-alphabet maps combined with periodic residue tests. Konieczny, Lemańczyk and Müllner's classification would then give a prime \(q\) and a multiplicative eventually periodic function \(f_2\) that agrees with \(f\) on integers coprime to \(q\). Take two distinct odd primes \(p,r\) beyond the preperiod, both one modulo a period of \(f_2\), and different from \(q\). Dirichlet's theorem supplies these primes. The values \(f_2(p),f_2(r),f_2(pr)\) must agree by eventual periodicity, while their values under \(f\) are \(-1,-1,+1\). [Konieczny, Lemańczyk and Müllner, Theorem 1 and Lemma 2](https://link.springer.com/article/10.1007/s00209-021-02834-3) · [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf#page=1)

Reduction of a finite output alphabet preserves automaticity. Every output modulus \(m\ge3\) has an odd prime divisor or is divisible by four, so \(K_1(n)\bmod m\) is nonautomatic in every fixed base. The residue modulo two is periodic, zero exactly when \(4\mid n\), by the prime-power factors above. In particular \(K_1(n)\bmod4\) cannot be the diagonal of a fixed rational expression \(U/V\) with \(U,V\in\mathbb Z_2[\mathbf z]\) and \(V(0)\) odd, since such diagonal coefficients are 2-automatic modulo four. The finite rank proof below concerns odd output primes. [Rowland and Yassawi, Theorem 2.1](https://arxiv.org/pdf/1310.8635#page=7)

## Exact finite-prefix digit cuts

Fix \(b,\ell\) and choose once an odd prime \(w\equiv1\bmod\ell\) with \(w\nmid b\). Given \(h\ge1\), choose \(2h\) distinct odd primes \(q_{j,v}\equiv2\bmod\ell\) outside the prime support of \(b\), indexed by \(1\le j\le h\) and \(v\in\{0,1\}\). All can be bounded by \((h+2)^{O_{b,\ell}(1)}\). Take a power of two of size \(O(h+\omega(b)+1)\) with at least \(2h+\omega(b)\) odd classes. Combine each chosen odd class with \(2\bmod\ell\). These distinct reduced classes yield distinct primes within a fixed power of the modulus by Linnik's theorem. Discard the primes dividing \(b\). Put \(P=\prod_{j,v}q_{j,v}\). [Linnik's bound as stated by Xylouris](https://arxiv.org/abs/0906.2749)

Use \(d=2^h\) bit words \(i=(i_1,\ldots,i_h)\). Put \(D=w\operatorname{lcm}(2\ell,\operatorname{rad}b)\) and choose each column representative \(0<r_i<DP\) by CRT:
\[
 r_i\equiv1\bmod D,\qquad
 r_i\equiv0\bmod q_{j,i_j},\qquad r_i\equiv1\bmod q_{j,1-i_j}.       \tag{3}
\]
Let \(B=b^k\) be the first power of \(b\) strictly above \(DP\). For each \(i\), use Linnik again to choose a prime \(p_i\) from the progression
\[
\begin{split}
  wp_i&\equiv r_i\pmod{2\ell B},\\
  wp_i&\equiv B\pmod{q_{j,i_j}},\qquad
  wp_i\equiv1\pmod{q_{j,1-i_j}},\\
  p_i&\equiv1\pmod w .
\end{split}                                                       \tag{4}
\]
Its modulus is \(2\ell BPw\) because \(2\ell B,P,w\) are pairwise coprime. The multiplier \(w\) is invertible in every constraint where it appears. This is a reduced progression because \(r_i\) is a unit modulo \(2\ell B\), the \(q_{j,v}\) do not divide \(B\), and the other specified residues are one. In particular \(p_i\ne w\) and \(p_i\equiv1\bmod\ell\). The row index \(n_i=(wp_i-r_i)/B\) is an integer divisible by \(2\ell\). It is nonnegative since \(0<r_i<B\), and equality \(wp_i=r_i\) contradicts (3) and (4) at \(q_{j,i_j}\). Thus \(n_i>0\).

Every index \(Bn_i+r_m\) is odd and coprime to \(\ell\). It is divisible by \(w\) since \(Bn_i=wp_i-r_i\) and all \(r_i\) are one modulo \(D\). The diagonal index is the distinct-prime semiprime \(wp_i\), whose count residue is \((w-2)(p_i-2)=1\bmod\ell\). Off the diagonal, choose a bit \(j\) with \(m_j\ne i_j\). At \(q_{j,m_j}\), (3) and (4) give \(Bn_i\equiv1-1=0\) and \(r_m\equiv0\). The index is thus divisible by the two distinct primes \(w,q_{j,m_j}\), and its count residue is zero. This is an identity matrix for the raw residues over \(\mathbb F_\ell\) as well as for the support indicator:
\[
   \bigl(K_1(Bn_i+r_m)\bmod\ell\bigr)_{i,m\in\{0,1\}^h}=I_d .        \tag{5}
\]

The chosen forbidden primes give \(\log P=O_{b,\ell}(h\log(h+2))\). Also \(B\le bDP\), and Linnik bounds \(p_i\) by a fixed power of \(2\ell BPw\) times an absolute constant. Therefore all indices, bounded by \(\max_i(wp_i+B)\), lie below \(\exp(C_{b,\ell}h\log(h+2))\) for a fixed positive \(C_{b,\ell}\). For every sufficiently large \(X\), choose \(h\) to be a sufficiently small constant times \(\log X/\log\log X\), rounded down, and the whole block lies below \(X\). Linnik supplies existence of the rank witness. No prime-search runtime is needed for that conclusion.

For a linear cut representation \(K_1(Bn+r)=\lambda_n(v_r)\) over \(\mathbb F_\ell\), the rank in (5) is at most the dimension of the state vectors \(v_r\). A deterministic digit automaton reading from the units end must keep all \(d\) padded \(k\)-digit column words in distinct states, since their continuations distinguish them. For most-significant-first reading the row words must reach distinct states before the common-length suffixes. This works with correctness promised only on odd composites coprime to \(\ell\). The witness has a common divisor \(w\), so this proof supplies no corresponding finite bound on a domain that excludes multiples of \(w\).

For a rational diagonal over \(\mathbb F_\ell\) with numerator \(U\) and denominator \(V\), \(V(0)=1\), put \(H_j=\max(0,\deg_j U,\deg_j V)\). The Cartier section \(\Lambda_e\), which selects digit \(e\) in every coordinate, satisfies
\[
     \Lambda_e(U/V)=\Lambda_e(UV^{\ell-1})/V,\qquad 0\le e<\ell .
\]
Frobenius gives \(V(\mathbf z)^\ell=V(\mathbf z^\ell)\), and the section factors out a series in \(\mathbf z^\ell\) after rescaling. The coordinate degrees of each updated numerator are at most \(H_j\). At base \(b=\ell\) the column residues in (5) determine \(k\) such sections, and the remaining coefficient is linear in the resulting numerator. Agreement on the promised inputs below \(X\) therefore requires degree volume \(\prod_j(H_j+1)\ge\exp(\Omega_\ell(\log X/\log\log X))\), even when the rational expression varies with \(X\).

This bound exceeds quarter-exponential size for an explicit linear state space or a full numerator degree box. A sparse polynomial, an implicit transition, or a rational expression built separately for one input may use different resources. The construction gives no count evaluator or general algorithmic time bound.
