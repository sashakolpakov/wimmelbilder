# Regulator bounds and class-number annihilators from scalar intervals

A supplied full-rank unit group with small written logarithms gives a sufficiently small bound on its index in the maximal unit group to turn a certified class-number-formula interval into an explicit class-number multiple. The interval may contain several bounded-denominator rationals: multiplying their numerators is enough. At the native degree, the conversion has quarter-exponential cost whenever the candidate list has that size. This is an arithmetic conversion, not an acquisition theorem for the analytic scalar. It also distinguishes the ordinary maximal-order class group from the Picard group of a supplied nonmaximal order.

## 1. A small bound for the missing unit index

Let \(K\) be a number field of degree \(d\ge2\) having a real embedding, with signature \((r_1,r_2)\) and unit rank \(t=r_1+r_2-1\ge1\). Write \(O_K\) for its maximal order, \(h_K=|\operatorname{Cl}(O_K)|\), and \(R_K\) for its conventional regulator, with twice the ordinary logarithm at a complex place. Suppose explicit independent integral units \(u_1,\ldots,u_t\) are supplied. Let \(E_0=\langle-1,u_1,\ldots,u_t\rangle\), and let \(R_0\) be their regulator. Since \(K\) has a real embedding its roots of unity are exactly \(\{1,-1\}\), and

\[
 I=[O_K^\times:E_0]=R_0/R_K.                                      \tag{1}
\]

Suppose an explicit integer \(H\ge1\) bounds every ordinary conjugate logarithm:

\[
 |\log|\sigma(u_j)||\le H.                                      \tag{2}
\]

Hadamard's inequality on the deleted-row logarithmic matrix gives

\[
 R_0\le(2H\sqrt t)^t\le(2Ht)^t.                                 \tag{3}
\]

[Friedman's original paper, printed page 600](https://gdz.sub.uni-goettingen.de/fulltext/PPN356556735_0098/00000606?_format=xml), states \(R_K/w_K>1/10\) apart from two specified totally complex fields. They cannot occur here, and \(w_K=2\). In particular \(R_K>1/5\). Thus the fully explicit integer

\[
 J=10(2Ht)^t                                                    \tag{4}
\]

bounds \(I\). No maximal-order basis or fundamental unit system is used in this bound.

In the [native absolute-unit construction](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md), the supplied units have full rank and all logarithms in (2) are bounded by a polynomial in the held field data \(s_f\). Consequently

\[
 J=\exp(O(d\log s_f)).                                          \tag{5}
\]

For \(L=\log(2N)\), \(d=O((L/\log L)^{1/4})\), and \(s_f=L^{O(1)}\), this is \(\exp(O(Q))\), where \(Q=L^{1/4}(\log L)^{3/4}\). The conventional regulator \(R_0\) itself can be approximated by root isolation, logarithms and a determinant at the requested precision. Equations (2)–(3) and \(R_0\ge R_K>1/5\) bound the extra precision needed for this finite calculation. They do not evaluate a Dedekind zeta residue.

## 2. What scalar is sufficient

Put \(\kappa_K=\operatorname{Res}_{s=1}\zeta_K(s)\). The analytic class-number formula gives

\[
 q=\frac{w_K\sqrt{|D_K|}}{2^{r_1}(2\pi)^{r_2}R_0}\,\kappa_K
   =\frac{h_K}{I}.                                              \tag{6}
\]

The maximal discriminant is not necessary for the conversion. If a supplied integral order \(O_0\subseteq O_K\) has known absolute discriminant \(\Delta_0\), and \(j=[O_K:O_0]\), then \(\Delta_0=j^2|D_K|\). Using the known \(\sqrt{\Delta_0}\) in (6) instead gives

\[
 \widetilde q=\frac{w_K\sqrt{\Delta_0}}{2^{r_1}(2\pi)^{r_2}R_0}
                     \,\kappa_K=\frac{j h_K}{I}.                \tag{7}
\]

In either case the reduced denominator is at most \(I\le J\). Let \(q_*=a/b>0\) denote the reduced value in (6) or (7), and define

\[
 \Lambda_J=\operatorname{lcm}(1,2,\ldots,J).                    \tag{8}
\]

For (6), \(h_K=a(I/b)\); for (7), \(jh_K=a(I/b)\). Here \(b\mid I\), and \(I/b\) is a positive integer at most \(J\). Therefore

\[
                         h_K\mid a\Lambda_J.                   \tag{9}
\]

This proves a multiple of the ordinary maximal-order class number, even when \(j\) and \(I\) themselves are unknown. It does not claim that the numerator \(a\) alone is a multiple of \(h_K\).

## 3. Certified intervals, candidate counts and bit cost

Suppose a certified rational interval \(\mathcal I=[\ell,u]\) contains \(q_*>0\); let its width be \(w=u-\ell\). Form the set

\[
 \mathcal C_J(\mathcal I)=
 \{a/b\in\mathcal I:a,b\in\mathbb Z_{>0},\ (a,b)=1,\ b\le J\}.
                                                                    \tag{10}
\]

Distinct members differ by at least \(1/J^2\). Thus, writing \(K_{\mathcal I}=|\mathcal C_J(\mathcal I)|\),

\[
 K_{\mathcal I}\le1+\lfloor wJ^2\rfloor.                        \tag{11}
\]

There is an elementary output-sensitive enumeration at the required scale: for each integer \(b\le J\), enumerate the positive integers \(a\in[b\ell,bu]\), reduce each fraction, and remove duplicates. The number of pairs before reduction is at most

\[
 J+\tfrac12wJ(J+1).                                            \tag{12}
\]

The interval is promised to contain \(q_*\), so its candidate set is nonempty. The explicitly written integer

\[
 M=\Lambda_J\prod_{a/b\in\mathcal C_J(\mathcal I)}a              \tag{13}
\]

is divisible by \(h_K\), by (9). Negative values and zero are simply omitted from (10).

The elementary Chebyshev estimate gives \(\log\Lambda_J=O(J)\), uniformly in \(J\ge2\). One proof uses \(\log\Lambda_J=\sum_{p^e\le J}\log p\): primes in each dyadic interval are bounded by the corresponding central binomial coefficient, giving \(\sum_{p\le x}\log p=O(x)\); summing over \(e\ge1\) gives \(O(J)\). A sieve and product tree therefore construct (8) in polynomial time in \(J\), with \(O(J)\) output bits. If the interval endpoints have total bit length \(B\), each numerator in (10) has \(O(B+\log J)\) bits, and

\[
 \log(2M)=O\bigl(J+K_{\mathcal I}(B+\log J)\bigr).              \tag{14}
\]

Equations (11)–(14) price both the arithmetic work and the written annihilator. In particular, if \(J\) and \(1+wJ^2\) are \(\exp(O(Q))\), and \(B\) is polynomial in the original input length, then the complete conversion costs \(\exp(O(Q))\). In particular a certified interval of width one has at most \(1+J^2\) candidates and is already sufficient at this cost. No unique rational reconstruction is required.

For a single-candidate interface, an approximation \(\widehat q\) satisfying

\[
 |\widehat q-q_*|<1/(4J^2)                                     \tag{15}
\]

and its certified radius \(1/(4J^2)\) give an interval of width \(1/(2J^2)\), hence a unique candidate. Its large numerator causes no ambiguity: distinct reduced denominators at most \(J\) are separated by \(1/J^2\) everywhere on the real line. The arithmetic cost still includes the numerator's bit length. Continued fractions may be used instead of the elementary denominator loop.

If a written upper bound \(Q_{\max}\ge q_*\) is available, a sufficient *relative* error for (15) is \(1/(8Q_{\max}J^2)\), with the remaining error budget assigned to the other factors in (6) or (7). A bound of polynomial bit length for \(Q_{\max}\) follows, for example, from a coarse Minkowski bound for \(h_K\), \(I\ge1\), and \(j\le\sqrt{\Delta_0}\). Having polynomially many required accuracy bits does not establish a polynomial or quarter-exponential algorithm for computing \(\kappa_K\) to those bits.

## 4. The unpriced analytic operation

The result above starts with a *certified scalar interval*. It does not obtain one from the near-Haar class bank, from principal-ideal tests, or from the unit-index bound. A constant relative estimate for \(h_KR_K\) need not make (11) small when \(h_K/I\) is large.

For a concrete comparison, [Belabas–Friedman, Theorem 1, printed page 358](https://www.math.u-bordeaux.fr/~kbelabas/research/residue-mcom2843.pdf#page=2), assumes GRH and bounds the error in a prime-ideal truncation for \(\log\kappa_K\) by a quantity of size \(\log|D_K|/(\sqrt X\log X)\), with explicit secondary terms. Its sum uses prime ideals of norm below \(X\). Their introduction explains its constant-accuracy use after relation collection has already produced tentative class and unit indices. Even a width-one interval for \(q_*\) generally requires a log-residue error of order \(1/q_*\); the single-candidate interface asks for the still smaller error specified after (15). Substituting those tolerances into the displayed cutoff estimate can require a numerical cutoff polynomial in \(Q_{\max}\) or \(Q_{\max}J^2\), rather than in their logarithms. Thus that particular source does not supply the missing interval at the target cost merely because its required output precision is polynomial. This is a statement about the cited cutoff calculation, not a lower bound for every possible scalar algorithm; no GRH assumption is adopted by the arithmetic conversion itself.

## 5. Maximal class groups and a written order

The integer \(M\) in (13) annihilates \(\operatorname{Cl}(O_K)\). For a nonmaximal order \(O\), the natural surjection \(\operatorname{Pic}(O)\to\operatorname{Cl}(O_K)\) can have an odd conductor kernel. Even an independently acquired power \(2^b\) annihilating the kernel's 2-primary subgroup only shows that \([I]^{M2^b}\) belongs to the odd part of that kernel. It need not be principal in \(O\).

A small exact example is \(K=\mathbb Q(i)\), \(O=\mathbb Z[11i]\), with maximal order \(\mathbb Z[i]\) of class number one. The conductor is \(11\mathbb Z[i]\), and 11 is inert. The order class sequence identifies the kernel with

\[
 \mathbb F_{121}^{\times}/
       (\mathbb F_{11}^{\times}\,\mu_4)\cong C_6.               \tag{16}
\]

Indeed the numerator is cyclic of order 120, while the denominator has order \(10\cdot4/2=20\). No power of two kills its subgroup of order three. This example concerns the maximal-to-written-order implication; it is not a counterexample about the native field family or about a particular accidental extra factor of (13).

## 6. Native index support and a supplied-square repair

There is also a direct native reason not to assume that the equation-order index is supported only at a fixed collection of small primes. This construction and the explicit repair were supplied by the companion conductor audit. Use the actual field polynomial from the absolute-unit source:
\[
 \Phi(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2),\quad
 b_i=2i-1,\quad B=\prod_i b_i,\quad d=2h,
\]
where \(h\) is odd, and put \(A=1+NkB^2\). For its monic equation polynomial
\[
 \mu(T)=(T-1)^d\Phi\!\left(\frac{(T+1)^2}{(T-1)^2}\right)
\]
one has
\[
 \mu(-1)=2^dA,\qquad \mu'(-1)=-h\,2^dA.                         \tag{17}
\]
The field supplier retains every positive lift of its acquired class \(k\equiv c_0/N\bmod q\), together with \(k\equiv3\bmod4\). For any supplied odd prime \(\ell\nmid NBq\), impose in addition
\[
                  k\equiv-(NB^2)^{-1}\pmod{\ell^2}.             \tag{18}
\]
CRT gives a positive representative \(k\le4q\ell^2\). It preserves the actual irreducibility register and all field-size guards, while \(\ell^2\mid A\). All extra coefficients have polynomial written bit length in the original data and \(\log\ell\).

Here is an explicit index certificate, also useful beyond prime \(\ell\). If a supplied integer \(C>1\) satisfies \(C^2\mid A\), division at \(-1\), using (17), gives integer polynomials
\[
 \mu(T)=(T+1)^2G(T)+C^2H(T),
 \qquad \deg G=d-2,\quad G\text{ monic},\quad\deg H\le1.
\]
For \(O=\mathbb Z[U]\) define
\[
 \gamma=\frac{(U+1)G(U)}C.
 \qquad\text{Then}\qquad \gamma^2=-G(U)H(U)\in O.                \tag{19}
\]
Thus \(\gamma\) is integral, and \(O'=O+O\gamma\) is an order, closed under multiplication. It is computed by HNF from the \(2d\) generators \(1,U,\ldots,U^{d-1},\gamma,U\gamma,\ldots,U^{d-1}\gamma\), in polynomial written bit work. In the rational power basis, the degree-\((d-1)\) coefficient of \(\gamma\) is \(1/C\). Consequently \(\gamma+O\) has exact additive order \(C\), so
\[
                 C\mid[O':O]\mid[O_K:O].                       \tag{20}
\]
Taking \(C=\ell\) proves the claimed large-prime index support. Conversely, (19) acquires a strict overorder from a *supplied* square divisor \(C^2\mid A\), without factoring \(C\). It does not find an unknown square divisor, prove that a large index forces an odd Picard kernel, or prevent a different parameter choice from having a smaller index.

The [growing-order relation contractor](growing-orders-and-polynomial-rank-principal-relations.md) starts with verified principal relations and enlarges an order when an actual square-principal witness exposes an integral root outside it. A class merely known to have odd order in a conductor kernel does not supply that witness. A further method to acquire the analytic interval and, where needed, the appropriate written-order principal relations remains necessary. No full relation lattice, useful class component, or all-input factorization follows from (13) alone.
