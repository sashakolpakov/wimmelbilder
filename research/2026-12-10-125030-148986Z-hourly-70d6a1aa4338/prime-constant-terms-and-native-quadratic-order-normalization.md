# Prime constant terms and the quadratic step in native order normalization

The native field parameter can be acquired so that one explicit norm has a completely known prime factorization, while preserving the original irreducibility register and full-rank unit family. For squarefree inputs this makes the quadratic step maximal at every odd prime after normalizing the degree-\(h\) base order. For arbitrary odd inputs the same conclusion holds away from the input primes. This is a paid parameter source and an exact index reduction; it does not acquire the base normalization, a class-group relation, or a useful marked unit.

## 1. The held native register

Use the field supplier in [All absolute-unit residues at a ramified nonmonic parameter](all-absolute-unit-residues-at-a-ramified-nonmonic-parameter.md#choosing-the-field). Let \(h\ge7\) be odd, \(d=2h\), \(b_i=2i-1\) for \(1\le i\le h-1\), and
\[
 N>(16h)^{1600h},\qquad N\ \text{odd},\qquad
 B=\prod_{i=1}^{h-1}b_i,\quad M=NB^2.
\]
The [original finite-field supplier](nonmonic-fields-with-complete-all-height-unit-sign-images.md#3-acquiring-an-irreducible-positive-parameter) acquires a prime \(q>2h\), \(q\nmid N\), and a class \(k_0\bmod q\) such that
\[
 \Phi_k(y)=1+N(y+k)\prod_{i=1}^{h-1}(y-b_i^2)                    \tag{1}
\]
has irreducible degree-\(h\) reduction for every \(k\equiv k_0\bmod q\). Indeed its class is \(k_0=c_0/N\bmod q\) in the notation of that source. The native construction permits every positive lift satisfying also \(k\equiv3\bmod4\), with the written bit length charged. It is an acquired residue class, not only an existence statement from Hilbert irreducibility.

Since \(q>2h\), one has \((q,M)=1\). Moreover
\[
                         a_0=1+Mk_0\not\equiv0\pmod q,          \tag{2}
\]
because this is the constant coefficient of the irreducible degree-\(h\) reduction. The initial supplier costs \(\exp(O(h\log h))\operatorname{poly}(\log(2N))\), and can use \(\log q=O(h\log h+\log\log(2N))\). Everything below also works with an independently supplied eligible register, charging its actual bit length.

## 2. Acquiring a known prime constant term

Define
\[
 \nu=\begin{cases}2,&N\equiv1\pmod4,\\1,&N\equiv3\pmod4.\end{cases}
 \qquad \mathcal M=2Mq.
\]
Request a prime \(P\) in the reduced progression
\[
 P\equiv 2^{-\nu}(1+Mk_0)\pmod{Mq},\qquad P\equiv1\pmod2.       \tag{3}
\]
The first inverse exists because \(Mq\) is odd. Equation (2) and the congruence \(1+Mk_0\equiv1\bmod M\) show that the resulting class modulo \(\mathcal M\) is a unit.

The exact analytic input is the already acquired [fixed zero-free half-plane prime-progression supplier, Section 1](prime-suppliers-from-a-fixed-zero-free-half-plane.md#1-a-uniform-effective-prime-progression-consequence). It uses [the 5 October 2026 companion, Corollary 1.2, printed page 2](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf), which states the absolute effective uniform estimate
\[
 \sup_{\substack{1\le Q\le x\\(a,Q)=1}}
 \left|\pi(x;Q,a)-\frac{\operatorname{li}(x)}{\varphi(Q)}\right|
 \le Cx^{11/12}\log x,\qquad x\ge2.                            \tag{4}
\]
That primary PDF has 784503 bytes and SHA-256 \( \texttt{f919b57829b178c8e60e7c17b018cf773e7907cf642ef5a3347d8a826e8dbf18}\). The theorem statement and the supplier's consequence are the literature inputs here; this note does not audit the full proof of the zero-free theorem.

As proved in the cited supplier, an absolute effective \(A_{\rm AP}\) makes
\[
                    X=A_{\rm AP}(\mathcal M+2)^{32}             \tag{5}
\]
large enough that uniform integer proposals in the class (3), restricted to \((X,2X]\), pass an exact primality test with probability at least \(1/(8\log X)\). Increase the absolute constant so that \(X>\mathcal M\). Accepted primes are exactly uniform on that finite prime set. Each proposal has \(O(\log(\mathcal M+2))\) bits, and expected work is polynomial in that bit length. Neither factoring \(\mathcal M\) nor computing \(\varphi(\mathcal M)\) is an algorithmic step. The bounds below use this fixed-interval supplier. The cited note separately describes a stage-mixture implementation when the effective constant is not hardcoded.

Set
\[
                 k=\frac{2^\nu P-1}{M},\qquad
                 A=\Phi_k(0)=1+Mk=2^\nu P.                    \tag{6}
\]
The integer \(k\) is positive and \(k\equiv k_0\bmod q\). Since \(B^2\equiv1\bmod4\), when \(N\equiv1\bmod4\) its residue is \(k\equiv4P-1\equiv3\bmod4\). When \(N\equiv3\bmod4\), oddness of \(P\) gives
\[
                   k\equiv(2P-1)\,3\equiv3\pmod4.
\]
Thus all native register conditions are preserved. Also \(P>\mathcal M\) implies \(P\nmid NqB\), and (6) is a complete known factorization of \(A\).

Put \(L=\log(2N)\). The additional expected cost is polynomial in \(L+h\log h+\log q\), and
\[
               \log P+\log(2k)=O(L+h\log h+\log q).             \tag{7}
\]
In particular the initial register can be used without increasing its native quarter-scale invoice. No assumption about the frequency of squarefree values of a discriminant polynomial enters this construction.

## 3. Field and explicit-unit preservation

Let \(y\) be a root of (1), \(F=\mathbb Q(y)\), \(z^2=y\), \(K=\mathbb Q(z)\), and \(U=(z+1)/(z-1)\). The irreducibility register gives \([F:\mathbb Q]=h\). Since
\[
                       \mathrm N_{F/\mathbb Q}(y)=-A/N<0,
\]
\(y\) is not a square in \(F\), so \([K:F]=2\). The equation polynomial
\[
 \mu(T)=(T-1)^{2h}\Phi_k\left(\frac{(T+1)^2}{(T-1)^2}\right)     \tag{8}
\]
is integral, monic, irreducible, and has constant one: the two leading/constant evaluations both use \(\Phi_k(1)=1\). Thus \(O=\mathbb Z[U]\) is the same type of written equation order as in the native source.

All its displayed units remain present. For
\(\mathcal S=\{\pm b_i:1\le i<h\}\), they are
\[
 A_a=\frac{z-a}{z-1}=\frac{(1-a)U+1+a}{2}
 \quad(a\in\mathcal S\setminus\{1\}),\qquad
 C_k=\frac{z^2+k}{(z-1)^2}
    =\frac{(1+k)U^2+(2-2k)U+1+k}{4}.                          \tag{9}
\]
Oddness of \(a\) and \(k\equiv3\bmod4\) make these integer polynomials in \(U\). Their norms have absolute value one, and all have marked value one at \(U=1\). The native root brackets and diagonal-dominance proof apply uniformly to every positive \(k\): the signature is \((2h-2,1)\), and the \(2h-2\) units in (9) have full absolute logarithmic rank. No new independence or incidence assumption is introduced.

Expanding (8) as a product of the displayed quadratic factors bounds its coefficient bit length by \(O(L+\log(2k)+h\log h)\); the expressions (9) have polynomial written size. Hence the root/logarithm bounds and the subsequent supplied-unit contractors retain their stated field-data invoices. For \(h=O((L/\log L)^{1/4})\), the original register and those native contractors still have cost \(\exp(O(L^{1/4}(\log L)^{3/4}))\). This preservation does not assert a useful unit in their output.

## 4. An exact quadratic tower of integral orders

Put
\[
 W=\frac{U-1}{2}=\frac1{z-1},\qquad
 X=\frac{W^2}{U}=\frac1{y-1},\qquad
 R'=\mathbb Z[X],\quad O'=\mathbb Z[W].
\]
The element \(W\) is integral: \(T^{2h}\Phi_k((T+1)^2/T^2)\) is a monic integer polynomial vanishing at it. The element \(X\) is integral with monic polynomial
\[
 f_k(T)=T^h+
 N((k+1)T+1)\prod_{i=2}^{h-1}(1+(1-b_i^2)T).                  \tag{10}
\]
Since \(U\) is a unit in \(O\), the identity \(X=W^2/U\) gives \(R'\subset O'\). Conversely
\[
                   W^2-2XW-X=0,\qquad O'=R'\oplus R'W.         \tag{11}
\]
Indeed \(K/F\) has degree two and \(O'=R'[W]\), so this is a free rank-two decomposition. The triangular change \(U=2W+1\) gives
\[
                         [O':O]=2^{h(2h-1)}.                 \tag{12}
\]
Furthermore \(f_k(0)=N\), \(f_k(-1)=-A\), and \(h\) is odd. Therefore
\[
 \mathrm N_F(X)=-N,\quad \mathrm N_F(X+1)=A,\quad
 \mathrm N_F(X(X+1))=-NA.                                    \tag{13}
\]

Write \(O_F\) for the maximal order of \(F\), without assuming it has been computed, and define the integral order
\(\mathcal B=O_F[W]=O_F\oplus O_FW\). The displayed bases give the exact identity
\[
                       [\mathcal B:O']=[O_F:R']^2.            \tag{14}
\]
This is a structural identity; computing \(\mathcal B\) by this description still requires the missing base-order data.

## 5. Odd maximality of the relative quadratic step

For every odd rational prime \(\ell\nmid N\), the order \(\mathcal B\) is maximal at \(\ell\). If \(N\) is squarefree, this holds for every odd \(\ell\), including primes dividing \(N\).

To prove it, set \(r=X(X+1)\) and \(Y=W-X\), so \(Y^2=r\). At a prime \(\mathfrak p\) of \(O_F\) above \(\ell\), use the normalized integral valuation \(v_{\mathfrak p}\). Equation (13) gives
\[
 \sum_{\mathfrak p\mid\ell}f_{\mathfrak p}v_{\mathfrak p}(r)
                         =v_\ell(NA).                         \tag{15}
\]
In either stated range the right side is zero or one: \(A=2^\nu P\), \(P\nmid N\), and the input primes under consideration have exponent one. Thus each \(v_{\mathfrak p}(r)\) is zero or one. This argument makes no assumption that \(\ell\) is unramified in \(F\).

Over the completed base DVR, value zero makes \(Y^2-r\) have unit discriminant \(4r\); its algebra is finite étale and therefore maximal, including the split case. Value one gives a quadratic Eisenstein extension. One can check maximality directly: the two terms in \(a+bY\) have valuations \(2v(a)\) and \(2v(b)+1\), so they cannot cancel; integrality forces both \(a\) and \(b\) into the base DVR. Hence the order with basis \(1,Y\), equivalently \(1,W\), is the full local ring of integers. This proves the claim.

Combining it with (12)–(14), one obtains
\[
 v_\ell([O_K:O])=2v_\ell([O_F:R'])
 \quad\begin{cases}
 \ell\nmid2N,&\text{for arbitrary odd }N,\\
 \ell\ne2,&\text{for squarefree }N.
 \end{cases}                                                  \tag{16}
\]
In particular the odd part of the equation-order index is a square in the squarefree-input case. At a prime \(p\mid N\) with \(v_p(N)=1\), (10) itself is Eisenstein, so the base order is already \(p\)-maximal. Equivalently Dedekind's criterion uses \(f_k(T)\equiv T^h\bmod p\) and \(p^2\nmid f_k(0)\). Thus (16) includes the previously known local maximality at squarefree input primes.

For repeated input primes, (15) need not be at most one. No assertion of relative maximality there is made. The parameter supplier (3)–(7) itself remains valid for all odd inputs satisfying the native size guard.

The explicit power of two in (12) need not exhaust the dyadic index. If desired, [Buchmann–Lenstra, Theorem 1.2, printed page 225](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1995a/oldart.pdf#page=5), gives a polynomial-time overorder maximal at any supplied squarefree integer \(m\), without requiring its factorization; \(m=2\) handles this remaining dyadic part. This theorem does not identify unknown odd index primes.

## 6. The base normalization is still a separate operation

Let
\[
 Q(T)=\prod_{i=2}^{h-1}(1+(1-b_i^2)T),\qquad g(T)=NTQ(T).
\]
Then \(f_k=f_0+kg\), \(\deg f_0=h\), \(f_0\) is monic, and \(g\) has degree \(h-1\) and distinct complex roots. Consequently
\[
 \deg_k\operatorname{disc}(f_k)=2h-2,\qquad
 [k^{2h-2}]\operatorname{disc}(f_k)
                  =\operatorname{lc}(g)^2\operatorname{disc}(g)\ne0.   \tag{17}
\]
For example, this follows by letting \(k\) grow: \(h-1\) roots tend to the simple roots of \(g\), and the last is \(-k\operatorname{lc}(g)+O(1)\); the product of squared root differences gives exactly (17). It is also an identity of polynomial discriminants.

Substitution \(k=(2^\nu P-1)/M\) leaves, after clearing denominators, a nonconstant discriminant polynomial of degree \(2h-2\) in \(P\). Primality of \(P\) neither factors this discriminant nor certifies maximality of \(R'\). Conversely, a nonsquarefree discriminant need not imply that \(R'\) is nonmaximal; the exact local index conditions, not a squarefree-discriminant assertion, are what remain to be settled.

Thus the source eliminates an actual unknown squarepart in the relative quadratic step and preserves the useful native algebraic infrastructure. It does not normalize the degree-\(h\) base order or control the odd conductor kernel of its Picard group. No generic squarefree-value hypothesis, successful marked-image rate, or all-input factoring consequence is inferred.
