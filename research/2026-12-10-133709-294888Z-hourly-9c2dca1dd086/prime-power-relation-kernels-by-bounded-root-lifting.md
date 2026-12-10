# Prime-power relation kernels by bounded-root lifting

This note lifts an exact prime-exponent field-power kernel to every binary-described prime-power depth. Its unconditional application uses the published squareclass contractor and acquires the complete kernel modulo \(2^k\) in expected \(\exp(O(d\log d))\operatorname{poly}(S,k)\) bit work. The odd-prime statement is a reduction to a supplied prime-level contractor. Neither statement supplies an initial lattice of principal ideal relations or a distribution of useful marked relations.

## 1. Inputs, outputs, and the prime-level interface

Let \(K=\mathbb Q(\theta)\) be specified by a monic irreducible integral polynomial \(f\) of degree \(d\), and suppose that \(K\) contains no quadratic subfield. Let \(\lambda_1,\ldots,\lambda_q\in K^\times\) be explicitly written rational power-basis elements. The nonzero inputs \(a_1,\ldots,a_r\) are multiplicative circuits on these leaves, allowing inversion and powers by written binary integers. Addition is allowed inside an explicit leaf, not as a circuit gate. Let \(S\) include the field equation, all dense leaves and circuits, and \(d,q,r\). Let \(\ell\) be a supplied prime and \(k\ge1\) an integer. The running-time parameter is \(k\), not \(\log k\); the modulus \(M=\ell^k\) itself needs \(k\log\ell+O(1)\) bits.

The required integer lattice and finite module are
\[
 \Lambda_k=\{v\in\mathbb Z^r:a^v:=\prod_i a_i^{v_i}\in K^{\times\ell^k}\},
 \qquad \mathcal R_k=\Lambda_k/\ell^k\mathbb Z^r
       \subseteq(\mathbb Z/\ell^k\mathbb Z)^r.                 \tag{1}
\]
The output is a column-Hermite basis of \(\Lambda_k\), its reductions generating \(\mathcal R_k\), and compact exact \(\ell^k\)-root certificates for the basis columns. A generating matrix is intended: \(\mathcal R_k\) need not be a free module over \(\mathbb Z/\ell^k\mathbb Z\). Smith reduction can additionally give invariant factors.

For the generic theorem assume an exact, zero-error expected-time procedure \(\mathsf{PK}_\ell\). On any supplied multiplicative circuits \(c_1,\ldots,c_t\) in the same field, it returns
\[
 \ker_\ell(c)=\{u\in\mathbb F_\ell^t:c^u\in K^{\times\ell}\}, \tag{2}
\]
as a vector-space basis. Assume its expected cost on written input length at most \(s\) is bounded by a nondecreasing function \(T_\ell(s)\). This interface must allow new explicit leaves of bounded dense size, not merely the original leaf list. Root certificates from this procedure may be used, but are not needed for the reduction below.

**Lifting theorem.** There is a fixed polynomial \(P\), independent of \(k\), such that (1) is acquired in expected work
\[
                    k\,T_\ell(P(S,k,\ell))+P(S,k,\ell).       \tag{3}
\]
There are exactly \(k\) prime-level calls. No step enumerates \(\ell^k\) objects, factors a polynomial of degree \(\ell^k\), or constructs \(K(\zeta_{\ell^k})\). Dependence on the numerical prime \(\ell\) is included in (3).

For \(\ell=2\), [Local characters for multiplicative-circuit squareclasses](local-characters-for-circuit-squareclasses.md) supplies (2), for \(d\ge3\), with
\[
              T_2(s)=\exp(O(d\log d))\operatorname{poly}(s).
\]
Consequently the complete dyadic kernel in (1) has expected cost
\[
                 \exp(O(d\log d))\operatorname{poly}(S,k).    \tag{4}
\]
This is an unconditional specialization of the lifting theorem under the stated field hypothesis. The odd-prime result here remains explicitly relative to (2); no unpublished prime-exponent source is incorporated into the archive dependency of this note.

## 2. Roots of unity and bounded expanded corrections

The only roots of unity in \(K\) are \(1,-1\). Indeed, any other root of unity generates an abelian extension of \(\mathbb Q\) of even degree, which has a quadratic subfield. Thus
\[
 \mu_{\ell^j}(K)=\{1\}\quad(\ell\text{ odd}),\qquad
 \mu_{2^j}(K)=\{1,-1\}\quad(j\ge1).                          \tag{5}
\]

Flatten the original circuits once:
\[
                   a_i=\prod_{t=1}^q\lambda_t^{e_{ti}},
                           E=(e_{ti})\in\mathbb Z^{q\times r}.\tag{6}
\]
The integers in \(E\) have polynomial bit length in \(S\). Multiplication gates add exponent vectors; inversion negates them; a binary power multiplies by its written exponent. The bit length increases by at most the total bit lengths of the power exponents plus a polynomial in the number of gates.

Use absolute logarithmic Weil height \(h\), and set
\[
                         H=\sum_{t=1}^q h(\lambda_t).
\]
A computable upper bound for \(H\), with polynomial numerical size in \(S\), suffices. For example clear each leaf denominator and bound all conjugates of its numerator by the coefficient majorant evaluated at \(1+\|f\|_\infty\).

We record why bounded height means bounded dense coefficients in this fixed presentation. If \(\beta\in K\) has \(h(\beta)\le H\), the positive leading coefficient \(A\) of its primitive minimal polynomial satisfies \(\log A\le dH\), and \(A\beta\) is integral. Every conjugate of \(\beta\) has absolute value at most \(\exp(dH)\). Let
\[
              G_{ij}=\operatorname{Tr}_{K/\mathbb Q}(\theta^{i+j}),
                         0\le i,j<d.
\]
This integral matrix has nonzero determinant \(\operatorname{disc}f\). For the power-basis coordinates of \(\beta\), the trace equations have right side \(\operatorname{Tr}(\beta\theta^i)\), whose product with \(A\) is integral. If \(R=1+\|f\|_\infty\), its absolute value after that multiplication is at most
\[
                         dA\exp(dH)R^{d-1}.
\]
Cramer's rule and the elementary cofactor bounds for \(G\) show that the rational coefficient numerators and denominators of \(\beta\) have bit length polynomial in \(d,H,\log(2\|f\|_\infty)\). This is a size bound, not an instruction to construct a maximal order or factor a discriminant.

## 3. A digit algorithm for an exact high root

Fix signed binary integers \(e_t\) and write
\[
 A_0=\prod_t\lambda_t^{e_t},\quad
 q_{t,j}=\left\lfloor\frac{e_t}{\ell^j}\right\rfloor,
 \quad t_{t,j}=q_{t,j}-\ell q_{t,j+1}\in\{0,\ldots,\ell-1\}. \tag{7}
\]
Euclidean floor division is used also for negative \(e_t\). Start with \(\beta_0=1\). At stage \(j\) form only the bounded product
\[
                \rho_j=\beta_j\prod_t\lambda_t^{t_{t,j}}.    \tag{8}
\]
For odd \(\ell\), factor \(Y^\ell-\rho_j\) over \(K\) and require a linear factor, giving \(\beta_{j+1}^\ell=\rho_j\). For \(\ell=2\), at stage \(j=0\) require a root of \(Y^2-\rho_0\). At every later stage try both \(Y^2-\rho_j\) and \(Y^2+\rho_j\); choose a root of either successful polynomial. If neither succeeds, the test fails. There is no tree of accumulated choices.

For the proof and the returned compact certificate, put
\[
                       A_j=\beta_j\prod_t\lambda_t^{q_{t,j}}.\tag{9}
\]
In the odd case \(A_{j+1}^\ell=A_j\). In the dyadic case the same equality holds at stage zero, and subsequently \(A_{j+1}^2=\varepsilon_jA_j\) for a recorded \(\varepsilon_j\in\{1,-1\}\). Since \(\varepsilon_j^{2^j}=1\) for \(j\ge1\), induction gives in both cases
\[
                              A_j^{\ell^j}=A_0.             \tag{10}
\]
If \(A_0\) is an \(\ell^{j+1}\)-th power, every previously chosen \(A_j\) differs from a suitable \(\ell\)-th power by an element of \(\mu_{\ell^j}(K)\). Equation (5) therefore proves that the next prescribed test must succeed. Conversely a successful next test proves (10) at level \(j+1\). Thus stopping at the first failure decides the exact maximal depth up to the requested cutoff, and any successful choices lead to a correct root at every attainable later depth. The sign is forbidden at stage zero: otherwise \(-1\) would falsely be declared a square in a real field.

The expanded elements stay uniformly bounded:
\[
 h(\beta_0)=0,\qquad
 h(\beta_{j+1})\le\frac{h(\beta_j)+(\ell-1)H}{\ell}\le H,
 \qquad h(\rho_j)\le\ell H.                                \tag{11}
\]
The optional sign has height zero. By Section 2 all \(\beta_j\) have polynomial dense size in the original input. Each \(\rho_j\) is a product of at most \(q(\ell-1)\) original leaves and one bounded \(\beta_j\), so it can be expanded in polynomial time in \(S,\ell\). Factoring the degree-\(\ell\) polynomial is polynomial in its dense data and the variable field degree by [A. K. Lenstra, Theorem 4.5](https://ir.cwi.nl/pub/2541/2541D.pdf#page=9). Its algorithm does not require integer factorization or a maximal-order oracle.

The element \(A_j\) itself need not have small height. Its large quotient exponents \(q_{t,j}\) remain binary in (9). Only \(\beta_j\) and the short radicand (8) are expanded. The certificate consists of the dense roots, their degree-\(\ell\) identities, the recorded dyadic signs, and the integer recurrences (7). These identities verify (10) without expanding the large powers.

## 4. The exact lattice update

For \(j\ge0\) define \(\Lambda_j\) by (1) with \(k=j\); thus \(\Lambda_0=\mathbb Z^r\). Assume its column-Hermite basis \(V_j\) is known. For each column \(v_i\), use Sections 2–3 on the ORIGINAL leaves with exponent vector \(Ev_i\), obtaining a compact root \(b_i\) with
\[
                          b_i^{\ell^j}=a^{v_i}.             \tag{12}
\]
At \(j=0\) simply use \(V_0=I_r\) and \(b_i=a_i\). The new leaf list for the prime-level call consists only of the original \(\lambda_t\), the current bounded corrections \(\beta_{j,i}\), and, if needed, \(-1\). Old corrections from previous lattice stages are discarded.

Every vector \(v\in\Lambda_j\) is uniquely \(v=V_jw\) with \(w\in\mathbb Z^r\). Equation (12) and the roots-of-unity calculation give the exact criterion
\[
 v\in\Lambda_{j+1}
 \quad\Longleftrightarrow\quad
 b^w\in K^{\times\ell}\mu_{\ell^j}(K).                      \tag{13}
\]
For the forward implication compare \(b^w\) to an \(\ell\)-th power of an \(\ell^{j+1}\)-root of \(a^v\). Their quotient has \(\ell^j\)-th power one. The reverse implication follows by raising the asserted product to \(\ell^j\).

If \(\ell\) is odd, or \(j=0\), call \(\mathsf{PK}_\ell\) on \(b_1,\ldots,b_r\). Let its kernel be \(D_j\subseteq\mathbb F_\ell^r\). If \(\ell=2\) and \(j\ge1\), call \(\mathsf{PK}_2\) on \(b_1,\ldots,b_r,-1\) and project its kernel onto the first \(r\) coordinates; this projected space is \(D_j\). Precisely in the latter case, membership means \(b^w\in\{1,-1\}K^{\times2}\). Projecting a vector-space basis computes the whole projected space; no enumeration of sign masks is involved.

Let \(\widetilde D_j\subseteq\mathbb Z^r\) be the inverse image of \(D_j\) under reduction modulo \(\ell\). It is generated by arbitrary integer lifts of a basis of \(D_j\) together with \(\ell I_r\). Compute its Hermite basis \(W_j\), then set
\[
                        V_{j+1}=\operatorname{HNF}(V_jW_j). \tag{14}
\]
Criterion (13) proves that (14) is exactly a basis of \(\Lambda_{j+1}\). After this update recompute roots for its columns directly from (6)–(9); do not recursively promote the old compact roots to expanded leaves. Induction proves correctness through \(j=k\).

The sign augmentation is indispensable. For example, in \(\mathbb Q\) the relation \(16=2^4\) has a square root \(-4\). A rule requiring this arbitrarily chosen square root itself to be a square would reject a valid fourth power. Testing \(\pm(-4)\) at the second stage repairs precisely this issue. The example illustrates the algebraic update and does not invoke the degree-\(d\ge3\) sampling specialization.

## 5. Bit complexity, certification, and the dyadic consequence

The inclusion \(\ell^j\mathbb Z^r\subseteq\Lambda_j\) holds by definition. Choose the upper-triangular column-Hermite convention with positive pivots and residues above a pivot reduced modulo the pivot in their row. Each pivot divides \(\ell^j\): express \(\ell^je_i\) in the triangular basis, starting with its lowest nonzero coordinate. Consequently every entry of \(V_j\) is between zero and \(\ell^j\), and its bit length is \(O(1+j\log\ell)\). The matrices used to form (14) also have polynomial bit length; polynomial-time integer Hermite and Smith operations suffice. There is no numerical determinant enumeration.

For every refreshed column, the exponents \(Ev_i\) have bit length polynomial in \(S,k,\log\ell\). Equations (7)–(11) keep the dense corrections polynomial in \(S,\ell\), uniformly in \(j\). Each call to the prime-level contractor therefore has written input length at most \(P(S,k,\ell)\) for one fixed polynomial. Refreshing all \(r\) columns at every stage uses at most
\[
                         r\sum_{j=1}^k j=O(rk^2)
\]
bounded degree-\(\ell\) root tests, with at most two factorings per test when \(\ell=2\). All remaining operations, including the final compact certificates, have polynomial cost and size in \(S,k,\ell\). This proves (3). Conditional on any earlier random outputs, the current exact prime-level input obeys the same size bound. Summing its expected running times over the \(k\) calls is therefore valid; no independence of successive kernels is assumed.

Correctness has zero error when the supplied prime-level procedure has zero error. Every integer lattice update is exact, and the returned root certificates are deterministic algebraic certificates. They prove membership of the returned basis; completeness is the induction (13)–(14), using the complete prime-level kernels. A collection of successful root tests alone would not prove completeness.

Applying the published squareclass contractor establishes (4) for every \(k\ge1\), without enumerating a \(2^k\)-torsion group. If \(L=\log N\), \(Q=L^{1/4}(\log L)^{3/4}\), \(d\log(d+1)=O(Q)\), and \(S,k\le\exp(O(Q))\), the bound in (4) is \(\exp(O(Q))=L_N[1/4,O(1)]\). In particular it applies when the original written data and \(k\) are polynomial in \(L\). This prices the field-power operation, not the acquisition of useful inputs to a factoring receiver.

For a supplied odd-prime contractor with \(T_\ell(s)=\operatorname{poly}(m,\ell,s)\), where \(m\) is the normal-closure degree of \(K\), the same proof would give \(\operatorname{poly}(m,\ell,S,k)\). This is a conditional interface consequence in the present note. The proof does not require the more expensive normal closure of a general \(\ell^k\)-radical extension and makes no claim to sample physical local characters of order \(\ell^k\).

Finally, (1) concerns powers in the FIELD \(K\). A compact field root need not lie in an original nonmaximal order, and a power relation among supplied field elements is not by itself a principal relation among supplied order ideals. The order-membership and conductor interfaces remain separate, as in [Growing orders and polynomial-rank principal relations](growing-orders-and-polynomial-rank-principal-relations.md). Likewise the theorem gives no algorithm for discrete logarithms or orders in an unrelated Gaussian residue torus and no lower bound for a useful full-rank initial ideal-relation lattice.

The bounded-digit and torsion checks were independently developed with the ROOT, implicit-center, and parameter-height agents. The prime-level-iteration suggestion was also supplied by the external research agent; this manuscript isolates the generic lifting proof and its already-published dyadic specialization.
