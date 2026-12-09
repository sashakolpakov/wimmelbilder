# Square-product readout of same-modulus Fourier records

This is a finite application of the existing rational squareclass kernel. It prices the complete multiplicative-square test on the records of [the same-modulus source](independent-fourier-readings-at-one-generated-modulus.md). It supplies no lower bound for the useful event and assumes no independent modular-root signs.

Let \(N\ge3\) be odd. A returned record has a positive integer \(D\), nonzero signed integers \(t_1,\ldots,t_s\), and factored spatial rows \(h_i\). The \(t_i\) are factored as well. The source does **not** supply a factorization of \(D\). Set
\[
 R_i=-Dt_i,\qquad L_i=N-Dt_i.
 \tag{1}
\]
These are written integers and \(L_i\equiv R_i\pmod N\). Their values, products, signs and integer square roots can be computed without factoring \(D\) or any \(L_i\).

## 1. The literal finite worker

For every nonempty subset \(S\subseteq\{1,\ldots,s\}\), form
\[
 R_S=\prod_{i\in S}R_i,\qquad L_S=\prod_{i\in S}L_i.
\]
Discard the subset unless \(R_S>0\), \(L_S\ge0\), and both are exact integer squares. Otherwise compute their nonnegative roots
\[
 X_S=\sqrt{R_S}>0,\qquad Y_S=\sqrt{L_S},
\]
and test
\[
 \gcd(Y_S-X_S,N),\qquad \gcd(Y_S+X_S,N).                 \tag{2}
\]
Return any gcd strictly between one and \(N\). Since \(Y_S^2\equiv X_S^2\pmod N\), every returned gcd is a verified proper factor. No modular square-root oracle or factorization of an unfactored product is used. Negative products are rejected rather than silently replaced by absolute values. A zero left product is allowed in this literal procedure.

Optional gcd tests on the supplied integers can return factors earlier. They are separate exits; this note does not assign them a probability. The later kernel characterization applies to the **unit branch**
\[
                 \gcd(L_i,N)=\gcd(R_i,N)=1
                       \quad\text{for every }i.          \tag{3}
\]
The two gcds in (3) agree. A full gcd \(N\) does not authorize an inverse. Restricting to (3) is part of the successful event below, not a free assertion about the source. The literal worker remains well defined outside that branch.

Write
\[
 W=1+s+s\log_2(2N)+s\log_2(2D)
                      +\sum_i\log_2(2+|t_i|).
\]
Every subset product has \(O(W)\) bits. Direct multiplication, integer square testing, and gcds therefore price all \(2^s-1\) subsets in \(2^s\operatorname{poly}(W)\) deterministic bit work, with an absolute polynomial exponent. Supplied prime factors of the \(t_i\) are unnecessary for this bound.

## 2. A basis is already complete on unit rows

The signed rational-squareclass algorithm in [Section 2 of the completed quadratic kernel proof](../wimmelbilder/notes/quadratic-squareclass-kernel.md) applies to any nonzero integer list, without integer factorization. Apply it separately to the lists \((L_i)\) and \((R_i)\), and stack the resulting binary matrices. Its kernel is exactly
\[
 K=\left\{e\in\mathbb F_2^s:
       \prod_iL_i^{e_i}\in\mathbb Q^{\times2},
       \ \prod_iR_i^{e_i}\in\mathbb Q^{\times2}\right\}.
 \tag{4}
\]
For a nonzero integer a rational square is a positive integer square. Thus exact positive roots \(Y_e,X_e\) are available for every vector of \(K\). The imported algorithm pays sign columns, gcd refinement, square tests and binary elimination. Its application to unfactored represented integers is already explained in [Odd products of represented values, the relation-search section](../wimmelbilder/notes/quadratic-form-odd-norm-relations.md).

Assume (3). Put
\[
 \varepsilon(e)=Y_eX_e^{-1}\pmod N,\qquad
 \bar\varepsilon(e)\in
       \mu_2(\mathbb Z/N\mathbb Z)/\{1,-1\},
 \tag{5}
\]
where \(\mu_2\) denotes the units whose squares are one. The quotient removes only the two globally constant signs.

The map \(\bar\varepsilon\) is a homomorphism. To see the overlap correction explicitly, let \(S,T\) represent two binary vectors, and put \(J=S\cap T\). Positive square roots satisfy
\[
 Y_{S\triangle T}=Y_SY_T/|L_J|,
 \qquad X_{S\triangle T}=X_SX_T/|R_J|.
\]
Since \(L_J\equiv R_J\pmod N\),
\[
 |R_J|\,|L_J|^{-1}
       \equiv\operatorname{sgn}(R_J)\operatorname{sgn}(L_J)
                         \in\{1,-1\}\pmod N.
\]
Consequently the correction vanishes in the quotient in (5). This proves the homomorphism without choosing or randomizing any square-root signs.

For odd \(N=\prod_jp_j^{a_j}\), a square root of one is \(+1\) or \(-1\) modulo each full prime power. Indeed the two factors of \((u-1)(u+1)\) have gcd dividing two. Thus (2) gives a proper factor on unit rows exactly when \(\bar\varepsilon(e)\ne1\), equivalently when the local signs are not all the same.

It follows that testing an arbitrary acquired basis of \(K\) is complete for the existence of a useful subset on (3). If every basis image is trivial, all images are trivial; if the homomorphism is nonzero, at least one basis image is nontrivial. This gives a polynomial-written-cost implementation on unit rows. A nonzero kernel by itself does not imply a useful factor.

## 3. Repeated quotients give defining relations

Partition the indices by the value of the **signed** integer \(t_i\). If each value occurring in a subset \(S\) has even multiplicity, then
\[
 L_S=U^2,\quad R_S=V^2,\qquad
 U=\prod_t(N-Dt)^{m_t/2},\quad
 V=\prod_t(-Dt)^{m_t/2}.
 \tag{6}
\]
Here \(m_t\) is its multiplicity in \(S\). Since \(U\equiv V\pmod N\), the nonnegative roots satisfy
\(Y_S=|U|\equiv\pm|V|=\pm X_S\pmod N\).
On (3) the roots are units, so both gcds in (2) are either one or \(N\).

In particular, every vector supported on a pair of equal quotients belongs to \(K\) and has trivial image under (5). Those pair vectors span exactly the subspace in which every signed quotient has even multiplicity. Quotienting it out loses no useful unit-row relation.

This is also the complete polynomial-identity obstruction for the left product:
\[
 \prod_{i\in S}(Z-Dt_i)\in\mathbb Q[Z]^2
 \quad\Longleftrightarrow\quad
 m_t\text{ is even for every distinct }t .
 \tag{7}
\]
Indeed the distinct linear factors are monic and pairwise coprime, so a square has even valuation at each one. The converse is (6) with \(N\) replaced by \(Z\). This assertion concerns identities, not all integer specializations. A nondefining product can still become an integer square at a particular input.

A useful subset on (3) must consequently have nonempty odd-multiplicity support. Cancelling its even multiplicities shows that
\[
 \prod_{\substack{t\text{ distinct}\\m_t\text{ odd}}}(N-Dt)
                  \quad\hbox{is an integer square}.                 \tag{8}
\]
To justify this necessity, divide \(L_S=Y_S^2\) by the nonzero integer square contributed by the even multiplicities. The remaining product is an integer and a rational square, hence an integer square. This does not assert that (8) is sufficient for either the right square condition or a useful mixed-sign comparison. Outside (3), the repeated-product argument does not rule out a nonunit gcd exit.

## 4. The event must be measured under the acquired law

The source starts with a reference modulus uniform on the integers in \([X,2X)\), together with \(s\) independent original Fourier pairs, and conditions jointly on nonzero angular labels divisible by that modulus. If
\[
 u_d=\Pr_{\rm original}(k\ne0,\ d\mid k),
\]
the returned modulus has probability
\[
 \Pr(D=d)=\frac{u_d^s}{\sum_{X\le e<2X}u_e^s}.                        \tag{9}
\]
Conditional on \(D=d\), its \(s\) pairs are independent under the original pair law conditioned on \(k\ne0,\ d\mid k\), and \(t_i=k_i/d\). Equal quotients retain their ordinary probability. Neither a uniform returned modulus nor a distinct-quotient gate is part of this law. An explicitly requested restriction to unit moduli changes and renormalizes (9); its acquisition is paid only in the source's stated balanced, matched-height regime.

Let \(\delta_N\) denote the probability, under the chosen acquired record law, that the literal worker of Section 1 returns a proper factor. One sufficient subevent is the conjunction of (3) with a nonzero homomorphism (5). Section 2 decides that subevent completely. It does not estimate its probability. The integer square roots used by this worker are deterministic functions of the record. Conditional independence of Fourier pairs does not turn those roots into independent saved modular-root fibers, and no factor of \(1/2\) may be inserted on that basis.

## 5. Complete expected work

Use the growing parameters of the source: for
\[
 n=\lceil\log_2(2N)\rceil,\qquad
 Q_N=n^{1/4}(\log n)^{3/4},
\]
take the largest \(s\ge2\) for which \(2^s\le(n/\log n)^{1/4}\), let \(H\le\sqrt N\), and put \(X=H^s\). This assertion is for sufficiently large \(n\), as in the source theorem. Then \(s=\Theta(\log n)\), and the expected work to acquire one complete record is \(\exp(O(Q_N))\), including all its failed proposals.

The written-size postprocessing also has that expected bound. Before acceptance, the source bounds every fixed polynomial moment of the written lengths by a polynomial in \(2^s,s,\log(2NHX)\). This follows there from the geometric block indices and the inverse-square magnitude law: all fixed moments of their *bit lengths* are finite and paid. For any nonnegative polynomial length cost \(G\), and raw acceptance probability \(\alpha\),
\[
 \mathbb E[G\mid{\rm accept}]
     =\frac{\mathbb E[G\,\mathbf1_{\rm accept}]}{\alpha}
     \le \frac{\mathbb E G}{\alpha}.                                 \tag{10}
\]
The source's bound on \(\alpha^{-1}\) is \(\exp(O(Q_N))\). Multiplying (10) by the deterministic \(2^s\) bound in Section 1 therefore pays the entire literal postprocessing within \(\exp(O(Q_N))\) expected bit work. The basis procedure has the same conclusion. This use of length moments does not assume higher moments of the source's separate numerical trial-division runtime; that operation already has its own paid first-moment invoice.

If independent complete epochs are repeated until the worker succeeds and \(\delta_N>0\), the expected total work is
\[
       \frac{\mathbb E[\hbox{work in one complete epoch}]}{\delta_N}.
 \tag{11}
\]
This renewal identity does not require within-epoch independence between work and success: the event of reaching an epoch depends only on previous epochs. Thus a lower bound \(\delta_N\ge\exp(-O(Q_N))\) would suffice for quarter-exponent expected work for this procedure. No such lower bound, either for every fixed input or on average, is supplied here.

## Provenance and review scope

The finite kernel algorithm and unfactored-integer relation search are prior results; this note applies them to the exact returned Fourier records and makes the quotient-sign test and repeated-label obstruction explicit. The exact source law and length-cost transfer were checked directly with the author of the separate receiving review. The probability reviewer received (8) as a necessary event, not as a probability estimate. No large-\(D\) specialization bound is used in this note.

Exact completed inputs:

| Input | SHA-256 |
| --- | --- |
| Same-modulus source, read in full | 3658a3b67c95d969ce6e794f5f5cb17d5fd9c82b8fb735605c7a59a22b5fe4a7 |
| Quadratic squareclass kernel, Section 2 used | 6a1e429f7bab3584c645f42a53498317c978d593d75bf910a0c02d0dfe5fe300 |
| Odd products of represented values, relation-search section used | cde9bc7f29094053a4d1a8aec7fd7c575eca2bf24dc4d9405e6a61475cb8661d |
| Separate receiving review, read in full: /tmp/independent-fourier-readings-generated-modulus-receiving-review.md | 526611ba14e6cfce4037770b2872aae403af9dc43f9b141256b1190af96337ab |

No source or factoring instances, numerical experiments, builds, Git operations, or stopped-task inputs are used. This is an ordinary finite proof and cost composition, not a formal verification or a new factoring success theorem.
