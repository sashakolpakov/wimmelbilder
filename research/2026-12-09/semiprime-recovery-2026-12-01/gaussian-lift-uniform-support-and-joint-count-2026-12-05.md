# The actual Gaussian lift: uniform support and the joint count

This note supplies a two-sided probability comparison and an exact public sampler for the support of the **existing** Gaussian lift. Its successful prime-product outputs are within a factor of four of uniform, for every eligible input label. Exact uniformization increases the mean proposal count by at most four, adds polynomial bit work, and preserves the old saved-root law. The resulting joint estimate still requires an arithmetic lower bound. Nothing here proves an improved factoring exponent or optimizes a leading complexity constant.

The input is the [public Gaussian lift](variable-gap-positive-word-menu-2026-12-04/public-gaussian-shanks-anchor-lift-source.md), SHA-256 `a37c0613aa969460c9b98a3b858adeca4fd63d1b07a7b0dbab6fc2034de3b1cd`. Its effective favorable-class prime premise and exact polynomial-time arithmetic are retained. This is a finite-law deduction, not a new validation or strengthening of that analytic premise. The [older atom bound](variable-gap-order-and-incidence-2026-12-04/evidence/gaussian-lift-atom-and-pell-height-reduction.md) supplied only the upper comparison. The [original positive-word composition](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md), SHA-256 `fe94180d3d9e5ab8730f7aa2c29438659251b12ad2364a166643fe0122e0330a`, specifies the genuine endpoint law, saved-root condition and complete catalogue.

## Exact raw atoms

Fix the entire public history before this lift. It supplies an odd input modulus \(N\) and a unit \(k_0\) modulo \(N\). Write

\[
 Q=8N,\qquad X=Q^{c_0},\qquad Y=X^2,
 \qquad a=k_0/2\pmod N,\quad a=1\pmod8,
\]

where \(c_0\ge32\) is the fixed integer in the existing source. In particular \(X/(2Q)\) and \(Y/(2Q)\) are positive integers. A raw trial flips a fair coin. Its first branch draws a uniform progression candidate \(v\in(Y/2,Y]\), \(v=a\pmod Q\), and returns \(P=v\) if prime. Its second branch draws a uniform integer \(u\in(X/2,X]\); if \(u\) is prime and \(u=1\pmod8\), it draws a uniform candidate

\[
     v\in(Y/(2u),Y/u],\qquad v=a/u\pmod Q,
\]

and returns \(P=uv\) if \(v\) is prime. Rejected trials remain in the cost. Every returned factor exceeds \(Q\), so all inverses used here are defined.

Let \(S_a\) be the set of distinct integers that a raw trial can return, and \(w_a(P)\) its unnormalized output mass. The support consists exactly of primes \(P\in(Y/2,Y]\) with \(P=a\pmod Q\), together with products of two primes having at least one permitted first factor \(u\in(X/2,X]\), \(u=1\pmod8\). The interval and progression tests for the other factor remain part of this definition. It is **not** the whole progression, nor all semiprimes in that progression.

There are exactly \(Y/(2Q)\) first-branch candidates, since both endpoints are multiples of \(Q\). Thus for a prime output

\[
                         w_a(P)=Q/Y.                         \tag{1}
\]

For a composite supported \(P\), let \(U_a(P)\) be its set of distinct eligible first-prime values. Define, using the least positive residue \(c_u=a/u\pmod Q\),

\[
 C_u=\left\lfloor\frac{Y/u-c_u}{Q}\right\rfloor
       -\left\lfloor\frac{Y/(2u)-c_u}{Q}\right\rfloor.
\]

This counts candidates before primality testing, not primes. Exactly \(X/2\) integers are available for the first draw, so

\[
                  w_a(P)=\sum_{u\in U_a(P)}\frac1{XC_u}.       \tag{2}
\]

A repeated prime contributes one first-prime value, not two. Unique factorization gives \(1\le |U_a(P)|\le2\). The first branch cannot return a composite, and the second cannot return a prime.

Put \(L=X/(2Q)\). The length, in progression units, of the interval counted by \(C_u\) is

\[
                 \frac{Y}{2uQ}\in[L,2L).
\]

For a half-open interval, the number of points of an integer progression is the floor or ceiling of its length in progression units. Since \(L\) is an integer, \(L\le C_u\le2L\). Consequently each summand in (2) lies between \(Q/Y\) and \(2Q/Y\). Equations (1)–(2) prove

\[
       \boxed{\quad Q/Y\le w_a(P)\le4Q/Y
                    \quad(P\in S_a).\quad}                 \tag{3}
\]

All these masses are rational and computable in polynomial bit work from the existing output's supplied prime factors. For a composite output, test both distinct factors as possible first values and add the eligible terms. This does not require factoring any new integer, enumerating the progression, or knowing the total number of supported outputs.

## Normalization and exact uniformization

Let \(s_a=\sum_{P\in S_a}w_a(P)\). The old source proves, including the exceptional-character case,

\[
        p_0=\frac1{256(\log X)^2}\le s_a\le1.               \tag{4}
\]

The uncapped first-success marginal is \(\omega_a(P)=w_a(P)/s_a\). Summing (3) and then dividing gives

\[
 \frac1{4|S_a|}\le\omega_a(P)\le\frac4{|S_a|},\qquad
 \frac{s_aY}{4Q}\le|S_a|\le\frac{s_aY}{Q}.                 \tag{5}
\]

There is also the elementary bound \(|S_a|\le Y/(2Q)\), since all its members lie in the same half-window progression. No support cardinality is presumed known by the algorithm.

Here is an exact uniform sampler. After a successful raw prime-product proposal, accept it with the computable rational probability

\[
                         \frac{Q}{Yw_a(P)}.                 \tag{6}
\]

On rejection restart the prime-product trial at the **same original public label**. Each supported \(P\) has raw accepted mass exactly \(Q/Y\); hence the first accepted product is uniform on \(S_a\). This accepts at least a quarter of successful original proposals. The mean number of raw trials is at most \(4/p_0\), and every trial and acceptance coin has polynomial expected bit cost. Uniformizing only the product is enough: after acceptance, run the original public Gaussian-root procedure and retain its full conditional output law. Alternatively, one can retain the original conditional transcript attached to a successful product; (6) is constant on all transcripts with that product.

The rejection coins and every probability in (6) use only the previous public history, the public product and its factors. Thus, for each old hidden-root value compatible with that history, the new public transcript has the same likelihood. Conditioning on this transcript preserves the old hidden-root posterior. This statement does not assert that this posterior was already a full uniform root fiber.

If a literal finite cap is needed, use \(\ell=\operatorname{bitlength}(X)\ge\log X\). Each integrated raw trial succeeds with probability at least \(1/(1024\ell^2)\). A bound of \(1024\ell^2(b+3)\) such trials makes their exhaustion probability at most \(e^{-(b+3)}\). The binary range draws, rational acceptance coin and the at-most-two Gaussian-root computations can be capped with the same union-bound construction as in the old source. This gives polynomial \(n,b\) work with exact output or failure and total coupling error at most \(2^{-b}\), after allocating that error among the operations. An output-dependent cap must be charged as deleted joint mass; the returned conditional law is not automatically exact uniform. This qualification also applies to the old sampler.

## Same-draw comparison, retaining the endpoint law

Let \(Z\) be the full original pre-lift reference record, including any saved roots for analysis. For the positive-word application this is the pre-censoring uniform-on-\(H\) reference \(\mu\), with invalid endpoints retained; it is not the executed law conditioned on avoiding a factor. Set the following functionals to zero on invalid endpoints. At a good endpoint let \(a(Z)\) be the public target, and let \(H(Z,P)\ge0\) be any nonnegative statistic of the continuing experiment. If subsequent auxiliary randomness is relevant, take its original conditional expectation given \(Z,P\) in the definition of \(H\). The same conditional continuation is used for both product laws.

Define

\[
 \begin{split}
 I_H&=\mathbb E_Z\sum_{P\in S_{a(Z)}}
                  \omega_{a(Z)}(P)H(Z,P),\\
 U_H&=\mathbb E_Z\frac1{|S_{a(Z)}|}
                         \sum_{P\in S_{a(Z)}}H(Z,P),\\
 T_H&=\mathbb E_Z\sum_{P\in S_{a(Z)}}H(Z,P).
 \end{split}
\]

The first is the actual old lift's reference expectation; the second is realized by the new uniform-support lift. Equations (3)–(5) give

\[
 \boxed{\quad\tfrac14U_H\le I_H\le4U_H,\qquad
       \frac QY T_H\le I_H\le\frac{4Q}{p_0Y}T_H.\quad}     \tag{7}
\]

These bounds hold pointwise before averaging over \(Z\). They therefore keep the original weights of every endpoint, rather than choosing endpoints in proportion to their numbers of supported or matched products. They also apply to adaptive public histories, provided that the next lift has exactly the specified conditional proposal law. They do not identify the original endpoint distribution with a uniform distribution on algebraically possible labels.

For the full-four-root sufficient event, let \(F(Z)\) be the original good endpoint and full saved-root condition. This is constant on an original public-label fiber. Let \(M_B(Z)\) be the number of distinct supported products \(P\in S_{a(Z)}\) for which the complete height-\(B\) catalogue is nonempty. Its value also depends only on the public label. The original reference probability \(\Xi_B\) obeys

\[
 \frac QY\,\mathbb E[1_F M_B]
       \le\Xi_B
       \le\frac{4Q}{p_0Y}\,\mathbb E[1_F M_B].             \tag{8}
\]

The half-reader in the existing composition then gives original reference useful probability at least \(\Xi_B/2\). Its original factor-or-shadow comparison gives actual factor probability at least \((1-\delta)\Xi_B/2\), before subtracting a declared finite-cap error. Early proper factors remain successes; none is bounded above or removed by this calculation. To cover all continuing fibers, including those that do not satisfy \(F\), take \(H\) to be the actual useful-comparison indicator over the entire catalogue. Equation (7) then compares the genuine \(J_B\) with its uniform-support counterpart, without assigning a half probability to a two-sign fiber.

At \(B\le\exp(KQ_N)\), where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), the existing attempt cost is \(\exp(O(Q_N))\). A sufficient arithmetic target is now

\[
       \mathbb E_Z[1_F M_B(Z)]
            \ge\frac YQ\exp(-O(Q_N)).                     \tag{9}
\]

All prime and prime-product restrictions remain in \(M_B\), and it counts on the **same** endpoint as the saved-root condition. The expectation in (9) has not been bounded below here. An ambient Pell count or a separate prevalence estimate for \(F\) does not prove it.

## Same-record witness moments

For a nonnegative witness count \(C(Z,P)\), let

\[
 T_j=\mathbb E_Z\sum_{P\in S_{a(Z)}}1_F C(Z,P)^j,
                    \qquad j=1,2.
\]

Both copies in \(C^2\) share the same full endpoint, the same supported product and the same saved-root condition. By (7) and Cauchy–Schwarz, when \(T_2>0\),

\[
       \Pr_{\mathrm{old}}(F,C>0)
               \ge\frac{p_0Q}{4Y}\frac{T_1^2}{T_2}.      \tag{10}
\]

Indeed the old first moment is at least \(QT_1/Y\) and its second is at most \(4QT_2/(p_0Y)\). The square of the first divided by the second gives (10). The gate appears once, including on the witness diagonal. This isolates an unnormalized weighted arithmetic count; it does not supply its positive signal. The exact projected-union operations in the [weighted-record note](weighted-projected-unions-and-attained-keys-2026-12-05.md) still require a genuine paid representation of this particular record law and these witnesses.

## For the actual bounded catalogue, a first moment suffices

Take \(C(Z,P)\) to be the number of entries in the actual complete height-\(B\) catalogue. Its acquired continued-fraction construction has an absolute bound
\[
                 0\le C(Z,P)\le K(B+1).                    \tag{11}
\]
This is uniform in the public input and counts all three branches. Each continued-fraction numerator grows by at least a factor of two every two steps after the first terms; the construction stops at the first numerator beyond its stated \(O(B)\)-bit bound. Each term generates at most three candidate entries. All filters and deduplication only reduce this count. This is the literal bounded catalogue, not a scan of an entire Pell period.

Write \(T_+=\mathbb E[1_F M_B]\), with \(M_B\) from (8). Termwise on the same endpoint and supported product,
\[
       1_{\{C>0\}}\le C\le K(B+1)1_{\{C>0\}}.
\]
It follows that
\[
       T_+\le T_1\le K(B+1)T_+,\qquad
       \boxed{\ \Xi_B\ge\frac{Q}{K(B+1)Y}\,T_1.\ }          \tag{12}
\]

Therefore, at \(B\le\exp(K_0Q_N)\) for fixed \(K_0\), it is enough to establish the **single joint first-moment estimate**
\[
       \mathbb E_Z\sum_{P\in S_{a(Z)}}1_F C(Z,P)
                 \ge \frac YQ\exp(-O(Q_N)).                \tag{13}
\]
No separate second-moment estimate is needed for this particular bounded menu. Conversely, a quarter-scale lower bound on \(\Xi_B\) implies a bound of the form (13), by the upper inequality in (8), \(T_1\ge T_+\), and \(\log(1/p_0)=O(\log\log N)=o(Q_N)\). These are equivalent requirements at this exponent scale. One may count the bounded number of raw candidate occurrences instead of deduplicated entries, provided exactly the same eligibility filters are kept and the multiplicity bound (11) is paid.

Equation (13) is still unproved. It is a weighted count of actual endpoint–prime-product–Pell-candidate configurations, with the saved-root gate on that same endpoint. Positivity for unrelated fields, independent endpoints or ambient congruence solutions does not establish it. The usefulness of the reduction is to avoid requiring extra variance or normalization estimates that this actual source does not need.

The new conclusions are the two-sided law, exact uniform-support acquisition, and the same-draw reductions (8)–(13). The first-success weighting is not an additional unknown source bias within this support. The elliptic endpoint distribution, the saved-root gate and the short Pell matching count remain substantive obligations. No source or factoring instances were run; no previous held task or partial was used.
