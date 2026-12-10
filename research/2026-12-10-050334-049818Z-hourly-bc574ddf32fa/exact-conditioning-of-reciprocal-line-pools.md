# Exact conditioning of a finite reciprocal-line pool

The [complete reciprocal-line selector](complete-square-parameter-searches-on-reciprocal-padding-lines.md) can be run over its entire written short-coefficient pool, not only one selected line. This acquires exact conditioning on a global-square record whenever the pool is nonempty. It does not establish that nonemptiness.

Retain the selector's \(N,m,k,J_{\max}\), binary irreducible target bank \(\mathcal H\), and all guards needed for its factor readout. If constructing any base target already finds a proper factor, it may be returned. Otherwise each \(h\in\mathcal H\) gives the actual monic base \(P_{0,h}\), its deterministic \(S\), and the slope grid
\[
 \mathcal G=\{0,\ldots,8k-4\}^{k-1}.
\]
For a vector in this grid, interpret its coordinates as the coefficients of \(H\), and compute the selector's two exact discriminant guards. Write
\[
 \mathcal G_h=\{H\in\mathcal G:\Gamma_{-2,h}(H)\Gamma_{2,h}(H)\ne0\},
 \qquad g_h=|\mathcal G_h|.
\]
The proved grid estimate gives \(g_h>|\mathcal G|/2\). All these counts are acquired by enumeration and exact polynomial arithmetic.

For every \(h,H\) with \(H\in\mathcal G_h\), run the complete selector through \(0\le J\le J_{\max}\), retain the exact square cases, and deduplicate the parameters within that line. Denote the resulting list by \(\mathcal J_{h,H}\). The complete pool consists of the written records
\[
              \mathcal R=\{(h,H,J):H\in\mathcal G_h,\,
                                      J\in\mathcal J_{h,H}\}.
\]
No integer parameter outside a curve list is tested, and no record in this definition is omitted. In particular an empty concatenation is an exact EMPTY certificate for this specific finite pool.

Its full expected bit invoice is
\[
 \max(2,J_{\max})^{1/2^k}
       \exp(O(k\log(k+1)))
       \operatorname{poly}(\log N,\log m,\log(J_{\max}+1)). \tag{1}
\]
Indeed \(|\mathcal H|\le2^k\), \(|\mathcal G|=(8k-3)^{k-1}\), and each complete line has the previously proved invoice. Every output record and the exact global-square verification are included. At the small-degree quarter parameters with \(J_{\max}\le m\), (1) remains \(L_N[1/4,O(1)]\).

There are two distinct acquired conditional laws.

* Uniform selection from the nonempty concatenated list is uniform on the triplets \((h,H,J)\). A field or parameter represented by several triplets receives that multiplicity. Uniform selection over distinct field polynomials instead requires explicitly forming and deduplicating those polynomials; the written output bound pays that operation.
* For the original hierarchical experiment—uniform \(h\in\mathcal H\), then uniform \(H\in\mathcal G_h\), then uniform \(J\in\{0,\ldots,J_{\max}\}\)—a successful triplet has unconditioned probability
\[
                 \frac1{|\mathcal H|\,g_h\,(J_{\max}+1)}. \tag{2}
\]
Thus its exact conditional probability is proportional to \(1/g_h\), not generally uniform over \(\mathcal R\).

The second law is also acquired without rejection on a rare square event. Put
\[
 L_h=\sum_{H\in\mathcal G_h}|\mathcal J_{h,H}|,\qquad
 W=\sum_{h\in\mathcal H}L_h/g_h.
\]
If \(W=0\), return EMPTY. Otherwise sample \(h\) with probability \((L_h/g_h)/W\), then choose uniformly among its \(L_h\) listed pairs \((H,J)\). The resulting triplet has weight \(1/(g_hW)\), exactly the conditioning of (2). All counts and rational weights are supplied by the completed enumeration. Even multiplying all denominators gives at most \(|\mathcal H|\log_2|\mathcal G|=\exp(O(k))\operatorname{poly}(k)\) denominator bits, so exact rational categorical sampling fits (1). No unknown normalizer is used.

On the selector's uniform height guard, each record of \(\mathcal R\) already yields a verified proper factor by the displayed polynomial-square readout. Consequently the first successful listed record suffices for factoring; the normalized laws are useful only when the record itself is requested. The complete pool may still be empty. Neither enumeration nor exact conditioning supplies an all-input lower bound on useful support, and choosing only the first good slope for each \(h\) would be a different, smaller pool.

