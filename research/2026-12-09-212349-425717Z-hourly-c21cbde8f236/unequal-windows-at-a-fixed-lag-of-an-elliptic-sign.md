# Unequal windows at a fixed lag of an elliptic sign

Fix an odd modulus \(n\), a written lag \(k\bmod n\), and a random unit \(S\) with \(S^2=1\pmod n\). For an independent uniform starting point \(A\), consider the two physical endpoints
\[
                       X=AS,\qquad Y=(A+k)S=X+kS\pmod n .
\]
Suppose an exact draw of \(S\) costs \(F\) expected bit operations. For a window \(U\) of \(H\) sites and a partition of the second endpoint into \(K\) cells, the joint observation consisting of \(\mathbf1_U(X)\) and the cell of \(Y\) takes at most \(\min(1,KH/n)F\) expected work for sign draws. On a hit it can return the actual endpoints from the same record. The lag can be a unit of full additive order. The remaining work consists of ordinary uniform draws, a rational coin and operations on the written sets.

## The joint sampler

Suppose one can determine the cell of a given residue, compute its size, sample uniformly from any occupied cell and from \(U\), and test membership. Canonical intervals with binary endpoints have these operations in polynomial bit work, including wraparound. Choose a label \(B\) by classifying a fresh uniform trial residue, then discard the residue. This gives probability \(|B|/n\) to the label, including for unequal cell sizes. If \(H=0\) return the label and a miss immediately.

Open a gate with probability \(g_B=\min(1,H/|B|)\). A closed gate returns \(B\) and a miss. On an open gate draw an independent sign \(S\) from its original source.

* If \(H\le |B|\), draw \(X'\) uniformly in \(U\) and set \(Y'=X'+kS\). Report a hit exactly when \(Y'\in B\).
* If \(H>|B|\), draw \(Y'\) uniformly in \(B\) and set \(X'=Y'-kS\). Report a hit exactly when \(X'\in U\).

Return the label and indicator. On a hit one may return \((X',Y',S)\), and hence the original \(A=X'S\). In the target law both \(X\) and \(Y\) are uniform independently of \(S\). Given label \(B\), each compatible hit \((s,x,y)\) with \(x\in U\), \(y=x+ks\in B\), has probability \(\Pr(S=s)/|B|\). The first branch assigns exactly this probability by multiplying \(H/|B|\) by \(\Pr(S=s)/H\). The second branch assigns it by uniform sampling in \(B\). This also determines the miss probability. The discarded trial residue serves only to choose the label. The hit endpoints come from the joint construction.

The probability of needing the sign is exactly
\[
                       \frac1n\sum_B\min(|B|,H)\le\min(1,KH/n).
\]
The decision to draw the sign is independent of its cost. Applying the procedure to \(U^c\) instead gives the complementary indicator and retains endpoints on a hit of the smaller set if \(|U^c|<H\). The window may also be selected as a public function \(U_B\) of the bin, giving the same formula with \(|U_B|\) in place of \(H\) in each summand. For an agreement bit at one written lag take the two cells of the second window test and compare its bit with the first.

For several written lags one can retain the entire vector of hits on the same trajectory. Given \(B\), let the tests be \(Y+k_iS\in U_i\), put \(m_i=\min(|B|,|U_i|)\) and \(T=\sum_i m_i\). If \(T\ge|B|\), draw \(Y\) uniformly in \(B\) and use one sign to run all tests. For \(0<T<|B|\), open with probability \(T/|B|\), select \(i\) with probability \(m_i/T\), and propose from the smaller of \(B,U_i\) as above. Keep the record only if both sets contain their respective endpoints and \(i\) is the first true test in the written order. Otherwise return all misses, as on a closed gate or when \(T=0\). For each nonempty record there is exactly one qualifying index, giving conditional mass \((T/|B|)(m_i/T)\Pr(S=s)/m_i=\Pr(S=s)/|B|\). On that record every requested endpoint may be retained. This first-hit argument was contributed in independent review.

## The binary OR sign

In the shared elliptic root test with the disjunction of \(j\) matches, let \(E\) be the idempotent that equals one on the extra-root sites and zero elsewhere. Set \(S=2E-1\). For its full-product address model on the preprocessed modulus and a specified eligible seed, the sign marginal has an exact expected-work bound
\[
     F\ll (1+\min(\sqrt j,n^{1/4}))\,\mathrm{poly}(L,\log(j+1)),
                  \qquad L=\lceil\log_2(2n)\rceil .
\]
This marginal can be drawn directly without generating the \(j\) addresses. If the level \(j\) itself is drawn from a public prior independent of the trial residue and gate, one can draw it only when the gate opens and use the prior average of its cost, including the draw of the level. [Binary disjunction and its sign sampler](shared-polynomial-root-tests-on-several-elliptic-addresses.md#a-binary-number-of-draws-and-the-disjunction)

For example, let \(k\) be any written unit and take one canonical window of length \(H\le n^{3/4}\) at \(X\), and membership in any other canonical window at \(Y\), so \(K=2\). The exact observation, including the endpoints on a hit of the first window, takes polynomial expected work in \(L,\log(j+1)\) even at \(j=\lceil\sqrt n\rceil\). For two windows of length \(\lfloor n/2\rfloor\) the gate probability is of order one.

## Hidden uniform lags and disclosed products

Let \(V=(V_1,\ldots,V_t)\) be a uniform tuple modulo \(n\), independent of \(S\). The transformed tuple \(SV\) is uniform independently of \(S\), and every product \((SV_i)(SV_j)=V_iV_j\) holds pointwise. To disclose any entries of this matrix of products together with interval tests of public affine forms of \(SV\), draw one ordinary uniform tuple, form its matrix and evaluate all tests on it. Public offsets in the forms are added to the masked coordinates. The same equality in distribution holds for adaptive tests based on earlier reported values.

In particular the lag square \(k^2\), the start square \(A^2\), and \(Ak\) may all be disclosed when \(A,k\) are independent uniform hidden coordinates. Fixing a written unit lag gives a different observation. The two unmasked endpoint squares then determine \(A=((A+k)^2-A^2-k^2)/(2k)\pmod n\). The unequal-window procedure works at that prescribed lag by sampling the bin and hit, and discloses endpoints only on the specified event.
