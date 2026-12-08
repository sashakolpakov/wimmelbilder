# Finite theta AGM branches and unramified norms

The arithmetic–geometric mean of the two complete quadratic sums is not an integral unit iteration on the nontrivial character branch. Its geometric mean does not exist in the unramified cyclic algebra. Adjoining a square root of minus one supplies a formal root through the same character projector, while the arithmetic mean already has zero determinant. This tests that specific pair, not all finite theta deformations.

Let \(N>1\) be odd, \(u\) a unit modulo \(N\), and
\[
 \mathcal R=\mathbb Z_2[X]/(X^N-1),\qquad
 P=P_1=\sum_{y\bmod N}X^{y^2},\qquad Q=P_u.
\]
Both \(P\) and \(Q\) are one modulo two and hence units. The [quadratic quotient identities](one-constant-coefficient-for-all-odd-inputs.md) give
\[
 R=Q/P=1-2E,\qquad R^2=1,\qquad E^2=E,
 \qquad E(1)=0.
\]
At a root of order \(m\mid N\), \(R\) has value \((u/m)\). Thus \(E\) is nonzero precisely when at least one prime divisor \(p\) of \(N\) has \((u/p)=-1\). These spectral descriptions are proofs of the identities; they do not supply a list of the factors or projector coefficients.

## The geometric mean is obstructed already modulo four

The reduction of the cyclic algebra modulo two is reduced: the derivative of \(X^N-1\) is \(X^{N-1}\), coprime to \(X^N-1\) in characteristic two. Suppose \(Z^2=PQ\) in the cyclic algebra, and put \(Y=Z/P\). Then
\[
 Y^2=1-2E.
\]
Modulo two, \((Y-1)^2=0\). Reducedness forces \(Y=1\) modulo two, so \(Y=1+2V\) for some \(V\). Consequently \(Y^2=1\) modulo four. The displayed equation forces \(E=0\) modulo two. An idempotent divisible by two is zero: iterating \(E=E^2\) makes it divisible by every power of two. Therefore a geometric mean exists in this algebra only on the trivial branch \(E=0\), where \(Q=P\) and \(Z=P\) is one choice.

No scalar unit normalization repairs the nontrivial branch. If \(Z^2=cPQ\), put \(Y=Z/P\). Augmentation gives \(Y(1)^2=c\), so \(Y(1)\) is a unit and \(Y/Y(1)\) would square to \(1-2E\). The preceding obstruction applies. This also covers scalar units in any finite unramified extension of the coefficient ring: its cyclic reduction is still reduced, two remains a uniformizer, and the extension is injective and separated. The argument does not apply unchanged to ramified extensions, whose reductions can contain nilpotents.

Every pair of unweighted complete sums \(P_a,P_b\) with unit multipliers is covered. Their quotient is \(R_{ba^{-1}}\), as follows from the quadratic characters at every reduced denominator. Dividing a proposed geometric mean by \(P_a\) reduces to the same proof. On the trivial quotient branch \(P_a=P_b\), the mean repeats the input without giving an independent initial norm.

For example, \(N=15,u=2\) have positive Jacobi symbol, but \(E\) is nonzero on the order-three and order-five components. The public total Jacobi sign does not remove this geometric-mean obstruction.

## A ramified root retains the character projector

Adjoin \(i\) with \(i^2=-1\). There is then the exact root
\[
 Z=P((1-E)+iE),\qquad Z^2=PQ.
\]
The arithmetic mean is
\[
 A=(P+Q)/2=P(1-E).
\]
If \(E\ne0\), \(A\) vanishes on a nonzero direct summand and its determinant is zero. In particular \(A\) is not a unit on which a principal-unit logarithmic norm iteration can proceed. If \(r\) is the rank of the idempotent \(E\), the displayed ramified root has norm \(D_0 i^r\). This follows by taking its eigenvalue \(P\) on the complement of \(E\) and \(iP\) on \(E\). The formula retains \(D_0\) and the rank residue modulo four; it is not a computation of either from the public input. In fact the rank is even, since nontrivial inverse frequencies have the same projector value and the augmentation value is zero, so the extra factor is \((-1)^{r/2}\). It does not determine the full rank. No assertion is made that every possible ramified algorithm must explicitly expand this root.

## Canonical residue lifting does not supply the principal unit

The Teichmuller lift of \(P\) modulo two is one. This can be seen without constructing the factorization of the cyclic algebra: on each finite unramified component, the Teichmuller lift of the residue one is the unique odd-order root of unity reducing to one, namely one. Thus lifting only the public residue \(P=1\) modulo two canonically erases the principal-unit data in \(P\), rather than recovering it.

The analytic norm method in Section 3 of [Satoh, Skjernaa and Taguchi, *Fast computation of canonical lifts of elliptic curves and its application to point counting*](https://doi.org/10.1016/S1071-5797(02)00013-8) computes a near-one norm through the trace of its logarithm in a supplied unramified extension. Its input includes an element represented in that extension, and its cost depends on the extension degree. This is not a theorem about an implicit element in an algebra whose rank is specified in binary.

Here the cyclic algebra has rank \(N\). Its decomposition into unramified components has degrees summing to \(N\), and a dense representation has \(N\) coefficient positions. Squaring \(P\) puts it in \(1+4\mathcal R\) and permits exactly the [existing trace-log computation](frobenius-digit-states-for-the-gauss-determinant.md), with its required cyclic traces. The canonical residue, the geometric-mean formula and the cited analytic norm identity do not evaluate those traces at the required cost. A different compressed norm computation remains open. The full classical expected \(L_N[1/4,O(1)]\) target is unchanged.
