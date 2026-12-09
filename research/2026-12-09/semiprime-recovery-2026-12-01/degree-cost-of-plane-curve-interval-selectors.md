# Degree cost of plane-curve interval selectors

A literal interval filter with one auxiliary finite-field coordinate cannot have small degree in the large field used by the direct integer-box encoding. This identifies a constraint on that construction, not on weighted point counts or arbitrary coefficient algorithms. The finite-field evaluator still needs an independently constructed encoding of the integer count. [Counting-input distinction](galois-point-counting-and-unfactored-composite-coefficients.md)

## A projection dichotomy

Let \(f\in\mathbb F_q[X,Y]\) be a nonzero polynomial of total degree \(D\ge1\), and put
\[
 S_f=\{x\in\mathbb F_q:\text{there is }y\in\mathbb F_q
                              \text{ with }f(x,y)=0\}.
\]
Then at least one of the following holds:
\[
 |S_f|\le D^2,\qquad
 |S_f|\ge
 \frac{q+1-(D-1)(D-2)\sqrt q-D}{D}.                 \tag{1}
\]
The lower alternative is harmless when its right side is negative.

Repeated factors do not change the zero set, so consider the distinct irreducible factors over \(\mathbb F_q\). Suppose one of them, \(g\), is absolutely irreducible and nonvertical, of degree \(d\le D\). Its projective closure has arithmetic genus \((d-1)(d-2)/2\). The singular-curve Weil bound gives at least
\(q+1-(d-1)(d-2)\sqrt q\) projective rational points. At most \(d\) lie on the line at infinity. Every vertical affine line meets \(g=0\) in at most \(d\) points: an identically zero specialization would make that line a component, contrary to the choice of \(g\). Dividing the affine lower bound by \(d\) gives the second alternative in (1), with \(D\) replacing \(d\). [Aubry and Perret, singular-curve bound and Lemma 1](https://www.i2m.univ-amu.fr/perso/yves.aubry/ManuscriptaMathematica1995.pdf#page=2)

Otherwise, each vertical factor contributes at most its degree to the projection. For a nonvertical irreducible factor of degree \(e\) that is not absolutely irreducible, its geometric components form a transitive Frobenius orbit of length \(r\ge2\), each of degree \(e/r\). A rational point lying on one component lies on all its Frobenius conjugates. Two distinct such components have at most \((e/r)^2\le e^2/4\) intersection points by Bezout. Its contribution to \(S_f\) is therefore at most \(e^2/4\). Summing these bounds over the distinct factors gives at most the sum of their squared degrees, which is at most \(D^2\). This proves the first alternative. Factorization is used only in the proof of this bound; no factorization algorithm is assumed as an input operation.

## Consequence for the direct integer box

Take an integer \(H\ge4\) and a prime \(q>H^2\). If
\[
                  S_f=\{1,2,\ldots,H\}\subset\mathbb F_q,
\]
then \(D\ge\sqrt H/2\). Indeed, if \(D<\sqrt H/2\), the first alternative in (1) gives \(|S_f|<H\). Also \(D^2<\sqrt q/4\), so the second alternative gives
\[
 |S_f|>\frac{3q}{4D}-1
       >\frac32H^{3/2}-1>H,
\]
again a contradiction. The argument uses only the cardinality of the selected set; the same conclusion holds for any subset of size \(H\) under these hypotheses.

In the direct divisor encoding, a separate prime \(q>N^2\) makes the congruence \(xy=N\pmod q\) exact inside \(1\le x,y\le N\). Implementing each interval literally by the projection of a plane polynomial would thus require degree \(\Omega(\sqrt N)\). This does not fit a degree bounded by \(L_N[1/4,O(1)]\), and a theorem for a fixed-degree curve family cannot be invoked for this selector without a new degree-dependent cost analysis.

The statement does not bound the runtime of every algorithm for a high-degree sparse curve. It does not cover higher-dimensional encodings, weighted or alternating counts, filters used only on a restricted subset of inputs, or recovery formulas that never represent the interval as an exact projection. Those remain separate possibilities for the required constructive reduction. No numerical fixture was run.
