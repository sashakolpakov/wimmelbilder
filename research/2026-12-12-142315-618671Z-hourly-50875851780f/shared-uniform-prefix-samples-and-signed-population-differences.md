# Shared uniform prefix samples and signed population differences

Alexander Kolpakov — Thanksgiving 2026

An exact sampler for each member of a nested family can supply one coupled process for all its prefixes. The coupling can reuse almost all its work across many endpoints. Its disagreement probabilities and the variance of the associated signed count estimates are explicit. For the factored positive-modulus populations below, the entire construction has polynomial expected bit cost. Sampling the joint process does not provide subunit count accuracy at that cost.

## An exact common-order process

Let \(S_b\) be the elements of a finite ordered set whose distinct labels are at most \(b\). Fix endpoints \(b_0\le b_1\), with \(0<m_0=|S_{b_0}|\le m=|S_{b_1}|\). Suppose an exact uniform sampler is available at every prefix in this range, with a uniform expected work bound \(A\). The cardinalities need not be known. Deterministic annotations, such as a complete factorization of the label, may be retained. A random annotation may also be retained when its conditional distribution given the label is the same at every prefix.

Draw uniformly from \(S_{b_1}\), record the returned label \(y\), and, if \(y>b_0\), draw uniformly from the prefix strictly below \(y\). Continue until a returned label is at most \(b_0\). For every endpoint \(b\in[b_0,b_1]\), return the first recorded label at most \(b\). Prefixes with the same population require no separate draw.

This is exactly the process obtained by assigning one uniformly random order to \(S_{b_1}\) and returning its first member in each prefix. Conditional on the first member of a current prefix, the relative order of the strictly smaller labels is still uniform, which proves the recursive construction. Every fixed endpoint has the required uniform marginal. For any two fixed endpoints \(a\le b\), the outputs agree precisely when the first member of \(S_b\) belongs to \(S_a\). Thus
\[
 \Pr(Y_a\ne Y_b)=1-\frac{|S_a|}{|S_b|}.                         \tag{1}
\]
This is a maximal coupling: the right side is the total variation distance between the two uniform laws. Equivalently, one can draw \(Y_b\), reuse it if it belongs to \(S_a\), and otherwise draw a fresh uniform member of \(S_a\).

A label of rank \(r\) is a record precisely when it comes first among the first \(r\) labels in the random order, an event of probability \(1/r\). The exact expected number of source calls is therefore
\[
                  1+H_m-H_{m_0}\le 1+\log(m/m_0),               \tag{2}
\]
where \(H_j=\sum_{r=1}^j1/r\). Conditional on every reached endpoint the source has mean work at most \(A\); hence the total mean source work is at most \(A\) times (2). Recording labels and answering a written list of queries incurs its ordinary additional bit work.

The process can be queried adaptively, but it remains this one coupled law. It does **not** return fresh independent samples, nor does it promise a uniform conditional law at an endpoint selected after observing earlier outputs. In particular a specified rank-\(r\) label above the base prefix is returned somewhere in the entire process with probability exactly \(1/r\), even if every prefix is queried. Independent complete repetitions expose that label after mean \(r\) repetitions. This is a property of this coupling, not a lower bound on other arithmetic uses of its annotated outputs.

## The existing factored positive-modulus source

For an odd nonsquare integer \(w\), let \(C_w(t)\) count pairs \(de=w\), \(1\le d<e\), with \(d+e\le2t\). Fix \(W,B,t,M\), a unit class modulo \(M\), and \(h=t^2-W\), with \(2\le B\le h\le W/64\). Let \(S_b\) consist of the odd nonsquare \(w\in[W,b]\) in this class with \(C_w(t)>0\). The cutoff \(t\), left endpoint and class are common to every prefix.

For sufficiently large \(W\), Theorem 2 of *Factored progressions and positive quadratic readings at a prescribed cutoff* supplies a uniform member of each such population, with its factors and a uniform witness, in polynomial expected bit work. Bounded cases can be handled directly when the base population is nonempty. Its asymptotic hypothesis is
\[
 \log(2MW/B')\le c_1(\log W)^{2/3}(\log\log W)^{1/3}
\]
for the current width \(B'\), with a sufficiently small absolute \(c_1\). To apply it uniformly here, impose the condition at \(B'=\lceil B/2\rceil\) and restrict endpoints to \(W+\lceil B/2\rceil\le b\le W+B\). All its geometric conditions then persist at every random endpoint reached by the recursion. [Source and proof](https://github.com/sashakolpakov/wimmelbilder/blob/4bb97a28caa2bb60ee611ee8a57f6efe4109181c/research/2026-12-12-131618-860861Z-hourly-a50ac16a6116/factored-progressions-and-positive-quadratic-readings-at-a-prescribed-cutoff.md)

The source also bounds the number of records more sharply. Put \(M'=\operatorname{lcm}(2,M)\). Its master proposal at width \(B'\) has public denominator
\[
 R(B')=(1+\lfloor\sqrt h\rfloor)
       \left(\left\lceil\frac{4B'}{M'\lfloor\sqrt W\rfloor}\right\rceil+2\right).
                                                                    \tag{3}
\]
After the witness correction \(1/C_w(t)\), each positive modulus has exactly mass \(1/R(B')\) per attempt. The source proves acceptance at least \(c/\log^4(2W)\), uniformly in this range. Consequently
\[
 \frac{R(B')c}{\log^4(2W)}\le |S_{W+B'}|\le R(B'),
 \qquad R(B)\le2R(\lceil B/2\rceil).
\]
Thus \(m/m_0=O(\log^4(2W))\), and the common process uses \(O(1+\log\log(3W))\) source calls in expectation. No population cardinality or incoming factorization is required. Since \(t\) is fixed, retaining a record's uniform witness preserves every fixed-prefix witness marginal as well.

## Signed count estimates with the normalization paid

At the largest prefix, perform one complete **proposal attempt** of that source, including legality tests and the \(1/C_w(t)\) correction, rather than repeating to acceptance. It either returns no label or returns each \(w\in S_{b_1}\) with probability exactly \(1/R\), where \(R=R(B)\) is public. Its expected bit work is polynomial by the original unconditional proposal analysis.

Partition the label range into any written disjoint slices. Let \(\Delta_j\) be the number of positive labels in slice \(j\), and let \(I_j\) indicate that this attempt accepted a label in that slice. For supplied rational weights \(a_j\),
\[
 Z=R\sum_j a_j I_j,qquad
 \mathbb E Z=\sum_j a_j\Delta_j,qquad
 \operatorname{Var}Z=R\sum_j a_j^2\Delta_j-
                         \left(\sum_j a_j\Delta_j\right)^2.        \tag{4}
\]
These identities use the mutual exclusivity of the slices. In particular the covariance of the two estimates \(RI_i,RI_j\), for distinct slices, is \(-\Delta_i\Delta_j\). The rational arithmetic and the written weights are charged. Formula (4) supplies an actual unbiased signed-count estimator; it is not a fine-count oracle.

For one nested difference \(\Delta=|S_b|-|S_a|\), the raw estimator has variance \(R\Delta-\Delta^2\). If the upper cardinality \(m_b\) were known, the completed maximal coupling instead gives the unbiased estimator \(m_b\mathbf1_{Y_a\ne Y_b}\), with variance \(m_b\Delta-\Delta^2\). The original source's relative normalizer estimate is another way to use (1); no exact knowledge of \(m_b\) is assumed in (4).

For \(\Delta>0\), the usual multiplicative Bernoulli bound gives relative error \(\epsilon\) and failure probability \(\delta\) with \(O((R/\Delta)\epsilon^{-2}\log(2/\delta))\) attempts, when using a sufficient sample size for the actual or a promised lower bound on \(\Delta\). Shared sampling improves on subtracting independent noisy totals. At a single incoming boundary label, however, \(\Delta\) is zero or one. Its accepted occurrence still has probability \(1/R\) when positive, and supplies its factors on that event. The common-record process raises this probability only to the corresponding reciprocal population rank. Sharing arbitrarily many prefix queries does not itself supply a high-probability factor of that incoming label.

## Other nested cutoffs and the limits of the statement

One may instead fix the physical interval and class and vary \(t\), provided every reached cutoff has the source's uniform guarantee and the smallest population is nonempty. A factored returned modulus has a computable first cutoff \(J(w)\); the source already charges enumeration of its divisors while evaluating \(C_w(t)\), so the minimum and the sorted witness list can be retained in that pass. Recurse to \(J(w)-1\). Labels entering at the same cutoff form one batch. If a batch has size \(q\) and its cumulative rank is \(r\), it contributes a record with probability \(q/r\); a particular label in it is selected with probability \(1/r\). The expected count of records is bounded by (2). When a witness is requested at a smaller cutoff, draw it from that label's admissible witnesses at the queried cutoff; a witness retained from a larger cutoff need not be valid there.

Non-nested translated boxes, changing residue classes, and simultaneous changes of unrelated constraints are not covered merely because their marginal samplers are available. Nor does the result replace positivity of \(C_w(t)\) by the number of its witnesses: the \(1/C_w(t)\) correction is essential to the uniform-modulus population and its count. The construction prices exact joint sampling and the variance of its signed estimates. Acquisition of subunit counts, or a different arithmetic use that yields all-input quarter-scale factor recovery, remains separate.
