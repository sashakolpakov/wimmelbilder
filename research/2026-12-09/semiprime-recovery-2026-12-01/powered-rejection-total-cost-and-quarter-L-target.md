# Powered rejection: total cost and the quarter-L target

The target remains expected total bit work
\[
 L_N[1/4,O(1)]=\exp(O(Q_N)),\qquad
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4}.
\]
The direct manuscript bound \(N^{1/4}\operatorname{poly}(\log N)\)
has logarithm \(\tfrac14\log N+O(\log\log N)\).
For every fixed constant \(C\), its leading expression divided by
\(\exp(CQ_N)\) is \(\exp((1/4-o(1))\log N)\).
These are comparisons of displayed complexity expressions, not runtime
lower bounds for the manuscript algorithm. A quarter power of N is not
a quarter exponent in L notation.

## Exact rejection accounting, for every power

Use the definitions and proposal in
[the reviewed higher-power argument](local-frequency-higher-powers-and-resonant-rows.md).
Let \(N=pq\), where \(p<q<2p\) are odd primes, and
\(H=\lceil\sqrt N\rceil\). Write
\[
 w_t(h)=A(h/H)^2|B_h|^{2t},\quad
 Z_t=\sum_h w_t(h),\quad
 W_t=\sum_{1<\gcd(h,N)<N}w_t(h).
\]
For any finite integer \(t\ge1\), the proposal and acceptance law gives
unconditional accepted probability \(w_t(h)/(8H)\) at row h.
Thus the acceptance probability is \(Z_t/(8H)\), and the conditional
factor probability at an accepted row is \(W_t/Z_t\). For independent
repetitions with fixed parameters, the expected number of raw proposals
until this readout finds a factor is exactly
\[
 \frac{8H}{Z_t}\frac{Z_t}{W_t}=\frac{8H}{W_t}.
 \tag{1}
\]
If \(W_t=0\), the expectation is infinite.

This identity is stronger for this implementation than an upper bound
on its cost per accepted sample. Since \(|B_h|\le1\) and
\(A(x)\le2e^{-x}\),
\[
 W_t\le4\sum_{k\ge1}e^{-2kp/H}
       +4\sum_{k\ge1}e^{-2kq/H}
 =\frac4{e^{2p/H}-1}+\frac4{e^{2q/H}-1}=O(1).
 \tag{2}
\]
The constant is uniform on these balanced inputs. Consequently this
rejection sampler followed by this gcd readout needs \(\Omega(H)\)
expected proposals for every t, independently of the resonant-row
estimate and independently of V. Even one unit of work per proposal
already exceeds the target. All actual arithmetic work is additional.

Checking the gcd before rejection cannot fix the proposal law either.
In shell \(jH<h\le(j+1)H\), there are at most
\(H/p+H/q+2=O(1)\) proper-gcd rows among H integers. The geometric
mixture over shells therefore proposes such a row with probability
\(O(1/H)\). Changing t or V adaptively before each independent proposal
does not change this bound. The union bound gives success probability
\(O(m/H)\) within m proposals, and hence expected proposal count
\(\Omega(H)\) whenever eventual success occurs with probability one.

## What this does and does not settle

For this sampler, improving conditional purity by a stronger acceptance
filter cannot avoid the raw acquisition cost. Tuning the power beyond
the previously reviewed range is therefore insufficient.

This is not a lower bound on factoring, on every sampler for the
normalized law, on arithmetic performed internally while constructing
a proposal, or on processing several rows together. In particular a
new interval-mass sampler could bypass this proposal-count argument;
its mass queries and navigation would need an independent cost proof.
The target requires a new acquisition mechanism or a readout using
ordinary rows, with all its costs charged.

Status: direct algebraic consequence checked from the displayed proposal
law. On 2026-12-06 the companion thread
`01a21464-91c8-75c0-8de2-0c67f5168ad8` reported reading this note in full
and checking the cited original row weight. Its review confirmed
\(8H/W_t\) expected raw calls and uniform \(W_t=O(1)\) on balanced
inputs for the declared proposal/retention/gcd procedure. This review
does not assert a lower bound for other algorithms. The target is not
proved.
