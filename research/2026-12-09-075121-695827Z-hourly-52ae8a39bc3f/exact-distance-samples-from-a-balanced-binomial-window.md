# Exact distance samples from a balanced semiprime window

For an odd squarefree semiprime \(n=pq,\ p<q\), let \(B_n(x)=[n\mid\binom{2x}{x}]\). Suppose a fixed rational \(1<R<3/2\) satisfies \(q/p\le R\). The factors are unknown. One public dyadic prefix has a computable disagreement probability for every shift in an interval whose length is proportional to \(\sqrt n\). This gives an exact sampler for a specified part of the distance law. The algorithm uses integer comparisons, sampling, and arithmetic on the shift. It never evaluates either binomial bit. [Full distance law and factoring reduction](factoring-from-unsigned-lags-of-binomial-divisibility-pairs.md)

Put \(L=\lceil\log_2(n+1)\rceil,\ S=300L+1,\ M=2^{300L}\). Let \(W\) be the largest power of two satisfying \(4R W^2\le9n\), and put \(s_0=\log_2 W\). Then
\[
 \tfrac34\sqrt{n/R}<W\le\tfrac32\sqrt{n/R}\le\tfrac32p,\qquad
 q/(2W)<2R/3.
\]
All claims below hold for \(n\) sufficiently large in terms of \(R\). The bounded remaining inputs can be factored directly.

## The bit is the indicator of one interval

For \(x<W\) neither prime contributes any carry beyond the first position when doubling in its own base, since \(2x<3p<p^2\). If \(x<p\), the two lowest carries occur exactly when \(x\ge(q+1)/2\). For \(p\le x<W\), the residue modulo \(p\) is below \(p/2\). The positive addresses on the prefix are consequently the consecutive integers
\[
 [(q+1)/2,\min(W,p)),\qquad a=\min(W,p)-(q+1)/2 .
\]
Their count \(a\) is positive, and \(a<W/2\). For the upper bound, when \(W\le p\) use \(W\le q\), and when \(W\ge p\) use \(2p-q<W\). For the lower bound let
\[
 c_R=\min\{1-2R/3,\ (2-R)/3\}>0 .
\]
In the first case \(a/W=1-q/(2W)-1/(2W)>1-2R/3-1/(2W)\). In the second \(p/W\ge2/3\) and \(a/W=(p/W)(1-q/(2p))-1/(2W)\ge(2-R)/3-1/(2W)\). Choose the public constant \(\gamma=c_R/2\). Thus \(\gamma W\le a<W/2\).

For any integer \(t\), write \(j=\min(t\bmod W,(-t)\bmod W)\), interpreting residues in \([0,W)\). Translating a cyclic interval of length \(a<W/2\) moves exactly \(2\min(j,a)\) sites into or out of the positive set. Therefore
\[
 \Pr_{x\bmod W}\big[B_n(x)\ne B_n(x-t\bmod W)\big]
      =2\min(j,a)/W.
\]
In particular the probability is \(2j/W\) throughout \(0<j\le\lfloor\gamma W\rfloor\). This conclusion holds without locating the interval endpoints.

## Sampling the exact contribution

Use the same public master-lag proposal as in the full law. Choose \(r\) uniformly in \(0,\ldots,300L\), set \(H=2^r\), draw independent \(u,v\) uniformly below \(H\), and set \(t=(u-v)\bmod M\). At scale \(s_0\), independent uniform translation of the two offsets gives exactly the disagreement probability above. Keep the proposed unsigned master distance \(\min(t,M-t)\) with probability \(2j/W\) if \(0<j\le\lfloor\gamma W\rfloor\), and otherwise discard the proposal. Repeat to acceptance. This samples the full disagreement law conditioned further on the latent scale \(s=s_0\) and on the displayed range of \(j\). The acceptance rule preserves the master-lag weights, including their variation among lifts of a single residue modulo \(W\).

At every \(r\ge s_0\), reduction of \(t\) modulo \(W\) is uniform. The contribution to the acceptance probability conditional on such an \(r\) is \(2K(K+1)/W^2\), with \(K=\lfloor\gamma W\rfloor\). Also \(s_0\le L+1\), so \(r\ge s_0\) with probability at least \(1/2\). The expected work is polynomial in \(L\) for each fixed \(R\). In the original experiment, where \(s\) is uniform too, this exact contribution has probability at least \(c/S\) for a constant \(c>0\) depending only on \(R\). Its fraction of the full law conditioned on disagreement is at least as large, since global acceptance is at most one.

The complementary part of this single scale depends on the interval length. At the antipodal shift its disagreement probability is \(2a/W\). An estimate there with absolute error strictly less than \(1/W\) determines the integer \(a\). If \(W\le p\), test \(q=2(W-a)-1\); if \(W\ge p\), then \(2p-q=2a+1\), so test the positive root of \(2p^2-(2a+1)p-n=0\). Integer root tests and division verify the correct branch. The exact sampler above needs only the linear part of the probability curve. Sampling the remaining scales with the correct weights remains open at the all-input target cost.

There is also an approximate sampler for the entire single-scale disagreement law. Keep the same public scale chosen with the fixed bound \(R\), and put \(g=\lfloor\sqrt n\rfloor\). Replace \(a\) in the full acceptance probability \(2\min(j,a)/W\) by \(\tilde a=\min(W,g)-\lfloor(g+1)/2\rfloor\), clipped to \([\gamma W,W/2]\). Since \(p\le\sqrt n\le q\), the Lipschitz bound for the minimum gives
\[
 |a-\tilde a|\le (\sqrt n-p)+(q-\sqrt n)/2+2
            =O\big(\sqrt n\,(q/p-1)+1\big).
\]
Clipping can only improve this bound. On the same proposal the two acceptance probabilities differ uniformly by at most \(2|a-\tilde a|/W\). Both have mean bounded below in terms of \(R\) by the preceding short-shift calculation. Dividing the two unnormalized measures by their masses gives total variation \(O_R(q/p-1+n^{-1/2})\), also after folding the lag. This supplies inverse-polynomial accuracy at this scale when the actual prime ratio is correspondingly close to one. It leaves the other hidden scales to be sampled.
