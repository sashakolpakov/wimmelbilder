# A single cosine approximates the prescribed padded reading

Fix one favorable channel of the [general-input bin-one experiment](one-balanced-fourier-reading-for-general-inputs.md). The padded length is \(M=tN=PQ\), the hidden period is \(P\), and \(Q=N/s\) is the cofactor. Suppose \(P\ge10^8\). Within the original admissible width range, use
\[
  0.98995\le\alpha=W/P\le0.99 .
\]
One such width is included by augmenting the public schedule with integer widths starting at 2 and stepping by \(W\mapsto\max(W+1,\lfloor(1+1/50000)W\rfloor)\). The first width reaching \(0.98995P\) is at most \(0.99P\) here. There are \(O(\log M)\) trials with a fixed absolute constant. The trial list uses no hidden period. This narrower part of the admissible range need not occur on the original one-percent mesh.

Let \(B\) be an odd auxiliary prime with \(B\nmid N\). If the fixed setup supplies the folded class \(\{\pm r\}=\{\pm Q\bmod B\}\), use either representative and the following mean for the response:
\[
 h(0)=1,\qquad h(v)=(1-D)\cos(2\pi rv/B)\quad (v\ne0),\qquad D=0.0108 .
\]
For uniform \(v\bmod B\) its mean absolute error against the actual individual-channel reading is below \(0.009975\). The same width, channel and scale work across the grids. The guarantee concerns the average over the prescribed numerators, as in the reduction.

## Mass of the fundamental harmonic

Write \(f_j=|D_W(j/P-1/W)|^2\), with \(D_W(u)=W^{-1}\sum_{b=0}^{W-1}\exp(2\pi ibu)\). The full uniform-grid posterior \(\nu(j)=\alpha f_j\) has total mass one. Take centered representatives \(j\bmod P\), choosing either representative at an even endpoint. Set \(a=\nu(1)\). The sine quotient gives
\[
 a\ge\alpha [1-\pi^2(1-\alpha)^2/6]^2>0.98962 .
\]
Write \(\mu\) for the actual posterior at bin one. If \(t=1\), its prior is uniform on the units of the odd period. Since 1 survives this restriction, \(\mu(j\ne1)\le(1-a)/a<0.01049\).

If \(t\ge2\), the individual favorable channel has prior supported on odd \(j\), with each atom at most twice the mass at 1. Consequently \(\mu(j)\le 2\nu(j)/a\). To use the odd support, compute the mean of \((-1)^j\) under \(\nu\). The Fejér expansion has exactly two surviving differences at the half-period, both of magnitude \(P/2<W\). Hence
\[
 \nu(j\text{ odd})
 =\tfrac12-(1-1/(2\alpha))\cos(\pi/\alpha)
 \le\tfrac32-1/(2\cdot 0.99).
\]
The posterior odds outside 1 are at most \(2[\nu(j\text{ odd})-a]/a<0.010771\). In both cases \(\lambda=\mu-(1-D)\delta_1\) is a nonnegative measure of total mass \(D\), where \(\delta_1\) denotes unit mass at 1. This calculation holds for the favorable individual mask even if its spectrum is unknown; the [complementary-channel bounds](balanced-one-bin-readings-for-all-semiprime-ratios.md) give the required prior inequality.

## Grid average and physical-lag rounding

The actual reading has mean \(m(v)=\mathbb E_\mu\cos(2\pi c_vj/P)\), where \(c_v=\operatorname{round}(Mv/B)\). Replacing the physical phase by \(2\pi Qvj/B\) changes the mean by at most \(\pi\mathbb E_\mu|j|/P\). For \(|j|\ge3\), the circular distance from \(j\) to \(1/\alpha\) is at least \(|j|-1/\alpha\ge |j|/2\). The sine quotient gives \(\nu(j)\le2/j^2\), so \(\mathbb E_\nu|j|\le6+4\log P\). Using \(\mu\le2\nu/a\) in both cases gives a rounding allowance less than \(0.0000051\).

At \(v=0\) there is no error. At each nonzero \(v\), after the phase replacement the discrepancy is the cosine integral against \(\lambda\). For \(B\le13\), the mean absolute discrepancy is at most \(D(1-1/B)\). Including rounding gives at most \(0.0108\cdot12/13+0.0000051<0.009975\).

For \(B\ge17\) and \(B\nmid j\), orthogonality and Cauchy–Schwarz bound the grid average of the absolute cosine by \(1/\sqrt2\). Indices divisible by \(B\) have weight at most \(0.0768/B\) under \(\lambda\). To verify this, \(j=0\) has zero Fejér likelihood. For \(|j|\ge17\), bound \(|\sin(\pi(\alpha j-1))|\) in the numerator by \(\min(1,\pi(1-\alpha)|j|)\). The circular distance bound in the denominator gives
\[
 \mu(j)\le
 \frac{\min\{\pi^2(1-\alpha)^2,\,1/j^2\}}
 {2a\alpha (1-1/(\alpha |j|))^2}
 \le 0.60\min\{0.032^2,\,1/j^2\}.
\]
For positive multiples \(j=Bk\), sum the decreasing envelope by integrating from zero to infinity, and double for negative multiples. The resulting bound is \(4\cdot0.60\cdot0.032/B\). It also applies to \(\lambda\le\mu\). The total grid mean absolute error for \(B\ge17\) is therefore at most
\[
 \frac{D}{\sqrt2}+
 (1-1/\sqrt2)\frac{0.0768}{17}+0.0000051 <0.008966 .
\]
Evaluation of the cosine to a dyadic mean within \(10^{-5}\) leaves both bounds below \(0.01\). Modular reduction of \(rv\) and ordinary fixed-precision trigonometric evaluation take polynomial bit work in \(\log B\). A bounded binary response with this dyadic mean uses fresh fair bits. There is no postselection loop in this response.

## How many coordinates preserve the candidate profiles?

For a prime \(B\ge5\) there are \(K=(B-1)/2\) candidate profiles, one per nonzero residue up to sign. Put \(a=0.9892\), so \(h_r(v)=a\cos(2\pi rv/B)+(1-a)1_{\{v=0\}}\). For two distinct profiles the mean squared distance \(B^{-1}\sum_v |h_r(v)-h_s(v)|^2\) is exactly \(a^2\). The common correction at zero cancels. The two cosines each have mean square \(1/2\) and their inner product is zero.

Choose \(m\) independent uniform labels \(v_i\bmod B\) once and map each profile to \(m^{-1/2}(h_r(v_i))_{i=1}^m\). For a fixed pair, the squared coordinate difference divided by \(a^2\), before the \(m^{-1/2}\) scaling, lies in \([0,4]\) and has expectation one. Hoeffding's inequality and a union bound over unordered pairs give
\[
 \Pr\!\left(\text{some squared distance differs from }a^2
      \text{ by more than }a^2/2\right)
 \le K(K-1)e^{-m/32}.
\]
Thus \(m=\lceil32\log(K(K-1)/\eta)\rceil\) labels suffice with confidence \(1-\eta\), for \(0<\eta<1\). The dependence on \(B\) is optimal for this geometric requirement at fixed confidence. In any Euclidean image satisfying these distance bounds, translate one point to the origin. All points then lie within radius \(R=a\sqrt{3/2}\), and their separation is at least \(b=a/\sqrt2\). Disjoint open balls of radius \(b/2\) give \(K\le(1+2R/b)^m=(1+2\sqrt3)^m\).

The same labels separate the exact means of any one favorable signal fixed before the labels are drawn. Let \(g(v)\) be its mean and \(r_*\) its true class. The expected sampled mean of \(|g-h_{r_*}|\) is below \(0.009975\). By Markov's inequality it is below \(0.1\) except with probability at most \(0.09975\). On the pair-distance event above, any two candidates have sampled mean absolute distance at least \(a/4\), since their sampled mean squared distance is at least \(a^2/2\) and every coordinate difference has magnitude at most \(2a\). Both sampled means here are averages on the unscaled labels. Thus with probability at least \(0.90025-\eta\), the correct candidate has sampled mean absolute distance below \(0.1\) from \(g\), and each other candidate has distance above \(a/4-0.1=0.1473\). This assertion is per fixed signal; it does not quantify simultaneously over signals chosen after inspecting the labels.

This quantifies the geometry behind the [existing random-lag score bound](balanced-one-bin-readings-for-all-semiprime-ratios.md). Drawing the labels and evaluating the map on a specified candidate are inexpensive. Evaluating the corresponding coordinates of \(g\) would require access to the signal's conditional means. The projection supplies no observations of those means.

## What is actually available

For \(B=5\), the [one-fixed-column setup](one-fixed-column-with-a-calibrated-conductor.md) at the unit 5 has an event of probability at least \(3/(64n)\), \(n=\lceil\log_2(N+1)\rceil\), on each residual input with \(5\nmid N\). On that event its fixed signed signal has \(1<s\le\sqrt N\) and its declaration gives the correct folded class of \(Q=N/s\bmod5\). On the compatible padding, width and favorable channel, the response above therefore achieves the required modulus-five accuracy for this setup, including for composite \(s\) and nontrivial padding. The setup has polynomial expected cost and does not identify its good event. Its declarations on other setups can be wrong.

The numerical success guarantee for this one grid also has a blind benchmark. Let \(G\) be the suitable-conductor event in the [original setup](one-balanced-fourier-reading-for-general-inputs.md). It has probability at least \(3/(32n)\). Conditional on any setup in \(G\), an independent fair guess between the two folded classes modulo five is correct with probability \(1/2\). Keeping that guess for the entire trial therefore gives \(\Pr(G\ \text{and a correct guess})\ge 3/(64n)\). The fixed-column construction gives an algebraic reason for its declaration on its good event. Its numerical lower bound alone establishes no predictive advantage on a given fixed signal.

Redrawing a fair class for each response has a different consequence. The conditional mean of those responses is the midpoint of the two cosine profiles. Their uniform five-point mean absolute distance is \(0.9892(2\sqrt5/5)>0.88476\), since they agree at zero and differ by \(0.9892\sqrt5/2\) at each other point. The true favorable mean lies within \(0.009975\) of the correct profile, so its distance from the midpoint exceeds \(0.4324\) before numerical rounding. Repeating these draws estimates the midpoint ever more accurately.

For larger \(B\), the analytic estimate still applies if the corresponding residue pair is obtained. The one-column setup supplies a single quadratic sign, which does not specify an arbitrary folded residue at these primes. The missing result is a target-cost source of informative classes, or equivalent responses, across sufficiently many grids. This calculation proves neither that source nor the all-input factoring bound.
