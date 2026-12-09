# Sharp joint-event bounds from stratified matching counts

Let \(A\) be a finite public stratum of a reference draw. Let \(F\) be an event, \(C\) a nonnegative integer witness count, and \(E=F\cap\{C>0\}\). All probabilities and moments refer to the same original reference law. The sharpness statements vary the joint law holding the specified summaries fixed. Atoms can be split by adding an independent uniform variable when constructing extremizers.

## What two conditional moments determine

Write \(\pi_a=\Pr(A=a)\), \(q_a=\Pr(F\mid A=a)\), \(b_a=\Pr(C>0\mid A=a)\). The sharp lower bound given these marginals is
\[
       \Pr(E)\ \ge\ \sum_a\pi_a(q_a+b_a-1)_+ .
\]
In each stratum put as much of \(F\) as possible on the zero-count records. This attains the bound.

If the count marginal is given by the first two conditional moments \(\mu_a,\nu_a\) only, put \(B_a=0\) when \(\mu_a=0\). Otherwise let \(j=\lfloor\nu_a/\mu_a\rfloor\ge1\) and set
\[
       B_a=\frac{(2j+1)\mu_a-\nu_a}{j(j+1)}.
\]
For every integer \(c\ge0\),
\[
       \mathbf 1_{c>0}\ge\frac{c(2j+1-c)}{j(j+1)} .
\]
For positive \(c\) this is the inequality \((c-j)(c-j-1)\ge0\), with equality at \(j,j+1\). Thus \(b_a\ge B_a\). The probabilities
\[
  p_j=\frac{(j+1)\mu_a-\nu_a}{j},\qquad
  p_{j+1}=\frac{\nu_a-j\mu_a}{j+1},\qquad p_0=1-p_j-p_{j+1}
\]
are nonnegative, since \(p_j+p_{j+1}=B_a\le b_a\le1\) for any feasible input moments. They have the stated moments and attain \(B_a\). If a cap \(C\le K\) is given, then \(j\le K\) and the \(j+1\) mass is zero when \(j=K\). Consequently \(\sum_a\pi_a(q_a+B_a-1)_+\) is sharp. For \(R=\nu_a/\mu_a\), the improvement over \(\mu_a^2/\nu_a\) is \(\mu_a(R-j)(j+1-R)/(j(j+1)R)\), positive when \(R\) is nonintegral. Even exactly known conditional marginals and count moments can be compatible with zero overlap.

## Combining stratified marginals with a weighted joint estimate

Suppose the conditional distribution of a nonnegative finite-support score \(W\) on \(\{C>0\}\) is specified *with its mass* \(b_a\), and the marginal gate probabilities \(q_a\) are specified. Suppose there is also a certified weighted signal \(\ell\le\mathbb E[W\mathbf1_E]\). Take \(W=0\) off \(\{C>0\}\). For each stratum put the score on its positive-count records in decreasing order, writing this rearrangement as \(w_a(u)\) on \([0,b_a)\). Set
\[
  r_a=(q_a+b_a-1)_+,\qquad s_a=\min(q_a,b_a),\qquad
  m_0=\sum_a\pi_a r_a,\qquad L_0=\sum_a\pi_a\int_0^{r_a}w_a(u)\,du.
\]
Define the finite measure \(\Lambda\) by summing the weighted score histograms only on ranks \([r_a,s_a)\), that is,
\[
    \Lambda(D)=\sum_a\pi_a\int_{r_a}^{s_a}\mathbf 1_{w_a(u)\in D}\,du.
\]
Then the sharp lower bound under these summaries is
\[
   \Pr(E)\ \ge\ m_0+\max\left\{0,\ \sup_{v>0}
     \frac{\ell-L_0-\int(w-v)_+\,d\Lambda(w)}{v}\right\}.       \tag{1}
\]

Indeed if \(m_a=\Pr(E\mid A=a)\) then necessarily \(r_a\le m_a\le s_a\). For that local mass the greatest weighted signal comes from the top \(m_a\) scores, since exchanging an included lower score for an excluded higher one increases the signal. Therefore the actual total signal is at most \(L_0\) plus the integral of scores selected from \(\Lambda\) with mass \(\Pr(E)-m_0\). Bounding \(w\le v+(w-v)_+\) for the selected scores gives (1).

To attain (1), put the baseline gate mass on the top \(r_a\) scores locally. If \(\ell\le L_0\), this suffices. Otherwise the largest remaining scores in \(\Lambda\) are taken globally until their integral is \(\ell-L_0\). This is feasible whenever the summaries are feasible. Take the required fraction of the last atom and use its positive score as \(v\) in (1). The selected scores are local initial segments of \([r_a,s_a)\), with any needed splitting at the tied boundary. Thus the resulting local overlap masses are attainable. Put the remaining \(q_a-m_a\) gate mass on zero-count records, which have capacity \(1-b_a\) by \(m_a\ge r_a\). The inequality at the threshold is an equality for this construction. The result also covers \(\Lambda=0\), when feasibility forces \(\ell\le L_0\).

For example, consider two equally frequent strata with \(b_a=1/2\) in each, \(q_a=1/5,4/5\), and all positive-count scores respectively \(10,1\). A certified signal \(\ell=13/20\) forces overlap at least \(1/5\). The baseline from the marginals is \(3/20\), carrying the same amount of score. The additional \(1/2\) of score can first be filled at score \(10\), using mass \(1/20\); the available mass there is \(1/10\). Using just the unstratified score distribution would give \(13/200\), and using just the stratified marginals would give \(3/20\).

## Scope for the original source

The use of weighted overlap follows the same-record emphasis in the [equal-parent collision note](../../morerumor/BALANCED_OVERLAP_MOMENTS.md). Here it is an optimization over known probability summaries, with no synchronized counting or sampling operation assumed. The [prior weighted-joint certificate](weighted-joint-event-certificates-2026-12-05.md) can furnish the input \(\ell\) if its checked hypotheses are available. For the [original factoring reference law](variable-gap-positive-word-menu-2026-12-04/actual-positive-word-source-and-complete-quarter-menu.md), take the gate to include endpoint validity and the required saved-root condition, and let \(C\) count matching catalogue entries. The summaries must be computed under that same law, including the original public-lift randomness and the mass of missing endpoints. None of the needed conditional histograms, gate estimates, or weighted signal is acquired here. The all-input \(L_N[1/4]\) question remains open.
