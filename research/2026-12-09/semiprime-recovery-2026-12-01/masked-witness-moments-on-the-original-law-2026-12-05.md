# Joint-event bounds from masked witness moments

Let \(C\) be a nonnegative integer witness count on one draw of a probability law and let \(F\) be a gate on that same draw. Put \(E=F\cap\{C>0\}\). Suppose a nonnegative mask \(K\) has a certified one-sided error
\[
                       \mathbf 1_F\le K\le\mathbf 1_F+\epsilon .
\]
The moments below all use the original law. The mask may depend on the count. A randomized mask can instead use its conditional mean given the full original record, provided that mean satisfies the displayed inequalities. The bounds use the fact that false mask weight contributes to both the first and the second moments. [Equal-parent masked moments](../../morerumor/BALANCED_OVERLAP_MOMENTS.md) · [Earlier weighted event certificates](weighted-joint-event-certificates-2026-12-05.md)

## Removing paired leakage

Write \(A=\mathbb EC\), \(L=\mathbb E[KC]\), \(H=\mathbb E[KC^2]\), \(s=\Pr(C>0)\), and \(M=1+\epsilon\). Assume these moments are finite. If \(L=0\), then \(\Pr(E)=0\), because \(KC\ge1\) on \(E\). Otherwise \(H\ge L>0\). Let \(b=\mathbb E[KC\mathbf 1_{F^c}]\) and \(d=\mathbb E[KC^2\mathbf 1_{F^c}]\). The false numerators satisfy
\[
 b\le B:=\epsilon(MA-L),\qquad d\ge b,\qquad b^2\le\epsilon s\,d.
\]
For the first inequality, \(b\le\epsilon(A-\mathbb E[C\mathbf1_F])\) and \(L-b\le M\mathbb E[C\mathbf1_F]\). Substitution gives \((M-\epsilon)b\le\epsilon(MA-L)\), and \(M-\epsilon=1\). The inequality \(d\ge b\) uses \(C^2\ge C\). The last one is weighted Cauchy–Schwarz on \(F^c\cap\{C>0\}\), where the integral of \(K\) is at most \(\epsilon s\).

For any actual \(b<L\), the same weighted Cauchy–Schwarz on \(E\) gives
\[
              \Pr(E)\ge\frac{(L-b)^2}{M(H-d)}.                   \tag{1}
\]
In particular, if \(B<L\),
\[
              \Pr(E)\ge\frac{(L-B)^2}{M(H-B)}.                   \tag{2}
\]
Indeed \((L-b)^2/(H-b)\) decreases for \(0\le b<L\) because its derivative has the sign of \(L+b-2H\), and \(H\ge L\). Subtracting the same upper budget from the second moment as from the first in (2) is justified by this monotonicity and the lower bound on the actual false second moment. It strengthens an estimate retaining \(H\) in the denominator when \(0<B<L\).

If \(s\) is also known, let \(\eta=\epsilon s\). For \(\eta>0\) define \(g(b)=\max(b,b^2/\eta)\). The best lower envelope of \((L-b)^2/[M(H-g(b))]\) subject to the upper leakage budget and its positive domain is obtained at
\[
                 \beta=\min(B,\eta H/L)
\]
when \(\beta<L\). Thus one can replace (2) by
\[
                 \frac{(L-\beta)^2}{M(H-g(\beta))}.               \tag{3}
\]
To check the minimization, the ratio decreases up to \(b=\eta\) in the linear branch. In the quadratic branch the derivative for \(b<L\) and positive denominator has the sign of \(Lb/\eta-H\). The turning point \(\eta H/L\) is at least \(\eta\). If \(\beta<L\) then the denominator is positive. The actual case \(b=L\) is excluded either by \(B<L\) or by \(\eta H/L<L\), since \(b^2\le\eta d\le\eta H\). If \(\beta\ge L\), use zero from this envelope. If \(\eta=0\), there is no false witness weight and (1) gives \(L^2/(MH)\). A separate direct bound, valid whenever \(H>0\), is
\[
                 \Pr(E)\ge (L^2/H-\epsilon s)_+ .                \tag{4}
\]
It follows from \(L^2\le H\mathbb E[K\mathbf1_{\{C>0\}}]\) and the upper mask bound. One may take the greatest applicable bound.

The integer count allows an additional discrete estimate with just \(A,L,H\). If \(B<L\), set \(L_*=L-B\), \(H_*=H-B\), and \(j=\lfloor H_*/L_*\rfloor\ge1\). Then
\[
              \Pr(E)\ge
                \frac{(2j+1)L_*-H_*}{M j(j+1)} .                \tag{5}
\]
For an integer \(c>0\), the inequality \((c-j)(c-j-1)\ge0\) bounds \((2j+1)c-c^2\) above by \(j(j+1)\). Integrate it with weight \(K\) on \(E\). The resulting numerator is \((2j+1)(L-b)-(H-d)\), bounded below by \((2j+1)L-H-2jB\). This is the numerator of (5). The rounding refinement agrees with (2) at integral \(H_*/L_*\) and is strictly stronger at nonintegral ratios. The bound is the two-moment integer-count inequality applied after accounting for paired leakage. [Earlier integer-count bound](stratified-joint-event-sharp-bounds-2026-12-05.md)

## Sharp use of available summaries

With the full histogram \(p_c=\Pr(C=c)\), \(m_c=\mathbb E[K\mathbf1_{\{C=c\}}]\), the sharp lower bound is
\[
                  \sum_{c>0}(m_c-\epsilon p_c)_+ .              \tag{6}
\]
In each bin \(m_c\) lies between its gate mass \(f_c\) and \(f_c+\epsilon p_c\). To attain (6) among compatible laws, split each bin into gate mass \((m_c-\epsilon p_c)_+\) and its complement. Add a constant mask slack in that bin to match \(m_c\). The required slack is in \([0,\epsilon]\) because the histogram is feasible. Equivalently, choose the indicator of the positive excess bins as a weight in the expectation of \(K-\epsilon\), using zero weight for the zero-count bin.

If only \(A,L,H\) and an integer cap \(C\le U\) are known, their exact sharp lower bound is a finite linear program. For each \(0\le c\le U\) use unknown bin mass \(p_c\), gate mass \(f_c\), and expected mask slack \(u_c\) in the bin. Minimize \(\sum_{c>0}f_c\) with
\[
\begin{gathered}
  0\le f_c\le p_c,\qquad 0\le u_c\le\epsilon p_c,\qquad
  \sum_c p_c=1,\qquad\sum_c c p_c=A,\\
  \sum_c c(f_c+u_c)=L,\qquad\sum_c c^2(f_c+u_c)=H .
\end{gathered}
Every feasible point is realized by the same bin splitting, using constant slack \(u_c/p_c\) when \(p_c>0\). Thus the program is sharp for compatible probability laws, including when the original law has no further available information on its dependence. If \(s\) is known as well, add \(\sum_{c>0}p_c=s\). For rational data the explicit program has polynomial bit cost in the numerical cap and the written data. These are computations on supplied moments and histograms. They do not acquire those summaries.

For the outstanding matching question, take the count and saved-root gate on the same original draw, including the public lift randomness. A certified mask and corresponding moments or histogram would turn the above estimates into a lower bound, with the rarity of the counted records included. The existing listing results concern individual supplied records and do not provide the mask or the weighted moments of that law. The quarter-scale same-draw estimate remains open. [Original probability requirement](interruption-recovery-and-joint-bound-status-2026-12-05.md#what-the-probability-work-still-needs)
