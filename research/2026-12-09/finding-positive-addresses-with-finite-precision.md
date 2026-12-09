# Finding a positive address from finite-precision product sums

Let \(w_x\) be real weights on \(d\)-bit addresses, \(A=\sum_x|w_x|\), and \(S=\sum_x w_x\). A query assigns a pair of nonzero signed integer weights to each digit and requests a bit about
\[
 F(v)=\sum_x w_x\prod_i v_i(x_i).
\]
The task is to return an address \(y\) with \(w_y>0\). The results below concern access to this whole sum. Evaluating a single entry is a different input operation.

* With \(S>0\), an exact sign oracle, and a known bound on the total absolute weight after integer denominator clearing, **\(d\) queries suffice deterministically**. This worst-case query count is sharp.
* With \(S\ge0\) and \(A>0\), **\(O(d)\) expected queries suffice without a coefficient-height bound**. A bit with a one-sided additive error allowance of \(2^{-O(d)}\) at the scale \(A\prod_i\|v_i\|_\infty\) suffices. The algorithm verifies its witness with the same oracle.
* For polynomially many queries, **\(\Omega(d)\) normalized precision bits are necessary** for a guarantee against every permitted response rule, even for weights in \(\{-1,1\}\). The necessary and sufficient precision bounds agree in asymptotic order.

Assume \(d\ge1\). For \(d=0\) there is only one address.

## One comparison per digit with known positive total

After clearing a common positive denominator, let \(H\) bound the absolute mass of the integer weights and choose an integer \(B>H\). Maintain a prefix of strictly positive total. Assign a multiplier \(B\) to matches and one to mismatches at earlier positions. At the next digit assign \(+1\) to zero and \(-1\) to one. Give every subsequent digit unit weights.

For a prefix of length \(k\), division by \(B^k\) gives the difference of its two child masses plus an off-prefix term of magnitude at most \(H/B<1\). Every nonzero integer child difference has the correct sign. When the difference is zero, both children have half of the strictly positive parent mass. Taking the zero child on a positive response and the one child otherwise preserves positivity in every case. After \(d\) queries the prefix is the desired address. A positive singleton can occupy any of \(2^d\) addresses, so a binary decision tree of smaller worst-case depth cannot always recover it.

## Precision guarantee for real weights

The following two implications specify the bit returned by the oracle.

\[
 \mathrm{YES}\ \Longrightarrow\ F(v)>0,\qquad
 F(v)>\varepsilon A\prod_i\|v_i\|_\infty\ \Longrightarrow\ \mathrm{YES}.
\]

The answer within the intervening positive range can depend on previous queries. The scale \(A\) is used for analysis, and the algorithm does not need to know it. A certified interval enclosure can implement the bit by reporting YES when its lower endpoint is positive, provided its width meets the displayed allowance. Multiplying an entire digit pair by a positive constant rescales the signal and its allowance equally. We therefore describe queries with normalized rational pairs and clear their denominators for the actual requests.

Write \(B=2^{142d+4}\) and take \(\varepsilon=1/B\). These constants simplify the proof.

### A random tilt with appreciable signed mass

Take \(q=2^s\) between \(128d\) and \(256d\). Draw each \(r_i\) independently from \(\{1+j/q:1\le j\le q\}\), and set \(u_i=(1,r_i)/3\). Write \(T_i\) for the contraction using \(u_1,\ldots,u_i\) and unit weights thereafter. Then \(T_0=S\).

Consider successively contracting the **unscaled** pairs \((1,r_i)\), keeping all later digits as free indices. Let \(U,V\) be the two slices at the current digit, \(M=\max(\|U\|_\infty,\|V\|_\infty)>0\), and \(L=\|U+r_iV\|_\infty/M\). For \(0<t\le1/4\),
\[
 \Pr(L<t\mid U,V)\le 8t+1/q .
\]
If \(\|V\|_\infty<M/4\), the new norm is at least \(M-2\|V\|_\infty>M/2\). Otherwise a coordinate with \(|V|\ge M/4\) confines all bad \(r_i\) to an interval of length at most \(8t\). The grid supplies the \(1/q\) endpoint term.

Put \(Z=\min(s,\lceil\max(0,-\log_2 L)\rceil)\), assigning \(s\) when \(L=0\). Once \(M=0\), set subsequent \(Z\)'s to zero. Summing the bounds for \(\Pr(Z>n)\) over \(0\le n<s\) gives \(\mathbb E Z\le16+s/q\le17\), using the trivial bound at \(n=0,1\). Markov's inequality gives \(\Pr(\sum_i Z_i>136d)\le1/8\). Separately, the probability of any step with \(M>0\) and \(L<1/q\) is at most \(9d/q\). Outside both events, \(L\ge2^{-Z}\) at every step. Starting from \(\|w\|_\infty\ge A/2^d\) and restoring the factor \(3^{-d}\) proves
\[
 |T_d|\ge A\,2^{-139d}
\]
with probability at least \(3/4\). This estimate applies to arbitrary real weights, including near cancellations.

### Choosing a positive product of digit weights

Query both signs of \(T_d\) as needed. If neither is certified, decline this trial. If positive, keep \(b(x)=\prod_i u_i(x_i)\). If negative, examine the positions backwards. Query \(T_{i-1}-T_i/2\) via the single product with factors \(u_j\) for \(j<i\), \(1-u_i/2\) at \(i\), and one thereafter. On YES, keep the **different** product \(b=(\prod_{j<i}u_j)(1-u_i)\), of signed mass \(T_{i-1}-T_i\). On NO, continue to the preceding position. Decline the trial if all backwards tests fail.

On the seed event just proved, after \(j\) backwards NO responses,
\[
 -T_{d-j}\ge2^{-j}|T_d|-2\varepsilon A ,
\]
since each NO gives \(T_{i-1}\le T_i/2+\varepsilon A\). As \(T_0\ge0\), a YES must occur on a good negative seed. It implies \(T_{i-1}-T_i>|T_i|/2\). In either successful sign case the selected \(b\) has \(0<b(x)\le1\), and on a good seed its signed mass satisfies \(m\ge A2^{-140d}-\varepsilon A\).

### Descent and sound verification

Use the selected tilt throughout descent. At earlier positions give a prefix match multiplier one and a mismatch multiplier \(1/B\). At the next position take the zero-minus-one contrast. Each normalized digit factor has magnitude at most one. The scaled reading differs from the true tilted child difference by at most \(A/B\). A YES certifies positivity of the reading, and a NO implies it is at most \(\varepsilon A\). Therefore, from a parent of tilted mass \(p\), the selected child has mass at least \((p-A/B-\varepsilon A)/2\).

On a good seed, iteration gives
\[
 w_y b(y)\ \ge\ m/2^d-(A/B+\varepsilon A)
 \ \ge\ A2^{-141d}-3A/B .
\]
This exceeds \(3A/B\), so the original \(w_y\) does too. To verify \(y\), use the \(d+1\) interlaced sign tests for its singleton prefix, with the same \(B\). Each normalized test has all match factors one and mismatch factors of magnitude at most \(1/B\). Its value differs from \(w_y\) by at most \(A/B\), so a good trial forces YES on every test. Conversely, the positive interpolation weights express \(w_y\) as a convex combination of the actual test values. All YES responses imply \(w_y>0\) on **every** trial, even if the random seed was poor or the selected tilt was weak. [Interlaced sign tests and proof](exact-prefix-signs-from-nonzero-digit-weights.md)

One trial uses at most \(3d+3\) oracle calls. On a nonzero source with \(S\ge0\), fresh seeds give expected at most \(4/3\) trials to a certified witness. If zero sources are also allowed, cap the run at \(\lceil\log_4(1/\eta)\rceil\) trials. An identically zero source always declines, and the probability of an empty report on a nonzero source is at most \(\eta\). These statements require the two oracle implications on every query. No independence of its choices in the error range is needed.

The rational digit pairs have nonzero entries. Positive denominator clearing gives integers of \(O(d+\log(d+1))\) bits per entry, including the grid, the backwards comparison, the large prefix weights, and verification. A full explicit query uses \(O(d^2)\) bits. The precision parameter costs \(142d+4\) binary places relative to the specified scale. Runtime includes the cost of attaining that accuracy on the **combined** marked sum.

## Precision lower bound

Let \(s\) be uniform over the \(2^d-1\) nonzero binary masks, and let \(\sigma\) be an independent fair sign. Give address \(x\) weight \(\sigma(-1)^{s\cdot x}\). Every such population has total zero and absolute mass \(2^d\). For a query with real digit pairs \((a_i,b_i)\), its response before thresholding is
\[
 F_{\sigma,s}=\sigma\prod_i(a_i+(-1)^{s_i}b_i).
\]
Summing its normalized absolute magnitude over **all** masks, including zero, gives one, since \(|a+b|+|a-b|=2\max(|a|,|b|)\). At most \(1/\varepsilon\) masks can therefore exceed the allowed threshold in absolute value.

Use the permitted oracle which returns YES exactly above its positive threshold. Fix the learner's private seed and follow its all-NO path for at most \(n\) queries. Outside the union of masks exceeding the absolute threshold somewhere on that path, both signs give exactly that transcript. Any reported address has positive weight for exactly one sign. Thus the success probability, averaged over the mask, sign, and seed, is at most
\[
 \tfrac12+\frac{n}{2\varepsilon(2^d-1)}.
\]
Uniform success \(2/3\) requires \(n\ge\varepsilon(2^d-1)/3\). Truncating at twelve times a worst-case expected query bound costs at most \(1/12\) success probability and gives the same lower order for expected queries. Hence polynomial query count requires \(\log_2(1/\varepsilon)\ge d-O(\log d)\).

This lower bound concerns the stated guarantee against all permitted response rules. A source that gives exact signs even deep inside the error range offers a stronger measurement. Neither the lower bound nor the witness algorithm establishes that the arithmetic interval family has a fast implementation of these marked sums. [Arithmetic interval search](semiprime-recovery-2026-12-01/progression-jacobi-interval-search.md#the-interval-theorem-still-missing)
