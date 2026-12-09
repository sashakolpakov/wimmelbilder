# Cold replica lags and Fejér labels under sparse quadratic lifts

Let \(n\) be odd with at least two distinct prime divisors, \(L=\lceil\log_2(2n)\rceil\ge8\), and \(p_{\min}\) its least prime divisor. For a proposed list of \(S\ge1\) terms assume \(p_{\min}>\max((2L)^4,(64S)^2)\). Let \(D_*=p_*^{e_*}\) be the largest whole prime power of \(n\), \(P=n/D_*\), and \(\gamma=(2L)^{-90}\). The native experiment has common unit low \(u\bmod n\) and digits \(J_1,J_2\bmod n\), with a single global normalization of \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), where \(F_n(z)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma z)\) and \(e_d(t)=e^{2\pi i t/d}\). Record the unsquared lag \(W=2(J_1-J_2)\bmod n\). Take an integer power \(m\) in
\[
                   4D_*^2\log(2L)\le m\le8D_*^2\log(2L).
\]
The interval includes a power of two.

A proposed lift draws \(x\in(\mathbb Z/n)^r\) with nonnegative density given by a nonzero sum of \(S\) affine quadratic phases \(c_j e_n(P_j(x))\), normalized on the full space, and reads an affine quadratic \(Q(x)\bmod n\). Both rank and coefficients may depend on the input and the requested observation. For every such fixed lift, the total variation distance between \(Q(x)\) and \(W\) is at least \(\gamma\). At the cofactor band below, even the laws of one Fejér label differ by at least \(\gamma/3\) when \(B\ge\max(64S,16384/\gamma)\). Both conclusions have all-low versions under the stronger roughness assumption at the end.

## The zero and cofactor atoms

At every whole power \(D\parallel n\), the native local digits disagree with probability at most \(1024\exp(-m/D^2)\) by the reference-weight estimate. Since \(D\le D_*\), this is at most \(1024(2L)^{-4}\le1/(8L)\). A union bound over fewer than \(L\) components gives \(\Pr(W=0)\ge7/8\). The oriented adjacent switch at \(D_*\) gives \(\Pr(W=P)\ge\gamma\) throughout the stated power interval. The first conclusion uses the disagreement bound also at \(D_*\). [Local disagreement, Eq. (11), and the heavy cofactor theorem](heavy-cofactors-in-globally-normalized-same-low-replicas.md#disagreement-after-global-low-tilting)

Use the uniform probability measure on the lift space. After normalizing, absorbing constants, symmetrizing modulo \(n\) and grouping equal matrix/linear-row pairs, write its density as \(g=\sum_j a_j\chi_j\), with distinct shapes \(\chi_j(x)=e_n(x^\mathsf T M_jx+\ell_j^\mathsf T x)\). Distinct shapes have complete inner product of magnitude at most \(1/\sqrt{p_{\min}}\). A nonzero linear difference has zero mean when its quadratic part vanishes. For a nonzero quadratic difference matrix \(M\), squaring the normalized sum and translating by an increment bounds its squared magnitude by \(|\ker M|/n^r\le1/p_{\min}\). Thus the Gram matrix differs from the identity in absolute row-sum norm by less than \(1/64\). Its product with \(a\) has entries \(\mathbb E\,\overline{\chi_j}g\) of magnitude at most one since \(g\ge0\) and \(\mathbb E g=1\). It follows that \(\max_j|a_j|\le2\) and \(g(x)\le2S\). [Full-space Gram bound at arbitrary prime powers](extracting-a-factor-from-an-affine-quadratic-lift-of-a-replica-lag.md#a-matching-pair-for-each-whole-power)

If \(Q\) is nonconstant modulo \(p_*\), its zero set in the uniform input has probability at most \(2/p_*\) by the degree-two polynomial zero bound over the field. Under \(g\) its probability is at most \(4S/p_*\), whereas \(W=0\bmod p_*\) has probability at least \(7/8\). If \(Q\) is constant modulo \(p_*\), it misses one of the residue classes \(0,P\bmod p_*\), which are distinct since \(p_*\nmid P\). Their native probabilities are at least \(7/8,\gamma\), respectively. Either case gives the claimed full-lag distance.

## One Fejér label

For a unit stride \(s\bmod n\) and a dyadic width \(B\ge2\), issue the label \(a\in\{0,\ldots,B-1\}\) from a word \(w\) with probability
\[
           K_B(sw/n-a/B),\qquad
 K_B(t)=\frac1{B^2}\left|\sum_{\ell=0}^{B-1}e^{2\pi i\ell t}\right|^2.
\]
Use this same channel on \(Q(x)\) and on \(W\). The weights sum to one, \(w=0\) issues label zero surely, and a nearest circular label has probability at least \(4/\pi^2\). [Fejér-label law and nearest-label bound](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank)

Let \(v\) be the flattened symmetric matrix and linear row of \(Q\), and \(h=n/\gcd(n,v_1,v_2,\ldots)\). If \(h>1\), every lift label has probability at most
\[
                    2S/B+4S/h+2S/\sqrt{p_{\min}}.                       \tag{1}
\]
Indeed the expansion of \(K_B\) has coefficients \((B-|k|)/B^2\) for \(|k|<B\), each at most \(1/B\) and summing to one. For a fixed shape of \(g\), the frequencies that cancel its nonconstant coefficients require \(ksv\) equal to one prescribed vector, up to a fixed sign. Since \(v\) has additive order \(h\) and \(s\) is a unit, these integers occupy at most one residue class modulo \(h\), with at most \(1+2B/h\) hits. Bound the corresponding complete means by one and all other means by \(1/\sqrt{p_{\min}}\), using the same quadratic estimate. Summing over \(j\) gives (1), including the constant offsets and label phase, which have modulus one. Since \(h\mid n\) and \(h>1\), \(h\ge p_{\min}\). For \(B\ge64S\) the right side is below \(1/8\), while the native zero-label probability is at least \(7/8\).

For \(h=1\) the lift readout is constant, say \(Q(x)=q_0\). Write \(\alpha=s q_0/n\) modulo one and \(\|t\|\) for distance to the nearest integer. If \(K_B(\alpha)<3/4\), the zero label alone gives a distance of at least \(1/8\). Otherwise the sine formula and \(|\sin\pi\alpha|\ge2\|\alpha\|\) give \(\|\alpha\|\le1/(\sqrt3 B)\), also at an integral phase. For \(B\ge64\), every label in
\[
                         \mathcal E=\{a:1/32\le a/B\le9/32\}
\]
has circular distance from \(\alpha\) at least \(1/64\). Its probability is at most \(1024/B^2\), so the entire set has lift mass at most \(1024/B\).

Choose a dyadic band \(X\le P<2X\) and take \(s=\lfloor n/(8X)\rfloor\) if it is a unit. Since \(n/(8X)\ge D_*/8>2\), a nonunit in this choice has a proper gcd with \(n\). Alternatively the dyadic stride \(s=2^{\lfloor\log_2(n/(8X))\rfloor}\) is always a unit on the odd input. Both choices obey \(n/(16X)\le s\le n/(8X)\), hence \(sP/n\in[1/16,1/4)\). For \(B\ge64\) a nearest label to this phase belongs to \(\mathcal E\). Its native probability from the event \(W=P\) gives \(\Pr_{\rm native}(\mathcal E)\ge4\gamma/\pi^2\). With \(B\ge16384/\gamma\), the constant lift has a deficit of at least \((4/\pi^2-1/16)\gamma>\gamma/3\). This completes all cases. The relevant temperature and band are among public dyadic menus, and the argument compares the laws at their correct entry. For the usual width restriction \(B<n\) one takes any width satisfying both inequalities. [Unsquared cofactor band](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-unsquared-label-gives-an-all-input-conditional-receiver)

When \(p_{\min}>(2L)^{128}\) as well, the all-low native law of \(W\) is within \(\tau=(2L)^{-122}\) of its unit-low law at every power. The same distance bound holds after the label channel. The all-low full-lag gap is therefore at least \(\gamma-\tau\), and the single-label gap exceeds \(\gamma/4\). These bounds concern a single normalized nonnegative full-space lift followed by the displayed scalar or label readout. They place no constraint on observation-specific signed evaluations or on implementations that can change the model through additional physical conditioning. [All-low comparison, Eq. (8)](all-low-replicas-and-their-folded-binomial-characteristics.md#uniform-comparison-of-the-lag-marginals)

The cold-atom and single-label tests were developed in discussion with ROOT and the sibling replica reviewers.
