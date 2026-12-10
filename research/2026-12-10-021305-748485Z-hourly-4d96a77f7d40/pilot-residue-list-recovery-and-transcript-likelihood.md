# Recovering a short list for a pilot residue

Consider one session of the native unit-trial experiment. A caller chooses positive integer generators and requests scales given by signed integer combinations of them. Let \(A_h\) be the matrix of coefficient rows on a stopped word history \(h\), with zero entries in positions of generators yet to be introduced. Define
\[
                 Z(h)=\det(I+2A_h^\top A_h)^{1/4}.
\]
If the caller recovers the hidden pilot residue modulo \(B=\varphi(n)\) in a list of at most \(m\) candidates with constant probability, then \(\mathbb E Z(h)=\Omega(\sqrt{B/m})\), provided the expected number of records is \(o(n^{1/10})\). The implicit constant can depend on the success probability. The statistical estimate allowing \(Z\) here has no prefactor exponential in the number of generators. For any fixed generator bound, \(Z\) is within a constant factor of the fourth-root determinant in the exact sampler's cost. This limits what that cost formula can certify for algorithms that recover the pilot residue. Algorithms that recover a factor by other observations have a different success event. [Exact sampler and coefficient matrix](gram-determinant-costs-for-adaptive-native-pilot-scales.md)

## Comparing a fixed history with independent uniform phases

Use odd \(n\ge3\), positive mesh denominator \(J\), even \(M\asymp n^{3/2}\) with fixed scale bounds, \(N=M^2\), \(P=4M\) and \(q=JPB\). The session retains \(U\) uniform among integers in \([JN,2JN)\). Its four-bit word uses a fresh paired-success count, a fresh rate-\(1/B\) waiting path, and the deadline and half-period tests at the requested scale. Write \(K\) for its visible stopping time. The caller's random tape is independent of the pilot. [Native experiment and single-word comparison](native-unit-trials-and-finite-pilot-factor-recovery.md#uniform-comparison-for-the-native-trial)

The public comparison experiment draws \(v\) uniformly in \([1,2)\), sets \(\tau=\sqrt v/4\), and gives each generator an independent Haar phase on \(\mathbb T=\mathbb R/\mathbb Z\) on first use. The phases persist. At a request with coefficient row \(a^\top\) and vector of phases \(\theta\), draw three normal displacements of mean \((a^\top\theta)\mathbf1\) and covariance \(\Sigma=\tau^2(I_3+\mathbf1\mathbf1^\top)\). From a fresh uniform circle anchor take the four half-period bits before and after successive displacements. All auxiliary randomness is fresh at each request given the phases and \(v\).

Denote the probability of a particular Gaussian word at scalar phase \(x\) by \(p_y(x)\), temporarily fixing \(v\). These probabilities are positive, periodic and smooth. Let \(X\) be the unwrapped triple of displacements. Changing the scalar phase by \(t\) multiplies the Gaussian density by
\[
    \exp\!\left(t\,\mathbf1^\top\Sigma^{-1}(X-x\mathbf1)-I_vt^2/2\right),
             \qquad I_v=\mathbf1^\top\Sigma^{-1}\mathbf1
                       =3/(4\tau^2)\le12 .
\]
The anchor law is unchanged. Condition this identity on the word \(y\) at \(x\) and apply Jensen's inequality to the exponential. The conditional mean of the linear coefficient is \((\log p_y)'(x)\), by differentiation under the normal integral. Hence the log probability at \(x+t\) lies above its tangent at \(x\) minus \(I_v t^2/2\) for all real \(t\).

Fix a caller tape and a finite terminal history \(h\). Its numerical generators, coefficient rows \(a_t^\top\) and words \(y_t\) are then fixed. Write \(d_h\) for the number of generators appearing. The Gaussian likelihood and its public probability at \(v\) are
\[
      L_h(\theta)=\prod_{t\le K}p_{y_t}(a_t^\top\theta),\qquad
      Q_v(h)=\int_{\mathbb T^{d_h}}L_h(\theta)\,d\theta .
\]
The identity for \(Q_v\) follows by preassigning Haar phases in order of first use. It holds even if another path chooses different numerical generators or stops sooner. At a torus maximum \(\theta_*\), the gradient of \(\log L_h\) vanishes. Adding the single-word inequalities gives, with \(H=I_v A_h^\top A_h\),
\[
     L_h(\theta_*+z)\ \ge\ L_h(\theta_*)\exp(-z^\top H z/2)
                           \qquad (z\in\mathbb R^{d_h}).
\]

To integrate this bound, start with independent uniforms on \([-1/2,1/2]\). Replace them, one coordinate at a time, by independent normals of variance \(1/(2\pi)\). With all other coordinates integrated out, the section of \(\exp(-z^\top Hz/2)\) is even. The joint integrand times the densities of those other coordinates is log-concave, so marginalization gives a log-concave section. The section thus decreases with absolute distance from zero. On every symmetric interval the uniform probability is at least the normal probability, since this normal density is at most one. Integration of the level sets of the section shows each replacement can only decrease the expectation. The final Gaussian integral is \(\det(I+H/(2\pi))^{-1/2}\), also for singular \(H\). The initial cube integrates over one full period. [Prékopa, *On logarithmic concave measures and functions*, Theorem 6](https://rutcor.rutgers.edu/Prekopa/pdf/SCIENT2.pdf#page=8)

It follows that
\[
  \sup_\theta L_h(\theta)
     \le Q_v(h)\sqrt{\det(I+I_v A_h^\top A_h/(2\pi))}
     \le Q_v(h)\,Z(h)^2 .                                             \tag{1}
\]
The empty history satisfies (1) with both sides one. All quantities in this inequality refer to the realized path, including when the numerical addresses differ on other paths.

There is an intrinsic version. Set \(V=\operatorname{im}_{\mathbb R}(A_h)\) in the space of chronological record phases, and let the integer columns of \(C\) be any lattice basis of \(V\cap\mathbb Z^K\). The maps defined by \(A_h\) and \(C\) both send their domain torus onto the same connected torus \(V/(V\cap\mathbb Z^K)\), with Haar pushforward. The likelihood is a function of those chronological phases. Its maximum and its integral therefore agree under the two parametrizations. One may use \(\det(I+2C^\top C)^{1/4}\) in place of \(Z(h)\), or take the smaller bound. For example a single nonzero scale has intrinsic basis \(C=(1)\) regardless of its written coefficient size. This pathwise refinement uses the original generator experiment for the public simulation.

## A list for the retained residue

For the physical law also draw a uniform \(v\) and partition the pilot interval into blocks cut at multiples of \(q\). Choose the block containing \(JNv\), then draw \(U\) uniformly among its integer sites. This gives precisely the required prior on \(U\). Within every such block,
\(\lvert U/(JN)-v\rvert\le q/(JN)=PB/N=O(n^{-1/2})\). The native single-word estimate at \(U\), followed by this bounded change of Gaussian scale, puts the physical word probability within \(O(n^{-1/5})\) of the Gaussian one at \(\theta_i=r_i U/q\), uniformly in every written generator combination. The Gaussian probability of each four-bit word has an absolute positive lower bound, uniformly in \(v\) and the phase. Consequently each physical probability is at most \(1+C n^{-1/5}\) times that Gaussian word probability. This single-word comparison applies on clipped endpoint blocks as well, because the pilot is fixed in the comparison. [Conditional error and positive word probabilities](linear-cost-sampling-at-three-or-four-written-pilot-scales.md#exact-adaptive-words)

Suppose the list \(\mathcal L(h)\) contains at most \(m\ge1\) residues modulo \(B\). Equivalently, the receiver may give \(m\) integers and success may be judged after reduction modulo \(B\). Such a list may depend on the entire stopped history, its numerical addresses and the caller's tape. For a slot cutoff \(H_0\ge1\) and \(w>0\), the joint bound is
\[
 \Pr_{\rm phys}\{U\bmod B\in\mathcal L(h),\ K\le H_0,\ Z(h)\le w\}
 \le (1+C n^{-1/5})^{H_0}w^2 m
                       \left(\frac1B+\frac2{JN}\right).                  \tag{2}
\]
Indeed, at fixed \(v,U,h\), multiply the one-word comparisons on the path and apply (1). The resulting upper bound on the probability of \(h\) is independent of \(U\). At fixed \(v\) the number of pilot sites in the chosen block is \(\ell\). A full block has \(q\) sites and exactly uniform residue modulo \(B\). On a clipped block the chance of membership in any fixed list is at most \(m(1/B+1/\ell)\), by counting consecutive integers. Average over \(U\) at this stage. Next sum the terminal probabilities \(Q_v(h)\) over the eligible paths, obtaining at most one. Finally each clipped block occupies \(\ell/(JN)\) of the uniform \(v\)-interval and there are at most two such blocks. This proves (2), also after averaging over caller tapes. For a receiver offering several lists before stopping, \(m\) must bound the size of their union if success means any list hits.

Let \(p_0=\Pr_{\rm phys}\{U\bmod B\in\mathcal L(h), K\le H_0\}\) and let \(b_0\) be the right-hand coefficient of \(w^2\) in (2). For every \(w>0\),
\[
 \mathbb E_{\rm phys}[Z(h)\mathbf1_{K\le H_0}]
     \ \ge\ w\,(p_0-b_0 w^2).
\]
Taking \(w=\sqrt{p_0/(3b_0)}\) when \(p_0>0\) gives \(2p_0^{3/2}/(3\sqrt{3b_0})\). In particular \(H_0=\max(1,\lfloor n^{1/10}\rfloor)\) keeps the physical comparison bounded by an absolute constant. If the unrestricted list hits with probability \(p\), then \(p_0\ge p-\mathbb E K/H_0\). Since \(B\le n\) and \(JN\asymp J n^3\), this proves the stated expectation bound at constant success probability. For fixed generator bound \(d\), \(Z(h)\le2^{d/4}\det(I+A_h^\top A_h)^{1/4}\), giving the corresponding lower bound for the source formula. No particular pattern of requests, such as successive doublings, was assumed.

A phase estimate of \(\pm U/B\bmod1\) within \(c/B\) gives a list of at most \(2(2\lceil c\rceil+1)\) possible residues once the estimate is interpreted on the true grid. For the proof of (2) the candidate set need only be determined by the transcript and the fixed modulus, so this interpretation needs no efficient computation of \(B\). A decoder achieving such accuracy on a constant fraction of pilots must therefore incur a fourth-root determinant of order at least \(\sqrt B\) in expectation at fixed rank and small mean record count. This observation concerns recovery of one retained pilot. It leaves open ways of learning arithmetic information about the modulus without locating that pilot.

Independent resets and interleaving permit a further distinction. To bound recovery of one named pilot, replace only that session by the public process, drawing the other sessions from their original laws. Fix a path, the caller tape and the other sessions' private tapes. On this path the other responses depend only on those tapes and the specified previous answers. Thus (2) still holds using the named session's own \(Z\) and cutoff. A receiver may select its target at the end from \(s\) prespecified session slots, such as the first \(s\) sessions created. A union bound over the \(s\) individual comparisons bounds the probability of a selected hit with all record counts at most \(H_0\) and every session satisfying \(Z\le w\), by \(s b_0w^2\). Here a never-created session is ineligible. The same optimization then gives an expected maximum \(Z\) of order at least \(p_0^{3/2}\sqrt{B/(s m)}\) for \(H_0=\max(1,\lfloor n^{1/10}\rfloor)\), where now \(p_0\) includes the count cutoffs. Random address choices across sessions are allowed. The factor \(s\) accounts for choosing which pilot to report.

## A public comparison for verified searches

There is also a positive use of (1). Suppose a cutoff search uses one session, verifies a proposed factor by ordinary arithmetic, and has physical probability at least \(\beta\) of a verified success with \(K\le H_0\) and \(Z(h)\le w\). Applying (1) to those same terminal paths and integrating over the common \(v\) gives public success probability at least \(\beta/[(1+C n^{-1/5})^{H_0} w^2]\). Each new generator in the public Gaussian experiment receives a lazy uniform scalar. Integer scale combinations, normal increments and half-period bits have polynomial expected bit cost in the written path bounds and record count. A fresh anchor bounds the probability of a difficult boundary comparison at each record. Publicly verified restarts cost at most the reciprocal success bound in expected cutoff runs.

For several independently reset sessions, the same argument conditions on their independent \(v\)'s on each fixed interleaved path. The likelihood ratios multiply, giving the product of the session factors \(Z(h_j)^2\) and the physical correction for the total record count. This extends the comparison to a reference that assigns independent phases to the written generators. [Earlier comparison of verified searches on interleaved sessions](comparing-interleaved-finite-menon-pilot-transcripts.md#stopping-events-and-verified-search)
