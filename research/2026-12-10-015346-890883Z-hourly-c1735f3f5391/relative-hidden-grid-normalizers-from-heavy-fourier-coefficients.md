# Relative hidden-grid normalizers from heavy Fourier coefficients

Complex Fourier coefficients of a dyadic likelihood admit exact carry contractions. Their squared energies can bound a search without replacing the required complex trace by an energy statistic. Listing every coefficient that could materially contribute to the trace, then applying the exact alias test at those written indices, gives an actual relative-normalizer algorithm for the unknown native grid. Its cost depends on a computable energy and a bound on the number of possible aliases. Neither is assumed small for a factoring receiver.

The coefficient contractor is from the [dyadic-neighbor posterior source](continuous-dyadic-neighbor-posteriors-by-cell-mixtures.md); the doubled-state energy contraction and heavy-index search were checked jointly with the norm-one branch. Arithmetic certificates are from [random Fourier coins for finite pilot dilation banks](random-fourier-coins-for-finite-pilot-dilation-banks.md).

## Finite likelihood and actual arithmetic inputs

Supply levels \(0\le i<k\), at most three factors per level, and addresses \(r_{i,\delta}=2^i+\delta\), \(\delta\in\{-1,0,1\}\). Address zero gives a constant factor. Put
\[
 q_{i,\delta}(z)=\sum_{h=-H}^{H}a_{i,\delta,h}z^h,\qquad
 P(z)=\prod_{(i,\delta)\in\mathcal I}q_{i,\delta}(z^{r_{i,\delta}})
      =\sum_{D=-A}^{A}c_Dz^D,\qquad A=H\sum_{(i,\delta)\in\mathcal I}r_{i,\delta}.
                                                                    \tag{1}
\]
Here \(m=|\mathcal I|\le3k\), \(H\ge1\) is charged numerically, coefficients have polynomial-cost precision oracles, and each factor is real on the circle. Supply fixed known positive bounds
\[
 q_{i,\delta}(e^{2\pi ix})\ge\alpha>0,\qquad
                         \sum_h|a_{i,\delta,h}|\le C.                \tag{2}
\]
Gaussian envelopes below meet this contract; rational or Gaussian-rational coefficients are special cases. Hence \(P>0\), \(c_{-D}=\overline{c_D}\), and
\[
 c_0=\int_0^1P(e^{2\pi ix})\,dx\ge\alpha^m,\qquad
 \mathcal R=\frac{\sum_D|c_D|^2}{c_0^2}
            =\frac{\int_0^1P(e^{2\pi ix})^2\,dx}{c_0^2}\ge1.          \tag{3}
\]
The sought scalar is
\[
                  Z_q=\frac1q\sum_{u=0}^{q-1}P(e^{2\pi iu/q})
                            =\sum_{j\in\mathbb Z}c_{jq}.              \tag{4}
\]

The unknown grid is one of two actual arithmetic families. Natively, any odd \(n\ge3\) is allowed, \(q=K\varphi(n)\), and the positive multiplier \(K\) is supplied in binary. With \(L=\lceil\log_2(2n)\rceil\), the public lower bound \(q_{\min}=K\lceil n/(L+1)\rceil\) suffices. Alternatively, for distinct odd \(p<q'\le Rp\), \(n=pq'\), fixed known \(R\), the chosen smaller grid is \(q=K(p-1)\); supply the positive \(q_{\min}\) given by the balance bound. For each written nonzero \(D\), the appropriate exact test either completely factors \(n\), or certifies \(q\nmid D\), in polynomial expected bit work. The native test certifies \(\varphi(n)\nmid D\), or completes factorization. The balanced test certifies both \(p-1\nmid D\) and \(q'-1\nmid D\), or factors. The latter is stronger and cannot be replaced by a totient-only test. These are witnessed certificates, not failure-to-find declarations. The native case includes arbitrary prime powers and numbers of prime bases.

Put \(E=\max(1,\lfloor A/q_{\min}\rfloor)\). At most \(2E\) nonzero aliases occur in (4). If \(A<q_{\min}\), there are none and \(Z_q=c_0\) is already a fine scalar. Otherwise supply rational \(0<\varepsilon\le1/4\).

**Theorem.** An algorithm returns a rational \(\widehat Z\) with
\[
                            |\widehat Z-Z_q|\le\varepsilon Z_q       \tag{5}
\]
with certainty, in expected bit work polynomial in
\[
                         S,\ k,\ H,\ \mathcal R,\ E,\ \varepsilon^{-1}.
                                                                    \tag{6}
\]
Here \(S\) includes binary arithmetic inputs and effective coefficient-oracle cost. More explicitly, the heavy search uses
\(O((1+\mathcal R E^2/\varepsilon^2)\log(2A+2))\) energy queries and arithmetic tests, each of polynomial bit cost in \(S,k,H,\log E,\log(1/\varepsilon)\). A discovered factor is a verified additional output; the scalar is still completed. No ordinary full-factorization fallback is invoked because an energy happens to be large.

The ratio \(\mathcal R\) is finely computable, and a constant-factor upper bound is acquired before searching. Its numerical value is charged, not merely its bit length. Thus quarter-exponent work follows when the displayed numerical quantities are within that budget. No unconditional bound of that kind is asserted for an informative receiver.

## A complex binary-carry representation

At level \(i\), aggregate its at most three Fourier indices as
\[
                  u_i=\sum_\delta h_{i,\delta},\qquad
                  v_i=\sum_\delta\delta h_{i,\delta}.
\]
They satisfy \(|u_i|\le3H,\ |v_i|\le2H\). Let \(A_i(u,v)\) sum the original complex coefficient products for this pair. Fixed-size convolution computes these arrays, and their total absolute mass is at most \(C^{|\mathcal I_i|}\). The coefficient index is
\[
                             D=\sum_i2^iu_i+\sum_i v_i.              \tag{7}
\]
All complex phases remain in these weights.

Shift to \(D'=D+A\in[0,2A]\), choose a binary output length
\(b\ge k+1\) with \(2^b>2A\), and treat \(A=0\) directly. For provisional \(V\in[-2kH,2kH]\), start at \((c,w)=(V+A,V)\). At level \(i\), on output bit \(e_i\), use transitions
\[
 (c,w)\longmapsto((c+u_i-e_i)/2,\ w-v_i),
       \qquad\text{weight }A_i(u_i,v_i),                             \tag{8}
\]
only for integral new carry. Append zero-input levels after level \(k-1\). Finish at \((0,0)\), summing over \(V\). The \(w\)-condition forces \(V=\sum_i v_i\), and the carries force \(D'=\sum_i2^ie_i=A+\sum_i v_i+\sum_i2^iu_i\). Thus the amplitude of this word is exactly \(c_{D'-A}\), without a multiplicity change.

Center the carry at \(\lfloor A/2^i\rfloor\); its deviation and \(w\) range over \(O(kH)\) integers. This is a polynomial-width matrix-product representation over \(O(k+\log(H+1))\) output bits. There is no numerical-\(A\) state inventory.

## Energy prefixes and precision

Take two copies of (8), conjugating the second copy's weights and forcing them to read the SAME output bit. Their amplitude for a full word is \(|c_{D'-A}|^2\). Summing both bit choices gives the total energy in (3).

For a written bound \(D\le W\), clip to the support and attach a two-state subtraction automaton: subtract the output word \(D'\) from \(W+A\), reading low bits first, and accept if the final borrow is zero. This computes
\[
                                  \sum_{D\le W}|c_D|^2               \tag{9}
\]
with polynomially many states. Subtracting two prefixes gives any written interval energy. The internal complex weights need not be positive; only the completed energies are nonnegative. A written coefficient is obtained by fixing its output bits in a single copy. In particular \(c_0\) uses \(D'=A\).

Total absolute coefficient-path mass is bounded by a polynomial factor times \(C^m\), and in the doubled system by a polynomial factor times \(C^{2m}\). Therefore \(O(m+\log(kH+2))\) additional guards price finite contractions to any specified absolute precision. State centers and comparison bounds have \(O(k+\log(H+1))\) bits. The positive guard \(c_0\ge\alpha^m\) adds \(O(m)\) bits for normalized energies. Acquire rational \(a>0\) with \(a\le c_0\le2a\), and a constant-factor upper bound for \(\mathcal R\). No nonzero test for an arbitrary coefficient is needed. Exact zeros and threshold coincidences do not create undecidable branches.

## Heavy coefficients expose factors or certify the trace

Set \(\tau=\varepsilon a/(32E)\). Start from \([-A,A]\). At each integer-interval node \(I\), evaluate \(e_I=\sum_{D\in I}|c_D|^2\) within \(\tau^2/8\). Discard if the computed value is below \(\tau^2/2\). Otherwise split the interval in two, or retain its index when singleton.

Every ancestor of a coefficient with \(|c_D|\ge\tau\) survives. Every retained node has true energy at least \(3\tau^2/8\). Nodes at a given depth are disjoint, so their number is at most
\[
 \frac8{3\tau^2}\sum_D|c_D|^2=O(\mathcal R E^2/\varepsilon^2).
\]
This proves the query bound in (6). All numerical errors have certified absolute bounds; there is no Monte Carlo false-negative event.

Ignore zero and run the exact arithmetic test on every retained singleton. If a test factors \(n\), compute its actual \(q\) and evaluate the \(O(E)\) written coefficients in (4), preserving their phases. Since \(Z_q\ge\alpha^m\), per-coefficient error \(O(\varepsilon\alpha^m/E)\) supplies (5). This uses \(O(m+\log E+\log(1/\varepsilon))\) extra bits and completes the branch.

Otherwise all listed nonzero indices are certified not to be aliases. Each unlisted coefficient has modulus less than \(\tau\), and there are at most \(2E\) nonzero aliases. Hence
\[
                          |Z_q-c_0|\le2E\tau
                                          \le\varepsilon c_0/16.    \tag{10}
\]
Return a relative-\(\varepsilon/8\) approximation to \(c_0\). Equation (10) proves (5) with slack. The energy contractions have only decided which written exponents require arithmetic tests; they have never replaced the complex trace in (4) by a squared coefficient sum.

## Public alias regions and a power-of-two stride

If a supplied union \(\mathcal W\) of \(s\) written integer intervals contains every possible nonzero alias and excludes zero, merge overlaps and search only that union. Its acquired energy is
\[
                    \mathcal R_{\mathcal W}
                         =c_0^{-2}\sum_{D\in\mathcal W}|c_D|^2.
\]
The forest proof replaces the heavy-search inventory by
\[
 O\bigl(s+(1+\mathcal R_{\mathcal W}E^2/\varepsilon^2)
                                      \log(2A+2)\bigr).              \tag{11}
\]
The true alias count is still at most \(2E\), irrespective of the number of integers in the cover. A small relative width alone does not imply small energy.

If the public \(K=2^a\), contract only coefficients \(c_{Km}\) by fixing the low \(a\) bits of \(D'=D+A\) to \(A\bmod K\). The remaining high bits represent \(m+\lfloor A/K\rfloor\). The same comparator therefore prices energy prefixes in \(m\), with polynomial dependence on \(\log K\), not on \(K\). If \(a\) exceeds the output length, only \(D=0\) remains. At a listed nonzero \(m\), test \(\varphi(n)\mid m\) directly, since \(K\varphi(n)\mid Km\) is equivalent to that assertion.

For example, on a balanced semiprime the public bounds on \(p+q'\) give integer endpoints
\[
 \varphi(n)\in[\phi_-,\phi_+],\qquad
 \phi_+-\phi_-=O_R(\sqrt n),\quad \phi_->0.
\]
All candidate indices \(m=j\varphi(n)\), \(1\le j\le E\), lie in the \(O(E)\) intervals \([j\phi_-,j\phi_+]\) and their negatives. Use \(q_{\min}=K\phi_-\) here. Their merged union, together with the low-bit condition, supplies the restricted energy in (11). This gives an actual improvement whenever the supplied coefficients have small energy on those strips. Signed strip sums are not upper bounds on the missing complex trace and are not used as such.

## Wrapped Gaussian observations

For wrapped Gaussian likelihoods of variance in \([1/16,1/8]\), centered at supplied angles, let \(f_{i,\delta}\) denote the circle densities. They satisfy \(f\ge1/16\) and Fourier absolute sum less than three. Choose rational \(\eta>0\), take \(4e^{-H^2}\le\eta\), and put
\[
                            q_{i,\delta}=f_{i,\delta}^{[H]}+\eta.
\]
Then \(f\le q\le f+2\eta\) pointwise. If \(\eta\le\varepsilon/[2^{14}(m+1)]\), the product \(P\) is between the true likelihood and \(1+\varepsilon/100\) times it, at EVERY point of every grid. Apply the finite theorem with a smaller constant multiple of \(\varepsilon\). This gives (5) for the true Gaussian grid normalizer as well. Here
\(H=O(\sqrt{\log((m+1)/\varepsilon)})\). Pointwise domination pays the infinite Fourier tail without counting infinitely many aliases.

The Haar normalizer and energy of the envelope are acquired with the preceding guards. Observation angles supplied as real tapes must have their stated precision cost; the theorem does not generate an unavailable observation of the physical pilot. The output is a coarse relative scalar with optional verified factors, not an exact unknown-grid posterior sampler. Its work is polynomial in numerical inverse tolerance, not merely in requested accuracy bits.

For a receiver application one must bound the actual energy and alias inventory on the informative histories it uses. Replicated dyadic channels have no automatic quarter-sized energy bound. The source is genuine under its explicit accounting, but the all-input \(L_n[1/4,O(1)]\) factorization objective remains unresolved.

