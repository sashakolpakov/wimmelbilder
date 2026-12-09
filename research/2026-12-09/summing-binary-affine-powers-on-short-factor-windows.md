# Summing the binary-power product weight on short factor windows

The explicit 36-factor rational weight \(\Phi_N\) has exponentially large positive integer exponents with short binary descriptions. On a supplied short interval of candidate factors we can sum its squared weight to any requested absolute accuracy in polynomial bit time, including empty intervals. The algorithm keeps a short list of nearby integer products, recovers all their divisors in the interval, and evaluates the original weight only at the resulting pairs. This uses the product concentration of this particular bank. [Definition of the weight and its uniform logarithmic estimate](semiprime-recovery-2026-12-01/binary-powers-of-affine-factors-and-product-concentration.md#uniform-error-and-actual-visibility)

Let \(N>1\) be odd, \(L=\operatorname{bitlen}(N)\), and \(C\subseteq\{2,\ldots,N-1\}^2\). We can impose further restrictions by an exact membership test for \(C\). An optional real or complex mark \(m(x,y)\) has \(|m|\le 2^K\), with known integer \(K\ge0\), and can be approximated at a supplied point to a requested absolute accuracy. Charge both routines at their actual bit cost. The unmarked sum uses \(m=1\). The requested answer is

\[
                  \sum_{(x,y)\in C} m(x,y)\Phi_N(x,y)^2
\]

to absolute error \(2^{-b}\), for integer \(b\ge0\).

## The retained products

Write \(a=L+1\), \(B=b+K+2L+10\), and \(J=\lfloor\sqrt{B/(192a)}\rfloor\). The defining estimate is

\[
       \log\Phi_N(x,y)^2=-192a(xy-N)^2+2e(x,y),\qquad
       0\le e(x,y)\le (L+1)2^{-2L-22}.
\]

On a word with \(|xy-N|>J\) its first term is strictly less than \(-B\). Summing the absolute contribution of all omitted words costs at most \(2^{2L+K}\exp(-B+2\max e)<2^{-b-3}\). This includes \(J=0\). If \(b+K>N\), direct enumeration of fewer than \(N^2\le(b+K)^2\) pairs already has polynomial cost in the numerical precision and mark bound. In the remaining case, for all sufficiently large \(N\) we have \(J<N/4\), hence all retained integers \(n=N+j,\ |j|\le J\), satisfy \(0<n<2^{L+1}\). Any bounded exceptions are handled by enumeration.

At a retained pair we need a numerical value of \(m\Phi_N^2\), including the small logarithmic defect. This is affordable even when expansion of the exact rational value would have exponential length. In the defining product, each logarithm is \(\log(1+t)\) with dyadic \(t\) of absolute value below \(1/2\), multiplied by an \(O(L)\)-bit integer. A truncated logarithm series to \(b+K+2L+O(L+1)\) absolute precision bits, with the guard chosen from the actual multiplier lengths and the fixed number of terms, gives the logarithm of the squared weight to \(b+K+2L+O(1)\) bits. Its value is at most \(2\max e<1/2\). A certified value sufficiently far below zero can be rounded to zero, and otherwise the exponential on the retained range is computable by Taylor expansion and scaling with polynomial bit work. The upper bound on the logarithm controls the propagated absolute error. Compute \(m\) to \(b+2L+O(1)\) bits and \(\Phi_N^2\) to \(b+K+2L+O(1)\) bits. Since \(\Phi_N^2<2\) everywhere, suitable absolute constants make all pointwise products and additions together cost less than \(2^{-b-2}\) in error over at most \(2^{2L}\) pairs. Dyadic approximations may be added exactly.

## Listing every retained pair in a window

Put \(U=L+1\). For a possible operand length \(h+1\), use low-bit windows

\[
       [c\,2^{w_h},(c+1)2^{w_h}),\qquad
                w_h=\lfloor h^2/U\rfloor ,
\]

within the exact-length band \([2^h,2^{h+1})\). For each retained \(n\) and each supplied window, we can list every integer \(x\) in the window that divides \(n\) in \(\mathrm{poly}(L)\) bit work. The following detail allows \(n=N+j\) to be even.

When \(w_h<3\), scan the window. Otherwise split it into eight consecutive intervals of length \(X=2^{w_h-3}\). In the interval starting at \(c'\), write \(x=c'+v,\ 0\le v<X\). The polynomial \(f(V)=V+c'\) is monic, and \(f(v)=0\bmod x\) at each desired divisor \(x\). Use the unknown-divisor lattice of dimension \(4U\) and multiplicity \(4h\) on this \(f\) and \(n\). The proof uses \(\log_2 n\le U,\ x\ge2^h\). Shifting the start has preserved the leading coefficient one for even and odd \(n\) alike. For clarity, its basis before scaling \(V\mapsto XV\) consists of \(n^{4h-i}f^i\) for \(0\le i<4h\) and \(V^j f^{4h}\) for \(0\le j<4U-4h\). The cited norm inequality makes a nonzero reduced polynomial vanish as an integer at **every** target root in that subinterval. Factor that polynomial over the rationals, list its integer roots in range, and verify divisibility in \(n\). This verification includes unsuccessful windows at the same polynomial cost. [Lattice determinant, strict norm bound and root listing](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

For each listed \(x\) put \(y=n/x\) and apply the domain and mark routines. Distinct retained products give disjoint pairs, and windows can be sorted and deduplicated within each length band. Clipping a window to smaller intervals or prefixes costs a final membership check. More generally it suffices that the supplied windows cover the first coordinates of every retained pair in \(C\). With \(W\) distinct listed windows the work is \((W+1)\mathrm{poly}(b+K+L)\), plus their acquisition and the pointwise routines on the returned candidates. This prices a joint sum over all second coordinates in the stated domain.

## Two explicit domains

- **All marked quotient blocks.** For \(R=2^\ell,\ p,q\in[R,2R),\ N=pq\), the slope construction prints \(O(H^2)\) intervals of length at most \(\sqrt R\) using \(N,R,H\). Here \(L\le2\ell+2\), so \(2^{w_\ell}\ge\sqrt R/4\). Each printed block intersects at most five aligned windows. The union of their first-coordinate rows, with any further cheap prefix cuts, therefore costs \(O((1+H^2)\mathrm{poly}(b+K+L))\) including block acquisition. This computes the original binary-power aggregate for every such input, whether or not the union contains a factor. The separately established fraction whose union contains a factor is \(\Theta(H^2/\sqrt R)\). [Marking, verification and coverage assumptions](factor-coverage-of-the-rational-slope-blocks.md)
- **The full proper box or an arbitrary membership restriction.** At length \(h+1\) there are \(2^{h-w_h}\le 2^{1+U/4}\) windows because \(h-h^2/U\le U/4\). Summing over \(O(L)\) lengths gives \(O(N^{1/4}\mathrm{poly}(b+K+L))\) bit work for polynomial-cost membership and mark routines. This is a numerical baseline for this method. A supplied rectangle intersecting fewer windows pays for those alone.

The interval price comes from the short-window divisor calculation and the rapidly decreasing mass at nonzero integer product errors. An all-input \(L_N[1/4,O(1)]\) factorization through these windows would still need an affordable way to cover a genuine divisor for each input, or to sum many windows jointly while retaining a verified factor readout.
