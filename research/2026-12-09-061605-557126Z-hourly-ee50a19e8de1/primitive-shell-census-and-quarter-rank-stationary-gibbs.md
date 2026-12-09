# A primitive-point census and adjustable-rank stationary shell conditionals

9 December 2026. ROOT and the frame-transport reviewer independently found the Gram--Schmidt expansion below after noticing that the original large-content estimate grew linearly with the physical radius. This note replaces that estimate and prices the resulting rank tradeoff. It makes no mixing or useful-comparison probability assertion.

The starting joint law and both conditional constructions are those of [stationary two-shell Gibbs](stationary-gibbs-updates-for-primitive-core-orthogonal-shells.md), 9785 bytes, SHA256 `cd9f469a62e6c256fabf1e5f2271add3f8b342789b3769862d4c0bac77880575`, and its [direct initialization source](uniform-joint-orthogonal-shells-with-a-primitive-short-core.md). The frame-transport author and ROOT whole-read the strengthened census and rank tradeoff; the joint-shell author independently whole-read this extension and its complete-comparison dependency.

## An elementary large-content bound

Let \(\Lambda\subset\mathbb Z^m\) have rank \(s\ge8\), with a supplied basis \(c_1,\ldots,c_s\). Put
\[
 \mu=\tfrac12\sum_i\|c_i\|_1,\qquad
 R_+=R(1+1/(128s)),\qquad
 E=\frac{V_sR_+^s}{\det\Lambda},\qquad \ell=1+\log_2R,
\]
where \(R\ge1\), \(V_s\) is unit-ball volume, and \(\det\Lambda\) is Euclidean covolume. Assume the explicitly testable certificate
\[
                 \mu\le\frac{R}{2^{20}s^2\ell}.                 \tag{1}
\]
For binary-power \(R\), all quantities in this test are rational. If \(\Lambda\) is saturated, the number of nonprimitive points, including zero, in \(\Lambda\cap B(R)\) is less than \(E/32\). The count is for the physical integer vectors, not a chosen-coordinate notion of primitivity.

Here is the proof with the large-radius dependence retained. Let \(g_i\) be the Gram--Schmidt lengths of this same basis. Then \(g_i\le\|c_i\|\le2\mu\) and \(\prod_i g_i=\det\Lambda\). Backsubstitution from the last coordinate shows
\[
 \#(\Lambda\cap B(t))\le\prod_{i=1}^s(1+2t/g_i).
\]
At each step the possible integer coordinate is in an interval of length at most \(2t/g_i\), even when its center depends on the already fixed later coordinates. Subtract the zero point before expanding this product. Writing \(\delta=\mu/R\), and using \(R_+\ge R\), gives
\[
 \frac{\#(\Lambda\cap B(t))-1}{E}
 \le\frac{2^s}{V_s}\sum_{j=1}^s\binom sj
                  \delta^{s-j}(t/R)^j.                        \tag{2}
\]
Indeed, after multiplying by \(\det\Lambda\), each degree-\(j\) term leaves a product of \(s-j\) Gram--Schmidt lengths, bounded by \((2\mu)^{s-j}\).

Put \(D_0=R/(s\mu)\). For contents \(2\le d\le D_0\), ordinary basis-cell counting gives
\[
 \#(d\Lambda\cap B(R))
 \le\frac{V_s(R+d\mu)^s}{d^s\det\Lambda}
 \le \frac{eV_sR^s}{d^s\det\Lambda}.
\]
Their union, already including zero, therefore has size at most
\(eE\sum_{d\ge2}d^{-s}<E/64\). For example use \(e<3\) and
\(\sum_{d\ge2}d^{-s}\le2^{-s}(1+2/(s-1))\), whose bound at \(s=8\) is already below \(1/64\).

For \(d>D_0\), omit zero and apply (2) with \(t=R/d\). Every nonzero integral vector has norm at least one, so only \(d\le R\) can contribute. The \(j=1\) sum is at most \(1+\log R\). For \(j\ge2\), since \(D_0>2\),
\[
 \sum_{d>D_0}d^{-j}
 \le\frac{(2/D_0)^{j-1}}{j-1}.
\]
Thus the relative large-content contribution is at most
\[
 \frac{2^s}{V_s}\delta^{s-1}
 \left[s(1+\log R)+\sum_{j=2}^s\binom sj
                         \frac{(2s)^{j-1}}{j-1}\right]
 \le (4s^{3/2})^s\delta^{s-1}(1+\log R).                      \tag{3}
\]
The last inequality uses \(V_s\ge(2/\sqrt s)^s\). Under (1), (3) is at most
\[
          2^{20-18s}s^{2-s/2}\ell^{2-s}<1/128.                \tag{4}
\]
Combining the small and large contents gives less than \(3E/128<E/32\). Saturation is used only to identify the physical nonprimitive vectors with zero and the union of \(d\Lambda\), \(d\ge2\). No contents, lattice points, or Gram--Schmidt enumeration tree are actually listed.

## The adjusted shell parameters

Let \(L=\operatorname{bitlen}(N)\), with \(N\) odd, and choose any integer
\[
             64\le k\le\sqrt L,\qquad
 t=\lceil L/k\rceil,\quad R=2^{8t},\quad h=R^2=2^{16t}.       \tag{5}
\]
For all sufficiently large \(L\), uniformly in this range, \(R\ge64k^3\) and \(N\ge4096k^6h\). In particular, \(h\) is a known pure power of two, not an auxiliary integer awaiting factorization. Use the acquired uniform law on
\[
 \mathcal J=\{(a,x,b,y):a,b\in\mathbb Z^k, x,y\in\mathbb Z^4,
 a\cdot b=0, \|a\|^2+\|x\|^2=N,
 \|b\|^2+\|y\|^2=h, \gcd(b)=1\}.
\]
The direct initialization and the long conditional retain their polynomial expected bit costs. For the reverse conditional, compute the same HNF/LLL basis of the physical kernel of the primitive part of \(a\), and replace the old fast certificate by (1), with its actual rank \(s=k-1\). At \(a=0\), use \(\mathbb Z^k\), rank \(s=k\), and its standard basis.

The thick-leaf proof supplies at least \(E/16\) residual-valuation-good inner prefixes. The new census removes fewer than \(E/32\), so at least \(E/32\) of those prefixes are physically primitive. The same ticket accepts there with probability at least \(1/(6L_hs)\). Thus every certified fast state has the exact primitive reverse conditional in polynomial expected work, with one-attempt success at least \(1/(192L_hs)\). This argument applies to the actual even power-of-two \(h\), using the source's residual-valuation ticket; no odd-residual premise is inserted.

## The actual stationary exceptional probability still pays the fallback

For nonzero \(a\), put \(r=k-1\). The previous LLL and transference calculation gives
\[
 \mu\le\frac{k r^2 2^{(r-1)/2}}
                  {2\lambda_1(\Lambda_0^*)}.
\]
Consequently failure of (1) implies
\[
 \lambda_1(\Lambda_0^*)<\epsilon,\qquad
 \epsilon=\frac{2^{19}k r^4\ell\,2^{(r-1)/2}}R.               \tag{6}
\]
The rational-ray/content census and the actual joint normalizer bound in the stationary source are unchanged. They give
\[
 \Pr_{\mathcal J}(\mathrm{bad})
 \le NR\epsilon^{k-1}\exp(O(k\log k))\operatorname{poly}(L).
                                                                    \tag{7}
\]
The explicit polynomial factor also harmlessly covers \(\log h\). Since
\(\log_2\epsilon=-8t+(k-2)/2+O(\log k+\log\ell)\), (5) yields
\[
 \log_2\Pr_{\mathcal J}(\mathrm{bad})
 \le -7L+16L/k+\tfrac12k^2+O(k\log L)
 \le -6L+o(L),                                                \tag{8}
\]
uniformly for \(64\le k\le\sqrt L\). In particular \(\epsilon<1/2\) for all sufficiently large inputs in this range, as required by that census.

The full fallback still samples the kernel with four free squares and rejects nonprimitive cores. Its unfiltered rank cost is \((k+1)^{O(k)}\operatorname{poly}(L)\). Ray by ray, primitive rejection loses at most \(O(h^{3/2}\log(h+2))\), because there are at most \(R\) multiples per primitive ray, each residual has at most \(O(h\log(h+2))\) four-square completions, and the primitive representative has at least one completion. The current state witnesses nonempty primitive support. Its whole expected work therefore has logarithm at most
\[
                  24t+O(k\log k+\log L)
                  \le\tfrac38L+o(L).                         \tag{9}
\]
Multiplying (9)'s cost by (8)'s probability pays all rare work. Every reverse half-step, under the actual stationary law, has polynomial expected bit cost. A prescribed finite schedule of \(u\) exact Gibbs half-steps costs \(u\operatorname{poly}(L)\) in expectation by stationarity and linearity. This includes a fixed choice \(k=64\): its expensive fallback remains rare enough. No polynomial worst-case cost for every prescribed atypical state is asserted.

## What the rank budget now permits

For example choose \(k\) of order \((L/\log(L+2))^{1/4}\), adjusted to at least 64. Then
\[
 (k+O(1))^{O(k)}
  =\exp\!\left(O\bigl(L^{1/4}(\log L)^{3/4}\bigr)\right).
\]
Thus the already priced complete isometry/automorphism comparison in rank \(k+O(1)\), on written lattices of polynomial bit height, fits the required quarter-exponential work budget. For the two full shell vectors \((a,x,0)\) and \((b,0,y)\), their orthogonal complement has rank \(k+6\). If the long vector has content greater than one, that content is a verified proper factor of \(N\); otherwise the two-vector frame is saturated because the two norms \(N,h\) are coprime and both vectors are primitive. The complement then has determinant \(Nh\) and its basis and discriminant data are written in polynomial bit work. [Complete comparison invoice](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md)

This prices comparisons when requested. It gives no lower bound on a useful same-class return, a mixed discriminant comparison, or a factor-producing statistic of a stationary trajectory. Those probability/acquisition steps remain open, so the all-input classical \(L_N[1/4,O(1)]\) factoring goal is not completed by this corollary.
