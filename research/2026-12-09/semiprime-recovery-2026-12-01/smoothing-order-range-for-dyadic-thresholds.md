# How far the threshold bound extends as the smoothing order grows

In the [dyadic threshold theorem](dyadic-weighted-threshold-fixed-order.md), fix constants \(b_1,b_2>0\) for \(b_1\sqrt N\le B\le b_2\sqrt N\). Keep its odd numerators and one sign or the equal mixture of signs. Its proof gives the following uniform estimate for any of the stated threshold conventions and every threshold independent of the window start. Here \(\log\) denotes the natural logarithm.
\[
 2\le r,\quad r^2\le\frac{\log_2\log N}{1200}
 \quad\Longrightarrow\quad
 \max_{1<\gcd(h,N)<N}|\widehat g(h)|
       \le \exp\!\left[-c\frac{\sqrt{\log N}}{(\log\log N)^2}\right]
\]
for all sufficiently large \(N\), with \(c>0\) independent of \(r\). In particular these magnitudes are below \(1/L_N[1/4,C]\) for every fixed \(C>0\), eventually. The numerical constants give an asymptotic range, not a predicted transition for small inputs.

To establish uniformity, use \(J=512r^2+128r+15\le600r^2\), \(M=J2^{J-1}\), \(D=4^k\asymp\sqrt N\) and \(T=\lfloor k/(8\cdot2^J)\rfloor\) from the proof. Now \(2^J\le\sqrt{\log N}\), so the required inequality \(k\ge8[2^J(1+J\log_2(J+1))+1]\) holds uniformly. For any number \(s\le J\) of active coordinates, a common upper bound for both rectangle errors is
\[
 E=(C_1\log(2D))^J
   \big[\,4^J M D^{-1/(4M)}+C_2 J4^J 2^{-T}\,\big].
\]
The first term charges the complete stationary sum and the interval Fourier expansions. The second charges the nonzero high-divisibility Fourier modes for the positive measure. In the range above \(E<1\) for large \(N\), and \(2^{-T}\le2D^{-1/(16\cdot 2^J)}\).

On any monotonicity rectangle with \(s\ge1\), choosing \(\lceil E^{-1/s}\rceil\) grid divisions costs at most \(C_3 s\,8^s E^{1/s}\) in the comparison with a threshold superlevel set; the number of divisions is at most \(D\). Each axis uses \(O_{b_1,b_2}(r^3)\) monotonicity pieces. Indeed \(H/D=O_{b_1,b_2}(r)\), each of \(O(1+H/D)\) possible representatives crosses \(O(r)\) polynomial-weight intervals, and on a common interval a polynomial of degree at most \(r-1\) has \(O(r)\) monotonicity pieces. Counting product rectangles, the eight classes mod eight, and the finite signed threshold decomposition contributes at most \(\exp(O_{b_1,b_2}(J\log(J+2)))\). Combining these estimates, the low-valuation contribution has logarithm bounded above by
\[
        -c_1\frac{\log N}{J^2 2^J}
               +O_{b_1,b_2}(J\log(J+2)+\log\log N).
\]
The high-valuation variation estimate costs \(O_{b_1,b_2}(r)2^{-T}\). Using the stated upper bounds on \(J\) and \(2^J\) yields the claim.

The result leaves open larger \(r\), including the order proportional to \(\log N\) used for inverse-power accuracy before thresholding. It also leaves open thresholds combining several labeled readings. The [finite four-draw study](weighted-threshold-harmonics.md) measures an exponent much larger than the one the fixed-order theorem certifies.
