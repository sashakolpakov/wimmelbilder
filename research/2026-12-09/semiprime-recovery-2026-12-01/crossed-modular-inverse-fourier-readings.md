# Crossed modular-inverse Fourier readings

Let \(N=pq\), where \(3<p<q<2p\) are primes, and \(X=\lceil\sqrt N\rceil\). Two arrays, each summed over one integer coordinate, have correlation exactly \(2\cos(2\pi ap/U)+2\cos(2\pi aq/U)\) at any prescribed label \(a\). An entire subgroup average involving \(\asymp X\) entries can be computed at cost proportional to the order of the remaining character, up to polynomial bit factors. For characters of quarter-bounded order, every residue class they can distinguish still contains many false coordinates. This bounds the factor coefficient of every bounded linear combination of their readings. The construction uses the smooth-window completion and matching principle of [Matching two computable modular-hyperbola readings](matching-two-computable-modular-hyperbola-readings.md).

## The arrays and their common label

Write \(e(t)=\exp(2\pi i t)\), \(e_M(t)=e(t/M)\). Let \(V_2,V_3\) be the least powers of 2 and 3, respectively, at least \(5X\). Both are \(O(X)\). Take \(U\) to be the least power of two exceeding \(64X^2\), for the separate output label \(a\bmod U\). For requested absolute error \(2^{-b}\), fix the same window at every label. Put
\[
 J=b+40\lceil\log_2(2UV_2V_3)\rceil+40,\qquad m=\lfloor X/(4J)\rfloor .
\]
Convolve the integer indicator of \([-2X,2X]\) with \(J\) uniform probability measures on the integers in \([-m,m]\), obtaining \(w\). It is even, between zero and one, equal to one on \(|x|\le7X/4\), and supported on \(|x|\le9X/4\).

For \(t\bmod V_2,\ c\bmod V_3\), use the arrays
\[
\begin{aligned}
 B_2(a;c,t)&=\sum_{2\nmid x} w(x)e_U(ax)e_{V_3}(cx)e_{V_2}(tN/x),\\
 B_3(c,t)&=\sum_{3\nmid y} w(y)e_{V_3}(cN/y)e_{V_2}(ty).
\end{aligned}
\]
Division in a phase means modular inversion at the indicated modulus. The pair \((c,t)\) is one cyclic label via CRT. Averaging \(B_2\overline{B_3}\) over this uniform label enforces \(xy=N\) modulo both \(V_2\) and \(V_3\). The product \(V_2V_3\ge25X^2\) exceeds \(N+(9X/4)^2\), so equality holds in the integers. For sufficiently large inputs the support excludes \(\pm N\), and the four signed ordered proper-factor pairs have weight one since \(q<\sqrt{2N}\). This proves the stated correlation. Finite small inputs can be checked directly.

## Computing a whole subgroup average

For any fixed \(c\), write \(c/V_3=u/W\) in lowest terms, with \(u=0,W=1\) for the trivial character. Let \(D=\max(3,W)\). Averaging over all \(t\) gives exactly
\[
 R_c(a)=
 \sum_{\substack{xy=N\bmod V_2\\3\nmid y}}
 w(x)w(y)e_U(ax)e_W\bigl(u(x-N/y)\bigr).
\]
At \(W=1\) the last phase is one. On \(\mathbb Z/D\mathbb Z\) expand the function equal to \(e_D(-Nu(D/W)/y)\) on units and zero elsewhere. Its normalized coefficient at \(s\) is
\[
 D^{-1}K_D(-s,-NuD/W),\qquad
 K_M(A,B)=\sum_{z\bmod M,\ (z,M)=1}e_M(Az+B/z).
\]
This also expands the units indicator when \(c=0\). Each resulting term in \(R_c\) is a complete binary congruence \(xy=N\bmod V_2\) with the two smooth windows and linear phases of frequencies \(a/U+u/W\) and \(s/D\).

Here are the bit costs. For \(M=V_2\) or \(V_3\), the Fourier expansion on the \(M\)-grid of the periodized \(w(x)e(\alpha x)\) has coefficients
\[
 M^{-1}D_{2X}(\theta)\bigl(D_m(\theta)/(2m+1)\bigr)^J,\qquad
 \theta=\alpha-h/M,\qquad D_v(\theta)=\sum_{k=-v}^v e(k\theta).
\]
If \(X\ge8J\), then \(m\ge X/(8J)\). Outside circular distance \(8MJ/X\) of \(\alpha M\), the geometric-sum bound \( |D_m(\theta)|\le1/(2\|\theta\|)\) makes the normalized power at most \(2^{-J}\). The discarded coefficient one-norm is at most \((4X+1)2^{-J}\), and the full one-norm is at most \(4X+1\). Each window therefore needs \(O(J)\) modes. Expanding both windows for a binary congruence gives complete sums \(K_{V_2}(h,Nl)\). A single-window inverse sum in either original array needs only one such expansion.

At a power \(M=\ell^i\) of 2 or 3, remove \(g=\gcd(A,B,M)\) from a complete sum. For \(g=M\) its value is \(\varphi(M)\). For \(g<M\) each unit at the reduced modulus has \(g\) lifts, giving a factor \(g\). At the primitive modulus \(\ell^j=M/g\), inversion permits taking the first coefficient \(A'\) to be a unit. Splitting a unit as \(z=z_0+\ell^{\lceil j/2\rceil}h\) leaves a sum over \(h\) that vanishes unless
\[
 A'z_0^2=B'\pmod{\ell^{\lfloor j/2\rfloor}}.
\]
For \(j\ge2\) this gives at most four unit root classes and at most \(\ell\) lifts of each to the required half-width. Successive binary or ternary lifting finds them. The \(h\)-sum on a surviving class is \(\ell^{\lfloor j/2\rfloor}\) times its original phase. For \(j=1\) sum directly. In particular \(|K_M(A,B)|\ll\sqrt{M g}\) with an absolute constant.

Each of the \(D\) coefficients and its associated binary congruence sum now costs \(\operatorname{poly}(\log N,b)\) bit operations. All phase denominators have \(O(\log N)\) bits, so nonzero geometric denominators are bounded below by an inverse polynomial in \(U V_2 V_3\). At a resonance use the exact length. The \(J\)-th powers have base of modulus at most one, and \(O(\log(J+1)+\log(UV_2V_3))\) additional precision bits suffice for arithmetic and summation. The choice of \(J\) covers truncation even after summing \(D\) terms, since \(D\le V_3\) and each normalized ternary coefficient has modulus at most one. If \(X<8J\), direct finite tabulation is polynomial in \(J\). Thus an individual array entry costs \(\operatorname{poly}(\log N,b)\) and the full \(V_2\)-term average \(R_c(a)\) costs \(D\operatorname{poly}(\log N,b)\). In particular it is affordable for \(W\le\exp(O(Q_N))\) and polynomial-bit precision, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## False coordinates at every paid residue

Fix a power \(3\le D\mid V_3\) of 3 with \(D\le\exp(O(Q_N))\). All \(D\) subgroup averages with orders dividing \(D\) can be evaluated at a label in \(D^2\operatorname{poly}(\log N,b)\) bit operations. Any linear combination of the \(R_c\) with orders dividing \(D\), using coefficients independent of \(a\), is of the form \(G(a)=\sum_x h(x)e_U(ax)\) with
\[
 h(x)=w(x)\!\sum_{\substack{xy=N\bmod V_2\\3\nmid y}}
       w(y)K(x-N/y\bmod D)
\]
for a function \(K\) on \(\mathbb Z/D\mathbb Z\), possibly complex or signed. This includes the trivial character alone by taking \(D=3\) and \(K\) constant. The full \(y\)-support has span less than \(V_2\), so each odd \(x\) has at most one partner. In particular \(h(p)=h(q)=K(0)\).

For each residue \(\delta\bmod D\), put \(P=V_2D\) and take \(\lambda=0\bmod V_2,\ \lambda=\delta\bmod D\) by CRT. In \(I=[X/2,3X/5]\cap\mathbb Z\) count the pairs \(x,y\in I\) satisfying
\[
                         (x-\lambda)y=N\pmod P .
\]
They have tag \(\delta\), unit weight, and \(xy<N\) for all sufficiently large \(N\). The count, uniformly in the shift, is
\[
            \frac{\varphi(P)}{P^2}|I|^2+O\bigl(\sqrt P\log^2(2P)\bigr).
\]
Indeed, complete the two shifted intervals by their normalized additive Fourier expansions. Their nonzero coefficients at \(t\) have magnitude \(O(1/\min(t,P-t))\), and their zero coefficients have magnitude at most one. CRT factors each complete hyperbola sum into binary and ternary sums with unit twists. The bound above gives \(O(\sqrt{P\gcd(t,l,P)})\), since \(N\) is a unit at both primes. For \(g\mid P\) the sum of absolute coefficients on nonzero multiples of \(g\) is \(O(\log(2P)/g)\). Bounding the square root of the gcd by the sum of \(\sqrt g\) over common divisors, the pairs with two nonzero frequencies cost \(O(\sqrt P\log^2(2P)\sum_{g\mid P}g^{-3/2})\). Each axis costs \(O(\sqrt P\log(2P)\sum_{g\mid P}g^{-1/2})\). Both divisor sums are bounded by geometric series at 2 and 3. The origin gives the displayed main term.

Here \(\varphi(P)/P=1/3\) and \(P\asymp XD\), so the main term is \(\gg X/D\) and dominates the error. Each tag therefore has \(\gg X/D\) false first coordinates, disjoint across tags by uniqueness of the \(y\)-partner. On each of these coordinates \(h(x)=K(\delta)\). Hence
\[
 \sum_x |h(x)|^2\gg (X/D)\sum_\delta |K(\delta)|^2,\qquad
 \sum_x |h(x)|\gg (X/D)\sum_\delta |K(\delta)|.
\]
The signed integer coordinates in the support are distinct modulo \(U\). Parseval gives \(\|G\|_\infty\ge(\sum_x|h(x)|^2)^{1/2}\). After any scalar normalization making the response bounded by one, its cyclic coefficient at either factor has magnitude \(O(\sqrt{D/X})\). With spatial one-norm normalization the bound is \(O(D/X)\). These estimates hold with arbitrary signed weights and gain in the specified residue table. Combining residuals of larger order, choosing coefficients as a function of the requested label, and nonlinear postprocessing remain outside the bound. The cost of acquiring the complete factor correlation on general balanced inputs remains open.
