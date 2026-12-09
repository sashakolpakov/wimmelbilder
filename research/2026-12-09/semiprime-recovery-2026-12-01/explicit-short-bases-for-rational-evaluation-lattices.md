# Explicit short bases for rational evaluation lattices

Let \(N\ge3\), \(d\ge1\), and \(a\ge b\ge1\) be integers with \(\gcd(a,b)=1\). Define
\[
 E(h)=\sum_{i=0}^d h_i a^i b^{d-i},\qquad
 \Lambda_N=\{h\in\mathbb Z^{d+1}:E(h)\equiv0\pmod N\}.                    \tag{1}
\]
For \(a\ge2\), an explicit basis of determinant \(\pm N\) is computable in \(\operatorname{poly}(d,\log N,\log a)\) bit work. Its centered fundamental parallelepiped has coordinate radius
\[
 \eta=\left\lceil\frac{N}{2a^d}+\frac{(d+5)a}{4}\right\rceil.             \tag{2}
\]
Thus \(a^d\ge N/2\) gives \(\eta=O(da)\). The construction also supplies an exact uniform sampler on sufficiently wide affine boxes, with constant rejection probability. These are elementary lattice operations, not an all-input \(L[1/4,O(1)]\) factoring theorem.

The motivating comparison is Proposition 2.2, pp.8–9, and the basis/box step of Lemma 4.2, pp.29–31, in the [pinned Cogentic manuscript](https://raw.githubusercontent.com/google-research/google-research/ff7ba34ff3028a22bd7ff3b7a89b6fdcc306b690/cogentic_research_papers/integer_factorization/paper.pdf), *Unconditional Integer Factorization in Time L_N[1/3,O(1)]*. The authoritative PDF has 1,072,968 bytes and SHA256 `9ac07593ca90c0f315af0b0214320823a43e7c905e6700948261ebb09a4d537d`; its commit is `ff7ba34ff3028a22bd7ff3b7a89b6fdcc306b690`. The inspected OCR has SHA256 `f32a3f5512ffa6e3dae03e39151101c9876d57bfcae722d72f625215a9640066`. Only the cited lattice/sampling ingredient is compared here; the manuscript's complete factoring theorem is not audited. The explicit-basis idea and architectural comparison are from the current root discussion.

## Exact kernel and lifted evaluations

With the coefficient convention in (1), put
\[
                   v_i=b e_{i+1}-a e_i\quad(0\le i<d).                  \tag{3}
\]
These vectors are a \(\mathbb Z\)-basis of \(\ker E\). Indeed \(E(v_i)=0\). If \(E(h)=0\), reduction modulo \(a\) gives \(a\mid h_0\), because \(b\) is invertible modulo \(a\). Subtract an integer multiple of \(v_0\) to clear coordinate zero, then divide the remaining evaluation identity by \(a\). Repeat with \(v_1,\ldots,v_{d-1}\). The last coordinate must vanish. Independence follows from the first nonzero coordinate. No saturation or missing index occurs.

For any integer target \(T\), construct \(c(T)\). Set \(R_0=T\). For \(0\le i<d\), choose a centered residue with a fixed even-modulus tie rule:
\[
 c_i\equiv R_i b^{-(d-i)}\pmod a,\quad |c_i|\le a/2,\qquad
 R_{i+1}=(R_i-c_i b^{d-i})/a;\qquad c_d=R_d.                             \tag{4}
\]
Every division is exact. Unwinding gives \(E(c(T))=T\), and
\[
 c_d=\frac{T}{a^d}-\sum_{k=1}^d c_{d-k}(b/a)^k,\qquad
 |c_d|\le\frac{|T|}{a^d}+\frac a2\sum_{k=1}^d(b/a)^k
       \le\frac{|T|}{a^d}+\frac{da}{2}.                                \tag{5}
\]
All intermediate integers have bit length polynomial in \(d,\log a,\operatorname{bits}T\). One extended-Euclidean inversion of \(b\) modulo \(a\), modular powers and exact divisions therefore acquire the vector at polynomial bit cost.

Set \(c=c(N)\) and
\[
                         B=[v_0\ \cdots\ v_{d-1}\ c].                   \tag{6}
\]
Its last-column cofactors are \((-1)^d a^i b^{d-i}\), so \(\det B=(-1)^dN\). More directly, any \(h\in\Lambda_N\) has \(E(h)=jN\), and \(h-jc\in\ker E\). Thus (6) spans exactly \(\Lambda_N\), of index \(N\). Its vector norms are \(O(da+N/a^d)\).

For \(P=B[-1/2,1/2)^{d+1}\), an interior coordinate has magnitude at most \((a+b+|c_i|)/2\le5a/4\); the first is at most \((a+|c_0|)/2\), and the last at most \((b+|c_d|)/2\). Equation (5) proves \(P\subseteq[-\eta,\eta]^{d+1}\) with (2), including \(d=1\). This sparse-row argument avoids an additional factor of the dimension in the radius.

If \(a=b=1\), use (3) and \(c(T)=Te_0\) directly, with radius \(O(N+d)\). Under \(a^d\ge N/2\), this case forces \(N\le2\), outside the opening range; no inverse modulo one is requested.

## Arbitrary affine targets and exact wide-box sampling

For a homogeneous residue \(\tau\pmod N\), choose its centered representative \(T\) and set \(c_*=c(T)\). Its solution set is exactly \(c_*+\Lambda_N\), even when \(T\) is not a unit. If \(\gcd(b,N)=1\), let \(\alpha=ab^{-1}\pmod N\). The ordinary condition \(\sum_i h_i\alpha^i\equiv r\pmod N\) is the homogeneous condition with \(\tau\equiv b^d r\pmod N\). Coprimality with \(N\) is needed only for this identification, not for the determinant or basis proof.

Let \(n=d+1\) and \(\mathcal B=\prod_i[A_i,B_i]\) have integer endpoints and widths \(W_i=B_i-A_i\). Define \(\mathcal B^+\) by expanding every endpoint by \(\eta\), and \(\mathcal B^-\) by contracting them. Draw \(x\) uniformly from \(\mathcal B^+\cap\mathbb Z^n\), compute exactly
\[
 k=\left\lfloor B^{-1}(x-c_*)+\tfrac12\mathbf1\right\rfloor,
                         y=c_*+Bk,                                    \tag{7}
\]
and accept iff \(y\in\mathcal B\). Rational Gaussian elimination acquires \(B^{-1}\) with polynomial bit lengths. Formula (7) gives the unique \(y\) in the affine lattice with \(x-y\in P\); the half-open convention settles ties.

Every accepted site \(y\) has exactly \(N\) integer preimages in \(y+P\), all inside \(\mathcal B^+\). This cardinality is the index: a half-open fundamental parallelepiped contains one integer representative of every class of \(\mathbb Z^n/\Lambda_N\). Accepted outputs are therefore exactly uniform. Every integer \(x\in\mathcal B^-\) is accepted, so when \(W_{\min}\ge16n\eta\),
\[
 \Pr(\mathrm{accept})\ge\prod_i
 \frac{W_i+1-2\eta}{W_i+1+2\eta}
 \ge1-\frac{4n\eta}{W_{\min}}\ge\frac34.                               \tag{8}
\]
The same tiling gives
\[
 \frac{|\mathcal B^-\cap\mathbb Z^n|}{N}
 \le|(c_*+\Lambda_N)\cap\mathcal B|
 \le\frac{|\mathcal B^+\cap\mathbb Z^n|}{N}.                             \tag{9}
\]
In particular every such wide box is nonempty. The analogous relative count error is \(O(n\eta/W_{\min})\), compared with the full integer-box count divided by \(N\).

Sampling each integer coordinate by rejection from binary strings needs expected fewer than two proposals. The entire sampler has polynomial expected bit work in the box description, \(d,\log N,\log a\), and expected at most \(4/3\) outer proposals. It uses no factorization. A cap of \(K\) outer proposals gives failure probability at most \(4^{-K}\); this does not certify emptiness of narrower boxes. A deterministic time cap also requires capping the elementary uniform-integer draws, with their separate exponentially small failure allowance.

This directly replaces the exponentially dimension-dependent LLL radius in the cited basis/box subroutine when its rational-root hypothesis is available. It does not replace the remaining Laplace-tail, evaluation-fiber, norm, smoothness, or reconstruction arguments. The proof here needs no LLL approximation factor.

## Architectural scope of the improvement

The following is only a conditional parameter invoice. Suppose an architecture with log-input scale \(\mathcal L=\log N\), log-work allowance \(T\), and polynomial degree \(d\) still has a smoothness parameter satisfying
\[
 u\ge c\left(\frac{\mathcal L}{dT}+d\right),\qquad
                         u\log u\le CT                               \tag{10}
\]
for fixed positive constants in its asymptotic range. Then necessarily
\[
                  T^3\ge c'\mathcal L(\log\mathcal L)^2.                \tag{11}
\]
If \(T\ge\sqrt{\mathcal L}\), this is automatic for large \(\mathcal L\). Otherwise arithmetic-geometric mean gives \(u\ge2c\sqrt{\mathcal L/T}\), so \(\log u\ge\tfrac15\log\mathcal L\) for all sufficiently large inputs. Substitute this into (10) and square. Thus removing this particular lattice-basis loss does not by itself make (10) compatible with the desired quarter-scale \(T=O(\mathcal L^{1/4}(\log\mathcal L)^{3/4})\).

No general factoring lower bound, nor a bound on an architecture that avoids (10), is asserted. The positive output is the explicit basis, its polynomial radius, arbitrary affine representatives, and exact wide-box sampler. A different arithmetic or smoothness acquisition would still be required for the all-input target.
