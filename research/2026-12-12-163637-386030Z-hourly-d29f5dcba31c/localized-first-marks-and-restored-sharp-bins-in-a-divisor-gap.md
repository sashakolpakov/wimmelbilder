# Localized first marks and restored sharp bins in a divisor gap

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, with least native prime \(p\), \(q=n/p\) and \(s=(p-1)/2\). A supplied pad \(m\) preserves \(p\) and is coprime to \(n\). On the physical pair from one common rank use \(A=[3x-y]_m,\ B=[n(x-y)]_m\). The published identities say that \(A\) is uniform independently of \(W=I-J\), with \(I,J\) independent uniform integers on \([0,s-1),[0,s)\), and \(B=[q(A-2W)]_m\). They apply to composite pads as well: the physical difference is uniform modulo \(m\), and \(p\) is invertible there. [Affine-frame identity](https://github.com/sashakolpakov/wimmelbilder/blob/cb8c0beb8d9f292cb4af8a2917b5448b7badc686/research/2026-12-12-161457-977712Z-hourly-d8b2c4c4b71e/conditional-half-bits-in-one-affine-frame-of-a-padded-divisor-gap.md).

Two localized laws below admit exact numerical outputs from an unfactored input. The first uses a sum of independent uniforms to concentrate the first mark near a chosen public center. It reports a fine first congruence, the whole second residue with independent additive noise, and the ordinary sharp bin of the original second residue. The second conditions on an explicit union of disjoint first intervals. It reports the complete second interval index together with the first interval's gcd and, in a public family, its Jacobi symbol.

## Completing one uniform block

Choose \(t\mid m\), \(k\ge1\), a public integer \(c\), and put
\[
        D=\left\lceil\frac{2m}{t\lfloor\sqrt n\rfloor}\right\rceil .
\]
To define the localized experiment take \(k\) independent uniform integers \(A_i\in[0,tD)\) and set \(A=[c+\sum_i A_i]_m\). Draw \(W\) independently with its original physical law. This is positive reweighting of the original first mark by its publicly specified discrete convolution. Independently of these variables take \(E_i\) uniform on \([0,nt)\), and put \(U=[B+\sum_i E_i]_m\). Given \(T\) distinct internal cutoffs in \([0,m)\), the reported outputs are \(A\bmod t\), the **full numerical \(U\)** and the bin containing the **unperturbed \(B\)**. The proof allows the cutoffs to use the first congruence, provided they are fixed before revealing \(U\).

Write \(F(n)\) for the expected bit cost of an independent algorithm to find the least native prime. In addition to polynomial work in the written data and \(k,T\), the factor cost of exact sampling is at most a constant times
\[
           \min\{1,\;2^{-k}+(1+T)knt/m\}\,F(n).                  \tag{1}
\]
In particular take \(k=\operatorname{bitlen}(n)+2\) and \(m/t\) substantially larger than \((1+T)kn^{3/2}\). Ordered trial division already gives polynomial expected bit work. The observable congruence can itself have many binary digits: for example \(t\) may be a supplied prime exceeding \(\sqrt n\), and \(m/t\) a sufficiently large supplied prime. Coprimality to \(n\) is checked directly. The first mark, on the unwrapped axis, has variance \(k((tD)^2-1)/12\). Adjusting \(c\) centers it to the nearest half-integer at any desired location. When \(t/m\ll1/\sqrt n\), its standard deviation divided by \(m\) is \(O(\sqrt{k/n})\). Thus a fixed multiple of this width contains a constant fraction of the reweighted first law, while a uniform first mark falls there with probability \(O(\sqrt{k/n}+1/m)\). The output noise moves the second residue by at most \(k(nt-1)\) lattice sites on the circle.

To prove (1), independently expose the residues \(r_i=A_i\bmod t\), leaving \(A_i=r_i+tL_i\) with \(L_i\) uniform on \([0,D)\). These residues already give the requested first mark because \(t\mid m\). For the proof decompose each noise as \(E_i=qtJ_i+R_i\) with independent uniforms \(0\le J_i<p,\ 0\le R_i<qt\). Then
\[
 C_i=qtL_i+R_i\sim\operatorname{Unif}\{0,\ldots,K-1\},\quad K=qtD\ge2m,
 \qquad U=\left[q(c+\sum r_i-2W)+qt\sum J_i+\sum C_i\right]_m.  \tag{2}
\]
Write \(K=Lm+d\) with \(0\le d<m\). Call a block complete when \(C_i<Lm\). On any flag pattern with at least one complete block the whole \(U\) is uniform modulo \(m\), independently of the pattern, of \(W,J_i\) and of the exposed residues. The exceptional probability for no complete block is \(\rho=(d/K)^k\le2^{-k}\).

Use a public gate of probability \(2^{-k}\). On opening, learn \(p\) and retain the exceptional branch with probability \(2^k(d/K)^k\). On that branch sample all \(C_i\) in the terminal range \([Lm,K)\), and \(W,J_i\) normally. Equation (2), followed by subtracting the actual noises \(qtJ_i+(C_i\bmod qt)\), produces both second reports. Zero terminal length gives zero exceptional probability. All branch coins use integers of polynomial bit length.

On the complementary branch draw \(U\) uniformly. If its circular distance from every bin boundary, including zero, exceeds \(k(nt-1)\), return its own bin for \(B\). Otherwise learn \(p\) and restore \(B\) **conditional on this already drawn \(U\)**. Draw independent complete flags with success probability \(Lm/K\), conditioned on at least one success; rejection takes at most two attempts on average. Draw \(W,J_i\) normally and choose one complete block as a pivot. Draw all the other \(C_i\)'s independently in their indicated ranges. In (2), \(U\) fixes the pivot residue modulo \(m\); add a uniform multiple of \(m\) with quotient in \([0,L)\). This is exactly the original conditional law, since the full pivot had one representative per residue in each complete period. Subtraction of the recovered noises yields the sharp bin on that same numerical output. The boundary branch has probability \(O(\min(1,(1+T)knt/m))\) by uniformity of \(U\). The same coupling bounds the total variation from a uniform numerical second residue recorded with its own bin by \(2^{-k}+O((1+T)knt/m)\), even after fixing all the exposed first residues. This quantifies the native information left in the inexpensive parameter regime. It also proves (1) without summing a polynomial weight over possible first marks. Keeping the actual sharp bin is important near a boundary; an independently resampled bin generally gives a different joint law.

## A sparse union with a complete second index

Here the first admission is a literal union of canonical intervals. Choose any integer \(T\ge2\) coprime to \(n\) and \(m\ge16nT\) satisfying the pad assumptions. Put \(H=\lfloor m/(16nT)\rfloor\). Admit exactly the physical residues
\[
        A=[\lfloor mj/T\rfloor+r]_m,\qquad 0\le j<T,\quad |r|\le H. \tag{3}
\]
These windows are disjoint, including the one that wraps through zero. Every pair \((j,r)\) has the same original mass \(1/m\). The total admission mass \(T(2H+1)/m\) lies between \(1/(16n)\) and \(3/(16n)\). Conditional on admission, the index \(j\) and offset \(r\) are independent uniforms and \(W\) keeps its original law.

Compute the second index by rounding \(TB/m\) to the nearest integer modulo \(T\). For every admitted tuple it equals
\[
                            v=[qj]_T.                              \tag{4}
\]
Indeed \(B/m\) is within circular distance \(q(H+1)/m+n/m\) of \(qj/T\), because \(|2qW|<n\). Multiplying by \(T\) gives at most \(3/16<1/2\); thus no rounding ambiguity occurs. As \(q\) is a unit modulo \(T\), \(v\) is uniform, with \(\gcd(v,T)=\gcd(j,T)\). An exact sampler returns the observed signed offset, the first index's gcd and the entire second index by drawing just a uniform \(r\) and uniform \(v\). No enumeration of the \(T\) windows is needed. Restricting the sampler to units can equivalently be done by sampling a uniform unit \(v\).

A nontrivial first sign is available if \(T\equiv1\bmod4\) and \(T\equiv1\bmod n\); \(T=4n+1\) always works. Jacobi reciprocity gives \((q/T)=(T/q)=1\) for the odd native cofactor, including repeated primes. Hence \((j/T)=(v/T)\), also when either symbol vanishes. Compute this symbol by the ordinary Euclidean algorithm and return it alongside the gcd and the full second index. The sign and index can be strongly correlated under the admitted physical law; their deterministic relation is public.

In contrast, exposing both numerical indices on a unit first index gives \(q\bmod T=vj^{-1}\bmod T\). At \(T=4n+1\) this is \(q\) itself. The paid joint report (4) retains precisely the stated public first tags. Neither of these localized samplers supplies this additional numeric first index or an all-input quarter-time factoring algorithm.

## Exact checks

The registered circuit controls enumerated 614,876 native increment, noise and offset tuples on three inputs, over five parameter profiles. All 565 nonempty cells of the branch, full noisy output and sharp-bin histograms were reproduced by inversion. All 127 individual outputs tested for a complete circuit had exactly equal mass within their respective profile. Four hundred small seeded calls included 37 all-residual draws and 363 sharp boundary repairs. At a 239-bit balanced input, 32 additional calls used a 127-bit first congruence and a product of the 127-bit and 521-bit Mersenne primes for \(m\). They all returned a full noisy residue and a certified original bin without calling the factor backend.

The comb checks compared 50,680 admitted index, offset and triangular-coordinate cases on eight inputs. At \(T=4n+1\) these included 3,724 signed index checks and 748 zeros. Another 320 seeded draws exercised the gcd and optional Jacobi reports. These tests grade the positive samplers; the stronger observation exposing both numerical indices is a separate factor receiver.
