# Complete inverse-graph contractions with multiplicative characters

This note records a paid complete-graph contraction for written sparse character weights, its visibility limitation, and an acquired normal form for uniform subgroup projections. All three statements keep the physical weight and every clip explicit. They do not acquire the far-left Cauchy-profile sums in [the visible dyadic bank](explicit-visible-profiles-on-a-dyadic-product-guard.md), and they give no lower bound for other algorithms.

## A paid sparse contraction

Let \(m\ge1\), \(M=2^m\), let \(N\ge3\) be odd, and put \(G=(\mathbb Z/M\mathbb Z)^\times\), \(q=|G|\). The complete canonical inverse graph is
\[
              \Gamma_N=\{(x,[Nx^{-1}]_M):x\in G\}.
\]
For \(m\ge3\), each unit has unique coordinates \(x=(-1)^\sigma5^u\), with \(\sigma\in\{0,1\}\) and \(u\bmod T\), \(T=2^{m-2}\). Characters have the explicit encoding
\[
 \chi_{a,b}((-1)^\sigma5^u)=(-1)^{a\sigma}e^{2\pi i bu/T},
 \qquad a\bmod2,\quad b\bmod T.                               \tag{1}
\]
The sign follows from reduction modulo four. Successively comparing powers modulo \(2^{j+3}\) recovers the bits of \(u\): multiplication by \(5^{2^j}\) flips the next available bit because \(v_2(5^{2^j}-1)=j+2\). Thus these coordinates, including those of \(N\), cost polynomial bit work in the input length and \(m\). The cases \(m=1,2\) are constant-size groups. [Signed base-five coordinates](witt-digit-sections-and-inverse-carry-counts.md#signed-logarithms-of-the-section)

Suppose the entire weight is supplied as a list of \(s\) terms
\[
                    W(x,y)=\sum_{\ell=1}^s c_\ell
                                      \chi_\ell(x)\psi_\ell(y),
                                                                    \tag{2}
\]
with characters encoded as in (1) and ordinary rational complex coefficients. On \(\Gamma_N\), each term is \(c_\ell\psi_\ell(N)(\chi_\ell\psi_\ell^{-1})(x)\). Character orthogonality therefore gives
\[
 \sum_{(x,y)\in\Gamma_N}W(x,y)
             =q\sum_{\ell:\,\chi_\ell=\psi_\ell}c_\ell\psi_\ell(N).
                                                                    \tag{3}
\]
Equality of the character indices is an exact integer test. The right side is a compact list of at most \(s\) roots of unity with known rational coefficients. It can be evaluated to absolute error \(2^{-b}\) in polynomial bit work in the whole written list, \(m\), and \(b\). Indeed, polynomially many guard bits cover the factor \(q\), coefficient heights and the list size; ordinary rational-angle exponential evaluation suffices. No enumeration of the \(q\) graph points or all characters is performed. A relative guarantee for a small, cancellation-dominated answer would require its own scale certificate.

The key input is the written representation (2). An interval, the proper ordered cap, a prefix, or a canonical-coordinate rational weight must be included inside \(W\) before (3) applies. Multiplying a short character list by such a mask does not preserve a short list automatically. The analogous torus-coset step in [binomial elimination](binomial-elimination-for-weighted-character-sums.md#weighted-character-sums-on-a-torus-coset) likewise retains the written weight and charges the remaining phase/weight representation; its finite-field presentation is not a free conversion of these integer-coordinate weights.

## Sparse support and true-point mass

Identify a function on \(\Gamma_N\) with its function of \(x\in G\). Suppose \(W\) has at most \(s\) distinct nonzero multiplicative Fourier coefficients. The list (2) implies this with at most its written length, even if terms coincide or cancel. With normalized Fourier coefficients,
\[
 \widehat W(\chi)=q^{-1}\sum_{x\in G}W(x)\overline{\chi(x)},
 \qquad |\widehat W(\chi)|\le\|W\|_1/q.
\]
It follows that \(\|W\|_\infty\le s\|W\|_1/q\). For any set \(T_0\) of \(R\) true points,
\[
 \left|\sum_{x\in T_0}W(x)\right|\le\frac{sR}{q}\|W\|_1.       \tag{4}
\]
For \(W\ge0\), \(W\not\equiv0\), this says that its true mass fraction is at most \(sR/q\). For a nonnegative actual weight \(A\) with positive total mass, even a signed or complex approximation obeying
\(\|A-W\|_1\le\epsilon\|A\|_1\) gives
\[
 \frac{\sum_{T_0}A}{\sum_G A}
          \le\epsilon+(1+\epsilon)\frac{sR}{q}.                \tag{5}
\]
This follows from (4), the triangle inequality on \(T_0\), and \(\|W\|_1\le(1+\epsilon)\|A\|_1\). Thus relative \(L^1\) approximation of the actual weight, at error less than its desired constant visibility, does not avoid the support cost.

For odd \(N\) and the largest power of two \(M<N\), one has \(q=M/2>N/4\). Every proper odd factor pair has both coordinates at most \(N/3<M\), so all such pairs occur on the canonical graph. Their number \(R\) is at most \(2\sqrt N\). Consequently constant true mass fraction in (4), or in (5) with a smaller fixed error, requires \(s=\Omega(\sqrt N)\). For a distinct odd semiprime there are two ordered orientations, so \(s=\Omega(N)\); an ordered weight has at most one of these points. These are support bounds for this character representation, not complexity lower bounds for another sum algorithm.

In particular the ordered cap and any additional clip must be zero-extended on the complete graph *inside* the Fourier expansion. A claim of sparsity only before clipping does not meet the hypothesis. If one begins with physical operands extending above \(M\), a nonnegative sum over their canonical lifts can first be pushed onto \(\Gamma_N\); acquiring a short expansion of that pushed weight is still an extra task. True proper-factor lifts are already canonical.

## Uniform subgroup projections reduce to ordinary low-bit guards

Here is a separate positive normal-form operation. Let \(m\ge2\), and supply odd residue generators for a subgroup \(H\le G\). Put \(H_0=H\cap\{x:x\equiv1\pmod4\}\). If every supplied generator is one modulo four, these generators generate \(H_0\). Otherwise choose one generator \(w\equiv3\pmod4\). Then \(H_0\) is generated by the original one-modulo-four generators, \(w^2\), and \(g w^{-1}\) for the other three-modulo-four generators. This follows by separating the parity of occurrences of \(w\) in any word in the abelian group.

Compute those generators modulo \(M\), and let \(d\) be the minimum of their valuations \(v_2(h-1)\), capped at \(m\); an empty list or identity-only list has \(d=m\). Put \(D=2^d\). Then \(2\le d\le m\), and
\[
                         H_0=\{x\in G:x\equiv1\pmod D\}.
                                                                    \tag{6}
\]
For a nonidentity minimizing generator \(h=1+2^d u\), \(u\) odd, repeated squaring gives \(v_2(h^{2^j}-1)=d+j\). It therefore has order \(2^{m-d}\), equal to the size of the class in (6), and generates that entire class. Every other kernel generator lies in it. The identity case is immediate. If a three-modulo-four generator exists, \(H=H_0\sqcup wH_0\); otherwise \(H=H_0\). This includes \(m=2\) and trivial subgroups. All inversions, multiplications and valuations cost polynomial bit work in \(m\) and the supplied generator list, without enumerating \(|H|\).

It follows pointwise that the product-residue condition \(xy\bmod M\in NH\) is either
\[
 xy\equiv N\pmod D,
 \quad\text{or}\quad
 [xy\equiv N\pmod D]\ \lor\ [xy\equiv Nw\pmod D].              \tag{7}
\]
The two classes in the second case are disjoint, since \(D\ge4\) and \(w\equiv3\pmod4\). A complete uniform annihilator-character projection is precisely this coset indicator: \(|H^\perp|^{-1}\sum_{\chi\in H^\perp}\chi(zN^{-1})=1_{z\in NH}\) for units \(z\). Formula (7) computes its support without materializing the annihilator list.

On any fixed physical clip, with any fixed nonnegative word energy, all exact product-\(N\) words lie in the first class. The optional second class adds only false mass. Hence the true energy fraction for the \(NH\) guard is at most that for the single ordinary guard \(xy\equiv N\pmod D\), whenever the first denominator is positive. If it is zero, the true mass is zero too. The comparison holds for each reading \(g\) with energy \(|g|^2\), and thus also for the best reading in the same supplied bank. The clip is retained unchanged in this pointwise comparison; no clipped count or weighted sum is thereby acquired.

This subgroup statement concerns a uniform complete projection. Arbitrary nonuniform or signed character filters are different; a written sparse one is governed by (3)–(5). Neither the subgroup normal form nor sparse orthogonality supplies the canonical Cauchy-profile expansion, its far-left joint dyadic aggregate, or a quarter-cost algorithm for finding a factor-containing clip.
