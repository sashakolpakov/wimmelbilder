# Listed threshold banks for an original critical quadratic value

Let \(n=pq\) be a product of two distinct odd primes, without its factors, and let \(L=\lceil\log_2(2n)\rceil\). Draw one critical line with reference \((1,0)^t\), weight \(D=\gcd(v,n)\), and a uniform primitive generator \((u,v)^t\) on it. Fix a unit \(c\bmod n\). After receiving the full coordinate \(u\), supply an affine mark \(X=[A(u^2-cv^2)+B]_n\) and a written list of cyclic intervals.

The entire vector of membership bits of **this one original value \(X\)** has an exact sampler in expected bit work polynomial in \(L\) and the written list size. All intervals and the affine mark may depend on \(u\), but the list is fixed before its answers are generated. Equivalently, for written cuts
\[
             0=t_0<t_1<\cdots<t_b<t_{b+1}=n,
\]
the source returns \(u\) and the unique bin \([t_i,t_{i+1})\) containing \(X\), at polynomial expected cost in \(L+b\). Sort the endpoints of the interval list and remove repetitions to obtain this partition. The cases \(b=0\), deterministic affine marks, and an exposed factor are immediate.

The source strengthens the [single original-quadratic interval bit](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md): the listed answers are coherent for one quadratic value. It does not supply a further conditional refinement after a bin has been returned, or an exponentially large threshold list described by a short adaptive program. The finite-bin construction below uses only positive rejection channels; no Bernoulli amplification is required.

## 1. The remaining mixed law and its scores

Use the exact transverse-coordinate sampler and the local ticket decomposition of the single-bit source. All its exceptional branches expose the semiprime factors; its two unexceptional unmixed branches give either the known point \(u^2\) or the explicitly sampled value \(u^2-cu^2T^2\) for uniform unit \(T\bmod n\). These branches return the full bin directly, after applying the affine mark.

It remains to sample the bin of the fair mixed law: choose one of \(p,q\) as a zero-slope component and take a uniform unit slope at the other, then form the affine \(X\). Denote its cumulative probabilities by
\[
         F_i=\Pr(X<t_i),\qquad s_i=t_i/n,\qquad 1\le i\le b.
\]
Given the factors, a draw of \(X\) takes polynomial expected bit work. For every written boundary there is also a supplied-factor score \(S_i\) with
\[
          \mathbb E S_i=F_i-s_i,\qquad
          |S_i|\le4L/\sqrt{\min(p,q)}.                         \tag{1}
\]
One score is evaluated to any requested absolute precision in polynomial bit work. These are actual quadratic Gauss scores on the appropriate CRT progression, not interval counts. Different score calls may be independent; the construction below requires their individual means and bounds, not a common realization. [Score and arithmetic proof](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md#2-a-supplied-factor-score-for-the-mixed-branch)

Use the deterministic prime searches and rational scales
\[
 R_0=(256L)^2,\qquad R_j=4^jR_0,\qquad
 g_j=8L/\sqrt{R_j}=2^{-j}/32                                \tag{2}
\]
from that source. If no prime has been found through \(R_j\), all cumulative errors in (1) are bounded by \(g_j\). The searches end at \(\lfloor\sqrt n\rfloor\); their cost through \(R\) is \(\sqrt R\,\operatorname{poly}(L)\).

## 2. One uniform variable and a union of strips

At scale \(j\) put
\[
 \mathcal B_j=\bigcup_{i=1}^b
       [\max(0,s_i-2g_j),\ \min(1,s_i+2g_j)] .
                                                                    \tag{3}
\]
These sets are nested. Start by searching through \(R_0\), drawing the actual mixed value if a factor is found. Otherwise draw one uniform \(U\in[0,1]\). Outside \(\mathcal B_0\), output the bin containing \(U\) under the nominal boundaries \(s_i\). Inside it, search through \(R_1\). An unsuccessful search permits narrowing to \(\mathcal B_1\), again using the same \(U\). Continue until either a bin is settled or a factor is found.

Every settled bin is correct for the inverse-CDF draw defined by the true boundaries \(F_i\). Indeed \(F_i\in[s_i-g_j,s_i+g_j]\) at an unsuccessful stage. Outside the larger strips, \(U\) lies on the same side of every nominal and true boundary. At the first successful search, the only remaining task is the conditional inverse-CDF draw on the connected component of \(\mathcal B_{j-1}\) containing \(U\).

Let that component be \([a,d]\), let its width be \(w=d-a\), and let its boundary indices be the consecutive set \(l,\ldots,r\). Write \(g=g_{j-1}\). Then
\[
 a=\max(0,s_l-2g),\qquad d=\min(1,s_r+2g),\qquad
                         w\le4bg.                              \tag{4}
\]
Conditional on reaching this component, \(U\) is uniform there. Its required bin probabilities are
\[
 \frac{F_l-a}{w},\quad
 \frac{F_{l+1}-F_l}{w},\ \ldots,\
 \frac{F_r-F_{r-1}}{w},\quad
 \frac{d-F_r}{w}.                                                \tag{5}
\]
The first and last entries refer to bins \(l-1,r\). If \(l=r\), there are no internal entries. All these masses are nonnegative by the smaller error strips.

## 3. Three positive channels

The factors are now known, so the following repeated trial is paid.

1. Choose one of three channels uniformly.
2. In the direct-value channel, draw an actual mixed \(X\). Accept it precisely when
   \[
   X\in[J_0,J_1),\qquad
   J_0=\begin{cases}0,&a=0,\\t_l,&a>0,\end{cases}\qquad
   J_1=\begin{cases}n,&d=1,\\t_r,&d<1.\end{cases}
   \]
   On acceptance return its actual bin.
3. In the left-edge channel, reject immediately if \(a=0\). Otherwise obtain a fresh score \(S_l\), flip a coin of parameter \(2g+S_l\), and on success return bin \(l-1\).
4. In the right-edge channel, reject immediately if \(d=1\). Otherwise use a fresh score \(S_r\), flip a coin of parameter \(2g-S_r\), and on success return bin \(r\).
5. If the chosen channel rejects, start a new trial.

The score coins are valid: their parameters lie in \([g,3g]\subset[0,1]\), since \(g\le1/32\). A nonclipped left-edge coin has mean
\[
              2g+F_l-s_l=F_l-a,
\]
and the right-edge mean is \(2g-F_r+s_r=d-F_r\). The direct-value channel supplies every internal bin with its actual mass. It also supplies the left edge when clipped at zero, and the right edge when clipped at one. Thus the three channel masses together are exactly the numerators of (5); their sum is \(w\). One trial succeeds with probability \(w/3\), and conditional on success it has exactly distribution (5).

This includes a component equal to \([0,1]\): then only the direct channel can succeed, and it always succeeds when selected. It also includes \(l=r\): the direct interval can be empty, and its channel simply rejects. No zero-probability test is needed. Every component has \(w>0\), so the race terminates almost surely.

The race is generated afresh after the component is identified. It replaces only the unresolved distribution of the original uniform variable on that component. Consequently all returned threshold bits belong to one common CDF draw, even though no actual quadratic value is sampled on most executions.

## 4. Uniform expected bit work

The measure of (3) is at most \(\min(1,4bg_j)\). Therefore the search through \(R_{j+1}\) is reached with probability at most \(4bg_j\); its expected work is
\[
 4bg_j\sqrt{R_{j+1}}\,\operatorname{poly}(L)
                       =\operatorname{poly}(b,L).               \tag{6}
\]
There are \(O(L)\) searches. Sorting cuts, forming the unions and locating the component cost polynomial work in \(b,L\).

At the successful search level, a particular component is reached with probability exactly \(w\). Its positive race has mean \(3/w\) trials. Each fresh trial costs polynomial expected bit work, including a direct CRT draw, interval location, or one supplied-factor Gauss score and an exact coin. Independence of successive trials gives expected total work at most \((3/w)\operatorname{poly}(b,L)\), even though a trial's runtime can depend on its outcome. Multiplication by the reach probability \(w\) pays this entire conditional cost. There are at most \(b\) components. This accounts for arbitrarily narrow components and bins.

The strip boundaries have \(O(L)\)-bit rational descriptions. Exact comparisons with the same uniform binary tape are refined until settled. With \(O(bL)\) tested boundaries, the union bound on unresolved dyadic intervals gives polynomial expected precision in \(L+\log(2b)\). Score coins use fresh independent tapes and absolute enclosures. A score is needed to only the precision demanded by that comparison, with a geometric precision tail; the factor \(1/g\) is not used in their parameters. The positive-race bound therefore pays arithmetic and random bits, not only the number of target samples.

For a single lower-clipped strip, this also simplifies the base construction. The direct channel has mean \(F\), and the nonclipped right score channel has mean \(s+2g-F\). Their positive race returns the bit with probability \(F/(s+2g)\), with expected cost proportional to the inverse strip width. The strip's reach probability cancels that cost. Thus the clipped cases admit a direct alternative to the Bernoulli factory used in the earlier single-bit proof.

The result covers a whole written threshold bank, however short its bins are. It also covers a fully written finite threshold decision tree by listing all its cuts before sampling. A compact adaptive tree can have exponentially many distinct cuts, and the argument charges the actual written list. In particular it does not turn a logarithmic sequence of conditioned refinements into a draw of the entire critical quadratic value. The remaining all-input \(L_N[1/4,O(1)]\) factoring goal is not inferred from this finite observation source.

The union-of-strips proposal was developed with ROOT. The positive-channel completion incorporates the independent observation from the biased-conic reviewer that a direct target coin and a positive complementary score can replace endpoint amplification.
