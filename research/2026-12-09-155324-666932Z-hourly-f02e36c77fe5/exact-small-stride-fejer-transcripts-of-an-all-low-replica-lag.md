# Exact Fejér transcripts of one all-low replica lag at small signed strides

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\) a binary integer. On triples \(u,J_1,J_2\in\mathbb Z/n\) take the globally normalized weights \(\lvert F_n(u+nJ_1)F_n(u+nJ_2)\rvert^{2m}\), where \(F_n(t)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma t)\) and \(e_N(t)=\exp(2\pi i t/N)\). Let \(W=2(J_1-J_2)\bmod n\). A public policy selects an integer stride \(s\) and a width \(B=2^q\) from its previous labels. It receives \(a\in[0,B)\) with conditional probability
\[
 K_B(sW/n-a/B),\qquad K_B(t)=B^{-2}\left|\sum_{j=0}^{B-1}e^{2\pi ijt}\right|^2 .
\]
All observations use the same \(W\), with fresh channel randomness at each step. Assume a supplied bit-work bound on the policy, including depth and the written sizes of its questions along every path. Fix its public randomness.

**Exact sampler.** Follow the public path on which all labels are zero. For its strides and widths \(s_i,B_i\), choose the least signed representative of each stride modulo \(n\). Independently draw \(U_i,V_i\) uniformly in \([0,B_i)\), and set \(k\) to the least signed residue of \(\sum_i s_i(U_i-V_i)\) modulo \(n\). The sampler factors \(n\) only on a gate of probability
\[
 R=\mathbb E\,\min\{1,2L k^2/(m+1)\}
 \ \le\ \min\left\{1,\frac{L}{3(m+1)}\sum_i s_i^2(B_i^2-1)\right\}.       \tag{1}
\]
Its expected bit work is polynomial in the policy bound, \(L\), and \(\log(2m)\), plus \(R\) times the cost of factoring \(n\). With a deterministic \(n^{1/4}\operatorname{poly}(L)\) factorization, the additional work is polynomial when \(\sum_i s_i^2(B_i^2-1)\le m n^{-1/4}\operatorname{poly}(L)\). The result includes zero and nonunit strides. For a random public policy average (1) over its initial randomness. The output is the complete requested transcript. [Fejér channel and adaptive bit implementation](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-actual-label-from-the-warm-bank) · [Deterministic factorization cost](scaled-signed-estimates-for-hard-cells-of-a-squared-lag.md)

## A folded binomial bound at every power

For each whole prime power \(D\parallel n\) put \(P=n/D\). In centered representatives, \(r=[2P^{-2}u]_D\), and \(r+Dx_i\equiv2P^{-2}(u+nJ_i)\pmod{D^2}\). CRT is bijective on the three original words. The local triples are independent with weights \(w(r,x_1)w(r,x_2)\), each divided by its own joint normalizer, where \(w(r,x)=\cos^{2m}(\pi(x+r/D)/D)\). Subtraction gives \(W/n\equiv\sum_D(x_1-x_2)/D\pmod 1\). Thus a global frequency \(k\) uses local frequency \(k\bmod D\). [Replica coordinates and normalization](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law)

Write \(c_a=4^{-m}\binom{2m}{m+a}\), extended by zero, and \(h_a=c_a/c_0\). Fold \(c_a\) modulo \(D^2\) to \(f(t)=\sum_{a\equiv t\bmod D^2}c_a\). The local characteristic is
\[
 \Phi_D(k)=\frac{\sum_{t\bmod D^2,\ t\equiv k\bmod D} f(t)^2}
                  {\sum_{t\bmod D^2,\ t\equiv0\bmod D} f(t)^2}.
\]
It is real, nonnegative, and at most one. A supplied \(D\) has a deterministic evaluator to absolute error \(2^{-b}\) in polynomial time in \(b,\log D,\log(2m)\). This formula and evaluator include the fine aliases when \(2m\ge D^2\). [Folded characteristic and supplied-component evaluator](all-low-replicas-and-their-folded-binomial-characteristics.md)

For all integers \(a,k\),
\[
                       c_{a+k}+c_{a-k}\ \ge\ 2h_k c_a.                 \tag{2}
\]
It suffices to take \(|a|\le m\) and \(0\le k\le m\). On \([-m,m]\) each function \(\max\{0,(m-j-x)/(m+j+1+x)\}\) is nonnegative, decreasing and convex for \(0\le j<k\). Their product \(G(x)\) has those properties too. For two such functions, multiply their convex chord bounds and use the fact that the endpoint differences have the same sign. Induction gives the product claim. At integer \(a\), \(G(a)=c_{a+k}/c_a\), including the truncated endpoint. Symmetry and \(G(a)+G(-a)\ge2G(0)\) prove (2).

Sum (2) in a fine residue class. Squaring and applying \((A^2+B^2)/2\ge((A+B)/2)^2\) gives \([f(t+k)^2+f(t-k)^2]/2\ge h_k^2 f(t)^2\). Sum over \(t\equiv0\bmod D\); the translated sums agree by evenness. Thus \(\Phi_D(k)\ge h_k^2\). For \(0\le k\le m\), the product for \(h_k\) gives \(1-h_k\le\sum_{0\le j<k}(2j+1)/(m+j+1)\le k^2/(m+1)\). The same last inequality holds beyond the support and at negative \(k\). Since \(\omega(n)\le L\), the full characteristic \(\Phi(k)=\prod_D\Phi_D(k)\) satisfies
\[
              0\le1-\Phi(k)\le1-h_k^{2\omega(n)}
                  \le\min\{1,2Lk^2/(m+1)\}.                         \tag{3}
\]

## Exact correction of the public zero path

Let \(q_*\) be the true probability of leaving that path at least once. Conditional on \(W\) the probability of leaving is \(1-\prod_i K_{B_i}(s_iW/n)\). Since \(K_B(t)=\mathbb E e^{2\pi i(U-V)t}\) for independent uniform \(U,V\in[0,B)\), one has \(q_*=\mathbb E_k[1-\Phi(k)]\). Draw the auxiliary \(k\) in the statement and open a gate with rational probability \(\rho_k=\min\{1,2Lk^2/(m+1)\}\). On a closed gate return the zero path. On opening, factor \(n\) and accept a second coin of mean \((1-\Phi(k))/\rho_k\), returning the zero path if it rejects. The ratio belongs to \([0,1]\) by (3). For lazy uniform comparison, \(j+O(1+\log L+\log(1/\rho_k))\) absolute bits in each local factor give \(j\) absolute bits in the ratio. On an open gate \(\rho_k\ge\min(1,2L/(m+1))\). The precision guard is therefore polynomial in the input length, and the continuous uniform draw separates almost surely, including when the ratio is an endpoint.

The two coins accept with probability exactly \(q_*\). On acceptance draw fresh factored native transcripts with the original public policy randomness, stopping at the first transcript that leaves the zero path. This gives the true conditional law away from that path. For \(q_*>0\) the conditional mean number of draws is \(1/q_*\), paid with unconditional probability \(q_*\). Even if the cost per draw depends on its outcome, the expected work of the stopped draws is the unconditional mean work of one draw divided by \(q_*\), by summing over trials reached before their independent fresh randomness. When \(q_*=0\) the correction is never entered. Finally \(\mathbb E(U_i-V_i)=0\), \(\mathbb E(U_i-V_i)^2=(B_i^2-1)/6\), and reducing the integer sum to a least signed residue can only decrease its square. These facts give (1).

## Full draws with supplied factors

Here is an elementary local sampler for the all-low triple with a uniform expected cost for every binary \(m\). Write \(\alpha=m/D^2,\ \eta=r/D\), and \(g_T(z)=2^{-\lfloor |z|/T\rfloor}\) on \(\mathbb Z\) for integer \(T\ge1\). Its total mass is \(4T-1\). To draw from it, take a shell index with probabilities \(2^{-j-1}\), a uniform offset in \([0,T)\), and a fair sign. Thin the doubled proposal mass at zero by a factor \(1/2\). Reject any proposed triple outside the three centered ranges. Inside those ranges, accept its true weight divided by its unnormalized envelope.

When \(\alpha\le1\), take uniform centered \(r\) and two independent \(g_T\) coordinates, \(T=\lceil D/\sqrt m\rceil\). For integer \(x\), \(|x+\eta|\ge|x|/2\); the Gaussian upper bound \(w(r,x)\le e^{-\pi^2\alpha(x+\eta)^2}\) implies \(w(r,x)\le g_T(x)\). The envelope mass is at most \(16DT^2\le64D/\alpha\). Meanwhile \(\sum_{r,x}w(r,x)\ge D^2c_0\) by the nonnegative binomial expansion and summation on the full \(D^2\)-grid. The central coefficient obeys \(c_0\ge1/(2\sqrt m)\), by induction from \(m=1\) using the ratio \((2m+1)/(2m+2)\). Cauchy–Schwarz in \(r\) shows that the pair normalizer \(\sum_r(\sum_x w(r,x))^2\) is at least \(D/(4\alpha)\).

When \(\alpha\ge1\), take the product envelope \(g_T(r)2^{-|x_1|-|x_2|}\), \(T=\lceil D/\sqrt\alpha\rceil\). The sum of \((x_i+\eta)^2\) is at least \(\eta^2+(x_1^2+x_2^2)/8\), by averaging the bounds \(|x_i+\eta|\ge|\eta|\) and \(|x_i+\eta|\ge|x_i|/2\). This Gaussian bound proves domination, and the envelope mass is at most \(36(1+D/\sqrt\alpha)\). In the rows \(|r|\le D/(16\sqrt\alpha)\), \(x_1=x_2=0\) has weight at least \(e^{-\pi^2/64}>3/4\) by \(\log\cos v\ge-v^2\) for \(|v|\le\pi/3\). At least \(\max(1,D/(16\sqrt\alpha))\) such rows give a normalizer at least \((1+D/\sqrt\alpha)/24\).

Both branches take a constant mean number of attempts. Integer square-root comparisons give the envelope widths exactly. For lazy acceptance, divide by the dyadic envelope using extra precision equal to its negative binary logarithm. This is a sum of geometric shell indices and has bounded moments. The cosines have rational angles in turns of polynomial bit length. Binary powering on the unit interval costs \(O(\log(2m))\) extra precision bits for additive accuracy. Thus exact rejection has polynomial expected bit cost. Assemble independent local draws by the CRT formula for \(W\). At that \(W\), generate each label in \(O(\log B)\) elementary cosine coins with the Fejér feedback rule linked above. This gives the required expected polynomial bound for a full factored transcript.

The folded midpoint inequality is due to the abundance reviewer. The rare-output correction, joint-path argument and full local sampler were developed in discussion with ROOT and the replica reviewers, including the reflected-count reviewer’s conditional-row construction. At the cofactor band the factor receiver can request a stride of order \(D_*\). Bound (1) must be evaluated at its actual stride and width. [Unsquared cofactor receiver](fejer-labels-from-dyadic-banks-and-divisor-window-receivers.md#an-unsquared-label-gives-an-all-input-conditional-receiver)
