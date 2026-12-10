# Shorter dilations from independently reset Menon pilots

Let \(n=pq\) with distinct odd primes \(p<q\le Rp\), for fixed \(R\). Put \(s=\lceil\sqrt n\rceil\), \(G=\lceil n^{1/4}\rceil\), and \(P=4M\) for a public even \(M\asymp G^3\) with fixed scale bounds. Supply a positive binary integer \(J\). Each session chooses its own independent grid size \(B\) uniformly from \(1,p-1,q-1,(p-1)(q-1)\) and hidden \(X=U/J\) with \(U\) uniform on the integers in \([JM^2,2JM^2)\).

At each requested positive integer dilation \(m\), draw \(D_m=1+\operatorname{Bin}(\lfloor m^2 X\rfloor,B^{-2})\) and a fresh Bernoulli waiting path of rate \(1/B\). At each of the quotas \(K_m,K_m+D_m\), record whether the hitting time is at most the quota times \(s\) and its residue modulo \(P_m=mP\) is below \(P_m/2\). Return only the agreement bit. Use \(H_m=2m^2M^2+1\) and \(K_m=5^{16}(16nP_m(4H_m+1))^8\). Repeated requests in one session keep \(B,X\) fixed and draw fresh trials. Sessions can be reset independently. The original integer pilot is \(J=1\). [Single-session phase estimate and finite-mesh clock](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md)

**Theorem.** For each integer \(k\ge2\), a receiver factors the promised semiprime using \(O_R(k)\) sessions in expectation. Its largest requested dilation is
\[
                    m_{\max}\le JP\,s^{\,1+1/k}\exp(O(k)).
\]
Put \(L_J=\lceil\log_2(2nJ)\rceil\). Its expected agreement draw count is \(O_R(k(L_J+k)\log(2k(L_J+k)))\) and its expected bit work outside those draws is polynomial in \(k+L_J\). In particular, \(k=\max(2,\lceil\sqrt{\log_2(2n)}\rceil)\) gives \(m_{\max}\le JP s\exp(O(\sqrt{\log n}))\) with polynomial expected work. Any fixed \(\epsilon>0\) permits \(m_{\max}=O_\epsilon(JP s^{1+\epsilon})\) by choosing \(k=\max(2,\lceil 1/\epsilon\rceil)\). All outputs are verified by division.

## Selecting the grid and an angle

Handle a fixed initial range directly and test \(s,s+1\) for proper divisibility. On the remaining inputs \(B=p-1\le s-2\) on the smaller stochastic role, while each larger grid exceeds \(s\). Write \(C_m\) for the conditional mean of the sign that is \(+1\) on agreement and \(-1\) otherwise. On the smaller stochastic role the single-session estimate gives
\[
        C_m/(2w_{1,m})=a\cos(m\theta)+e_m,\qquad
        \theta=2\pi U/(JPB),\qquad a=\exp(-4\pi^2 X/P^2),
\]
where \(w_{1,m}=4/(P_m^2\sin^2(\pi/P_m))\), \(a_{\min}=e^{-\pi^2/2}\le a\le e^{-\pi^2/4}\), and the uniform error satisfies the calibration bounds of the linked proof. Estimating sign means to \(10^{-6}a_{\min}\) gives calibrated estimates of every \(\cos(m\theta)\) to \(10^{-3}\), including guarded arithmetic. The amplitude estimate from the two normalized readings \(y_1,y_2\) is \((\sqrt{y_2^2+8y_1^2}-y_2)/2\). [Uniform physical error and amplitude calibration](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md#the-same-frequency-and-amplitude-across-all-scales)

At a new session estimate \(C_1,C_2\). Retain it if \(|\widehat C_1|<1/2\), the estimated amplitude exceeds \(a_{\min}/2\), and the calibrated cosine at 1 has absolute value at most \(0.55\). The required mean precision for both estimates fails with probability at most \(\epsilon_k=10^{-5}/k\), conditional on every grid and pilot, with \(O(\log(2k))\) calls. On grid 1 the agreement is deterministic for a fixed pilot. On the larger two grids both deadlines fail except with probability \(O(n/K_1)\). Indeed, for quota \(j\ge K_1\), the waiting time has mean \(jB\), variance \(jB(B-1)\), and \(B/(B-s)\le s+1\). Condition first on the independent quota gap. Both cases are rejected when the estimates attain their precision. On the smaller stochastic grid \(|C_1|<1/4\) for sufficiently large \(n\). A retained smaller-grid session with accurate filter estimates has \(|\cos\theta|\le0.551\), so \(|\sin\theta|>1/2\) and dyadic phase unwrapping applies.

Call a retained session valid if it has the smaller stochastic grid and both filter estimates attain their specified precision. For every fixed residue of \(U\bmod B\), the probability of retention with accurate estimates conditional on this residue and the smaller grid lies between \(0.36\) and \(0.38\) for sufficiently large \(n\). In one complete turn of \(JPB\) consecutive pilot integers that residue gives \(JP\) equally spaced angles. The fractions with \(|\cos\theta|\le0.549\) and \(|\cos\theta|\le0.551\) equal \(2\arcsin(0.549)/\pi\) and \(2\arcsin(0.551)/\pi\), respectively, up to \(O(1/(JP))\). With accurate readings the first set passes and all passes lie in the second. At most two incomplete turns contribute a fraction \(O(PB/M^2)=O_R(1/G)\) even conditional on the residue. These errors and \(\epsilon_k\) fit within the displayed margins.

A candidate session thus passes with probability at least \(0.36/4\). Conditional on retention its probability of being invalid is at most \(4\epsilon_k/0.36\). Conditional on validity, the largest point probability of \(U\bmod B\) is at most \(1.1/B\). The prior point probabilities are \((1+O(B/(JM^2)))/B\), and retention with accurate estimates multiplies them by at most \(0.38/0.36\). Collect \(k\) retained sessions by independent trials. They are independent under the retained law, and remain independent under conditioning on all being valid.

## A lattice for the common denominator

Define
\[
 F=2^{\lceil k/2\rceil+1}\lceil\sqrt{k+1}\rceil,\qquad A=Fs,\qquad
 H=64A\,2^{\lceil\log_2(64A)/k\rceil}.
\]
The last power of two is the smallest \(2^j\) with \(2^{jk}\ge64A\), computable by integer comparisons. For each retained session use the dyadic and neighboring scales through \(2^{\lceil\log_2(16JPH)\rceil}+1\). The phase unwrapping lemma estimates \(\min(\{U/(JPB)\},1-\{U/(JPB)\})\) within \(1/(16JPH)\) on a valid session with accurate scale readings, where braces denote fractional part. Multiply by \(JP\), round in units of \(1/H\) and reduce modulo one. This gives \(t_i\in[0,H)\cap\mathbb Z\) with
\[
             \left\|t_i/H-\sigma_i U_i/B\right\|_{\mathbb R/\mathbb Z}\le1/H
             \quad\text{for some }\sigma_i\in\{1,-1\}.
\]
Use the two accurate filter readings for the initial calibration and fresh estimates for other scales. Hoeffding's inequality gives simultaneous failure probability below \(1/100\) for the fresh estimates on all \(k\) valid sessions with \(O(\log(2k(L_J+k)))\) calls per scale. All arithmetic and draw caps apply on invalid sessions as well. [Dyadic orientation and lifting](factor-recovery-from-dilations-of-one-hidden-integer-pilot.md#amplitude-calibration-and-a-reduced-denominator)

Form the integer lattice of vectors
\[
            (b,\;bt_1-Hz_1,\ldots,bt_k-Hz_k),\qquad b,z_i\in\mathbb Z .
\]
The vector with \(b=B\) and centered residuals has norm at most \(\sqrt{k+1}\,s\). Standard \(3/4\)-LLL in dimension \(k+1\) returns a first basis vector of norm at most \(A\). Its first entry is nonzero since all nonzero lattice vectors with \(b=0\) have norm at least \(H\). Every vector of norm at most \(A\) satisfies
\[
                         \|bU_i/B\|_{\mathbb R/\mathbb Z}\le \alpha=2A/H
                         \qquad(1\le i\le k).
\]
Indeed \(|b|\le A\), and its residuals put each \(bt_i/H\) within \(A/H\) of an integer. Independent choices of the signs \(\sigma_i\) give the same inequalities. [Lenstra, Lenstra and Lovász, Propositions 1.11 and 1.26](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Bound spurious \(b\) using the independent residues conditional on validity, before imposing accuracy of the remaining scale readings. For \(q'=B/\gcd(b,B)>1\) with \(q'<1/\alpha\), the inequalities force \(q'\mid U_i\) for every \(i\). The probability of any such common divisor is at most
\[
        \sum_{\ell\mid B,\ \ell\ {\rm prime}}(1.1/\ell)^k
           \le 1.1^2(1/4+1/9+\textstyle\int_3^\infty x^{-2}\,dx)<0.85 .
\]
For \(q'\ge 1/\alpha\) each of the \(q'\) possible phases of \(bU_i/B\) occurs with probability at most \(1.1/q'\), and at most \(1+2\lfloor\alpha q'\rfloor\) satisfy the displayed inequalities. Over the \(k\) rows and all \(0<|b|\le A\), the probability of a spurious candidate of this kind is at most \(2A(3.3\alpha)^k<1/32\).

On the event excluding both cases and with accurate readings, all short vectors have \(b=\ell B\). Write \(r_i\) for the centered residual of the true \(B\)-vector. Each has \(|r_i|\le B\), so \(|\ell r_i|\le A<H/2\). The short vector's \(i\)-th residual is congruent to \(\ell r_i\bmod H\) and also has magnitude below \(H/2\), hence the residuals agree as integers. The first LLL vector is primitive in the lattice because it belongs to a lattice basis. Consequently \(|\ell|=1\). The algorithm tests the single candidate \(1+|b|\) by proper division of \(n\).

With \(k\) retained sessions the probability of any invalid filter is at most \(4k\epsilon_k/0.36\). Combining this with the two spurious-vector bounds and the fresh reading errors gives a success probability greater than \(1/10\). Independent batches and verified restarts yield the theorem. The lattice has a written basis of dimension \(k+1\) and entries of \(O(L_J+k)\) bits. Ordinary polynomial-time LLL suffices even when \(k\) grows. The largest requested dilation is \(O(JPH)\), and the number of scales per retained session is \(O(L_J+k)\). This receiver requires independent resets between sessions and joint access to several dilations on each retained pilot. Separate single-dilation marginals give a different observation contract.
