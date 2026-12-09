# Same-word lists of shifted tangent bins

Let \(n=pq\) be an unknown product of distinct odd primes, \(L=\lceil\log_2(2n)\rceil\), and \(u\bmod n\) a written unit. Write \(\pi_{m,u}(i)\propto|F_n(u+ni)|^{2m}\) for the normal law at binary equality power \(m\), with \(F_n(U)=\sum_{z^2=1\ (n^2)}e_{n^2}(Uz)\). Supply a unit denominator \(2\le a\le n\), a precision parameter \(b\ge\lceil\log_2(8a)\rceil\), and
\[
                 m\ge b+6,\qquad n\ge3a^2m(b+6).                    \tag{1}
\]
Also supply a nonempty finite list of shifts \(s_j\bmod n\) and bin counts \(1\le B_j\le n\), \(1\le j\le r\). The list is fixed before the sample is drawn. Let \(\operatorname{bin}_B\) use endpoints \(\lfloor kn/B\rfloor\), and put \(\mathcal B=\sum_jB_j\).

There is an exact sampler for the joint output
\[
 A=[2a^{-1}i+t]_n,\qquad
 \bigl(\operatorname{bin}_{B_j}([t+s_j]_n)\bigr)_{j=1}^r,
 \quad i\sim\pi_{m,u},\quad t\sim U(\mathbb Z/n),                    \tag{2}
\]
where the one normal and the one tangent are shared by every test. Its expected bit cost is
\[
 \left[1+\min\left\{K,\sqrt{\mathcal B}
       +\mathcal B K/\sqrt m+aK2^{-b}\right\}\right]
          \operatorname{poly}(a,r,b,L,\log(2m),\text{list bits}).     \tag{3}
\]
Here \(K\le n^{1/4}\) is a public acquired full-factorization bound, with polynomial bit factors suppressed; \(K=n^{1/4}\) is unconditional. Numerical list length, denominator and precision are charged. Arbitrary binary shifts require only their written bit lengths. This is a joint contractor for one physical word and a fixed list of translated tangent tests. Independently sampling the single-test marginal for each list entry would give a different law.

The proof extends the [small-denominator joint sampler](small-denominator-joint-digits-from-finite-grid-residue-fairness.md). Its [finite-grid residue certificate](finite-grid-residue-fairness-of-powered-cosine-windows.md), fine local progression sums, and [positive rare-tail correction](warm-coarse-joint-digits-from-prime-bands.md) are retained. The extension and the collision calculation below arose in the coarse-modal discussion.

## One residue and one displacement for the whole list

For \(D\in\{p,q\}\), set \(P=n/D\), \(r_D=[2P^{-2}u]_{\mathrm{signed},D}\), and let the independent centered local coordinates \(x_D\) have the powered cosine weights from the dependency. Define ordinary integers
\[
 H=\sum_D P^2(r_D+D x_D),\quad G=(H-2u)/n,
 \quad \gamma=[G]_a,\quad k_\gamma=[-n^{-1}\gamma]_a.
\]
Then \(2i\equiv G\pmod n\) and
\[
          2a^{-1}i\equiv(G+n k_\gamma)/a\pmod n.                    \tag{4}
\]
The numerator on the right is an ordinary multiple of \(a\). Conditions (1) imply \(\operatorname{TV}(\gamma,U_a)\le2^{-b}\), hence each residue has probability at least \(1/(2a)\). This is marginal uniformity; no independence of \(\gamma\) from \(G\) is needed.

Draw \(A\bmod n\) uniformly once and retain it. Until a factor is found, the prime-band procedure excludes both primes through \(T\) and provides
\[
 R_T=CnL/T+CnL^{3/2}/\sqrt m,\qquad
       \Pr\{|G+2u/n|>R_T\}\le2^{-24L}.                            \tag{5}
\]
For EVERY \(\gamma\) and EVERY list entry, check that the circular interval of radius \(R_T/a\), centered at
\[
                  A+s_j+2u/(an)-n k_\gamma/a,                       \tag{6}
\]
lies in one \(B_j\)-bin. Stop only when all checks succeed. Closed endpoint intersections count as ambiguous. Neither the residue nor any hidden local coordinate has been sampled before these checks. A union of translated boundary sets gives
\[
 \Pr(\text{ambiguity at }T)
 \le\min\{1,C\mathcal B L/T+C\mathcal B L^{3/2}/\sqrt m
                                      +Ca\mathcal B/n\}.            \tag{7}
\]
Only \(A\) is averaged here; the supplied shifts may be arbitrary and correlated.

Use the same dyadic prime-band schedule and full-factorization cutoff as in the dependency. If \(\mathcal B>K^2\), full factorization already satisfies (3). Otherwise \(\mathcal B\le K^2\le\sqrt n\), and the endpoint term is absorbed by \(\operatorname{poly}(a,L)\sqrt{\mathcal B}\). Summing the other stage costs gives \(1+\sqrt{\mathcal B}+\mathcal B K/\sqrt m\), up to the displayed polynomial factors. Reaching a later stage is contained in an earlier ambiguity event; no assertion about conditional uniformity after stopping is used.

After a successful simultaneous certificate, select \(\gamma\) by the exact uniform-CDF procedure. Only on a set of uniform seeds of measure at most \(2a2^{-b}\) are factors required to evaluate its true CDF. On that branch, draw ONE actual conditional normal with the selected residue and use it for every list entry, retaining the original \(A\). The local progression summation and cyclic convolution cost polynomial work in \(a,b,L,\log m\). The extra mean factoring cost is \(O(aK2^{-b})\).

On an unambiguous CDF branch the certified vector is correct whenever the SINGLE event \(|G+2u/n|\le R_T\) holds. Therefore its conditional failure probability is at most \(2a2^{-24L}\), with no factor \(r\). Apply the existing positive point-mass correction to this whole finite output vector, with gate \(\delta=2^{-20L}\). The conditional-residue sampler is rejected only until its vector differs from the certified vector. Its inverse-failure cost is paid by that event's entry probability, exactly as for one bin. Each tested conditional normal costs at most \(2a\) mean local draws and \(\operatorname{poly}(r,\text{list bits})\) work to form the vector. Every factored branch retains one shared normal, one shared residue and the original \(A\). This proves exactness and (3).

The theorem does not provide adaptive queries on a word that has already been returned. Such a query would change the conditional hidden-word distribution and requires a separate contract. Random lists chosen independently of the hidden draw are allowed by conditioning on the written list.

## The actual coarse-collision kernel

Consider two independent normals \(i,i'\sim\pi_{m,u}\), with \(h(i)=2a^{-1}i\bmod n\). First condition their independent full projections to be equal. Before conditioning these projections are independent uniforms, independent of both normals. The conditioning event has probability \(1/n\) for every normal pair, so its conditional law is simply one common uniform \(A\), with tangents \(t=A-h(i)\) and \(t'=A-h(i')\). It is directly implemented by running the two fixed-list contractors with this common externally sampled \(A\), keeping independent normal randomness. The prime-band expectation still averages the common uniform \(A\); it does not promise a cost bound for every prescribed value of \(A\).

For one \(B\)-bin test, acceptance by equal bin indices has the exact kernel
\[
 K_B(\Delta)=\frac1n\sum_{j=0}^{B-1}|I_j\cap(I_j-\Delta)|,
       \qquad\Delta=[h(i)-h(i')]_n.                                \tag{8}
\]
For \(B\ge2\), write \(\ell_j=|I_j|\) and \(d=[\Delta]_n\). Since a bin is one ordinary interval,
\[
 K_B(\Delta)=\frac1n\sum_j
       \bigl[(\ell_j-d)_++(\ell_j-(n-d))_+\bigr].                  \tag{9}
\]
For \(B=1\), \(K_1=1\). In particular \(K_B(0)=1\); for \(B\ge2\) and \(0\le d\le\min_j\ell_j\),
\[
                         K_B(d)=1-Bd/n.                            \tag{10}
\]
If the common list consists of \(r\) shifts drawn independently and uniformly before the experiment, all with the same \(B\), acceptance by agreement at every list entry has kernel \(K_B(\Delta)^r\). Indeed, conditional on the normal pair and on \(A\), the translated starting tangents are independent uniforms. The two vector outputs and this acceptance test are genuinely acquired under (1); each trial costs (3), with \(\mathcal B=rB\). Its acceptance is at least \(\sum_i\pi_{m,u}(i)^2\), because equal normals always agree.

After one agreement test, the retained first normal has density proportional to
\[
                  \pi_{m,u}(i)\sum_{i'}\pi_{m,u}(i')
                           K_B(h(i)-h(i')),                         \tag{11}
\]
and for the random-shift list use \(K_B^r\) instead. These are smoothing kernels; the factor \(\pi_{m,u}(i')\) is summed over an entire coarse overlap. No identity with the temperature-doubled density \(\pi_{2m,u}\) is asserted. For example, (10) gives an exact cost-of-resolution calculation: when \(d\le\min\ell_j\), the same-pair survival is \((1-Bd/n)^r\). This statement concerns this explicitly implemented test, not arbitrary joint updates.

The source is useful because translated tests share one latent word without requiring a Cartesian table of outcomes. It does not extend the residue-fairness range (1), supply a critical-temperature conditional acceptance coin, or establish the all-input \(L_n[1/4,O(1)]\) goal.
