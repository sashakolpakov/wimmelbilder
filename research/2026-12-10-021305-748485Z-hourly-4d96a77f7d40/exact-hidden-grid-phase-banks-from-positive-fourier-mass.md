# Exact hidden-grid phase banks from positive Fourier mass

A positive bound on Fourier coefficients can price an exact unknown-grid phase sample without being substituted for the signed grid trace. The bound used here is the total coefficient mass in public regions that could contain nonzero aliases. A heavy-coefficient search has linear, rather than quadratic, dependence on inverse accuracy. A single uniform acceptance threshold then pays its successive refinements. The resulting cost still contains an explicitly computed mass and a numerical alias inventory; no quarter-exponent bound on those quantities is asserted.

The continuous coefficient contractor is the [dyadic-neighbor carry source](continuous-dyadic-neighbor-posteriors-by-cell-mixtures.md). The [energy-based normalizer](relative-hidden-grid-normalizers-from-heavy-fourier-coefficients.md) supplies a different coarse scalar with a squared-energy invoice. The positive-mass refinement and exact acceptance argument below arose in discussion with the implicit-center branch and ROOT.

## Inputs, law, and the public mass

Let \(n\ge3\) be odd, \(L=\lceil\log _2(2n)\rceil\), and \(K=2^\ell\) be a supplied positive power of two. The unknown grid order is
\[
                 q=K B,\qquad B=\varphi(n).
\]
Supply rational \(0<B_-\le B\le B_+\). The all-input interval
\(B_-=\lceil n/(L+1)\rceil,\ B_+=n-1\) is available. A narrower certified interval is allowed. For a balanced distinct semiprime, for example, bounds on \(p+q'\) give one for \(B=n+1-p-q'\). Such a promise is not assumed in the main theorem.

Supply \(m\ge1\) observations, at positive addresses
\[
 r_j=2^{i_j}+\delta_j,\quad 0\le i_j<k,\quad
 \delta_j\in\{-1,0,1\},\qquad 1/16\le\tau_j^2\le1/8.                \tag{1}
\]
Repeated addresses are permitted and \(m,k\) are charged numerically. Zero addresses, if desired, can instead be generated independently. Variances have polynomial-cost certified precision oracles. Write \(e(x)=\exp(2\pi i x)\) and
\[
 f_j(x)=\sum_{h\in\mathbb Z}a_j(h)e(hx),\qquad
 a_j(h)=\exp(-2\pi^2\tau_j^2h^2).
\]
These are the wrapped normal densities. They satisfy \(1/16\le f_j<3\) and \(\sum_h a_j(h)<3\). For \(\theta\in(\mathbb R/\mathbb Z)^m\), put
\[
 \begin{split}
 F_\theta(a)&=\prod_j f_j(r_ja-\theta_j)
                   =\sum_D c_D(\theta)e(Da),\\
 f_C(\theta)&=c_0(\theta),\\
 f_q(\theta)&=\frac1q\sum_{u\bmod q}F_\theta(u/q)
                   =\sum_{q\mid D}c_D(\theta).                       \tag{2}
 \end{split}
\]
Both \(f_C,f_q\) are normalized densities in \(\theta\). Sampling \(f_C\) is immediate: draw a uniform continuous \(A\), independent normals, and return \(r_jA+\tau_jZ_j\bmod1\). The desired law is the corresponding draw with one uniform \(u\bmod q\). The latent \(u\), or a posterior for it, is not an output.

Define nonnegative, phase-independent coefficients
\[
 A_D=\sum_{\sum_jr_jh_j=D}\prod_j a_j(h_j),\qquad
                         |c_D(\theta)|\le A_D.                      \tag{3}
\]
Let \(A_D^{[H]}\) restrict every \(|h_j|\le H\), let
\(R_0=\sum_jr_j,\ A_H=HR_0\), and set
\[
 \mathcal E=1+\left\lceil R_0/(KB_-)\right\rceil,\qquad
 E_H=\max(1,\lceil A_H/(KB_-)\rceil).                                \tag{4}
\]
The numerical value of \(\mathcal E\), not just its bit length, is charged.

Within \([-A_H,A_H]\), form the public region \(\mathcal U_H\) consisting of the nonzero multiples \(D=Kt\) for which
\[
 |t|\in\bigcup_{j=1}^{E_H}
                  [\,\lceil jB_-\rceil,\ \lfloor jB_+\rfloor\,].
                                                                    \tag{5}
\]
Intersect with the support and merge overlapping intervals. All actual nonzero aliases in that support are in \(\mathcal U_H\). There are at most \(2E_H\) of them. The region may contain many false candidates.

For every \(H\ge1\), a union bound on the positive Fourier labels gives
\[
 \sum_D(A_D-A_D^{[H]})
                  \le 4m\,3^{m-1}e^{-H^2}.                          \tag{6}
\]
Choose \(H_0=O(\sqrt{m+\log(m+1)})\) making (6) at most one. Compute
\[
                 W_0=\sum_{D\in\mathcal U_{H_0}}A_D^{[H_0]}
\]
to absolute error \(1/4\), and choose a rational
\[
                         W_0+1\le W\le W_0+3.                      \tag{7}
\]
For example add two to that approximation. Thus \(W\ge1\). The finite computation is priced below. Put \(\mathcal U_\infty=\bigcup_{H\ge1}\mathcal U_H\), equivalently allowing every positive index \(j\) in (5). Positivity and (6) imply
\[
 \sum_{D\in\mathcal U_\infty}A_D\le W,\qquad
          f_q(\theta)\le f_C(\theta)+W.                             \tag{8}
\]
Every later truncated region also has positive mass at most \(W\). The bound is uniform in \(\theta\); it is not a normalizer estimated from a sampled phase.

**Theorem.** The exact phase law \(f_q\), returned through lazy real enclosures, has expected bit cost
\[
                (1+W)\operatorname{poly}(S,m,k,\mathcal E,b),        \tag{9}
\]
for \(b\) requested output bits. Here \(S\) contains the written arithmetic inputs and effective precision costs. Setup, including computing (7), is included. A factorization found internally is verified and is used to complete the same random experiment. In particular, if all numerical parameters in (9) are at most \(\exp(O(Q))\), where \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), this source is within that budget. The theorem does not establish those bounds for a factoring receiver.

## Positive prefix contractions and repeated factors

Here are explicit terminals for (7) and the later search. At level \(i\), convolve the finite coefficient arrays for its factors to obtain weights \(T_i(u,v)\), where \(u\) is the sum of their labels and \(v\) is the sum of \(\delta_jh_j\). If there are \(m_i\) factors at that level, then \(|u|,|v|\le m_iH\). Iterated two-dimensional convolution costs polynomial work in \(m,H\); it does not enumerate \(H^{m_i}\) tuples. The total outgoing absolute weight over all levels is at most \(3^m\). Use either the positive \(a_j(h)\), or the complex \(a_j(h)e(-h\theta_j)\), as appropriate.

For a written exponent \(D\), the carry program starts at \((c,w)=(V-D,V)\), for \(|V|\le mH\), and uses
\[
       (c,w)\longmapsto((c+u)/2,w-v)\quad\hbox{when }c+u\text{ is even}.
                                                                    \tag{10}
\]
The terminal is \((0,0)\). Its equations impose \(V=\sum v_i\) and \(D=\sum_i2^iu_i+\sum_i v_i\), with one and only one initial \(V\) for each label tuple. At level \(i\), \(c\) lies in a polynomial-width interval about \(-D/2^i\), and \(w\) has size \(O(mH)\). This proves the repeated-factor extension of the published coefficient contractor.

For a prefix sum, output the bits of \(D'=D+A_H\in[0,2A_H]\) instead. Start at \((c,w)=(A_H+V,V)\); for an output bit \(b_i\in\{0,1\}\) use
\[
           (c,w)\longmapsto((c+u-b_i)/2,w-v).                        \tag{11}
\]
Parity determines the allowed bit. Run all \(k\) original levels, appending zero-input levels as necessary until all bits of \(2A_H\) have been covered, and require terminal \((0,0)\). The carries lie about the known center \(A_H/2^i\), with polynomial-width deviations. A two-state subtraction-borrow automaton tests \(D'\le t+A_H\): subtract the output bits from the written bits of \(t+A_H\), and accept precisely final borrow zero. Cutoffs outside the support are handled directly.

To impose \(K\mid D\), force the lowest \(\ell\) output bits of \(D'\) to equal those of \(A_H\); include zero high bits if necessary. This is why the power-of-two multiplier is part of the contract. Differences of prefixes, and the disjoint intervals in (5), now give
\[
       \sum_{D\in I\cap\mathcal U_H} A_D^{[H]}                       \tag{12}
\]
for any written interval \(I\), in polynomial work in \(S,m,k,H,E_H\). Zero is removed explicitly. No numerical grid or strip-length list is used. The same automaton can contract signed coefficients, but only the positive version is used as a search mass.

Intermediate absolute weights are bounded by \(3^m\) times a polynomial state count. Consequently \(b+O(m+k+\log(H+E_H+2))\) working bits, with conservative polynomial rounding guards, give absolute error \(2^{-b}\). Oracle errors propagate through additions and multiplications only. Cancellation in a complex coefficient does not require division by its magnitude. In particular the work for (7) is polynomial in \(S,m,k,\mathcal E\).

The fine scalar \(f_C=c_0\) is evaluated by (10), with the actual complex phases. Choose a cutoff using (6), then contract \(D=0\). This gives any requested absolute accuracy in polynomial bit work. Once factors are known, \(q\) is known and (2) is evaluated by listing the \(O(1+H\mathcal E)\) actual multiples in the finite support and applying (10); (6) bounds the omitted infinite terms. These evaluations retain all complex phase information.

## A mass-heavy exact alias search

We use the [native totient-exclusion certificate](random-fourier-coins-for-finite-pilot-dilation-banks.md#a-native-totient-exclusion-or-factorization-test). For a written nonzero integer \(t\), it either proves \(\varphi(n)\nmid t\), or completely factors \(n\), in expected polynomial work in \(L+\log(2+|t|)\). Briefly, a unit witness \(a^t\ne1\) modulo any unresolved divisor certifies exclusion, since its group exponent divides \(\varphi(n)\). If that exponent divides \(t\), the ordinary two-adic ladder splits a component with at least two prime bases with fixed probability; primes and prime powers are completed directly. At most \(O(L)\) splits are needed. This is a witnessed alternative, not a test that interprets repeated failures as exclusion. For \(D=Kt\) it gives exactly the needed exclusion of \(q\mid D\).

Fix a proposed phase \(\theta\), and use one fresh uniform threshold \(U\in[0,1]\) throughout this entire acceptance decision. The desired probability is
\[
                    p_\theta=\frac{f_q(\theta)}{f_C(\theta)+W}.      \tag{13}
\]
It lies in \([0,1]\). At stage \(j\ge0\), let \(\epsilon_j=2^{-j}\), choose
\(H_j=O(\sqrt{m+j+\log(m+1)})\), with \(H_j\ge H_0\), so that (6) is at most \(\epsilon_j/256\). Put
\[
              E_j=E_{H_j},\qquad
                     t_j=\frac{\epsilon_j W}{64E_j}.                \tag{14}
\]
Use (12) on a binary interval tree over the support, restricted to \(\mathcal U_{H_j}\), to list every index with \(A_D^{[H_j]}\ge t_j\). A concrete guarded rule evaluates each node mass within \(t_j/8\), retaining it when its approximation is at least \(t_j/2\). A discarded leaf has mass less than \(t_j\), and every retained node has mass at least \(3t_j/8\). Disjoint nodes at one level have total mass at most \(W\). Thus there are
\[
                  O((1+E_j/\epsilon_j)\log(2A_{H_j}+2))              \tag{15}
\]
queries and candidate leaves. Coefficient zeros or exact equality at a threshold do not require exact real comparisons.

Apply the arithmetic certificate to each listed \(|D|/K\). A factor discovery switches to the known-\(q\) evaluator, but keeps the current proposal and threshold. If all candidates are excluded, every remaining true alias has truncated absolute coefficient less than \(t_j\), and there are at most \(2E_j\) such aliases. Hence
\[
             |f_q(\theta)-f_C(\theta)|
                \le 2E_jt_j+\epsilon_j/256
                <\epsilon_j W/16.                                 \tag{16}
\]
Evaluate \(f_C\) to absolute error \(O(\epsilon_j W)\). Because \(f_C+W\ge W\), this gives a certified interval for (13), centered near \(f_C/(f_C+W)\), of length at most \(C\epsilon_j\) with an absolute constant \(C\). Intersect with the previous interval and \([0,1]\). If \(U\) lies outside, its side decides the exact Bernoulli outcome. Otherwise refine. The interval is valid on every arithmetic-test branch, including a discovered factor. On a known-factor branch simply refine the actual numerator and denominator instead.

For each fixed \(\theta\), reaching stage \(j\ge1\) is confined to an interval of uniform-threshold length \(O(2^{-j})\). The stage work from (12)--(15) is \(2^j\operatorname{poly}(S,m,k,\mathcal E,j)\). These two factors cancel, but summing this bound over infinitely many stages would not be justified. Instead cap the unknown-grid search at
\[
                             j_*=L+10.                              \tag{17}
\]
If its comparison is still unresolved, completely factor \(n\) by ordinary trial division, costing \(O(\sqrt n)\operatorname{poly}(L)\). This event has probability \(O(2^{-L})\), so that cost is paid. Continue the same coin with the known-grid evaluator. At precision stage \(j>j_*\), its cost is only polynomial in \(S,m,k,\mathcal E,j\), whereas threshold reach is still \(O(2^{-j})\). The remaining sum converges. Early factor discoveries only remove work from this upper bound. This proves polynomial expected work for the exact coin (13), uniformly in the proposed phase.

All numerical tests use enclosures. The Gaussian coefficients have bounded absolute derivative sums, so requesting \(j+O(m+k+\log\mathcal E)\) phase bits suffices for the stated absolute bounds, with polynomial guards for the finite contractions. The factor \(W\ge1\) prevents an inverse-small-denominator requirement. After factors are known the explicit alias sum has polynomial growth in the precision parameter. The same uniform-threshold reach argument pays those extra real and arithmetic bits. Equality of the continuous uniform threshold with the true acceptance probability has probability zero; no decision about equality of computable reals is assumed.

## Exact proposal and the native word corollary

Propose \(\theta\) from the normalized public density
\[
                   \frac{f_C(\theta)+W}{1+W}.                       \tag{18}
\]
It is the mixture of the directly sampled continuous-master law and uniform torus measure, with known rational weights \(1/(1+W)\) and \(W/(1+W)\). Apply (13). Its mean acceptance is exactly \(1/(1+W)\), since \(\int f_q=1\). Fresh attempts therefore give the exact law \(f_q\), with the work (9). This argument remains valid when attempt cost is correlated with its outcome. Internal factors do not authorize replacing an in-progress acceptance experiment by a fresh unconditional sample.

For the native physical experiment of the [finite-pilot source](native-unit-trials-and-finite-pilot-factor-recovery.md), choose its public \(M\), hence \(P=4M\), and mesh \(J\) to be powers of two, so \(K=JP\) has the required form. A static list of scales of form (1), including repeated scales, is allowed. At a full pilot block the all-Gaussian shared phases have exactly density (2), with \(\tau_j^2=v/16\), \(v\in[1,2)\). Use the universal positive coefficient bound \(\exp(-\pi^2h^2/8)\) in (3)--(7) if a single public \(W\) independent of this random \(v\) is desired. It dominates every actual variance in the whole block construction, and all the mass-search and error estimates remain valid.

Transfer to physical four-bit words only through the [upfront physical flags](random-fourier-coins-for-finite-pilot-dilation-banks.md#assigning-physical-corrections-before-returning-records). The public endpoint event is treated directly. Before any output, assign all \(m\) physical correction flags. If any opens, factor before output, retain the correct actual block and pilot, and use the prescribed Gaussian or local residual kernel at each slot. If all close, use the present exact phase bank, then append the fresh Gaussian noises and anchors. Averaging the independent flags restores the product of the physical kernels conditional on the same pilot. The known endpoint, flag and residual charges are polynomial in \(m,S\); they do not acquire a posterior pilot from this phase sampler. Thus a static physical bank has the invoice (9) plus those polynomial charges, with the universal \(W\) just specified.

A supplied finite menu of addresses can also support adaptive visits through a declared numerical per-address cap: preallocate that many fresh slots at each address, draw this entire static physical bank once, and return the next unused slot of the requested address. Conditional on the one pilot, those slots have the required independent record laws. Their entire number is the charged \(m\) in (9), and \(W,\mathcal E\) are computed for that full bank. This gives no unseen-address or unbounded-depth extension.

Beyond such finite preallocation there is no free online continuation of the returned latent phase or pilot, no raw fine physical normalizer, and no guarantee of a small \(W\) or \(\mathcal E\). In particular (8) is a domination measure used for sampling, not the replacement of the unknown comb by its containing strips. A bank meeting the quarter-budget guards would be an actual source within that budget; proving those guards for a factor-bearing receiver remains a separate requirement.

## Normalize repeated-address groups before the search

The preceding bound can be improved without changing the observed law. This extension uses a completing-squares observation from the implicit-center branch, independently checked by ROOT and the author. Keep the same \(m\) observations, but group them by their \(d\) distinct positive addresses \(s_1,\ldots,s_d\). Choose one dyadic-neighbor representation for each address. Let \(\mathcal G_i\) be its group, \(t_i=|\mathcal G_i|\), and define
\[
 \begin{split}
 F_i(x;\theta_i)&=\prod_{j\in\mathcal G_i}f_j(x-\theta_j),&
 Z_i(\theta_i)&=\int_0^1F_i(x;\theta_i)\,dx,\\
 Q_i(x;\theta_i)&=F_i(x;\theta_i)/Z_i(\theta_i),&
 \sigma_i^2&=\left(\sum_{j\in\mathcal G_i}\tau_j^{-2}\right)^{-1}.
                                                                    \tag{19}
 \end{split}
\]
Each \(Z_i\) is an acquired one-dimensional scalar, not a hidden-grid normalizer. In particular \(16^{-t_i}\le Z_i\le3^{t_i}\). The normalized Fourier coefficients satisfy the uniform bound
\[
 Q_i(x;\theta_i)=\sum_h b_i(h;\theta_i)e(hx),\qquad
               |b_i(h;\theta_i)|\le e^{-2\pi^2\sigma_i^2h^2}.         \tag{20}
\]

To prove (20), expand \(F_i\) as a positive sum over the integer Gaussian lifts of its \(t_i\) factors. Complete the square in \(x\), with the variance \(\sigma_i^2\) in (19). Quotient the lift vectors by their common integer shift. One such orbit contributes a positive constant times a wrapped Gaussian of variance \(\sigma_i^2\), centered at the precision-weighted mean of the corresponding lifted observations modulo one. After integration and division by \(Z_i\), these constants are mixture weights summing to one. Every component has Fourier modulus \(e^{-2\pi^2\sigma_i^2h^2}\), proving (20) by the triangle inequality. This argument does not require enumerating the mixture.

The coefficients in (19)--(20) are finely computable. Truncate the original Gaussian factors, multiply their ordinary one-variable polynomials, and obtain their constant and requested coefficients. The raw product tail is at most \(4t_i3^{t_i-1}e^{-H^2}\). Thus an original-factor cutoff \(H=O(\sqrt{t_i+b+\log(2+h_{\max})})\), with conservative constants, gives the coefficients through \(|h|\le h_{\max}\) to \(b+O(t_i)\) absolute bits. Divide by the certified \(Z_i\ge16^{-t_i}\). Product degrees, arithmetic work and precision remain polynomial in the numerical \(t_i,b,h_{\max}\). Relative precision at a vanishing coefficient is never required.

Put
\[
 g(\theta)=\prod_{i=1}^d Z_i(\theta_i),\qquad
 P_\theta(a)=\prod_{i=1}^d Q_i(s_i a;\theta_i),\qquad
 Z_C(\theta)=\int_0^1P_\theta(a)\,da,\quad
 Z_q(\theta)=q^{-1}\sum_{u\bmod q}P_\theta(u/q).                       \tag{21}
\]
Then the original densities in (2) are exactly \(f_C=g Z_C\) and \(f_q=g Z_q\). Moreover \(g\) is a normalized, acquired density in all \(m\) observations: independently for each group draw a Haar phase \(A_i\) and its original observation noises. This has density \(Z_i\) on that group. The shared-Haar proposal of (2) is still acquired as well.

Replace the positive coefficients in (3) by the products of the envelopes in (20), now one factor per distinct address. Use \(R_0'=\sum_i s_i\) and
\[
                    \mathcal E'=1+\lceil R_0'/(KB_-)\rceil.          \tag{22}
\]
The same possible-alias regions, positive prefix contractions and construction (7) give a rational \(W'\ge1\). It bounds the total positive envelope mass on every possible nonzero alias, and therefore
\[
                         Z_q(\theta)\le Z_C(\theta)+W'              \tag{23}
\]
for every observation vector. Both \(W'\) and \(\mathcal E'\) are independent of that vector.

Here all cutoff and precision costs stay polynomial. Indeed
\(\sigma_i^2\ge1/(16t_i)\ge1/(16m)\), so each envelope has total mass at most \(C\sqrt m\), and its tail beyond \(H\) is at most
\(C\sqrt m\exp[-\pi^2H^2/(16m)]\). The global positive tail is consequently at most
\[
           d(C\sqrt m)^d\exp[-\pi^2H^2/(16m)].                       \tag{24}
\]
A cutoff
\[
             H_j=O\!\left(\sqrt{m\{d\log(2m)+j+\log(d+1)\}}\right)  \tag{25}
\]
reduces this to \(2^{-j-8}\); increasing the fixed constant handles \(j=0\) and the initial mass construction. Total outgoing absolute coefficient mass has logarithm \(O(d\log(2m))\). Together with the \(O(m)\) denominator guards in (19), the signed contractions and their phase derivatives require only polynomially many bits in \(m,k,j,S\). The overshoot in every stage is \(O(H_j\mathcal E')\). Thus this extension does not hide an exponential expansion of the group posteriors.

Use the actual normalized proposal
\[
                   \frac{f_C(\theta)+W'g(\theta)}{1+W'}:            \tag{26}
\]
with weight \(1/(1+W')\) generate the shared-Haar observation bank, and otherwise generate independent group-Haar observation banks. Accept with probability
\[
                   \frac{Z_q(\theta)}{Z_C(\theta)+W'}.              \tag{27}
\]
The denominator is at least \(W'\ge1\). Equations (20), (23)--(25) give exactly the mass-heavy refinement proof (14)--(17), with the same finite cutoff and same in-progress-coin rule after a factor discovery. The fine scalar \(Z_C\), and the known-\(q\) completion, use the normalized coefficients just priced. The mean acceptance in (26)--(27) is \(1/(1+W')\), since the accepted density is \(f_q/(1+W')\). Therefore the exact original \(m\)-observation phase bank has expected cost
\[
                    (1+W')\operatorname{poly}(S,m,k,\mathcal E',b).
                                                                    \tag{28}
\]
For the native physical word corollary, \(\tau_j^2=v/16\) makes \(\sigma_i^2=v/(16t_i)\). The universal envelopes \(e^{-\pi^2h^2/(8t_i)}\) make \(W'\) independent of \(v\). The upfront physical flags and finite-menu preallocation apply unchanged. This preserves every within-group and shared-pilot correlation through the final acceptance; independently generating the groups without (27) would give the different law \(g\).

The improvement replaces a phase-stripped product over all records by \(d\) normalized envelopes with widths \(O(\sqrt{t_i})\), and replaces the address sum in the overshoot by the sum over distinct addresses. It still leaves the explicitly computable \(W'\) and numerical \(\mathcal E'\) in the cost. No bound on those quantities for the complete factor-recovery menu is supplied here.
