# An explicit dyadic all-class bank with a visible factor column

This note gives a small, input-constructed positive bank on a joint dyadic product filter. Every odd nonsquare composite input has a column with constant true-factor energy fraction. It gives verified recovery if an actual constant-total-variation sampler, or the specified prefix-sum interface, is acquired. It does not acquire that interface for the full bank. In particular no all-input \(L[1/4,O(1)]\) algorithm is claimed.

## Input, bank and exact profile identity

First remove even factors, use exact integer square root for squares, and use a polynomial-time primality test for prime inputs. Inputs \(N<32\) may be handled directly. It remains to find a proper divisor of an odd nonsquare composite \(N\ge32\). Put
\[
 L=\operatorname{bitlen}(N),\qquad M=2^{L-1},\qquad N/2<M<N,
\]
and take an integer \(E\ge N\), for example \(E=N\) or \(E=16NL\). In the remaining range this implies \(E\ge4L+2\), because \(L\ge6\) and \(2^{L-1}\ge4L+2\). The visibility estimate below itself only needs this last inequality; \(E\ge N\) matches the acquired unmasked high-jet source.

Use the same finite domain for every profile:
\[
 \Omega_M=\{(x,y)\in\mathbb Z^2:2\le x<y<N,\ x,y\text{ odd},\
                xy\ge N,\ xy\equiv N\pmod M\}.
\]
This domain is nonempty because a nonsquare composite has a proper ordered factor pair. The explicit oddness is redundant when \(M\ge2\), but fixes the physical domain. For \(d=y-x\), \(n=xy\), \(r=((x+y)/d)^2\), define
\[
 f_\delta(x,y)=d^{-E}(r-1+\delta)^{-E}
             =\left(\frac{d}{4xy+\delta d^2}\right)^E,
 \qquad \delta>0.                                             \tag{1}
\]
The menu is
\[
          \delta=2^i,\qquad i=2-L,2-L+1,\ldots,L+2.             \tag{2}
\]
There are \(2L+1\) profiles. Their poles \(t=1-\delta<1\) and all other parameters have polynomial binary length. For the displayed choices of \(E\), its binary length is \(O(L+\log L)\). The bank is constructed from \(N\), without knowing a factor or drawing a hash.

Set \(\alpha=4n/d^2\), \(v=\log\alpha\), and \(A_\delta=(16N\delta)^{-E}\). Direct substitution gives the exact squared-profile identity
\[
 \frac{f_\delta(x,y)^2}{A_\delta}
 =\left(\frac Nn\right)^E
  \operatorname{sech}^{2E}\!\left(\frac{v-\log\delta}{2}\right).
                                                                    \tag{3}
\]
Thus \(A_\delta\) is the continuous squared maximum at \(n=N\), \(\alpha=\delta\). This scale is a compact binary-power expression; its potentially long expanded numerator or denominator is never part of the bank construction.

## A visible column on every remaining input

For any proper true pair, \(n=N\), \(1\le d<N\), hence \(4/N<\alpha\le4N\). A nearest node in (2) has
\[
       |\log\alpha-\log\delta|\le\tfrac12\log2.
\]
The endpoints in (2) cover this whole range. Let
\[
 \kappa=\cosh^2(\log2/4)=\frac{4+3\sqrt2}{8}<\frac{25}{24}.
\]
At the selected true pair, (3) gives \(f_\delta^2\ge A_\delta\kappa^{-E}\). Every false word in \(\Omega_M\) instead has
\[
                  n\ge N+M>3N/2,
\]
so its squared profile is at most \(A_\delta(2/3)^E\). There are fewer than \(N^2\) words. Writing \(T_\delta\) and \(F_\delta\) for the total true and false squared masses,
\[
 \frac{F_\delta}{T_\delta}
 \le N^2\left(\frac{2\kappa}{3}\right)^E
 <2^{2L-E/2}\le\frac12.                                      \tag{4}
\]
Here \(2\kappa/3<25/36<2^{-1/2}\). Consequently this explicit menu contains a column satisfying
\[
            \frac{T_\delta}{T_\delta+F_\delta}>\frac23.         \tag{5}
\]
This is a deterministic all-composite existence guarantee for the written bank on its written filtered domain. No coherent coefficients, random restriction law or favorable prime-factor distribution is needed.

## Verified recovery from an actual sampler

Suppose a supplied algorithm, on each input \((N,E,\delta)\) in (2), returns a word from a distribution at total variation distance at most \(1/12\) from
\[
            \Pr_\delta(w)=\frac{f_\delta(w)^2}
                                {\sum_{z\in\Omega_M}f_\delta(z)^2}.
                                                                    \tag{6}
\]
Its expected bit work and all preprocessing must be charged. This is a sampler for the actual same-pair masked domain, not independent samples from its operand marginals. Invalid outputs can be counted as failure in the total-variation guarantee and are rejected.

Try each of the \(2L+1\) profiles and verify every returned word by exact integer multiplication and the domain guards. The good column in (5) returns a true factor pair with probability greater than \(7/12\). Repeat complete sweeps with fresh randomness; equivalently require the sampler's guarantee conditional on the preceding history. The expected number of sweeps is less than two, and the probability of no success after \(a\) sweeps is at most \(2^{-a}\). Every reported divisor is verified, so sampling failure can only delay recovery. The expected work is at most twice the sum of the actual per-profile sampler costs, plus polynomial construction and verification. Recursive verified splitting, with the preceding primality and square tests, gives complete factorization with a polynomial additional factor in the input length. This is an algorithm only when the stated sampler itself has been acquired.

One sufficient alternative is an explicitly priced fine-relative positive prefix source. For every MSB-first physical prefix of \(x\), followed by one of \(y\), require the source to return a nonnegative approximation to
\[
       Z_\delta(I,J)=\sum_{w\in\Omega_M\cap(I\times J)}f_\delta(w)^2
                                                                    \tag{7}
\]
within multiplicative error \(1\pm\epsilon\), with exact zero for zero sums. Prefixes give ordinary coordinate intervals; the same \(N,M,E,\delta\) and full joint filter persist. Set \(\epsilon=2^{-b}\le1/[1000(L+1)]\), so only \(b=O(\log(L+1))\) relative accuracy bits are requested. At each of at most \(2L\) binary choices evaluate both child sums, normalize them, round the resulting branch probability to absolute error at most \(\epsilon\), and draw that dyadic Bernoulli choice. Probability rounding preserves zero and one exactly, so an empty child is never selected. Normalizing two relative-\(\epsilon\) answers changes the conditional distribution by at most \(4\epsilon\); rounding adds at most \(\epsilon\). Sequential coupling bounds the final total variation distance by \(10L\epsilon<1/12\). Both children cannot be zero on an occupied prefix.

Compact mantissa/exponent outputs suffice: if exponents differ by more than the accuracy guard, discard the smaller contribution to the stated tolerance; otherwise align the mantissas. Rational probability rounding and random-bit work are polynomial in the supplied output bit lengths and \(b\). The source pays for every attempted prefix and its actual encoding. This reduction makes \(O(L)\) source calls per profile. A global scalar \(Z_\delta(\Omega_M)\) alone is not asserted to supply these prefixes or a sample.

## The precise remaining acquisition

Another concrete geometric target involves no large exponent. For each node define
\[
 C_\delta=\left\{(x,y)\in\mathbb R^2:
 2\le x,\quad x+1\le y\le N-1,\quad xy\ge N,\
 (4xy+\delta(y-x)^2)^2\le\frac{64}{3}N\delta(y-x)^2\right\}.    \tag{8}
\]
It is a convex set on \(d=y-x>0\): its last inequality is the sublevel
\[
 \frac{4xy}{d}+\delta d
 =\frac{(x+y)^2}{d}+(\delta-1)d
 \le\frac8{\sqrt3}\sqrt{N\delta}
\]
of a convex perspective quadratic plus a linear function. The cap \(xy\ge N\) in the positive quadrant is also convex. The squared description in (8) has fixed numerical degree and rational coefficients of \(O(L)\) bits. AM–GM gives \(4xy+\delta d^2\ge4\sqrt{xy\delta}\,d\), so every point of (8) has \(xy\le4N/3\). Therefore its integer product-congruence filter modulo \(M>N/2\) contains only exact factors. Conversely, the nearest node for each true pair places it in (8), since \(\kappa<4/3\). Thus an acquired feasibility algorithm for this explicit list of \(O(L)\) convex sets with the full product filter would also recover a factor. This is a description of the remaining operation, not a price for it.

The large guard also makes the elementary pure-product weight \((N/xy)^C\) concentrate on exact factors for numerical \(C=O(L)\): it is one at a true word, while the total false weight is at most \(N^2(2/3)^C\). No new general filtering principle is claimed. The distinction of (1)–(2) is that it is an explicit \(O(L)\)-member menu of the common-\(P=E\) high-jet family, with \(E\ge N\), whose unmasked sums already have a fine relative source. A masked pure-product scalar remains a different unacquired operation.

The existing [fine unmasked high-jet source](../fine-relative-high-symmetric-jets-on-the-full-product-cap.md) applies to (1) with squared-profile order \(j=E\). The [cardinal source](../cardinal-coordinates-for-grams-of-cauchy-product-profiles.md) gives masked readings on the unmasked full-Gram error scale. Neither statement supplies (6) or the masked-relative prefix scale in (7). The [near-endpoint guarded source](relative-guarded-cardinal-grams-near-the-endpoint.md) controls a strip with \(\delta\le1/N\); the menu (2) generally includes much larger \(\delta\), so that theorem cannot be applied to the whole menu.

On an already supplied physical line, the [factored quadratic-congruence source](../fine-line-sums-with-factored-quadratic-congruences.md) does sum these positive weights finely: a dyadic product condition reduces to at most two compressed arithmetic-progression classes. The unresolved cost is acquiring the relevant lines or the whole all-class contraction. The [dyadic area and occupied-class algorithm](../dyadic-product-filters-by-area-and-occupied-residue-classes.md) prices explicit convex queries such as (8), but no \(\exp(O(Q_N))\) bound for their complete inventory has been proved here, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Splitting all inverse classes still pays their numerical number. Fourier projection prices an individual quadratic frequency, not the additional sum over all frequencies enforcing the product mask. All previous unmasked, single-class and endpoint sources retain their stated scopes.
