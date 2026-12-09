# Conditional and harmonic tilts of global replica lags

Let \(n>1\) be odd and let \(m\ge1\) be an integer given in binary. In the globally normalized law on \((u,J_1,J_2)\), the weight is \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), where \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}e^{2\pi i v\sigma/n^2}\). Allow either all lows \(u\bmod n\) or only unit lows. Put \(W=2(J_1-J_2)\bmod n\) and \(e_N(t)=\exp(2\pi i t/N)\).

**Theorem.** Given the prime factors of \(n\), the full triple can be sampled exactly, in expected polynomial bit work in \(\log n,\log(2m)\), under either of two changes to its law:

1. Condition on \(W\ne0\).
2. Multiply the weight by \(\ell(W)=|1-e_n(kW)|^2\) and normalize, for any written integer \(k\not\equiv0\bmod n\). Charge the bit length of \(k\).

The work bound is independent of the inverse probability or inverse mean weight used in these definitions. Conversely, a sampler returning just \(W\) from either changed law at the single public power \(m=64n^2\) gives a verified proper factor with probability at least \(15/16\) on every odd input with at least two prime bases. For the second law use \(k=1\). This holds for each low convention.

## Local weights and monotone row envelopes

For each whole power \(D=p^e\parallel n\), put \(P=n/D\). There are independent local triples \((r,x,y)\), all in the centered range \([-(D-1)/2,(D-1)/2]\). The row \(r\) is unrestricted or satisfies \(p\nmid r\), respectively. Their weights and lag relation are
\[
 w(r,x)w(r,y),\qquad w(r,z)=\cos^{2m}\!\left(\pi(z+r/D)/D\right),\qquad
 W=\sum_D P(x_D-y_D)\bmod n .
\]
Indeed \(r=[2P^{-2}u]_D\), and \(r+Dx,\ r+Dy\) are \(2P^{-2}(u+nJ_i)\bmod D^2\). These coordinates can be inverted by CRT to give the original triple. At a fixed row, \(x,y\) are independent copies with weights \(w(r,\cdot)\). The globally normalized row includes the square of its row sum. [CRT coordinates and normalization](heavy-cofactors-in-globally-normalized-same-low-replicas.md#exact-factorization-of-the-globally-tilted-law) · [All-low coordinates](all-low-replicas-and-their-folded-binomial-characteristics.md#exact-aliases-and-the-unit-subtraction)

The local construction will use three raw weights: the ordinary one, the same weight times \({\bf1}_{x\ne y}\), and the same weight times \(\ell_D(x-y)=|1-e_D(k(x-y))|^2\). In the last case skip \(D\mid k\), whose mark is zero. Let \(z_1=-\operatorname{sign}r\) for \(r\ne0\), choosing \(z_1=1\) at zero. The two largest digit weights at distinct sites are \(w(r,0),w(r,z_1)\). Use row reference
\[
 b_0(r)=w(r,0)^2\quad\hbox{for the ordinary law},\qquad
 b_1(r)=w(r,0)w(r,z_1)\quad\hbox{for both marked laws}.
\]
The first decreases with \(|r|\); the second increases. Before taking its \(2m\)-th power, the second cosine product equals \(\{\cos(\pi/D)+\cos(\pi(2|r|/D-1)/D)\}/2\).

For either reference \(b\), sort allowed signed rows by decreasing \(b\), breaking sign ties consistently, and partition the one-based ranks into clipped intervals \([2^j,2^{j+1}-1]\). In each bucket \(I\) use the value \(b_I\) at its first rank. Then
\[
                   \sum_r b(r)\ \le U_b=\sum_I |I| b_I
                                      \ \le3\sum_r b(r).
\]
Every bucket past the first charges at most twice the true mass of its full predecessor, by monotonicity; the first charges its own mass. Propose bucket \(I\) with weight \(|I|b_I\) and a uniform rank inside it. Ranks can be converted to signed rows by ordering absolute values and counting multiples of \(p\) in integer prefixes when using units.

## Proposing two digit positions

Put \(\alpha=m/D^2,\ V=D/\sqrt m,\ K=\lceil V\rceil\). For a proposed signed integer \(z\) let \(j=\lfloor |z|/K\rfloor\), \(E_j=2^{-(j-1)_+}\) and \(\bar E_j=2^{-\lfloor(j-1)_+/2\rfloor}\). Propose \(j\ge0\) with probabilities \(\bar E_j/5\), a uniform offset in \([0,K)\), and a fair sign on the resulting magnitude. The sum of the block weights is five: \(j=0,1,2\) have weight one, followed by two copies of each \(2^{-a}\) for \(a\ge1\). The signed proposal probability \(q(z)\) is \(\bar E_j/(10K)\), doubled at zero. Draw \(x,y\) independently and discard proposals outside their centered ranges.

On the valid range,
\[
 \frac{w(r,z)}{w(r,0)}\le e^{-\pi^2\alpha |z|(|z|-1)}\le E_j.
\]
For \(z\ne0\) the same bound holds with \(w(r,z_1)\) in the denominator. Indeed if \(\eta=|r|/D\le1/2\), the squared-distance difference relative to the nearest nonzero site is at least
\((|z|-\eta)^2-(1-\eta)^2=(|z|-1)(|z|+1-2\eta)\ge |z|(|z|-1)\). Integrate \(\tan t\ge t\) on nonnegative absolute cosine arguments to obtain the weight bound. Comparison to site zero gives at least as much decay for \(z\ne0\). For \(j\ge2\), \(\alpha z^2\ge j^2\) and \(|z|\ge2\), which gives the final dyadic upper bound. In a pair \(x\ne y\), assign the \(w(r,z_1)\) denominator to a nonzero coordinate. Thus the raw ordinary or off-diagonal weight is bounded by its row reference times \(E_{j_x}E_{j_y}\).

For the harmonic mark let \(\rho=\|k/D\|\) be distance to the nearest integer and \(\lambda=\min(1,K^2\rho^2)>0\). Then
\[
  \ell_D(x-y)\le 40\lambda(j_x+j_y+2)^2.
\]
This follows from \(|1-e^{2\pi i z}|\le\min(2,2\pi|z|)\) and \(|x-y|\le K(j_x+j_y+2)\). Also \(E_j/\bar E_j\le\sqrt2\,2^{-j/2}\). It follows that the raw harmonic weight is at most \(2^{14}\lambda b_1(r)\bar E_{j_x}\bar E_{j_y}\); for example \(2(s+2)^2 2^{-s/2}\le128\) at integral \(s\ge0\).

For each case take the following explicit upper constant for the raw normalizer \(Z\):
\[
   C=U_b(10K)^2 c,\qquad
   (b,c)=(b_0,1),\ (b_1,1),\ (b_1,2^{14}\lambda),
\]
respectively. Propose a row and two digits as above. For a valid triple accept with probability its raw weight divided by \(b_I(10K)^2c\,q(x)q(y)\). Each single trial thus gives a coin of mean \(Z/C\); repeating to success gives the exact indicated triple.

Each coin mean is bounded below by an absolute constant. It suffices to bound the marked sum in each row below by a constant times \(b(r)K^2 c\), using \(U_b\le3\sum_r b(r)\). For \(V<64\), \(K\le64\). The leading ordinary pair or the two oriented distinct leaders contribute their full reference, and the latter have harmonic mark \(4\sin^2(\pi\rho)\ge16\rho^2\gg\lambda\) in this bounded range. For \(V\ge64\), the centered integer interval \(I_0=\{|z|\le V/8\}\) has length \(B\asymp K\), lies in range, and every \(w(r,z)\) there is at least \(e^{-\pi^2/8}\), by \(\log\cos t\ge-t^2\) for \(|t|\le\pi/3\). The references are at most one. There are \(\gg K^2\) ordered distinct pairs in \(I_0^2\). Their harmonic mark summed over the whole square is \(\gg B^2\min(1,B^2\rho^2)\). For \(B\rho\ge1\) the interval average of \(e_D(kz)\) has modulus at most \(1/(2B\rho)\), and the pair-average mark is twice one minus twice the squared modulus. For \(B\rho\le1\), a fixed positive fraction of pairs has \(|x-y|\in[B/4,B/2]\), and \(\rho|x-y|\le1/2\) gives the asserted lower bound by the sine inequality. This proves all three acceptance claims.

## Sampling a size-biased prime-power index

Let \(s\) be the number of active components, all components for off-diagonal conditioning and those \(D\nmid k\) for the harmonic case. Write \(Z_{i0},C_{i0}\) for the ordinary local normalizer and upper constant, and \(Z_{i1},C_{i1}\) for the chosen marked version. The means of the two local trial coins and the public ratio are
\[
      a_i=Z_{i0}/C_{i0},\quad b_i=Z_{i1}/C_{i1},\quad
      h_i=C_{i1}/C_{i0}.
\]
Here the \(b_i\) denote probabilities. Both coins have an absolute lower bound. We want index \(i\) proportional to the native expectation of the local mark, \(\theta_i=h_i b_i/a_i\). This remains possible when all \(\theta_i\) are extremely small.

Use independent random maps on the \(s\) indices. For one map choose a common candidate \(j\) proportional to \(h_j\) and draw its \(b_j\)-coin. If the coin fails, the map is the identity. If it succeeds, each index \(i\) with a successful independent \(a_i\)-coin maps to \(j\), and the others stay fixed. The off-diagonal transition probability is \(h_j b_j a_i/\sum h_l\). Detailed balance gives the stationary probabilities proportional to \(h_i b_i/a_i\). Given any two distinct current states, their next images coincide with probability at least an absolute positive constant, since both \(a\)-coins and the shared \(b\)-coin have such lower bounds. Therefore after \(t\) maps the chance that the composite image contains more than one point is at most \(\binom{s}{2}(1-c_*)^t\) for an absolute \(c_*>0\).

Use coupling from the past: generate maps backwards from time zero in doubling windows, preserving all maps on overlaps, until the composition in forward time sends every starting index to one point. Return that point. A chain initialized in stationarity at a fixed earlier time still has its stationary law at zero. Its chance of differing from the coalesced output is at most the probability of no coalescence from that time, which tends to zero. This proves the output law. The tail estimate gives \(O(1+\log(2s))\) generated maps in expectation, each stored with at most \(s\) ordinary-coin outcomes. The bounds also price reapplying stored maps across doubling windows. For \(s=1\) take its sole index.

## Removing the index multiplicity

Given the sampled index, draw its marked triple and ordinary triples at every other component, independently. Relative to the original global probability measure the resulting density is the sum of local marks divided by \(\sum_i\theta_i\). For off-diagonal marks the sum is \(N_+=\#\{i:x_i\ne y_i\}\). Retain the joint draw with probability \(1/N_+\). This gives conditioning on \(N_+>0\), exactly \(W\ne0\) by CRT and the centered digit range. There are at most \(s\) expected proposals since \(\mathbb E N_+\le s\Pr(N_+>0)\).

For harmonic marks write \(M_+=\sum_i \ell_{D_i}(x_i-y_i)\). The triangle inequality applied successively to the product of the unit phases gives \(\ell(W)\le s M_+\). Retain with probability \(\ell(W)/(s M_+)\). On this proposal \(M_+>0\). In both low conventions, \(\phi_i=\mathbb E e_{D_i}(k(x_i-y_i))\) lies in \([0,1]\): at each row the conditional mean is the squared modulus of a one-digit characteristic, and averaging rows preserves the interval. Therefore
\[
           \mathbb E\ell(W)=2(1-\prod_i\phi_i)
                    \ge\max_i 2(1-\phi_i)=\max_i\theta_i .
\]
Retention gives the desired global mark with at most \(s^2\) expected proposals. All local weights are strictly positive before marking. If \(k=0\bmod n\), \(s=0\) and the harmonic normalizer is zero; report an empty marked law. A nonzero stride with some inactive components simply leaves those components ordinary.

## Bit costs at very small normalizers

All rank buckets and \(K\) are computed with integer arithmetic and square comparisons. On the centered grid every cosine used in a positive raw term is at distance at least \(1/(2D^2)\) in units of \(\pi\) from its nearest zero. Computing a log cosine to \(b+O(\log(2m)+\log D)\) guard bits therefore permits the scaled log weights to be computed to absolute error \(2^{-b}\) with polynomial bit work. The magnitude of a raw log is \(O(m\log(2D))\); its **bit length** for fixed absolute accuracy is polynomial. Zero harmonic factors are recognized by \(D\mid k(x-y)\); positive ones are at least \(16/D^2\). Evaluate the local acceptance ratio from log differences before exponentiation. Values below the current absolute tolerance may be bounded by that tolerance. The proposal exponents have geometric tails, and after rejection of out-of-range sites even their integer bit lengths are \(O(\log(2D))\).

To sample the rank bucket or compute \(\log U_b\), divide all \(b_I\) by the modal reference \(b_{\max}\) using their log differences. The resulting weighted sum lies between \(1\) and \(D\). Only \(O(\log D)\) terms are present, and \(\log U_b=\log b_{\max}+\log(U_b/b_{\max})\). Compute every \(\log h_i\) by subtracting the corresponding log constants, with additive precision. For index selection first approximate their maximum within one, and subtract a common integer within two of that maximum before exponentiating. The shifted weight sum is at least \(e^{-2}\) and at most \(s e^2\). These operations use no numerical loop of length \(m\), nor bits proportional to an unshifted negative log. In global harmonic retention the positive denominator has \(M_+\ge16/n^2\). All categorical or Bernoulli decisions can therefore use independent uniform tapes and successively refined absolute enclosures. For a list with \(J\) cuts the probability that a uniform tape is within \(2^{-b}\) of some cut is at most \(2J2^{-b}\). This gives polynomial expected bit work for the comparisons. The local, map and global repetition bounds then give the stated overall cost, using fresh randomness on each new proposal.

## A single cold power gives a factor

Suppose \(n\) has \(r\ge2\) distinct prime bases and set \(m=64n^2\). Every local disagreement probability \(q_i=\Pr(x_i\ne y_i)\) is at most \(1/64\). In fact \(\alpha=m/D_i^2\ge64\). At \(D_i\ge9\) the bound \(1024e^{-\alpha}\) follows by dividing the off-diagonal Gaussian upper sum by the two unit reference rows and their neighborhood. The numerator bound includes all rows, so the same bound holds for the all-low law with its larger denominator. At \(D_i=3,5,7\) each nonmodal site has weight relative to zero at most \(e^{-\pi^2\alpha/D_i}\) by the squared-distance gap \(1-2|r_i|/D_i\ge1/D_i\) at every row. A two-digit union bound gives \(q_i\le2(D_i-1)e^{-\pi^2\alpha/D_i}<1/64\). [Reference rows and the disagreement bound, equations (8)–(11)](heavy-cofactors-in-globally-normalized-same-low-replicas.md#disagreement-after-global-low-tilting)

Whenever some components agree and some disagree, \(\gcd(W,n)\) is a verified proper factor: an agreeing whole power divides \(W\), and a disagreeing whole power does not. Under nonzero-lag conditioning, the probability that all components disagree is at most \((\max q_i)^{r-1}\), because the numerator is \(\prod_i q_i\) and the conditioning event has probability at least \(\max q_i\). Under the harmonic mark with \(k=1\), the all-zero configuration has no weight. Independence, \(\ell(W)\le r M_+\), and the preceding lower bound for its mean give
\[
   \Pr_{\rm marked}(\text{all disagree})
    \le \frac{r\sum_i \theta_i \prod_{j\ne i}q_j}{\max_i\theta_i}
    \le r^2\,64^{1-r}\le 1/16 \qquad(r\ge2).
\]
Thus one returned residue suffices with the claimed probability. Prime and prime-power recognition, verified splitting and recursion give full factorization with polynomial overhead from either normalized sampler on odd inputs, using fresh calls at \(64N^2\) on each composite subproblem \(N\). The unconditioned cold distribution can give negligible mass to a disagreement. This reduction uses the explicitly normalized conditional or harmonic law.

The row and digit envelopes, the size-biased index sampler and the proper-factor readout were developed in discussion with ROOT.
