# Prime-band score coins and coarse stride-prefix factor recovery

This gives an exact arithmetic score source for an unfactored integer, without a semiprime or balance promise. It also identifies a sufficient constant-accuracy prefix reading that is not supplied by the coin. The first-harmonic score and inverse-window method were developed in joint discussion; this extension uses prime bands, real-endpoint inversion, and a count-weighted threshold law. [Individual balanced score source](first-harmonic-score-coins-for-menon-lag-progressions.md)

For an integer \(n\ge2\), put \(L=\lceil\log_2(2n)\rceil\), \(W=\lceil n^{1/4}\rceil\), and
\[
 M=2\lceil W^3/2\rceil,\quad P=2^k,\quad 2\le P\le\lfloor\sqrt n\rfloor,
 \qquad G=M/P,\qquad H=\lceil G^2\rceil .                       \tag{1}
\]
Let \(\mathcal P_P\) consist of the **distinct primes** dividing \(n\) in \([P,2P]\cap[3,\lfloor\sqrt n\rfloor]\). Multiplicities are not counted. The public stride cover and exact progression counts are
\[
 \mathcal G_P=\left[\max\{1,\lfloor M/(4P)\rfloor\},
                      \lceil4M/(P-1)\rceil\right]\cap\mathbb Z,
 \qquad c_g=\lceil H/g\rceil=1+\lfloor(H-1)/g\rfloor .           \tag{2}
\]
For \(p\in\mathcal P_P\), set \(B=p-1\) and
\[
 z_p=\frac1{1+B(e^{-2\pi i/M}-1)},\qquad
 F_p(g)=z_p\frac{1-z_p^{g c_g}}{c_g(1-z_p^g)},\qquad
 S_p(g)=|F_p(g)|^2.                                             \tag{3}
\]
Thus \(F_p(g)\) averages \(z_p^D\) over the actual progression \(D=1,1+g,\ldots,1+(c_g-1)g\le H\). All parameters and exponents have \(O(L)\) bits, including for small \(P\): \(H=O(n^{3/2})\).

For every supplied \(g\in\mathcal G_P\), an exact algorithm returns a tail or a verified prime factor, with
\[
                  \Pr(\text{return }p)=S_p(g)/1536
                       \quad(p\in\mathcal P_P).                 \tag{4}
\]
It has polynomial expected bit work in \(L\). It does not first select a hidden prime. Factors discovered but not selected for output may be withheld. This is an arithmetic marked coin, not an assertion about an unspecified physical grid law. Inputs with \(W<64\) can be completely factored directly and (4) sampled from the resulting finite list. Below assume \(W\ge64\).

## Complete searches at a public amplitude threshold

For real \(B\) in the public band
\[
 I_B=[\max(2,P-1),\ \min(2P-1,\lfloor\sqrt n\rfloor-1)]          \tag{5}
\]
(an empty band gives a tail), let \(\rho_B=|z_B|\) and let \(\psi_B\) be the continuous phase with \(\psi_1=2\pi/M\). Differentiation gives
\[
 \frac{\psi'_B}{2\pi}
 =\frac{\sin(2\pi/M)}{2\pi[1+4B(B-1)\sin^2(\pi/M)]},\qquad
 \frac1{2M}\le\frac{\psi'_B}{2\pi}\le\frac1M,
 \qquad \frac{B}{2M}\le\frac{\psi_B}{2\pi}\le\frac B M .        \tag{6}
\]
These estimates use \(B\le\sqrt n\), \(M\ge W^3\), and \(W\ge64\). Put \(w(B)=g\psi_B/(2\pi)\). The cover implies \(0<w(B)<18\). Also
\[
 |1-r e^{2\pi i x}|\ge2\|x\|\quad(0\le r\le1),\qquad
 |F_B(g)|\ge\lambda\ \Longrightarrow\
                         \|w(B)\|\le\frac1{c_g\lambda}.         \tag{7}
\]
For \(\lambda=2^{-j}\), \(j\ge1\), invert the phase neighborhoods of the integers \(0,\ldots,20\), of radius \(\min(1/2,1/(c_g\lambda))\), and clip to (5). Each interval has length at most
\[
               \frac{4M}{g c_g\lambda}
                     \le\frac{4P^2}{M\lambda}.                 \tag{8}
\]
This uses \(g c_g\ge H\), retaining the floor carries. Every prime with \(S_p(g)\ge V\), for \(\lambda^2\le V<4\lambda^2\), belongs to this cover.

Compute outward rational endpoint enclosures with error at most \(\epsilon_B=P^2/(1000n)\). This needs only \(O(L+j)\) absolute guard bits: a phase error \(g\epsilon_B/(100M)\) suffices by (6). Monotone interval inversion with padding avoids exact endpoint-equality decisions. Clip the enclosures again to (5), shift by one, and apply \(x\mapsto n/x\) to the **real** intervals before integer rounding. Since \(x\ge P\), the derivative has magnitude at most \(n/P^2\); endpoint padding changes the cofactor range by \(O(1)\). Rounding \(B\) to integers first would instead introduce a potentially large \(n/P^2\) error.

The resulting ranges for \(q=n/p\ge\sqrt n\) have \(O(1)\) components and total length \(O(n/(M\lambda)+1)=O(W/\lambda+1)\). Tile them by complete divisor searches of radius \(\lfloor W/32\rfloor\). This requires \(O(1+1/\lambda)\) tiles. Each lists **all** divisors \(q\mid n\), \(q\ge\sqrt n\), in its interval in polynomial bit work. The lattice proof uses only these two conditions; neither \(q\)-primality nor a semiprime premise occurs. Its single polynomial contains all the divisor offsets in a tile, including composite cofactors and prime powers. [Uniform lattice construction and integer-root listing](semiprime-factorization-from-constant-accuracy-long-window-densities.md#completing-the-approximate-divisor)

Verify every candidate by division, test primality of \(p=n/q\), and retain membership in \(\mathcal P_P\). Deduplicate the prime labels. Evaluate their scores against the original \(V\). The resulting list is exactly
\[
                  \mathcal Q(V)=\{p\in\mathcal P_P:S_p(g)\ge V\}.
                                                                    \tag{9}
\]
Primality and verification cost polynomial bit work. No unknown-factor root test is called on a missing candidate.

## A count envelope gives constant normalization

The qualifying count satisfies
\[
                         |\mathcal Q(V)|\le512/\lambda.          \tag{10}
\]
If \(P^2\le M\), the 21 real intervals in (8) contain at most \(21+84/\lambda<128/\lambda\) integers. This bounds the actual qualifying set, independently of candidates added by search padding. If \(P^2>M\), then \(P>\sqrt M\ge n^{3/8}\); three distinct primes in the band would have product exceeding \(n\). There are at most two. Thus (10) holds in both cases.

Draw \(j\ge1\) with probability \(2^{-j}=\lambda\); independently draw \(V\) uniformly on \([\lambda^2,4\lambda^2)\) and \(J\) uniformly through \(512/\lambda=2^{j+9}\). Acquire (9). Return a tail if \(J\) exceeds its size, and otherwise its \(J\)-th prime in increasing order. For any fixed prime the joint density of the band, threshold and its rank is
\[
              \lambda\cdot\frac1{3\lambda^2}\cdot\frac\lambda{512}
                              =\frac1{1536}.                   \tag{11}
\]
The bands partition \((0,1)\); integrating \(V\le S_p(g)\) proves (4), including its marked law.

For \(\lambda>W^{-2}\), use the interval searches. Their expected work before the common bit polynomial is
\[
          \sum_{2^{-j}>W^{-2}}2^{-j}(1+2^j)=O(1+\log W).         \tag{12}
\]
On all smaller bands factor \(n\) completely by elementary trial division and form (9). Trial division takes \(O(\sqrt n)\le O(W^2)\) arithmetic steps, while these bands have total probability \(O(W^{-2})\). This branch also costs polynomial expected work; no fast general factoring premise is needed. The smaller cutoff is intentional: the importance law (11) assigns band probabilities proportional to \(\lambda\), not \(\lambda^2\).

Certified binary powering evaluates (3), using
\[
 |z_B|^2=[1+4B(B-1)\sin^2(\pi/M)]^{-1}<1,
 \qquad |1-z_B^g|\ge1-|z_B|\gg M^{-2}.                         \tag{13}
\]
All exponents are at most \(H+g\) and have \(O(L)\) bits. Absolute evaluation has polynomial bit cost; exponentially small scores need not be relatively approximated. Searches depend only on \(j\). Conditional on it, the remaining threshold is uniform on a length-\(3\lambda^2\) interval. At most \(L\) distinct dividing primes are compared, so \(O(L+j+\log L)\) initial guards followed by lazy refinement pay exact comparison in expected polynomial work. Further ambiguity has an exponentially decreasing tail. The geometric law of \(j\) also pays the remaining bit costs and the \(j+9\) bits used for \(J\).

## Bounded total score and a visible atom

For every \(p\in\mathcal P_P\), the absolute constants \(\sigma=2^{-30}\) and \(C=2^{14}\) satisfy
\[
       \max_{g\in\mathcal G_P}S_p(g)\ge\sigma,
               \qquad \sum_{g\in\mathcal G_P}S_p(g)\le C.       \tag{14}
\]
The cover can contain a constant times \(n^{3/4}/P\) integers; the coin does not enumerate it.

Put \(t=-\log\rho_B\). Since \(P\) is dyadic and \(p\) odd, \(p\ge P+1\), so \(B\ge P\). The estimates in (6) give
\[
        tH\ge3/2,\qquad t\le80/G^2,\qquad
        \pi B/M\le\psi_B\le2\pi B/M.                           \tag{15}
\]
For the first bound, use \(\sin(\pi/M)\ge2/M\) and \(\log(1+x)\ge x/2\) at the present \(x<1\), obtaining \(tH\ge4B(B-1)/P^2\ge2\). Let \(g_*\) be a nearest integer to \(2\pi/\psi_B\). It lies inside the cover, and \(G/3\le g_*\le4G+1\), \(c_{g_*}\le4G\). Therefore
\[
 |1-z_B^{g_*}|\le g_*t+\psi_B/2\le512/G,
 \quad c_{g_*}|1-z_B^{g_*}|\le2048,
 \quad |1-z_B^{g_*c_{g_*}}|\ge1-e^{-tH}>1/2.
\]
Since \(\rho_B>1/2\), (3) yields \(S_p(g_*)\ge2^{-26}>\sigma\). Radial damping supplies this bound even when the phase is close to an integer resonance.

For the upper bound set \(\alpha=\psi_B/(2\pi)\). Throughout the cover, \(c_g\ge G/9\), \(1/(4G)\le\alpha\le2/G\), and \(\alpha g<18\). Hence
\[
 |F_p(g)|\le\min\{1,1/(c_g\|\alpha g\|)\}
    \le\min\{1,36/\operatorname{dist}(g,\alpha^{-1}\mathbb Z)\}.
                                                                    \tag{16}
\]
Assign each stride to a nearest center \(m/\alpha\), with \(m\in\{0,\ldots,20\}\). The sum over the integer line of \(\min(1,1296/(g-y)^2)\), interpreted as one at \(g=y\), is less than 160 uniformly in real \(y\): count the integers within distance 36 and bound both remaining tails by the integral of \(1296/x^2\). Summing 21 such bounds is smaller than \(C\). This proves (14) while retaining every actual \(c_g\).

## A sufficient coarse prefix interface, not an acquired one

Define the **raw** prime-band prefix
\[
 A_P(K)=\sum_{\substack{g\in\mathcal G_P\\g\le K}}
                           \sum_{p\in\mathcal P_P}S_p(g).       \tag{17}
\]
Its total mass is at most \(CL\), and a nonempty prime band has a leaf of mass at least \(\sigma\). Suppose an additional supplier evaluates (17) at arbitrary written \(K\) with additive error at most \(\sigma/64\). This fixed absolute accuracy suffices for all-input verified factorization with polynomially many queries and polynomial other expected work.

Bisect the public stride cover. Subtract two prefix readings to estimate an interval mass with error at most \(\sigma/32\); retain a node if its estimate is at least \(\sigma/2\). Every ancestor of a \(\sigma\)-mass leaf survives. Every retained node has true mass at least \(\sigma/4\), so disjoint nodes at any depth number at most \(4CL/\sigma\). There are \(O(L)\) depths. A band therefore costs \(O(L\log(2|\mathcal G_P|))\) queries. A retained leaf has total score at least \(\sigma/4\); repeating the actual coin (4) there returns a verified prime in at most \(6144/\sigma\) expected trials. Empty bands retain no node.

Strip factors two, test primality, and try the \(O(L)\) dyadic bands when the remaining integer is composite. Some odd prime factor is at most its square root and lies in a tested band. Divide out the verified prime's full multiplicity and recurse on the remainder. All parameters and addresses have \(O(L)\) bits, with no conductor inflation. Consequently a uniform all-input \(L_n[1/4,O(1)]\)-time supplier for (17) would yield that factoring bound. The supplier itself has not been acquired here.

The exact coin does not provide the raw prefix. Drawing \(g\) uniformly from a prefix of \(K'\) strides gives a head of probability \(A_P/(1536K')\), with a factor on a head. Rejection to the score-weighted stride pays \(1536K'/A_P\) expected trials. Knowing the total bound, the constant normalization in (4), or the exact floor-carry identity in the earlier score note does not remove this numerical stride-selection cost.
