# Prime-ideal banks with one exceptional character

Two explicit pairs of quadratic or quartic orders admit a randomized, expected polynomial-bit procedure returning a selected order and any prescribed finite bank of classes jointly close to independent Haar measure on its Picard group. Neither the order conductor nor the class number is computed. The prime-counting law may contain one exceptional real character. Mixing one and two prime-class draws, then convolving, reduces that bias to the requested accuracy without identifying the character. Choosing between two fields supplies the prime acceptance rate. The construction does not bound odd class orders or acquire principal relations.

## Output and input size

Let \(T\ge1\) and \(0<\epsilon<1/2\) be supplied. In either setup below, the algorithm returns an index \(i\) and \(T\) invertible integral ideals of \(\mathcal O_i\), each with a basis and a factorization into explicitly constructed degree-one prime ideals. Conditional on the returned index, their classes have total variation distance at most \(\epsilon\) from \(T\) independent uniform elements of \(\operatorname{Pic}(\mathcal O_i)\). Thus the joint output is within \(\epsilon\) of the same index law followed by a Haar bank. Uniformity concerns classes, not the chosen ideal representatives.

The expected work is polynomial in \(B,T,\log(1/\epsilon)\), where \(B\) bounds the binary length of the supplied order data. All bounds are effective. The returned index is part of the output: this is not a polynomial-rate guarantee for an externally prescribed member of the pair. There is no numerical scan through a prime interval or through a class group.

**Quadratic setup.** Let \(N>1\) and \(m\ge1\) be odd integers, supplied in binary. Set
\[
 (c_1,c_2)=\begin{cases}(1,5),&N\equiv3\pmod4,\\(3,7),&N\equiv1\pmod4,\end{cases}
 \qquad D_i=-m^2c_iN,\qquad
 \mathcal O_i=\mathbb Z[(1+\sqrt{D_i})/2].                 \tag{1}
\]
These are odd negative order discriminants. A proper gcd with a displayed small multiplier can instead terminate with a verified factor; bounded small inputs can be handled directly. The construction itself remains valid without a squarefreeness promise. One may take \(B=O(\log(2mN))\). The fields \(K_i=\mathbb Q(\sqrt{-c_iN})\) are distinct because \(c_1/c_2\) is not a rational square.

**Quartic setup.** Let \(N>1\) be odd and take \(s=1,3\):
\[
 K_s=\mathbb Q(\sqrt2,\sqrt{-sN}),\qquad
 \mathcal O_s=\mathbb Z[\sqrt2,\sqrt{-sN}].                 \tag{2}
\]
The displayed integral basis is \(1,\sqrt2,\sqrt{-sN},\sqrt{-2sN}\), and
\[
 |\operatorname{disc}\mathcal O_s|=1024s^2N^2.             \tag{3}
\]
Both fields have degree four and signature \((0,2)\), and their intersection is exactly \(\mathbb Q(\sqrt2)\). Here \(B=O(\log(2N))\). The unit \(3+2\sqrt2\), with inverse \(3-2\sqrt2\), lies in both orders and has full unit rank one. The separate supplied-ideal contractor developed in *Compact units and common norms in an explicit quartic order* uses that unit. No principal-ideal test or unit computation is required for the sampler proved here.

## The normalized prime-class law

Write \(d=[K:\mathbb Q]\in\{2,4\}\), \(\Delta=|\operatorname{disc}\mathcal O|\), and \(j=[\mathcal O_K:\mathcal O]\), used only in the proof. The conductor ideal contains \(j\mathcal O_K\). The ring class field of \(\mathcal O\) is contained in the maximal-order ray field of that conductor. Consequently every primitive Hecke conductor in this abelian extension has norm at most \(j^d\), and
\[
 |D_K|\,\mathcal Q\,d^d\le d^d\Delta j^{d-2}
                  \le d^d\Delta^{d/2}.                     \tag{4}
\]
This includes nonmaximal orders. The ring-class and maximal-ray comparison is [Kopp–Lagarias, Theorems 1.2–1.3 and §7.1](https://msp.org/ent/2025/4-1/ent-v4-n1-p01-p.pdf#page=6).

Apply [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5) to the ring class extension over \(K\). For every class \(g\), its prime-ideal count in \((X,2X]\) has main term
\[
 \frac1{|G|}\int_X^{2X}\frac{1-\chi(g)t^{\beta-1}}{\log t}\,dt,
                  \qquad G=\operatorname{Pic}(\mathcal O),   \tag{5}
\]
if an exceptional real Hecke character \(\chi\) with zero \(\beta\) is present. Without it omit the second term. The cumulative relative error is uniformly
\[
 O\!\left(e^{-c\log X/\log A}+e^{-c\sqrt{\log X}}\right),
                 \qquad A=d^d\max(3,\Delta)^{d/2}.          \tag{6}
\]
The relative estimate also gives the annular version (5): for the suppressed sign, the main term at \(X\), at \(2X\), and in their difference are comparable up to absolute constants, of size
\(X\min(1,(1-\beta)\log X)/\log X\).

Restrict to degree-one primes whose rational norm is coprime to the order discriminant. Removing higher-degree prime ideals costs \(O_d(\sqrt X)\), and the finitely many additional primes cost \(O_d(\log\Delta)\). These errors can be absorbed into any prescribed relative accuracy. Indeed, Stark's bound as used in [Thorner–Zaman, Theorem 3.3](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=15) gives \(1-\beta\ge A^{-O_d(1)}\). Also \(|G|\le\Delta^{O_d(1)}\): Minkowski's ideal bound gives a polynomial class-number bound in fixed degree, and the order-to-maximal-order class kernel has size at most the norm of the conductor. Neither bound requires computing these quantities.

Let \(0<\delta<1/4\). It follows from (4)–(6) that choosing
\[
 \log X\ge C\{B\log(2/\delta)+\log^2(2/\delta)+B\}          \tag{7}
\]
with one sufficiently large effective absolute \(C\) gives the following law. Select a rational prime uniformly in \((X,2X]\) that splits completely in \(K\), avoiding the order discriminant, and then choose uniformly one of its \(d\) degree-one prime ideals. Its class distribution \(\mu\) satisfies
\[
 \|\mu-\mu_0\|_{\rm TV}\le\delta,\qquad
 \mu_0(g)=|G|^{-1}(1-a\chi(g)),\quad 0\le a\le1,           \tag{8}
\]
for one possible **nontrivial** real character. If the exceptional Hecke character is trivial, normalization of (5) instead gives \(\mu_0=U_G\); use the same convention when there is no exception. For a nontrivial character,
\(a=\int_X^{2X}t^{\beta-1}dt/\log t\,/\int_X^{2X}dt/\log t\).
The multiplicative error in (5) gives (8) after normalization even when some classes are strongly suppressed. A trivial exceptional character can make raw acceptance slow, but does not bias the normalized class law.

All the fields here are Galois over \(\mathbb Q\). Hence a rational unramified prime has degree-one primes precisely when it splits completely, and then has exactly \(d\) of them. This proves that the rational-prime procedure realizes the normalized ideal counts, rather than introducing a norm-dependent weight.

## At least one stream has a polynomial acceptance rate

Use one Chebotarev application over \(\mathbb Q\) to the compositum \(E=K_1K_2\), not two unrelated choices of an exceptional-zero window. In the quadratic setup \(E/\mathbb Q\) is biquadratic. Its quadratic characters have conductor at most \(28N\), apart from harmless bounded initial cases. The two fields have intersection \(\mathbb Q\). In the quartic setup
\[
 E=\mathbb Q(\sqrt2,\sqrt3,\sqrt{-N})
\]
has abelian Galois group of order eight, and all its quadratic characters have conductor at most \(24N\).

The set of Frobenius elements corresponding to complete splitting in \(K_i\) is the subgroup \(\operatorname{Gal}(E/K_i)\). Sum Theorem 1.4 over this subgroup. Its exceptional term cancels unless the exceptional character factors through \(\operatorname{Gal}(K_i/\mathbb Q)\). A nontrivial character cannot factor through both fields in the quadratic setup. In the quartic setup the only possible common nontrivial character is the conductor-eight character belonging to \(\mathbb Q(\sqrt2)\). It has no real zero at positive \(\sigma\): its Dirichlet series can be grouped into strictly positive blocks
\[
 (8n+1)^{-\sigma}-(8n+3)^{-\sigma}
 -(8n+5)^{-\sigma}+(8n+7)^{-\sigma}>0,
\]
by strict convexity of \(x^{-\sigma}\). The blocks converge for every \(\sigma>0\). The trivial rational character likewise has no exceptional positive real zero.

Thus in at least one stream the exceptional term cancels. At the common \(X\) in (7), enlarged by an absolute constant if needed, uniform integer proposals in \((X,2X]\) have probability at least
\[
                         c/\log X                           \tag{9}
\]
of being primes that split completely in that field and avoid the order discriminants. Excluding the extra finite primes from an order conductor is harmless; in these explicit examples \(X\) may be chosen larger than all their possible rational prime divisors. No quadratic core, conductor factorization, class number or exceptional character is identified by the algorithm.

## Removing the bias

For uniform \(U=U_G\), a nontrivial order-two character obeys
\[
 [U(1-a\chi)]*[U(1-a\chi)]=U(1+a^2\chi).
\]
Mix one draw and the product of two independent draws by a fair coin. For the idealized law, the result is \(U(1+\kappa\chi)\), where
\[
             \kappa=(a^2-a)/2\in[-1/8,0].                   \tag{10}
\]
For the actual law \(\mu\), convolution contracts total variation, so this mixture differs from the idealized mixture by at most \(3\delta/2\). Taking the product of \(k\) independent such mixtures therefore gives
\[
           \|\nu^{*k}-U\|_{\rm TV}
                       \le\tfrac12 8^{-k}+\tfrac32k\delta. \tag{11}
\]
The trivial-character case is easier and satisfies the same bound. Choose
\[
 k=\left\lceil\log_8(2T/\epsilon)\right\rceil,
                 \qquad \delta=\epsilon/(12kT).             \tag{12}
\]
Then \(T\) independent outputs of this procedure have joint distance less than \(\epsilon\) from Haar product measure. This uses the standard tensor-product bound that joint total variation is at most the sum of the individual distances.

## Exact stopping protocol and bit work

For each of the two fields prepare an independent stream of uniform integers in \((X,2X]\), taking integer \(X\), for example a power of two satisfying (7). Process one proposal from each stream in each deterministic round. Test primality and complete splitting, and record every accepted rational prime. Quadratic splitting is a Kronecker-symbol test. Quartic splitting is the pair of tests \((2/p)=(-sN/p)=1\). Require coprimality to the displayed discriminants. Stop when one stream has recorded exactly \(2kT\) primes; break a simultaneous tie by a fixed rule.

The winner is selected by proposal counts, not elapsed running time or the ideal labels. In an iid rejection stream, the accepted values are iid with the conditional acceptance law and are independent of the waiting-time sequence. Therefore, conditional on the winning index, its recorded primes still have that iid law. This can be seen by generating the infinite accepted-value sequence and the geometric waiting times independently before interleaving the two streams.

Only **after** selecting the winner, construct the uniformly oriented prime ideals and flip the mixing coins. In degree two, a square root modulo \(p\) and a fair sign select the two orientations. In degree four, square roots of \(2\) and \(-sN\) and two independent fair signs select the four ideals
\((p,\sqrt2-a,\sqrt{-sN}-b)\). Root computation is randomized expected polynomial work; no factorization of \(N\) is used. Allocate two prime ideals to every mixture, use the first alone or their product according to its fair coin, and multiply the \(k\) mixtures assigned to each output. Unused second draws are discarded. This fixed collection size prevents the field choice from biasing the one-versus-two coins.

By (9), one stream reaches its quota in expected \(O(kT\log X)\) proposals. Alternating rounds costs at most twice that expected number. Primality and splitting tests are polynomial-bit operations. Ideals are computed by fixed-dimensional integer lattice arithmetic; each final product has norm at most \((2X)^{2k}\), so its basis has a polynomial-size HNF representation. Binary ideal products suffice: canonical class reduction and a principal-ideal algorithm are unnecessary. Equations (7) and (12) give \(\log X=\operatorname{poly}(B,\log T,\log(1/\epsilon))\), proving the stated expected work and output-size bounds.

For the odd-discriminant setup, a sufficiently long near-Haar bank can be fed to the genus-spanning argument in [the quadratic class receiver](visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#from-independent-classes-to-factors); any event probability changes by at most \(\epsilon\). A supplied full-rank principal relation lattice then enables the separate polynomial-rank factor readout. The present sampler supplies neither those relations nor an annihilator of the odd component. In particular, it does not reduce the unresolved odd rough-image parameter in the projected-collision method.
