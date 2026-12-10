# Divisor residue classes and logarithmic arcs in one multiplier

Let \(q\ge2\), \(u\ge1\), \(r=\lceil\log_2(2q)\rceil\) and \(v=r+u\). In expected time polynomial in \(v\), sample a list of \(O(v)\) primes, all of size \(\operatorname{poly}(v)\) and coprime to \(q\). Its product \(K\) has \(O(v\log(2v))\) bits. With probability at least \(0.998\), for **every** unit class \(a\bmod q\) and **every** \(\theta\in\mathbb R/\mathbb Z\), some divisor \(D\mid K\) has
\[
 D\equiv a\pmod q,\qquad \|\log_2 D-\theta\|_{\mathbb R/\mathbb Z}<2^{-u-3}.
\]
The same list works if \(a,\theta\) are specified after the list is drawn. The analytic input is the published preprint's uniform zero-free half-plane for Dirichlet \(L\)-functions. The operations below sample the list and its public multiplier. The proof of coverage may use a factor unknown to the algorithm. [Theorem 1.1 of the September 2026 preprint](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-September-30-2026/paper.pdf) · [Smooth character estimate and primary reference](prime-suppliers-from-a-fixed-zero-free-half-plane.md#2-a-smooth-character-estimate-with-no-hidden-conductor-constants)

## A prime distribution with small joint Fourier coefficients

On \([1,2]\) put \(\psi(t)=(t-1)^3(2-t)^3\), extended by zero. Use the nonnegative weight
\[
 w(x)=\frac{1}{x}\int_{x/2}^x\psi(t)\,dt
     =\int_1^2\psi(x/b)\frac{db}{b^2}.
\]
It is supported in \([1,4]\) and is rational and exactly computable at positive rational inputs. In the convention \(\widehat w(z)=\int_0^\infty w(x)x^{z-1}\,dx\), its transform is
\[
 \widehat w(z)=\widehat\psi(z)\frac{2^{z-1}-1}{z-1}.
\]
In particular \(\widehat w(1)>0\) and \(\widehat w(1+it_j)=0\) for every nonzero \(j\in\mathbb Z\), where \(t_j=2\pi j/\log 2\). Here \(\log\) denotes the natural logarithm.

Set \(\delta=2^{-u-3}\), \(J=\lceil 100q/\delta^2\rceil\) and \(X=\lceil C(v+1)^{32}\rceil\) with a sufficiently large effective absolute constant \(C\). Enumerate the primes in \([X,4X]\) coprime to \(q\) and sample \(p\) with weight \(w(p/X)\). For any Dirichlet character \(\chi\bmod q\) and any \(|j|\le J\), except for the principal character at \(j=0\), this law satisfies
\[
                  |\mathbb E\,\chi(p)p^{it_j}|\le\tfrac14.                 \tag{1}
\]
To see this, start with the sum over prime powers weighted by \(\Lambda(n)\chi(n)n^{it_j}w(n/X)\). In Mellin inversion shift the argument of integration from real part \(2\) to \(15/16\), with logarithmic derivative \(-L'/L(z-it_j,\chi)\). On the new line its absolute value is \(O(\log(2q(3+|\Im z-t_j|)))\). The local partial-fraction estimate and count of nearby zeros are uniform, and the zero-free half-plane \(\Re z>7/8\) gives a fixed horizontal separation. The principal pole is also a fixed distance from this line. The sole residue in the shift, when \(\chi\) is principal, is \(X^{1+it_j}\widehat w(1+it_j)\). The fixed smooth weight has \(O((1+|\Im z|)^{-2})\) Mellin decay in this strip. The integral on the new line is therefore \(O(X^{15/16}\log(2q(J+3)))\), uniformly through the stated frequencies. The same bounds justify the horizontal limits, sending the height to infinity for each fixed \(j\). [Montgomery and Vaughan, Lemma 11.1](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=2)

The total weight of higher prime powers is \(O(\sqrt X(\log X)^2)\). At the trivial frequency the remaining prime weight with \(\log p\) included is \(X\widehat w(1)+o(X)\). At every other frequency the residue vanishes. Since \(\log(2q(J+3))=O(v)\), increasing \(C\) makes the normalized errors smaller than \(1/10\). Removing \(\log p\) from the weights perturbs each normalized mean by \(O(1/\log X)\), since \(p\in[X,4X]\). This proves (1). The finite rational weights can be added and sampled by integer ranks after clearing denominators, with polynomial bit length since \(X=\operatorname{poly}(v)\). The character and frequency sums enter only in the proof.

## One coverage event for all residue classes and arcs

Draw \(b=\lceil 20\log_2(2000q(2J+1))\rceil\) independent primes from this distribution. Conditional on the list, let \(\mu\) be the joint law of the residue of a fair subset product and its logarithm modulo one, choosing each position independently with probability one half. Repeated entries are allowed. For one position and \(z=\chi(p)p^{it_j}\), (1) gives
\[
 \mathbb E|(1+z)/2|\le\sqrt{(1+\Re\mathbb Ez)/2}\le\sqrt{5/8}.
\]
Independence and the product formula for \(\widehat\mu(\chi,j)\) imply that with probability at least \(0.998\) the sum of its absolute values over all nontrivial frequencies with \(|j|\le J\) is at most \(1/4\). Indeed the expected sum is at most \(q(2J+1)(5/8)^{b/2}\); apply Markov's inequality. The trivial coefficient equals one.

Use the continuous triangular function \(h_\delta(x)=\max(1-\|x\|/\delta,0)\) on the circle. It is the convolution of two centered interval indicators of width \(\delta\), divided by \(\delta\). Its Fourier coefficients are \(\delta(\sin(\pi j\delta)/(\pi j\delta))^2\), with constant term \(\delta\). They are at most \(\delta\), with tail sum at most \(2/(\pi^2\delta J)\). Expand \(\mathbb E_\mu[\mathbf1_{D\equiv a}h_\delta(\log_2D-\theta)]\) by finite character orthogonality and the absolutely convergent circle series. Before division by \(\varphi(q)\) the main term is \(\delta\), the low-frequency error is at most \(\delta/4\), and the high-frequency error is at most \(2\varphi(q)/(\pi^2\delta J)\le\delta/4\). The expectation is at least \(\delta/(2\varphi(q))\) on the same event for all \(a,\theta\). A positive contribution gives the asserted strict inequality. This also specifies the fair-subset success scale available from the proof when both targets are given.

## Applying the cover to reciprocal polynomial evaluations

Use the native reciprocal construction with \(N=3^{a_0}n\), \(n^2\le N<3n^2\), and an unknown balanced pair \(P_1P_2=N\) obtained by distributing the threes across an original factor pair. Its ratio and reciprocal are at most three. The radix \(s\) is a power of two, \(m=s^2\) and \(M=m+1\). Write \(h_i\) for the coefficients of the specified binary polynomial, \(q=6s\), and sample the list above. Choose the positive correction \(z\le12m\), coprime to three, as in the earlier construction, so that \(\kappa=M^2Kz\) satisfies \(\kappa N\equiv1+m(2h_2-h_1)\pmod{4m}\). [Balanced operands, congruences and interpolation](multiscale-divisor-coverage-for-a-single-reciprocal-multiplier.md#one-multiplier-in-the-reciprocal-coefficient-family)

The desired divisor class modulo \(2s\) satisfies \(MDP_1\equiv1+s h_1\pmod{2s}\). Extend this unit class to one modulo \(6s\) by taking it to be one modulo three. Let \(c=\log_2(P_1/(KzP_2))\). Select in the existence proof a divisor in that class and in the arc centered at \((1-c)/2\bmod 1\). For \(U=MDP_1,\ V=M(K/D)zP_2\), the quantity \(\log_2(U/V)=c+2\log_2 D\) is within \(2\delta\) of an odd integer \(j\). One has \(|j|\le R\) with \(R=4+\operatorname{bitlength}(3Kz)\). This step uses the joint coverage, since \(c\) depends on the same list as its divisor.

There is a public correction for every such odd integer. Set \(b_0\) to the least positive integer with \(2^{b_0}-1\ge R\), \(Q_0=12m\), and \(B_0=1+Q_0(b_0+1)2^{u+8}\). For \(0\le i<b_0\), take \(A_i\) nearest to \(2^{2^i}B_0\) in the class \(1\bmod Q_0\), breaking ties toward the smaller value. It is positive and
\[
 \big|\log_2(A_i/B_0)-2^i\big|\le\frac{2^{-u-6}}{b_0+1}.
\]
The signed sums of \(1,2,\ldots,2^{b_0-1}\) cover all odd integers between \(\pm(2^{b_0}-1)\), by ordinary binary expansion. Form the public multiplier
\[
              \kappa'=\kappa\prod_{0\le i<b_0} A_iB_0 .
\]
For the hidden choice of \(j\), allocate one of each pair to each operand so that its signed ideal sum is \(-j\). The resulting operands \(U',V'\) satisfy
\[
 U'V'=\kappa'N,\qquad |\log_2(U'/V')|<2^{-u},\qquad
 0\le U'+V'-2\sqrt{\kappa'N}\le C_1\,2^{-2u}\sqrt{\kappa'N}.           \tag{2}
\]
The last inequality uses the Taylor bound for \(\cosh\) on a fixed interval. Both operands remain multiples of \(M\); each correction is one modulo \(12m\), preserving both parity congruences of the original interpolation and coprimality with three of the multiplier. The original argument therefore gives a monic reciprocal integral \(G\) of the required binary reduction with \(G(s)=U'\), \(G(-s)=V'\). Its proof chooses a real solution at the two outermost free positions and rounds in the kernel of the two evaluations. From (2), both target values are \(O(\sqrt{\kappa'N})\), so that proof gives \(\|G\|_\infty=O((1+\sqrt{\kappa'})m+m^2)\). Set \(F(Z^2)=G(Z)G(-Z)\). Then \(F(m)=\kappa'N\) exactly and the field it defines has the required global square.

The list costs \(O(v\log(2v))\) bits, \(R=O(v\log(2v))\), and the correcting pairs cost \(O(2^{b_0}+b_0(\log(2m)+u+\log(2b_0)))=O(v\log(2v))\) bits altogether. Building them uses shifts of that total written size. If \(v\log(2v)=o(\log N)\), the multiplier and the witness height are \(N^{o(1)}\). In particular \(\gcd(U',n)\) is a proper factor for the planted split: its original smaller factor \(p\) divides \(U'\), and after removing \(p\) and the threes the extra factor divides \(\kappa'=n^{o(1)}\), smaller than \(n/p\). This proves support in the relative window (2) with one public multiplier. A window in the unscaled sum still has width proportional to \(2^{-2u}\sqrt{\kappa'N}\). The construction provides neither the hidden divisor nor a small absolute sum search at the factoring target.

## Simultaneous moduli and the bit length needed for coverage

One list also works for **every** \(2\le q\le Q\), taking \(v=\lceil\log_2(2Q)\rceil+u\) and \(J=\lceil100Q/\delta^2\rceil\). Sample from all the primes in \([X,4X]\) with the same rational weights. For a particular \(q\), omit positions whose prime divides \(q\) before taking the fair subset. This replaces the single-position character value at such a prime by one in both coordinates. Their total unconditioned probability is \(O(\log(2Q)/X)\), since at most \(\log Q/\log X\) of the primes in this band divide \(q\), each weight is bounded, and the total prime weight is \(\gg X/\log X\). Thus every nontrivial single-position mean used above has modulus at most \(1/3\), upon increasing the absolute constant in \(X\). Sum the expectation of the absolute product coefficients over at most \(Q^2(2J+1)\) labels, using \(\sqrt{2/3}\) per position and \(b=\lceil20\log_2(2000Q^2(2J+1))\rceil\). The same Markov event and tent argument gives all unit classes and arcs for every \(q\) at once with probability at least \(0.998\). The residue-dependent subproduct always divides the original public product.

Even for one modulus \(q\), universal coverage requires \(\tau(K)\ge\varphi(q)/(2\delta)\), since the arcs of radius \(\delta\) about the divisors in each unit class must cover a circle of measure one. The elementary bound \(\varphi(q)\ge q/(1+\log_2 q)\) follows by bounding the \(i\)-th smallest distinct prime divisor below by \(i+1\). Hence \(\log\tau(K)=\Omega(v)\) for large \(v\). If \(\log K\le v^2\), then prime divisors at most \(\sqrt v\) contribute \(O(\sqrt v\log(2v))=o(v)\) to \(\log\tau(K)\). For larger primes use \(a+1\le 2^a\) for each exponent \(a\). Their total contribution is at most \(2(\log2)(\log K)/\log v\). This proves \(\log K=\Omega(v\log(2v))\), also immediate when \(\log K>v^2\). The one-scale construction meets this size bound.

## How often can the absolute sum lie close to the diagonal?

Let \(E(X),H(X)\ge1\) be fixed envelopes of size \(X^{o(1)}\). Take \(n=p_1p_2\) with primes in the separated intervals \([\sqrt X,1.1\sqrt X]\) and \([2\sqrt X,2.2\sqrt X]\), respectively, and pad to \(N=3^{a_0}n\) as above. The fraction of these inputs admitting **any** integer \(\kappa_*\le E(X)\), \(\kappa_*\ge1\), and positive factors \(U_*V_*=\kappa_*N\) satisfying both
\[
     1<\gcd(U_*,n)<n,\qquad
     U_*+V_*-2\sqrt{\kappa_*N}\le H(X)
\]
is at most \(X^{-1/2+o(1)}\). In particular the estimate permits input-dependent choices of the multiplier even using the factors themselves.

For large \(X\), \(\kappa_*<p_1,p_2\), so the two original primes have to be on different sides. After exchanging the sides if necessary, write \(U_*=3^j d p_1,\ V_*=3^{a_0-j}e p_2\) with \(de=\kappa_*,\ 0\le j\le a_0\). This representation allows \(\kappa_*\) to be divisible by three. The sum excess equals \(2\sqrt{\kappa_*N}\,[\cosh(\tfrac12\log(U_*/V_*))-1]\). Since \(\sqrt{\kappa_*N}\ge n\) and \(\cosh t-1\ge t^2/2\), the absolute logarithmic ratio is at most \(X^{-1/2+o(1)}\). Thus \(p_1/p_2\) is within this logarithmic distance of one of the centers \(3^{a_0-2j}e/d\). Across the entire input band there are at most \(O((\log X)^2E(X)^2)=X^{o(1)}\) possible centers. For each fixed \(p_2\) and center whose interval intersects the \(p_1\) band, the possible integers \(p_1\) lie in an interval of length \(X^{o(1)}\). Counting choices gives at most \(X^{1/2+o(1)}\) pairs, out of \(\gg X/(\log X)^2\) pairs by the prime number theorem. This proves the estimate. It applies to searches through subpower-many consecutive sites of a subpower-step progression starting at its first site above the diagonal. A sum interval supplied at a different address is a separate input. [Prime number theorem](https://dlmf.nist.gov/27.12.E5)

More generally, for \(1\le W\le X\) the same argument with sum excess at most \(W\) gives a logarithmic ratio bound \(O(\sqrt{W/X})\). Each intersecting interval for \(p_1\) has length \(O(\sqrt W)\), uniformly since \(p_1\asymp\sqrt X\). The exceptional fraction is at most \(X^{-1/2+o(1)}(1+\sqrt W)\). Thus for any fixed \(0<\eta<1\), even allowing absolute excess \(X^{1-\eta}\) admits at most an \(X^{-\eta/2+o(1)}\) fraction in these bands. This counts all possible bounded multipliers without imposing the unit or arc requirements.
