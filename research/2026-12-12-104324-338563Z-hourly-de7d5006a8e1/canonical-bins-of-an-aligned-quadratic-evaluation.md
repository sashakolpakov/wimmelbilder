# Canonical bins of an aligned quadratic evaluation

Let \(f_i(X)=X^2+A_iX+B_i\) be independent uniform monic quadratics modulo an odd \(n>1\), and \(U\) one uniform unit shared by all \(h\ge1\) rows. At each native prime power, a unit evaluation is multiplied by an independent uniform unit square, and a nonunit evaluation is replaced by a fresh uniform unit. In the equal-target model both readings, at \(U,U^2\), equal one. The output here is the full \(S_i=f_i(U)\) for every row and the canonical bin of \(Y_i=f_i(1)\). For \(1\le J\le n\) the bins are the integer intervals
\[
 I_j=[\lfloor jn/J\rfloor,\lfloor(j+1)n/J\rfloor),\quad
 r_j=|I_j|/n,\quad W=n/J,\qquad 0\le j<J.
\]
We obtain an exact sampler for all the \(S_i\) on every odd modulus. For balanced semiprimes we give a scalar comparison for the equal-target bins. A second, public choice of squareclass for the targets gives an **unconditional exact joint sampler** at every count, including critical counts, for bin widths slightly above the square root of the modulus. Its cost includes a quantified rare factorization branch. With independent Fejér reporting noise, square-root resolution itself is attainable in exact polynomial expected work. [Quadratic observation law and its native factors](https://github.com/sashakolpakov/wimmelbilder/blob/dc8177ce314c7547819df1d8819daf3f07d9cf20/research/2026-12-12-095938-389871Z-hourly-845733da6aca/sampling-equal-target-quadratics-by-the-complementary-divisors.md)

## The exact hidden-value marginal

For \(p\mid n\), write \(\mu_p\) for the square of a uniform field element and \(\nu_p\) for the distribution with mass \(1/(2p-1)\) at zero and \(4/(2p-1)\) at each nonzero square. The coincident type \(u=U\bmod p=1\) has probability
\[
 \alpha_p=\frac{(2-1/p)^h}{(2-1/p)^h+p-2}.
\]
Given this type the field values \(S_i\) are independent with law \(\nu_p\). In the generic type the parent field value is uniform outside \(0,1\), and the \(S_i\) independently have law \(\mu_p\), irrespective of its value. Given either type, all higher digits of the \(S_i\) are independent uniform lifts: the coefficient of \(B_i\) in the evaluation is a unit and the likelihood sees only field reductions.

Draw \(h\) independent uniform residues modulo \(n\), one per row, and factor their gcds with \(n\) by trial division. Mark native base \(p\) on row \(i\) if it divides that row's ticket. At each prime ever marked, draw just **one** type with the above odds. At a generic prime retain every mark. At a coincident prime independently retain each mark with probability \(p/(2p-1)\). These are exactly the joint zero flags: the proposals are independent across rows and primes with probability \(1/p\), and a type may be deferred until its first proposal. Take full prime powers at retained sites, draw independent uniform multiples of their primes there, and square a uniform unit on each row's complementary cofactor. Combine by CRT. Conditional on the zero flags, the nonzero square classes and higher digits indeed have these same laws for either type. Expected trial work per ticket is polynomial in \(L=\lceil\log_2(2n)\rceil\): the trial step count, apart from multiplicities, is bounded by a constant times one plus the sum of the distinct prime bases in that gcd, of expectation \(\sum_{p\mid n} p/p\le L\). This proves exact marginal sampling in expected \(\operatorname{poly}(h,L)\) work, without a prime list or radical.

At a generic field site let \(Z=f_i(u^2)\). Interpolation gives
\[
 Y_i=(1-u)(1-u^2)+(1+u)S_i/u-Z/u.                                      \tag{1}
\]
In the equal-target model \(Z\sim\mu_p\) independently of \(S_i\). In particular (1) is an affine square law for every generic \(u\), including \(u=-1\). At a coincident prime one simply has \(Y_i=S_i\) in the field.

## Equal targets and the probability that both sites coincide

Assume \(n=pq\) with distinct odd primes lying within fixed factor \(R\) of \(P=\sqrt n\). Set \(c=\alpha_p\alpha_q\). The following comparison uses one Bernoulli variable of mean \(c\): draw the exact \(S\)-bank above independently; on success return the bins of the actual \(S_i\), and otherwise return independent bins with probabilities \(r_j\). The total variation from the true output is at most
\[
 O_R\!\left(\min(1,h/P)+\min(1,\sqrt{hP/W})\right).                     \tag{2}
\]
A numerical \(\tilde c\) adds at most \(|c-\tilde c|\). Formula (2) explicitly charges this scalar if it is used.

Here is the bin estimate. In any type other than simultaneous coincidence, take \(q\) to be one generic prime, temporarily exchanging labels if necessary. Fix all parents. At \(q\), conditional on \(S_{i,q}\), the raw \(Y_{i,q}\) is an affine square. Its probability Fourier transform \(\sum_y\Pr(Y=y)e^{2\pi i k y/q}\) has modulus \(q^{-1/2}\) at every nonzero frequency. Squaring the Gauss sum's modulus and substituting the invertible coordinates \(x-y,x+y\) proves this directly. If \(m\le q\), for a uniform shift \(a\bmod q\) the mass on \(a+p[0,m)\) therefore has squared deviation from \(m/q\) of exact mean
\[
                              (qm-m^2)/q^3.                               \tag{3}
\]
This is Parseval and \(p\) is a unit modulo \(q\).

At the other prime, temporarily reveal \(Y_{i,p}\). If that prime is generic its mass at any value is at most \(2/p\) even conditional on \(S_{i,p}\). If it is coincident, \(Y_{i,p}=S_{i,p}\) and hence has largest mass \(4/(2p-1)\le3/p\) when averaging over \(S_{i,p}\). In both cases this coordinate is independent of the \(q\)-data at fixed parents. In a bin starting at \(l\), the eligible integers are \(l+d+pk\), where \(d=[Y_{i,p}-l]_p\), and \(k\) runs through an interval of length \(m\) equal to \(\lfloor |I_j|/p\rfloor\) or its successor. The residue of \(l+d\) modulo \(q\) has probability at most \(3\lceil p/q\rceil/p=O_R(1/q)\) at each shift. Apply (3) separately to the two possible lengths using their unrestricted second moments; the selected length may depend on \(d\). Also \(|m/q-r_j|\le1/q\). The bin's mean squared mass discrepancy is \(O_R((1+W/p)/q^2)\). If all \(d\) give the same length only this length is needed, including when it is \(q\).

For \(W\ge2p\) all positive \(r_j\asymp W/n\). Dividing each squared discrepancy by \(r_j\) and summing gives one-row chi-squared divergence \(O_R(p/W)\) against blind bins, with the common \(S\) and auxiliary \(p\)-coordinate retained in both laws. Conditional on parents the rows are independent. The product second moment is at most \((1+C_Rp/W)^h\); using the elementary total-variation bound by half the square root of chi-squared, or the trivial bound one, gives the second term of (2). Marginalize the auxiliary coordinates and the common parents only after this product comparison. The narrower regime is covered by one. In the all-coincident type the correct bins already equal the bins of \(S_i\). Finally, the \(S\)-law in any type differs from its unconditioned mixture by \(O_R(h/P)\), by coupling the zero probabilities of \(\mu\) and \(\nu\) one row and site at a time; their conditional nonzero laws coincide. This gives (2).

There is a sharper scalar comparison for fixed coarse bins. Conditional on all parents, all \(S\), and even the other site's full \(Y_{i,p}\), one generic prime \(q\) suffices. Each matching bin contains at most \(|I_j|/p+1\) eligible residues at \(q\), each of probability at most \(2/q\) by (1). Thus at a non-all-coincident type the probability of matching all rows is at most \(\min(1,2/J+O_R(1/P))^h\). The rows are independent under this conditioning. The true all-match probability lies between \(c\) and \(c+\min(1,2/J+O_R(1/P))^h\).

The probability that **all** posted bins match the bins of the posted \(S_i\) differs from \(c\) by at most (2) plus \((\max_j r_j)^h\). Thus this comparison has a converse as a scalar measurement. For \(p,q>2h\), \(c=O_R((2^h/P)^2)\), and \(1-c=O_R(P/2^h)\). In either saturation range the corresponding constant prediction already gives a factor-free sampler with the displayed accuracy. Small primes through \(2h\) can be tried directly. At the balanced critical count the unknown weight in (2) can be of order one.

## A public Jacobi target and an exact progression

Fix a public unit \(g\) of Jacobi sign minus modulo a squarefree semiprime. Independently per row use target one at the first site and \(g^{B_i}\) at the second, where \(B_i\) is a fair bit. This notation denotes a target bit unrelated to the polynomial coefficient. Average over the hidden bits **in the likelihood before normalizing**; the bits are not posted. Denote the plus prime of \(g\) by \(p\) and its minus prime by \(q\). These names specify no factors to the algorithm.

At \(p\) the bit has no effect. At \(q\) the two possible relative likelihoods of the second observation average to one at every field value, including zero. The single bit shared across the CRT components therefore leaves the two native laws independent on this semiprime. The plus component has the equal-target law. At \(q\), the field parent remains a uniform unit, independent of the whole \(S\)-bank, whose rows have law \(\mu_q\). If the minus parent is generic, its \(Z\) in (1) is fully uniform, independently between rows and of \(S\); hence \(Y_{i,q}\) is fully uniform at every fixed generic parent. If it is coincident then \(Y_{i,q}=S_{i,q}\). The exact zero-ticket sampler above applies to the planted \(S\)-marginal at every \(h\), using the local symbol of \(g\) at each proposed prime to decide whether to apply the equal-target rule or simply retain every mark.

Conditional on the generic minus parent and on the entire plus-side state, each \(Y_i\) is exactly uniform on the \(q\) canonical integers congruent to \(Y_{i,p}\bmod p\), independently across rows. Hence its bin mass \(m_{ij}/q\) satisfies
\[
                   |m_{ij}/q-r_j|\le1/q.                                 \tag{4}
\]
Here \(m_{ij}\) is an ordinary count in the bin. This statement holds whether the plus parent is coincident or generic. It gives an unconditional approximate algorithm on the planted model: draw the exact \(S\) marginal and independent blind bins. At \(W\ge2\) its error is at most
\[
               1/(q-1)+O\!\left(\min(1,\sqrt h\,p/W)\right).               \tag{5}
\]
Indeed the one-row chi-squared divergence is \(O((p/W)^2)\) by (4) and \(r_j\ge W/(2n)\). The product argument applies conditionally on the latent plus state. The first term is the exact probability of the exceptional minus parent. These bounds retain one common parent throughout the bank.

## Exact correction of the planted bins

Suppose supplied bounds \(p\le P_+\) and \(q\ge Q_-\ge3\) hold for the plus and minus primes; a promise of balance gives such bounds without identifying the orientation. Take public rational gates
\[
        \eta=\min(1,1/(Q_--1)),\qquad \delta=\min(1,2P_+/W).
\]
Use integer bounds if necessary. Let \(F(n)\) be a known expected bit cost for a verified full factorization on the given input. There is an exact algorithm of expected cost
\[
                 \operatorname{poly}(h,L)+O\!\left((\eta+h\delta)F(n)\right),              \tag{6}
\]
at every count. The independent factorization randomness is drawn only when needed.

First sample the exact planted \(S\) marginal. Open a global gate with probability \(\eta\). If it opens, factor \(n\); select the exceptional minus type with probability \(1/((q-1)\eta)\) and otherwise select the generic minus type. A closed gate selects the generic type. This leaves its exact unconditioned probabilities and preserves \(S\). If the exceptional type is selected, use the known factors to sample the correct conditional remaining field data, so its \(Y_q=S_q\). In particular at the plus prime the posterior type odds given all of \(S\) are
\[
   \alpha_p\prod_i\nu_p(S_{i,p})\quad\hbox{against}\quad
   (1-\alpha_p)\prod_i\mu_p(S_{i,p}).
\]
Draw that type once. If generic, draw its one parent uniformly outside \(0,1\) and draw its independent second values for use in (1).

In the generic minus type reserve \((1-\delta)r_j\) as common mass in each bin of each row, for every possible plus state. For \(W\ge2\), (4) gives \(|(m_{ij}/q)/r_j-1|\le2p/W\); when \(\delta=1\) the reserved mass is zero. Use independent row gates of probability \(\delta\). Before any row gate opens, output a blind bin on each closed row. After the first opening, factor if needed and sample the entire latent plus state conditional on the posted \(S\). Previous closed-row bins have the blind distribution independently of this state. At each open row the residual bin probabilities are
\[
       \frac{m_{ij}/q-(1-\delta)r_j}{\delta}.
\]
When \(\delta<1\) sample these by proposing \(j\) from \(r_j\), counting \(m_{ij}\) by two floors, and accepting with probability \(((m_{ij}/q)/r_j-1+\delta)/(2\delta)\). This has mean one half and returns the required conditional law. If \(\delta=1\), draw the appropriate uniform progression point directly using the factors, then take its bin. Closed later rows continue to use blind bins. If \(W<2\), set \(\delta=1\) and use the same direct procedure. The total probability of ever needing the factorization is at most \(\eta+h\delta\). This proves (6) with all scalar gates publicly specified.

For balanced inputs \(P_+=O_R(\sqrt n)\) and \(Q_-=\Omega_R(\sqrt n)\). A proven subexponential choice of \(F\) comes, for example, from running the small-prime-factor algorithm of Lenstra, Pila and Pomerance with bound \(\sqrt n\), repeating verified attempts on a semiprime. Its expected cost is \(L_n[2/3,O(1)]\). Hence bin widths \(W\ge h\sqrt n\,L_n[2/3,C]\) for a sufficiently large constant \(C\) yield an exact expected-polynomial-work sampler whenever such widths are available. For polynomially many rows this still posts \(\tfrac12\log_2 n-o(\log n)\) leading bits per bin. At narrower widths (5) remains an unconditional approximate source. The expected work in (6) allows rare expensive paths. [Lenstra, Pila and Pomerance, *A hyperelliptic smoothness test I*, Corollary 1.2](https://hdl.handle.net/1887/3840)

## Exact reported values at square-root resolution

A smoother observation avoids the bin correction entirely. Instead of a hard bin, post \(Z_i=Y_i+E_i\bmod n\) with independent Fejér errors at the written integer bandwidth \(1\le D\le n\),
\[
 \Pr(E=e)=\frac1{nD}\left|\sum_{j=0}^{D-1}e^{2\pi i j e/n}\right|^2.
                                                                            \tag{7}
\]
Assume \(D\le q\), for example using a supplied lower bound for the smaller factor on balanced inputs. This planted law has an **exact expected-polynomial-work sampler** on a bare squarefree semiprime. When the minus parent is generic, condition on all plus-side data and on \(S\). Each \(Y_i\) is uniform on a whole progression of length \(q\). Its probability Fourier coefficients vanish except at multiples of \(q\). On expanding the square in (7), the frequencies are integers \(|k|<D\), with weight \(1-|k|/D\). Only the zero frequency survives convolution. All posted \(Z_i\) are therefore independent uniform residues, also independent of \(S\). This holds for either plus type, at every count.

Sample the minus coincidence of probability \(1/(q-1)\) exactly using two independent uniform-residue gcd tickets. Whenever the negative prime divides either ticket, inspect it using the factors exposed by a proper gcd. A globally zero ticket with no proper gcd allows full trial division on a branch of probability at most \(2/n\). The proposal probability is \((2q-1)/q^2\). Accept such a proposal with probability \(q^2/((2q-1)(q-1))\le1\) for \(q\ge3\). This gate is independent of the exact planted \(S\) sampler. If it is positive the factors are now available. Sample the remaining state given \(S\) by the displayed plus odds, set \(Y_{i,q}=S_{i,q}\), and draw the actual independent errors (7). In all other cases return independent uniform reports. The two-ticket test can also replace the global \(\eta\)-gate in (6), removing its factorization cost; the row correction term remains for hard bins.

To sample (7), put \(r=\min(e,n-e)\). For \(r>0\) the sine formula bounds its probability by \(\min(D/n,n/(4Dr^2))\); at zero it equals \(D/n\). Take the constant central envelope out to \(\lceil n/D\rceil\), then constant rational envelopes \(n/(4D r_0^2)\) on successive dyadic annuli beginning at \(r_0\). Their summed mass is \(O(1)\). Select an annulus proportionally to its envelope mass, choose a uniform residue within it, and use an exact lazy acceptance coin for the probability-to-envelope ratio. Absolute dyadic enclosures of the sines require only \(O(\log n)\) guard bits beyond the requested precision: \(\sin(\pi r/n)\ge2/n\) off zero and all nonempty envelope heights are inverse-polynomial in \(n\). Standard series for the elementary functions at reduced arguments give polynomial bit work. Comparison to a fresh binary uniform stream has a geometric precision tail; probability-zero ties can be ignored. Thus the expected noise sampling cost is polynomial in \(L\). The tail bound also gives \(\Pr(r>Cn/D)=O(1/C)\). At \(D\asymp\sqrt n\) these are numerical observations of square-root resolution with an explicit error law.

The bandwidth threshold has a literal first harmonic. Suppose the plus parent is coincident, the minus parent is generic, and \(q<D<2q\). The conditional mass function of \(Z_i-S_i\) is
\[
 \frac1n\left[1+2(1-q/D)\cos(2\pi y/p)\right],\qquad y\in\mathbb Z/n.
\]
Only \(0,\pm q\) survive in the integer-frequency expansion. This law contains the unknown native period when the bandwidth exceeds the minus prime. The exact uniform-report construction above uses the stated range \(D\le q\).

## Finite controls

The accompanying exact checker compares polynomial enumeration and (1) for 212 field conditional laws, including the exceptional slope \(u=-1\). It verifies (3) in 1,292 field windows and checks 20,200 canonical CRT progression masses over three ordered prime pairs and three bin partitions. It also enumerates the two-row shared zero flags for the distinct bases of 9, 25 and 45. A second preregistered exact calculation certified 3,475 Fejér marginal identities by reduction modulo the cyclotomic polynomial, 646 two-row hard-gate products, and the rare-flag arithmetic on 5,475 ordered pairs of gcd tickets. These field-flag controls do not test the distribution of higher digits. They are covered by the uniform-lift argument above. The finite protocol fixes the fixtures before execution.

The exact hidden-value sampler, the translation-averaged signed-square bin estimate, and the rare arithmetic correction for the Jacobi-target model arose from joint work on transverse and aligned quadratic observations.
