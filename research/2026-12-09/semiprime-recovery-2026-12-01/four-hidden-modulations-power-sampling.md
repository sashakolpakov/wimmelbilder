# Fourier-power draws for a Jacobi signal with hidden modulations

Let \(N=pq\) for distinct odd primes, \(U=(\mathbb Z/N)^\times\), and \(J(x)=(x/N)\). All characters take value zero at nonunits of their conductor. Choose a public unit \(d\) with \(J(d)=-1\), and name \(p\) as the prime where \(d\) is a square. For a public unit gap \(h\), define
\[
 a=(h\bmod p,\,0\bmod q),\qquad b=(0\bmod p,\,h\bmod q)
\]
in CRT coordinates. Thus \(a+b=h\). The output frequency \(k\bmod N\) below is numerical. The samplers use \(h,d,N\), without needing the numerical values of \(a,b,p,q\).

Write \(e_N(t)=\exp(2\pi it/N)\), \(\widehat f(k)=N^{-1}\sum_x f(x)e_N(-kx)\). For a nonzero matrix \(C\in\mathbb Q(i)^{2\times2}\) consider
\[
 f_C(x)=J(x)\sum_{i,j=0}^1 C_{ij}e_N(-(ia+jb)x).
\]
The normalized power law assigns probability \(|\widehat f_C(k)|^2/\sum_s|\widehat f_C(s)|^2\). The primitive quadratic Gauss sums at \(p,q\) give \(\widehat J(k)=c_N J(k)\) at every residue, including zeros, with \(|c_N|^2=1/N\). Hence
\[
 N|\widehat f_C(k)|^2=W_C(k)=|v_p(k)^{\mathsf T} C v_q(k)|^2,\qquad
 v_\ell(k)=\binom{\chi_\ell(k)}{\chi_\ell(k+h)} . \tag{1}
\]
The transpose in (1) acts on real signs. The squared modulus includes the complex phases of the entries of \(C\). Cyclic modulation in this convention shifts the argument of \(\widehat J\) by **plus** the CRT displacement. [Gauss-sum conventions](../round43_fourier_counts.md) · [Conrad, Theorems 4.17 and 4.21](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf#page=17)

## An unconditional two-tap draw

Take \(f(x)=J(x)(1+\eta e_N(-ax))\), where \(|\eta|=1\). Equation (1) gives \(W(k)=\chi_q(k)^2|\chi_p(k)+\eta\chi_p(k+h)|^2\). Its total is
\[
 Z=(q-1)\,[2(p-1)-2\operatorname{Re}\eta].
\]
Indeed \(\sum_{u\bmod p}\chi_p(u)\chi_p(u+h)=-1\), by the bijection \(u\mapsto(u+h)/u\) on the punctured line. Only multiples of \(p\) can have a proper gcd and nonzero power. Their exact probability under the power law is \(1/[2(p-1-\operatorname{Re}\eta)]\).

For **\(\eta=+1\)** there is an unconditional sampler for every public unit \(h\). Call \(k\) admitted if both \(k,k+h\) are units. Write \(H=\ker(\chi_p|_U)\). A uniform \(X\in H\) is supplied as \(d^e z^2\) for a fair bit \(e\) and uniform unit \(z\). The map \(k=h/(X-1)\) pairs units \(X\) having \(X-1\) a unit with admitted \(k\). On these positions \(W(k)\) is four for \(X\in H\) and zero otherwise. The following two modes include the endpoints in their original proportions. [Subgroup acquisition and fractional linear change of variable](a-labelled-sample-for-one-mixed-root.md:7)

1. With probability \(1/3\), require an independent uniform raw residue to be a unit. Draw \(X\) uniformly in \(H\). If \(X-1\) is a unit, output \(k=h/(X-1)\). A failed gate restarts.
2. With probability \(2/3\), draw a uniform raw \(k\). Restart on admitted \(k\). At the other positions, output \(k\) with probability \(W(k)/4\), restarting otherwise. At \(k=0,-h\) the weights are respectively zero and one. Every other nonadmitted position exposes a proper divisor through one of the two separate gcds with \(k,k+h\), permitting direct evaluation of (1).

Writing \(\varphi=|U|\), mode 1 gives each admitted positive-weight position probability \((1/3)(\varphi/N)(2/\varphi)=2/(3N)\) per trial. Mode 2 gives each nonadmitted position \(W(k)/(6N)\). Thus each trial's output mass is \(W(k)/(6N)\) everywhere. Its total is \((q-1)(p-2)/(3N)\ge 2/27\). This includes \(p=3\), when the first mode has no admitted positive-weight position.

An implementation may report a verified proper divisor as soon as it appears. Couple this version to the exact sampler that continues using the discovered factors. Either the implementation returns that sampler's frequency or a proper factor supersedes it. Conditioning on the absence of factor exits can change the frequency law.

For this specified implementation even the extra gcd exits can be bounded. Put \(\gamma=1/p+1/q\). The gcd of any fixed translate of a uniform raw residue exposes a proper divisor with probability at most \(\gamma\). Sampling a uniform unit takes at most two raw draws in expectation and choosing \(d\) of Jacobi sign \(-1\) takes at most four. Under uniform \(H\), the two CRT coordinates are independently uniform among the \(p\)-squares and all \(q\)-units, so the \(X-1\) gcd costs at most \(2/(p-1)+1/(q-1)\le3\gamma\). The unit coin, the unit generator, this last gcd and the two raw position gcds jointly cost at most \(8\gamma\) per trial by a union bound. The probability of *any* such factor up to and including output is at most \((4+8\cdot27/2)\gamma=112\gamma\), by summing over trials reached in the exact sampler. This upper bound applies to the listed gcds and the emitted frequency.

## Four taps on one random setup

Choose a uniform unit \(g\) of Jacobi sign \(+1\), once for the entire setup. With probability exactly \(1/2\) its signs are \((-,-)\). On this event, independently sampling \(T\in H\) and a fair bit \(c\) gives \(X=g^cT\) uniform in \(U\) with \(\chi_p(X)=(-1)^c\). A single successful setup works for every unit gap \(h\); the setup event is unobserved.

At an admitted \(k=h/(X-1)\), set \(D=J(X)=J(k)J(k+h)\) and \(r=\chi_p(X)\). Then
\[
 W_C(k)=|(C_{00}+D C_{11})+r(C_{10}+D C_{01})|^2. \tag{2}
\]
Only a ratio sign is needed. This matters when the input gap has no supplied squareclass representation.

Use equal-probability modes. In the first mode require the independent raw-unit coin, draw the labelled \(X\) just described, and propose \(h/(X-1)\) if \(X-1\) is a unit. In the second mode propose a uniform raw \(k\) only if it is nonadmitted. Failed gates restart. On the good setup each residue is proposed with probability \(1/(2N)\) per trial. At \(k=0,-h\) the weights are \(|C_{11}|^2,|C_{00}|^2\); the remaining nonadmitted positions reveal a proper divisor. Accept a proposed position with probability \(W_C(k)/(4\|C\|_F^2)\). This is at most one since \(\|v_\ell\|_2^2\le2\).

The uniform local second-moment matrix is \(G_\ell=I-\mathbf1\mathbf1^{\mathsf T}/\ell\), by the same two-point character sum. Therefore the uniform mean of \(W_C\) is the quadratic form of \(G_p\otimes G_q\) on the coefficient array and is at least \((1-2/p)(1-2/q)\|C\|_F^2\). On the good setup the probability of an accepted draw per trial is at least \(1/40\). A cap of \(B\) trials gives a timeout probability at most \((39/40)^B\) on that setup. It also bounds work on the other setup, where the claimed spectral law need not hold. For a fixed good setup, conditioning the exact continuing sampler on accepting before the cap preserves its power law. A verified factor may again supersede that draw. The two setup draws and \(B\) trials have probability at most \((8+8B)\gamma\) of any of the specified gcd exits even counting the bad setup: there \(X\) is uniform in \(H\), and on a good setup it is uniform in \(U\).

All tests use integer gcds, unit inverses, Jacobi symbols and exact rational probability coins. For Gaussian rational coefficients the squared numerator in (2) and its common bound have bit length polynomial in the written coefficient size. Exact sampling of their rational ratio has expected polynomial bit cost. Every trial takes expected polynomial bit work in that size and \(\log N\), including the uniform-unit sampling. The unconditional two-tap procedure has a constant expected number of trials.

## An unconditional class of coefficients and a converse

For \(D=\pm1\), let \(W_+(D)\) and \(W_-(D)\) denote (2) evaluated at \(r=+1,-1\). An unconditional draw is available whenever \(W_+(D)\ge W_-(D)\) for both \(D\). Put \(M=\max_{D,r}W_r(D)>0\). This bounds all endpoint and other nonunit weights as well, since a bilinear form's absolute value on two real cubes is maximized at vertices. Use two proposal arms. With probability \(2/3\) draw a uniform raw \(k\) and assign it weight \(W_-(D)\) on admitted sites, its true weight on nonadmitted sites. With probability \(1/3\) use the raw unit coin and \(H\)-proposal from the two-tap sampler, assigning the excess weight \(W_+(D)-W_-(D)\). Accept with the assigned weight divided by \(M\). The raw proposal density is \(1/N\); the other proposal has density \(2/N\) at each admitted \(r=+\) site. Hence output mass per trial is \(2W_C(k)/(3NM)\) throughout the reference process. Since \(M\le4\|C\|_F^2\), the expected number of trials is bounded by an absolute constant. The [runnable sampler](four-hidden-modulations-sampler.py) tests these two inequalities exactly and labels its outputs and timeouts by mode. Its favorable proposal also handles complex coefficients.

Even the two-term destructive choice \(\eta=-1\) illustrates what an exact extension would supply. At admitted sites its positive power requires \(\chi_p(X)=-1\), \(X=(k+h)/k\). Retain \(J(X)=+1\). Then \(X\) is a guaranteed simultaneous quadratic nonresidue at the two primes. Each such \(X\) automatically has \(X-1\) a unit, so there are exactly \(\varphi(N)/4\) matching sites and each has weight four. The full normalization for \(\eta=-1\) is \(2p(q-1)\). A reference draw therefore supplies this helper with probability \((p-1)/(2p)\ge1/3\); a proper gcd may supersede it. Conversely, given a guaranteed simultaneous nonresidue, the full-matrix construction above works for any coefficients without a latent setup event. This gives a precise arithmetic requirement for a uniformly valid destructive-phase sampler. A trial on an unrecognized good helper can still be used in a factoring procedure that verifies its final divisor.

## Largest possible direct gcd probability

At one prime the local zero event contributes \(v_\ell(0)v_\ell(0)^{\mathsf T}/\ell\) to \(G_\ell\). Normalizing by \(G_\ell^{-1/2}\) on both sides gives a rank-one matrix \(E_\ell\) with nonzero eigenvalue
\[
 t_\ell=\ell^{-1}v_\ell(0)^{\mathsf T}G_\ell^{-1}v_\ell(0)
       =\frac{\ell-1}{\ell(\ell-2)}.
\]
Here \(G_\ell^{-1}=I+\mathbf1\mathbf1^{\mathsf T}/(\ell-2)\) and \(v_\ell(0)=(0,\pm1)^{\mathsf T}\). A proper gcd means exactly one zero CRT coordinate. Its normalized quadratic form on the coefficient space is
\[
 E_p\otimes I+I\otimes E_q-2E_p\otimes E_q.
\]
The largest probability over all nonzero \(C\) is consequently
\[
 \max\{t_p,\ t_q,\ t_p+t_q-2t_pt_q\}.
\]
This supremum is attained even by rational product coefficient arrays. Each local generalized eigenvector can be chosen as \((1,0)\) for eigenvalue zero and \((1,\ell-1)\) for eigenvalue \(t_\ell\). Attainment here describes the full family; the maximizing coefficient choice may use the factors. In particular even optimum four-tap mixing has direct factor probability \(O(1/p+1/q)\).

The numerical output is a frequency of a Jacobi signal modulated in one or both CRT components. The [fixed-bin decoder](fixed-bin-factor-bit-readings.md:56) requires a terminal sign conditional on a prescribed bin of a different, named-prime signal. That operation still needs an acquisition bound. The four terms in (1) use two coordinates at each prime and just one fractional linear change of variable. They do not require a simultaneous three-position square-class source. For example, in characteristic zero, imposing actual square roots of three distinct translates \(k+h_i\) gives an eight-sheeted cover of the \(k\)-line with four branch values (including infinity), each of inertia two; Riemann–Hurwitz gives genus one. No rational parametrization of that cover is used here.

### What happens if more shifts are added

Allow a list of \(m_\ell<\ell\) distinct local shifts \(h_i\) at each prime, and any complex coefficient matrix coupling the two lists. This includes an arbitrary selection of shift pairs by setting other coefficients to zero. The local sign columns still have uniform Gram matrix \(I-\mathbf1\mathbf1^{\mathsf T}/\ell\), since distinct shifts have character correlation \(-1/\ell\). At frequency zero put \(v_i=\chi_\ell(h_i)\). The single nonzero eigenvalue of the normalized local zero-frequency form, when \(v\ne0\), is exactly
\[
 t_\ell=\frac{1}{\ell}\left(\sum_i v_i^2+\frac{(\sum_i v_i)^2}{\ell-m_\ell}\right)
 \le \frac{m_\ell}{\ell-m_\ell}.
\]
For \(v=0\) put \(t_\ell=0\). The proper-gcd event requires a zero in at least one component; adding the two local zero forms bounds the power probability by \(t_p+t_q\) for **every** mixing matrix. For explicit public integer shift lists, check the gcd of each distinct pairwise difference with \(N\) and merge exact repetitions modulo \(N\) before applying the bound. A proper gcd during that preprocessing already recovers a factor.

On balanced surviving inputs, any explicit lists of at most \(L_N[1/4,O(1)]\) shifts and as many exact spectral draws have total direct-output gcd probability at most \(N^{-1/2+o(1)}\). The union bound also covers lists chosen from prior observations if fresh draws have the stated law conditional on their lists and history. This conclusion prices direct gcds of the emitted frequencies; it does not bound the sampler's own arithmetic exits or joint inference from its outputs. A much larger list represented implicitly would require a cost analysis for actually generating its normalized spectrum.

## Direct finite checks

I tested the two orientations of \(15,21,35,77\), each at \(h=1,2,-1\bmod N\), with ten coefficient arrays per case. The tests included genuinely complex mixtures, the two-tap phases \(1,-1,i\), and the four tensor products of local maximizing and zero-eigenvalue directions. For each frequency I computed the DFT directly from \(J(x)\) and the modulations, multiplied by its conjugate, and reduced the result modulo \(\Phi_{4N}\) in integer polynomial arithmetic. All 8,880 entries equaled \(N W_C(k)\) for the unnormalized DFT. Exact rational enumeration verified the Gram total and each good-setup proposal mass on all 240 arrays, the two-tap gcd formula on 72 arrays, and the unconditional proposal mass at all 24 gap/orientation pairs. In each of those 24 cases a tested tensor product attained the stated maximum proper-gcd probability.

The sampler's separate checks covered 5,328 individual reference probabilities across 144 favorable and setup-conditional cases. An exact rational test on 312 local shift lists verified every Gram entry, the zero-frequency bound, and its attaining coefficient vector (or its identically zero form).
