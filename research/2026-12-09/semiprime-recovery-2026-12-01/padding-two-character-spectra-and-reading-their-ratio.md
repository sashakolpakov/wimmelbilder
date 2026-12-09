# Reading the ratio of two padded character spectra

Let \(N\) be odd with at least two distinct prime factors. Two public signed spatial signals can be padded so that their exact Fourier-power marginals admit a coupling with **perfectly synchronized harmonic numbers modulo a public grid**, for every such \(N\). A constant-accuracy four-bit reading of this coupling would suffice to split \(N\). Ordinary joint Fourier power of the zero-inserted signals gives independent uniform coordinates on that grid. We give the exact calculation for both statements and a sharp bound for more general spatial offsets.

## Two signed signals and their actual padded power laws

Write \(n=\lceil\log_2(N+1)\rceil\). In the public table construction, choose its column count uniformly from \(1,\ldots,n\). On the event that it equals the number of distinct prime factors and the local sign matrix is invertible, any nonzero sign tag selects a primitive quadratic character on a nonempty squarefree divisor of \(N\). This event has probability at least \(9/(32n)\). Retain the two signs \((-1)^{b_1},(-1)^{b_2}\) on the *same* spatial record whenever the table has at least two columns. On the good event the two coordinate tags have different inverse images under the invertible sign matrix. Consequently their conductors \(s,t\) are distinct, and both exceed one. One may equal \(N\). All positions and both signs are sampled in expected polynomial bit work. [Signed spatial source and proof](isolating-one-divisor-in-the-ordered-fourier-bit-test.md)

Let \(D\) be the least power of two at least \(8N\), and put \(L=D/2\). On both arms replace the spatial position \(x\bmod N\) by \(Dx\bmod DN\), retaining its sign. This multiplies an integer of \(O(n)\) bits and requires no dense array. For a signed measure \(\mu\) on the \(N\)-cycle, its discrete Fourier coefficient at index \(k\) after this embedding is \(\widehat\mu(k\bmod N)\), using the transform \(\sum_x\mu(x)\exp(-2\pi i kx/N)\). Each original power is repeated \(D\) times. The **normalized** power on the first arm is uniform on the canonical bins
\[
  X=(N/s)J,\qquad 0\le J<Ds,\quad (J,s)=1 .
\]
There are \(D\varphi(s)\) such bins. The second arm has the same formula \(Y=(N/t)K\) with \(t\) in place of \(s\). A mask of period \(D\) is periodic on each native \(DN\)-cycle.

Here is a joint probability law with these two exact marginals. Take \(U\) uniformly modulo \(D\). Independently choose primitive residues modulo \(s\) and \(t\). The Chinese remainder theorem defines unique \(J\in[0,Ds)\) and \(K\in[0,Dt)\) with those respective primitive residues and \(J=K=U\bmod D\). The first index is uniform over its \(D\varphi(s)\) possibilities, and likewise for the second. Throughout this law,
\[
 Y=s\,t^{-1}X\bmod D,\qquad \Pr(X\text{ odd})=\tfrac12 .
\]
The inverse here is dyadic. This description proves existence using the unknown conductors. Sampling \(U\) publicly gives its value, while a mask on either scaled bin still depends on the unknown conductor.

The padding resolves a genuine marginal constraint. On the original \(N\)-grid the canonical ordinal ranges have sizes \(\varphi(s)\) and \(\varphi(t)\). Under any coupling of the true powers, the probability that the two ordinals are equal is at most the number of shared primitive indices divided by \(\max(\varphi(s),\varphi(t))\). For \(N=pq\) with \(q\asymp p^2\), every pair of distinct nontrivial conductors among \(p,q,pq\) gives an upper bound \(O(1/p)\). In the padded law the relevant equality is modulo \(D\), which is exactly what the periodic masks read.

## From four binary readings to a verified divisor

More generally, suppose that on each good table four odd-stride half-circle readings on two bins come from a fixed joint law with
\[
 \Pr(X\text{ odd},\ Y=s\,t^{-1}X\bmod L)\ \ge\ \eta .
\]
Each new quartet uses a fresh pair. For the displayed CRT coupling one can take \(\eta=1/2\). To handle arbitrary outlier bins, estimate the odd-filtered mass \(P_M(v)=\Pr(X\text{ odd},Y=vX\bmod M)\) for powers \(2\le M\mid L\). The four-offset estimator for \(e_M(AX+BY)\) has absolute value less than \(6.1\). Draw uniform \(h\bmod M\) and a uniform bit \(b\), take \(A=-hv+bM/2,\ B=h\), and multiply its score by \((-1)^b\). Averaging over the bit inserts \((1-(-1)^X)/2\), and averaging over \(h\) tests the congruence. Both added operations are public. [Four-offset estimator and capped search](four-mask-search-for-correlated-factor-harmonics.md)

The masses of the two child residues add to the mass of their parent since \(X\) is odd on the counted event. Start at modulus two and test both residues. Applying the bounded-score search down to \(L\) retains the heavy residue with constant probability, using \(O(n\eta^{-3}\log((n+2)/\eta))\) quartets. Uniform quartet total variation error at most \(\eta/100\) suffices. A bound valid conditionally on each public query history, with independent fresh draws for the reference experiment, suffices for adaptive calls.

For each listed odd \(v\in[0,L)\), compute the continued fraction of \(v/L\). Write \(g=(s,t),\ a=s/g,\ b=t/g\). For the target residue, \(vb-a=mL\) for some \(m\ge0\). Indeed \(0<a\le N<L\) and \(vb>0\). From \((a,b)=1\) it follows that \((m,b)=1\). Since \(s,t\) are squarefree divisors of \(N\), \(ab\mid\operatorname{rad}(N)\). Hence
\[
 \left|\frac{v}{L}-\frac{m}{b}\right|=\frac{ab}{L b^2}<\frac{1}{2b^2}.
\]
Thus \(m/b\) occurs among the convergents. Test the gcds of each denominator \(b'\) and of \(vb'-m'L\) with \(N\), including \(0/1\) explicitly. The squarefree integers \(a,b\) cannot both be one since \(s\ne t\). Neither equals \(N\), since that would force the other nontrivial conductor to be coprime to \(N\). At least one tested gcd therefore splits \(N\). The number of convergents is \(O(n)\). [Legendre’s criterion, Theorem 8.1.5](https://www.staff.science.uu.nl/~beuke106/getaltheorie/getalscript.pdf#page=88)

For the running-time implication let \(\eta^{-1}\) and the uniform expected price \(C\) of a requested quartet on every good history be bounded by \(\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). Require uncapped total variation error at most \(\eta/200\). Stop each call after \(\lceil200(C+1)/\eta\rceil\) steps and supply a fixed reply on timeout. Markov's inequality gives the stated capped accuracy on good tables. The list cap and call cap also bound every bad-table attempt. Fresh tables cost \(O(n)\) retries in expectation. Prime tests, removal of powers of two, perfect-power handling, verification and recursive splitting then give a *conditional* all-input expected \(L_N[1/4,O(1)]\) bound. The spatial embeddings are explicit. The quartet acquisition is the remaining hypothesis.

## Three of the labeled readings are available classically

For the specific shared-\(U\) law above one can already implement up to three adaptive odd-stride interval readings per pair on every good table, to any total variation error \(0<\delta\le1/4\), or return a verified proper factor. Work is polynomial in \(n,\delta^{-1}\). This applies for *all* conductor sizes. It supplies a joint transcript without sampling either hidden conductor.

Fix the public decision tree and put \(H=\lceil(128/\delta)^2\rceil\). If \(D\le2H\), trial division fits the stated cost. Otherwise use the probability Fejér kernel on \(\mathbb Z/D\) with Fourier support \(|a|<H\). Each smoothed cyclic-interval indicator has normalized \(L^1\) error \(\epsilon_H\le(4+\log H)/H\le\delta/64\), by the geometric-sum estimate. Both single coordinates are uniform modulo \(D\), since \(N/s\) and \(N/t\) are odd. [Interval smoothing and decision-tree estimate](three-odd-stride-readings-of-two-factor-harmonics.md)

For each path, form both sums \(A,B\bmod D\) of the chosen strides times their Fourier indices. Under the synchronized law a mode can survive precisely when \(A+(s/t)B=0\bmod D\). Under two independently uniform addresses the condition is \(A=B=0\). In the latter case all phases agree. If a mode has both totals nonzero and really survives, the totals have equal dyadic valuation \(h\). One arm has a single term, so \(2^h<H\) by oddness of its stride. Enumerate every lift to modulus \(D\) of
\[
           - (A/2^h)(B/2^h)^{-1}\pmod{D/2^h}.
\]
There are \(2^h<H\) lifts. Apply the continued-fraction and gcd test above to each lift, now with modulus \(D\) in place of \(L\). If the mode survives, one lift equals \(s/t\bmod D\) and a proper gcd is found. A mode with precisely one zero total cannot survive under either law. Paths querying only one arm require no tests.

With no factor found, use two public independent uniform addresses throughout the record. The smoothed leaf probabilities agree exactly, and replacing each of at most three indicators on each side gives total variation at most \(24\epsilon_H\) over the at most eight leaves. The reference uses a uniform dyadic ordinal from the start. Screening costs \(O(H^4\operatorname{poly}(n+\log H))\) in addition to specifying the queries. One can screen the whole tree before emitting its first answer. Public random choices can be fixed first. On other tables the procedure still has this cost and verifies every reported factor.

The same argument acquires four precommitted readings when one stride pair is separated. Choose its strides \(u,(2H+1)u\) with \(u\) odd. Every nonzero short arm sum on that pair has \(2^h\le 2H^2\) when \(D>4H^2\), by taking the unreduced combination before multiplying by the odd \(u\). Smaller \(D\) permits direct trial division. Thus \(O(H^2)\) lifts per frequency vector suffice, with arbitrary odd strides and offsets on the other arm. Independent Fejér displacements on the four mask arguments give joint error at most \(8\epsilon_H\) as in the linked proof. The ratio reader deliberately chooses two close strides on *both* arms. Their differences can be divisible by \(D/M\) at an intermediate precision \(M\), leaving \(D/M\) lifts in this screen.

## What an ordinary joint Fourier scan measures

For any nonzero complex spatial array \(F\) on \((\mathbb Z/(DN))^2\), group its entries by their pair of residues \(r\bmod N\). With canonical \(r\), write \(F_r(z)=F(r+Nz)\) for \(z\bmod D\) in each coordinate. Let \(\widehat F_r(k)=\sum_z F_r(z)e^{-2\pi i k\cdot z/D}\). If an index is drawn from the normalized *joint* power of \(F\), its folded pair \(k\bmod D\) has probability
\[
 \frac{\sum_r|\widehat F_r(k)|^2}{D^2\sum_r\|F_r\|_2^2}.
\]
To see this, sum the unnormalized squared amplitudes at \(k+Dh\) over \(h\bmod N\) in both coordinates. Orthogonality on the \(N\)-cycles cancels all terms between distinct \(r\)'s, and the remaining phase depending only on \(r\) cancels in absolute value. Parseval gives total power \((DN)^2\sum_r\|F_r\|_2^2\).

Exactly \(D\) of the \(D^2\) folded pairs satisfy \(k_1\) odd and \(k_2=vk_1\bmod L\). It follows that their total mass is at most
\[
 \frac{\kappa}{D},\qquad \kappa=\frac{\sum_r\|F_r\|_1^2}{\sum_r\|F_r\|_2^2}.
\]
For one occupied site per nonempty residue pair all \(D^2\) folded bins are equiprobable. This includes any joint array obtained by embedding original coordinates as \((Dx,Dy)\), since multiplication by \(D\) permutes residues modulo \(N\). Even arbitrary weights and arbitrary choices of one spatial offset for each residue pair give the same uniform folded law. Its mass on the desired odd slope is exactly \(1/D\). With at most \(K\) occupied sites per residue pair, Cauchy–Schwarz gives \(\kappa\le K\). For \(K=\exp(O(Q_N))\) and this width, the marked slope still has mass at most \(N^{-1+o(1)}\).

The offset bound is sharp, even with the odd-coordinate restriction. In one fiber take \(H_v=\{(-2vh,2h)\bmod D:0\le h<L\}\). Give points of \(H_v\) weight \(+1\) and points of its disjoint translate \(H_v+(L,0)\) weight \(-1\). Every marked bin has unit phase on \(H_v\) and negative unit phase on the translate. Using any \(m\) sites of this signed union therefore gives folded marked mass exactly \(m/D\), for \(1\le m\le D\). This example requires the slope \(v\) to specify its offsets. The bound on occupied sites leaves open dense arrays with an inexpensive description and other ways to obtain joint readings.

## A spatial measurement that can be made directly

Consider a proposed dense mask \(g_R\) on the \(D\)-by-\(D\) grid. Here \(R\) is a publicly sampled record, possibly including both observed spatial sign tags. Its complete description must allow evaluation of \(g_R(z)\) at any requested \(z\) while retaining the same record. Suppose \(|g_R|\le1\) and \(c=\mathbb E_{R,Z}|g_R(Z)|^2\ge\nu>0\) for uniform independent \(Z\), with a public lower bound \(\nu\). With the Fourier transform normalized by \(D^{-2}\), consider the probability distribution
\[
 \pi(k)=\mathbb E_R|\widehat g_R(k)|^2/c .
\]
This weights records in proportion to their energy. Averaging amplitudes across records before squaring would define a different experiment.

One can estimate the odd slope mass of this actual distribution without sampling any frequency. For each candidate \(v\bmod M\), \(2\le M\mid L\), choose \(h\bmod M\) and a bit \(b\) independently and uniformly. Put
\[
 w=\tfrac{D}{M}(-hv+bM/2,h)\bmod D,\qquad
 W=(-1)^b\operatorname{Re}\{g_R(Z+w)\overline{g_R(Z)}\}.
\]
The translation identity for the discrete Fourier transform gives
\[
 \mathbb E_{R,Z,h,b}W=c\,\pi\{k_1\text{ odd},\ k_2=vk_1\bmod M\}.
\]
Indeed the uniform \(Z\) average removes cross terms between different frequencies. The two public averages give the parity projector and the congruence projector. Each trial uses two values of the same realized mask. Also \(|W|\le1\) and \(\mathbb E W^2\le\mathbb E|g_R(Z)|^2=c\). The denominator score \(|g_R(Z)|^2\) obeys the same bounds.

Estimate the denominator once and the numerator at each tested prefix. Bernstein's inequality gives sampling error at most \(c\eta/16\) for each mean with \(O((\nu\eta^2)^{-1}\log(J_0/\epsilon))\) fresh trials per estimate, where \(J_0=O((1+\log D)/\eta)\) bounds the number of tests in the capped search. This follows by substituting variance at most \(c\) and threshold \(c\eta/16\) in the inequality, then using \(c\ge\nu\). Uniform absolute evaluation error \(\nu\eta/256\) on the complex mask values adds at most \(3\nu\eta/256\) to each mean error. Dividing the estimates then gives error below \(\eta/4\), since each true numerator is between zero and \(c\). Abort if the denominator estimate is below \(\nu/2\). Fresh trials conditional on the public history and a union bound give the stated simultaneous confidence \(1-\epsilon\). Total cost is \(O(J_0(\nu\eta^2)^{-1}\log(J_0/\epsilon))\) record samples and mask evaluations, plus polynomial bit arithmetic per trial. The formula uses the ability to re-evaluate a stored public mask. Two independently regenerated records cannot supply its autocorrelation.

Consequently a bank of evaluable dense masks with inverse-quarter energy and inverse-quarter mass on the true odd slope would already suffice for the continued-fraction decoder. Its prefix measurements are paid in terms of the actual generation and evaluation costs. No such useful dense bank is established here. The two-tag spatial source gives records at random positions, and supplies no pointwise evaluation of either hidden character at a requested shift.
