# Adaptive angular readings from the upper digit of a cubic spectrum

Alexander Kolpakov — Thanksgiving 2026

A cubic Fourier measurement at modulus \(n^2\), with \(n=pq\) for distinct primes \(p,q>3\), has two base-\(n\) digits. We give a factor-independent sampler for its low digit together with a stationary root. The upper digit can then be read through a regular partition into \(K\) bins in expected \((1+K/\sqrt n)\operatorname{poly}(\log n)\) bit work. The two digits belong to the same physical frequency.

After seeing the bin, a client may choose a new affine unit carrier, offset and hard cyclic interval, and ask whether the *same* upper digit falls in that interval after the affine change. For any fixed number \(d\) of such adaptive bits and \(0<\epsilon<1/4\), their complete joint law with the original bin can be sampled within total variation \(\epsilon\) in expected
\[
             (1+K/\sqrt n)\operatorname{poly}_d(\epsilon^{-1},\log n)
\]
bit work, plus the cost of generating the queried branch data. A separate guarantee locates a proper divisor: if this law differs by \(\eta\) from the same policy applied to a specified public comparison distribution, the branch computations alone find a factor with constant probability at the same cost with \(\eta\) in place of \(\epsilon\). The procedure also handles a prescribed primary interval of length \(H>0\), given its low stationary root, with \(K_0=\lceil n/H\rceil\). For \(K\le\sqrt n\,e^{O(Q_n)}\) and \(\epsilon^{-1}\le e^{O(Q_n)}\), where \(Q_n=(\log n)^{1/4}(\log\log n)^{3/4}\), these costs are \(e^{O(Q_n)}\). Finding a distinguishing policy on every input remains open.

## The two digits

Let \(M=n^2\), choose any unit \(a\bmod M\) and write \(e_m(z)=\exp(2\pi iz/m)\). Use modular division by two in \(P(x)=a(3x-x^3)/2\bmod M\). The physical probability of \(b=b_0+nj\), where \(0\le b_0,j<n\), is
\[
 M^{-2}\left|\sum_{x\bmod M}e_M(P(x)+bx)\right|^2 .
\]
For the high-digit reading one may use any supplied offset and unit stride, \(j=j_0+ut\bmod n\). The primary bins are consecutive in \(t\); bin lengths differ by at most one and \(1\le K\le n\).

Draw \(r\) uniformly modulo \(n\), or use the supplied stationary root. Take \(b_0=[3a(r^2-1)/2]_n\) and put \(\mathcal R=\{s:s^2=r^2\bmod n\}\). Using the lift \(x=s+nk\) gives the stationary condition \(P'(s)+b_0=0\bmod n\). The inner sum over \(k\) is then \(n\). Its phase \(\alpha_s=e_M(P(s)+b_0s)\) is independent of the chosen lift of \(s\). Orthogonality in \(j\) gives \(\Pr(b_0)=|\mathcal R|/n\) and
\[
 \Pr(j\mid b_0)=\frac1{n|\mathcal R|}
       \left|\sum_{s\in\mathcal R}\alpha_s e_n(js)\right|^2 .
\]
When \(r=0\) the high digit is uniform. When exactly one prime divides \(r\), the full set of roots is \(\{r,-r\}\); both are public and the squared sum gives direct rejection sampling with envelope two. In these two cases take the public comparison equal to the physical law. In the latter case the supplied root also gives a proper gcd, after which its positive conditional bin masses can be computed directly. When \(r\) is a unit there are four roots, including the two public ones \(r,-r\). [Earlier cubic stationary-phase calculation](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-09-104529-547871Z-hourly-da3d0da6977a/modulated-cubic-lags-and-full-digit-windows.md)

For the unit case, compute the public lift
\[
 c=[1+2b_0/(3a)]_M,\qquad s=r+n\big[((c-r^2)/n)(2r)^{-1}\big]_n .
\]
All stationary roots are \(sz\bmod n\) as \(z\) runs over the four roots of \(z^2=1\bmod M\). Since \(s^2=c\bmod M\), the phase at the lifted root is
\[
               P(sz)+(b_0+nj)sz=(as^3+njs)z\pmod M .
\]
Thus the high-digit intensity is precisely the unit-low Kloosterman power law of the existing root-window algorithm with power one, low residue \([as^3]_n\), high-index stride \(su\bmod n\), and the public carry from \(as^3\) incorporated into the high offset. This reduction does not require a mixed stationary root. [Earlier Kloosterman root-window sampler](https://github.com/sashakolpakov/wimmelbilder/blob/f076574cbbd42eb29fbbc38d0c4a7358eaa0a0ee/research/2026-12-09-103006-448166Z-hourly-11ae732d1259/short-frequency-windows-in-square-modulus-kloosterman-powers.md)

## Searching for mixed Fourier frequencies

Use normalized time coordinate \(t\). Put \(\gamma_s=\alpha_s e_n(j_0s)\). Write \(\mu\) for the physical conditional law on \(t\), and keep all four diagonal terms and the unordered cross pair of the public roots. The resulting normalized public probability is
\[
 \nu(t)=\frac1n\left(1+\tfrac12\Re\left[
             \gamma_r\overline{\gamma_{-r}}\,e_n(2ur t)\right]\right).
\]
Its mean is \(1/n\) because \(2ur\) is a unit. It lies between \(1/(2n)\) and \(3/(2n)\), and a uniform point with a real rejection coin samples the complete public site. Dropping the diagonals of the two mixed roots would change the normalization.

For each other unordered pair the signed frequency \(h=u(s-s')\) has local values from \(\{0,2ur,-2ur\}\). Only two primes occur, so \(h\) solves at least one of the three monic quadratics made by choosing two different elements \(v,w\) of that set and taking \((h-v)(h-w)=0\bmod n\). A root distinct from all three public labels reveals a proper divisor by a gcd with a difference \(h-v\). Conversely, the two nonzero public labels can occur only for the public pair: over each odd field a difference equal to \(2ur\) fixes the ordered pair uniquely, and the same holds for \(-2ur\).

To clear least signed frequencies \(|h|\le D\), tile the range by intervals of radius \(\sqrt n/32\) and use the monic, full-modulus univariate small-root theorem on each shifted polynomial. The endpoint fraction follows, for instance, by taking \(\epsilon=1/\lceil\log_2(2n)\rceil\) in the radius \(\tfrac12 n^{1/2-\epsilon}\) bound. It takes \((1+D/\sqrt n)\operatorname{poly}(\log n)\) bit work to return a verified factor or certify absence of the other differences in the band. [Cohn and Heninger, *Ideal forms of Coppersmith's theorem and Guruswami–Sudan list decoding*](https://arxiv.org/abs/1008.1284)

After clearance the normalized geometric sum over any interval \(I\) for any omitted frequency has absolute value at most \(1/(2D)\), in the convention \(n^{-1}\sum_{t\in I} e_n(ht)\). Five omitted pairs, each with coefficient modulus \(1/2\) for the real cross term, imply
\[
 |\Pr(t\in I\mid b_0)-\nu(I)|\le 5/(4D),\qquad
 \operatorname{TV}(\text{true bins},\text{public bins})\le 5K/(8D).
\]
For \(T\) fresh readings, a width \(D\ge5TK/(8\epsilon)\) caps their total coupling error by \(\epsilon\), unless a public search returns a factor; the search can stop at the full period. The interval bound alone does not imply the same conclusion after conditioning on a previous bin of the retained site.

For an exact sample of a regular bin propose it with its uniform-site mass \(w\ge1/(2K)\), and accept with probability \(\Pr(I\mid b_0)/(4w)\). Proposals have overall acceptance \(1/4\). After a clearance, its difference from the computable public value \(\nu(I)/(4w)\) is at most \(5/(16wD)\). Compare one retained uniform number to this enclosure and double \(D\) if ambiguous. A discovered factor gives the full four-root law and a geometric-sum comparison with the same ticket. The cost at radius \(D\) is \((1+D/\sqrt n)\operatorname{poly}(\log n)\), paid with probability \(O(\min(1,K/D))\) after the preceding stage. There are \(O(\log n)\) stages and lazy certified real comparisons have polynomial expected precision cost. This reproves the stated invoice specialized to the cubic record. A prescribed \(b_0\) without a supplied modular root has an additional root-acquisition issue.

## Shifted windows for a secondary reading

Translate an interval test in the secondary coordinate into the primary coordinate \(t\). For a public AP stride \(b\) that is a unit and any known Fourier carrier \(k\), omitted stationary differences \(h\) appear at \(b(h+k)\). Their two local labels come from the three public values \(b(k+v)\) for \(v\in\{0,\pm2ur\}\). The same three monic quadratic searches now clear \(\|b(h+k)\|_n\le D_f\) at cost \((1+D_f/\sqrt n)\operatorname{polylog} n\), or reveal a factor. A nonunit search stride can first be checked by gcd.

For a disjoint union of \(P_0\) public APs and a written trigonometric polynomial \(W(t)=\sum_k c_k e_n(kt)\), the difference between the \(\mu\)-mass and the \(\nu\)-mass weighted by \(W\) is at most \(5P_0\sum_k|c_k|/(4D_f)\) after all these searches clear. Every geometric sum of a remaining frequency contributes at most \(1/(2D_f)\) in Haar normalization. A factor gives the four roots and all the geometric sums. The public mass itself uses only the public pair and the four diagonals.

For example, let the physical secondary bit have probability \((1+\cos(2\pi v_i t/n+\phi_i))/2\) after the first bin \(i\). Its carrier \(v_i\) and rational-turn phase \(\phi_i/(2\pi)\) may vary on every branch. Propose \(i\) with its Haar mass \(w_i=|I_i|/n\) and a fair sign, let \(W\) be its conditional probability at \(t\), and accept with probability \(\mu({\bf1}_{I_i}W)/(4w_i)\). Accepted proposals have the exact joint law and the global acceptance rate is \(1/8\). The three shifted windows enclose that acceptance probability to \(O(1/(w_iD_f))\), so the same retained-ticket argument gives expected \((1+K/\sqrt n)\operatorname{polylog}n\) work, plus the bit cost of the branch data. The algorithm computes only the proposed bin's carrier. The following construction extends it to hard bits with a specified total-variation tolerance.

## The short-step dichotomy

Fix a proposed initial interval \(I\) of length \(H\), a unit secondary slope \(v\), and \(0<\beta<1/4\). If \(1/\beta\) is as large as a fixed fraction of \(n\), trial division and sampling with the known factors are within the declared polynomial in \(1/\beta\); take \(\beta n\) large in what follows. Put \(B=\lceil16/\beta\rceil\) and \(D=\lceil (1+\log_2(2B))n/(H\beta)\rceil\). Test \(b=1,\ldots,B\) for \(\|b v\|_n\le D\). This uses ordinary modular arithmetic even for a different \(v\) at every initial bin.

If such \(b\) exists, a nonunit \(b<n\) splits \(n\). Otherwise \(z=[b v]_n\) in centered coordinates is a signed nonzero step. On each residue class modulo \(b\) inside the unwrapped interval \(I\), the secondary angle follows an integer progression of step \(z\). Its accepted sites in a fixed cyclic interval \(J\) form one contiguous run per winding, with exact integer endpoints given by two rounded divisions. Across all residue classes there are at most \(2b+H|z|/n+1=O(\beta^{-1}\log(2/\beta))\) runs. They are disjoint APs of stride \(b\) in the primary coordinate. The complement is handled in exactly the same way. All endpoints are computed from public data. Empty classes, a negative \(z\), and either seam of \(J\) are covered by rotating \(J\) to start at zero and, if necessary, reversing the index of the progression.

If the tests all clear, every nonzero Fourier frequency \(1\le |a|<B\) averages on \(I\) at \(v a\) with modulus at most \(n/(2HD)\). This gives a conditional Haar bound for the points of \(I\) within circular distance \(\beta\) of either endpoint of \(J\). Indeed enlarge this two-endpoint union by \(\beta\), and convolve its indicator with the probability kernel
\[
     K_B(s)=\frac1{nB}\left|\sum_{j=0}^{B-1}e_n(js)\right|^2 .
\]
Its Fourier coefficients vanish at centered frequencies of absolute value at least \(B\), by expanding the square and using discrete orthogonality. This finite Fejér kernel has tail \(O(1/(B\beta))<1/2\) outside that radius: the bound \(K_B(s)\le n/(4B\|s\|_n^2)\) and an integral comparison suffice when \(\beta n\ge2\). The convolution is therefore at least \(1/2\) on the original collars. Its constant coefficient is \(O(\beta+1/n)\); the sum of absolute values of its other coefficients is \(O(\log(2B))\), by the finite geometric bound for each interval and the unit Fejér multipliers. The mean collar mass of the actual visits \(v I\), with Haar weight on \(I\), is accordingly \(O(\beta+n\log(2B)/(HD))=O(\beta)\). [NIST Digital Library of Mathematical Functions, §1.15](https://dlmf.nist.gov/1.15)

Replace the hard bit on a dispersed branch by the probability
\[
 W_+(t)=({\bf1}_{J}*K_M)(v t),\qquad W_-(t)=1-W_+(t),\qquad
 M=\min(n,\lceil 8/\beta^2\rceil).
\]
These are nonnegative trigonometric polynomials bounded by one, having \(O(M)\) known terms, total absolute coefficient mass \(O(\log(2M))\), and computable geometric coefficients. Taking \(M=n\) gives the exact indicator. Away from the \(\beta\)-collars their disagreement probability with the hard bit is \(O(1/(M\beta))=O(\beta)\) when \(M<n\). Including the collars gives \(O(\beta)\) mean mismatch under Haar on each \(I\). The physical law is at most four times global Haar and the public law at most \(3/2\) times Haar. Summing with weights \(H_i/n\) yields global joint total-variation errors \(O(\beta)\) under either law, without any lower bound on the physical mass of a specified parent interval.

## Sampling and factor detection

For one secondary bit, each branch's new acceptance weight is either an AP union or a positive trigonometric polynomial on the first interval. More generally propose one complete binary path of length \(d\). Intersect the AP pieces of its resonant predicates by ordinary CRT and interval endpoints, regarding them as integer APs within the same unwrapped \(I\). The resulting disjoint pieces have strides dividing the lcm of at most \(d\) public unit strides, hence are units; alternatively their gcd can be checked. Multiply the dispersed polynomial probabilities along that path. The number of pieces, terms, and coefficient sum are all at most \(\beta^{-O(d)}\operatorname{poly}_d(\log n)\). The expanded weights \(W_\ell\) of the leaves satisfy \(0\le W_\ell\le1\) and sum to one for every \(t\in I\). For either physical or public sites the probability of disagreeing with the hard tree is \(O(2^d\beta)\), by the preceding collar bound at each potential node, before conditioning on its previous decisions.

Propose \(i\) with probability \(w_i=H_i/n\) and a uniform length-\(d\) binary word \(\ell\). Accept with probability \(\mu({\bf1}_{I_i}W_\ell)/(4w_i)\). Proposals are accepted with unconditional probability \(1/(4\cdot2^d)\); successful proposals have the exact softened joint law. Compare one retained uniform number to the acceptance probability. If \(P_i\) is the piece count and \(A_i\) the Fourier coefficient sum, after a cleared radius \(D_f\) the uncertainty is \(O(P_i A_i/(w_iD_f))\). Double radii to a full list, computing the public mass with outward rounding. On contact use the verified factors and the finite geometric sums over all four stationary roots. The ambiguity bound pays for the successive list searches, with \(w_i^{-1}\le2K\); exact arithmetic decisions for rational trigonometric phases require only expected polylog precision on independent uniform tickets. Taking \(\beta\) a sufficiently small multiple of \(\epsilon/2^d\) proves the expected-work and total-variation claims.

For the factor guarantee take \(\beta\) a sufficiently small multiple of \(\eta/2^d\). If the physical and public hard transcript laws are \(\eta\) apart, their softened laws are at least \(\eta/2\) apart. Write \(A=\mu({\bf1}_{I_i}W_\ell)\) and \(B'=\nu({\bf1}_{I_i}W_\ell)\). Under the same public proposal, \(\mathbb E|A-B'|/w_i\ge\eta/2^d\). This random quantity is bounded by four. On a clear at radius \(D_f=C2^d K\max_i(P_i A_i)/\eta\), or using a uniform public bound from the construction in place of the maximum, it is at most \(\eta/(2^{d+1})\). A single proposal therefore reveals a verified divisor with probability at least \(\eta/2^{d+3}\). The test only checks the AP/frequency windows for its chosen path. Independent repetitions achieve constant probability. This is a promise on the actual distributional excess, with no assumption that an oracle returns the observations.

## A prescribed rare primary interval

The preceding construction also gives a conditional interface. Let an initial interval \(I\) of length \(H>0\) be prescribed, with \(K_0=\lceil n/H\rceil\), and supply the low stationary root as before. A preliminary primary window of radius \(D_0=\min(\lfloor n/2\rfloor,\lceil10K_0\rceil)\) either returns the factors or certifies
\[
 \mu(I)\ \ge\ \nu(I)-5/(4D_0)\ \ge\ (H/n)/4 .
\]
For the untruncated cutoff this follows from \(\nu(I)\ge H/(2n)\) and \(D_0\ge10n/H\); at full signed bandwidth all mixed differences are listed and a factor is found. On a clear the proposal now fixes \(i\) at the prescribed address. Its acceptance rate is \(\mu(I)/(4(H/n)2^d)\ge1/(16\cdot2^d)\). The hard-to-soft error conditioned on \(I\) is \(O(2^d\beta)\) by the same boundary estimates, using the lower bound on \(\mu(I)\). All costs use \(K_0\) in place of \(K\).

If the preliminary deterministic window finds a factor, return an exact conditional physical site by binary inversion of its high-digit CDF on \(I\), using the four stationary roots and geometric sums, and run the specified hard policy on that site. If a factor is discovered later during a retained-ticket comparison, finish that comparison on the same ticket using the known factors. After a genuine rejection, any new trials continue targeting the same softened conditional law. This keeps the decision to open a factor window from biasing the current proposal. No difficult normalization occurs in the known-factor direct sampler. Indeed the cubic-to-Kloosterman transfer expresses the unnormalized amplitude as the product of two \(2\cos(2\pi v/d^2)\) factors, \(d=p,q\). The denominator \(d^2\) is odd and thus each absolute value is bounded below by \(1/d^2\). Consequently \(\mu(I)\ge H/(4n^5)\). Polynomially many guard bits suffice to evaluate the CDF ratio at any specified additional binary precision, and each retained comparison has polynomial expected precision cost. The benchmark concerns approximate hard cuts after the prescribed bin; exact known-factor CDF evaluation and the positive soft masks have their separate stated meanings.

## Numerical protocols and results

On \(n=35,55,77,143\) with \(a=1,2\), a direct Fourier transform of the original cubic covered 61,256 full-frequency cells. All 620 supplied-root cases agreed with the conditional law; 488 unit cases also agreed with the Hensel transfer, and 132 nonunit cases had only their stated public roots. The normalized public-baseline bounds held in 4,392 partition tests. Two registered tests at the 150-bit modulus \((2^{61}-1)(2^{89}-1)\) used certified FLINT lattice reductions at radius \(2^{24}\); six four-dimensional certificates sufficed. The fixed public root cleared; the separately planted address exposed a nonpublic difference \(2^{23}+1\) and split the input. No native prime entered these two searches. At \(n=1009\cdot1013\), 64 returned labels took 253 proposal tickets, including 69 factor repairs and 184 public clearances. The actual accept/reject decision matched the independent full stationary-root law on every identical ticket. This operational stream used direct finite band searches; the large fixtures separately exercised the small-root code. None of these tests supplies a factor on arbitrary bare inputs.

The registered hard-cut comparison at \(1009\cdot1013\), for \(K=4,16,64\), exercised 75 resonant branches and nine dispersed branches. Every one of the 1,424,408 positive sites in the resonant branches was reconstructed by the public AP lists. The whole joint hard-to-soft errors at these three resolutions were approximately \(3.25\cdot10^{-6}\), \(7.84\cdot10^{-6}\), and \(9.60\cdot10^{-6}\) under the physical oracle. The large 150-bit check used \(K=2^{60}\), \(\beta=2^{-8}\): one stride produced an exact single AP, and two different large input-derived strides passed all 4,096 short-step tests. It graded the dichotomy at those parameters, without a full high-digit census. Separately 48 operational adaptive cosine-bit outputs at the same 20-bit modulus used 363 checked proposal tickets, including 328 public clears and 35 factor repairs. All 363 matched the independent same-ticket true law. That stream used the direct finite root scan; the preceding lattice tests separately executed certified FLINT small-root tests on the larger input.

The adaptive hard-cut control chose \(\beta=1/8\) and cycled between \(v_i=i+1\), \(\lfloor314159n/10^6\rfloor+i^2+17\), and \((n+1)/2+i\), advancing each to the next unit when necessary. Its secondary interval started at \(7921i+11\bmod n\) and had length \(\lfloor n(2+(i\bmod4))/7\rfloor\). The cosine-bit sampler used \(v_i=i^2+107i+31\bmod n\), phase \(2\pi(11i)/n\), and 16 returned records per \(K\). Known prime factors were used to grade those same-ticket comparisons and to construct the separately identified planted addresses. On the larger bare-input searches, the program received the modulus, the public root or stride, and the declared radius.
