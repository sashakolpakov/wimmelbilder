# Two shifted copies on the idempotent shell

Alexander Kolpakov — Thanksgiving 2026

Two shifted gcd amplitudes at a shared residue concentrate on factors whenever the modulus has two or more prime bases. For shifted Ramanujan sums on a product of two distinct odd primes, the ordered local anchor labels can be sampled exactly. A unique most frequent shift also permits an exact sample of the canonical residue. When two or more shifts tie for the maximum, such a residue gives a proper divisor with probability at least one half. The uniform mean of one anchor-trimmed squared column recovers both primes at absolute error \(1/40\). Selected normalized Walsh readings of the two-copy law recover a mixed root.

## A shared residue on every composite with two prime bases

For \(x\in\mathbb Z/n\mathbb Z\) take \(g_a(x)=\gcd(x-a,n)\), using \(g_a(a)=n\). The intensity on restricting the tensor of the two translates to its diagonal is
\[
 W(x)=g_0(x)^2g_1(x)^2=\gcd(x(x-1),n)^2.
\]
Consecutive integers are coprime. Each of the \(2^{\omega(n)}\) idempotents chooses 0 or 1 on every full prime-power component and has weight \(n^2\). A mixed choice gives a factor by gcd. With at least two prime bases, the mixed roots alone weigh at least \(2n^2\). The unsuccessful sites weigh at most \(2n^2+n-2\), since off the anchors failure requires both gcds to be one. The normalized split probability exceeds \(2n^2/(4n^2+n)\), or \(1-1/(2n+1)\) after deleting the anchors. Primality and perfect-power tests cover the other inputs.

For \(B(x)=(W(x)/n^2)^k\), each nonroot contributes at most \(4^{-k}\). At \(k=\lceil\log_4(16n)\rceil\) all nonroots together contribute at most \(1/16\). An unnormalized interval sum of \(B\) to absolute error \(1/4\) therefore rounds to the exact idempotent count. Subtract the known anchors and bisect to locate a mixed root in \(O(\log n)\) readings.

## Sampling either shifted input law

Under \(g_a^2\), the cofactor \(D=n/\gcd(x-a,n)\) has weight proportional to \(\varphi(D)/D^2\) on divisors of \(n\). Given \(D\), return \(x=a+(n/D)u\bmod n\) for a uniform unit \(u\bmod D\), using \(x=a\) at \(D=1\).

Draw \(U\) uniformly modulo \(n\) and trial-divide \(\gcd(U,n)\), stripping powers until the residual is one. Each prime \(r\mid n\) is proposed independently with probability \(1/r\). The scan ends by the largest proposed prime, so its expected length is at most \(1+\sum_{r\mid n,\ r\text{ prime}}r/r=1+\omega(n)\). For each proposed \(r\), find \(e=v_r(n)\) by division. The local weights at exponents \(j=0,1,\ldots,e\) are \(1\) and \((1-1/r)r^{-j}\) for \(j>0\). Keep \(r\) with probability \(r(1-r^{-e})/(r+1-r^{-e})\), then sample its positive exponent from those weights. This gives \(D\) factored in expected polynomial bit time. Since \(\sum_{D\mid n}\varphi(D)/D^2\le1+\log n\), accepting with probability \(D^{-2(k-1)}\) also samples \(g_a^{2k}\) at the logarithmic power above.

Independent draws from the two single-copy laws give the product law when conditioned on equality. For \(n=pq\) squarefree the single total is \(\prod_{r\in\{p,q\}}(r^2+r-1)\) and the product total is \(\prod_{r\in\{p,q\}}(2r^2+r-2)\). Their ratio, with the single total squared in the denominator, is of order \(n^{-2}\) on balanced inputs.

## The divisor relation projector and its product law

Let \(n=pq\) for distinct odd primes \(p<q\), \(s=p+q\), and \(\phi=(p-1)(q-1)\). For products of translates \(f_a(X)=(X-a)(X-a-1)\), local zero multiplicities are sums of consecutive margins of the exponent table in CRT coordinates. On an odd cycle their vanishing forces every margin to vanish. Thus the real divisor relation projector \(\Pi\) centers both coordinates. Its column \(C_a=n\Pi\delta_a\) is the shifted Ramanujan sum \(\prod_{r\in\{p,q\}}(r{\bf1}_{x\equiv a\bmod r}-1)\). The elementary rectangles generate the zero-margin lattice. [Bacher, de la Harpe and Nagnibeda, *The lattice of integral flows and the lattice of integral cuts on a finite graph*](https://doi.org/10.24033/bsmf.2303). [Ramanujan, *On certain trigonometrical sums and their applications in the theory of numbers*](https://ramanujan.sirinudi.org/Volumes/published/ram21.pdf).

Consider \(\big|\prod_i C_{a_i}(x)^{m_i}\big|^2\) with positive binary multiplicities and pairwise unit anchor differences. The two local choices are independent. At \(r\), let \(m(z)=m_i\) on anchor \(a_i\) and zero elsewhere. Write \(H=\max m_i\), and let \(t\) anchors attain it. Dividing by the largest local weight gives weight 1 at each maximizer and \((r-1)^{-2d}\) elsewhere, with \(d=H-m(z)\ge1\).

To sample the ordered local labels, propose weight 1 at each maximizer and \((r-1)^{-2}\) at every other residue. The latter group has proposal probability
\[
 \beta_r=\frac{r-t}{t(r-1)^2+r-t}\le1/r.
\]
Use the uniform gcd ticket above and thin each proposed prime with probability \(r\beta_r\) for its first proposal. Otherwise choose a uniform maximizing anchor. On a retained prime propose uniformly among the other residues and accept if the first \(2(d-1)\) independent base-\((r-1)\) digits are zero, stopping at the first nonzero digit. After rejection restart the local proposal. A trial accepts with probability at least \(1-1/r\), and the digit test uses at most two digits in expectation. The ticket identifies each retained prime and its position in \(p<q\). Untouched coordinates require only a uniform maximizing anchor index. This samples the actual anchor index, or a known exceptional residue, at each prime in expected polynomial bit time in the written input.

With one maximizer, correct that public anchor by CRT at the exceptional primes to return the full numerical \(x\). This includes the exact single-column law, whose chance of differing from its anchor modulo \(r\) is \(1/r\). With \(t\ge2\), let \(E_r\le(r-t)/(r-1)^2\le1\) be the total weight outside the maximizers after scaling. All top-anchor gcd tests on a numerical draw fail with probability \((t+E_pE_q)/[(t+E_p)(t+E_q)]\le1/t\), since the coordinates must choose the same maximizer or both miss. For the two anchors 0 and 1, each with power one, the ordered labels report mixed-corner incidence. Rejecting the two public anchors costs at most two trials in expectation.

In one local field the product at shifts 0 and 1, each with power one, is \(-(r-1)\) on those two labels and \(+1\) elsewhere. The local squared mass is therefore \(2(r-1)^2+(r-2)=r(2r-3)\). Each of the four CRT corners has product amplitude \(\phi\). Consequently
\[
 Z=\sum_x |C_0(x)C_1(x)|^2=n(2p-3)(2q-3),\qquad
 \Pr(\text{mixed corner})=2\phi^2/Z .
\]
When both primes grow this probability tends to \(1/2\). The independent-draw equality probability is \(Z/(n\phi)^2\), asymptotic to \(4/n^2\) in that regime.

Define \(w(x)=|C_0(x)C_1(x)|^2\) off the anchors and set \(w(0)=w(1)=0\). Every individual value is obtainable from \(n,x\) by gcd and integer arithmetic. For either translate off its anchor the column value is \(+1\) if the difference is a unit, and \(1-g\) if its gcd is a proper divisor \(g\). The zeroth Fourier coefficient, in mean normalization, is
\[
 \widehat w(0)=\frac1n\sum_x w(x)
       =4n-6s+9-\frac{2(n+1-s)^2}{n}.
\]
The derivative of the displayed polynomial in \(s\) is \(-2+(4-4s)/n<-2\) throughout the admissible range. An estimate of this **one specified mean** with absolute error at most one therefore identifies the unique integer \(s\) by monotone search over \(2\le s\le n\). Recover \(p,q\) from \(T^2-sT+n=0\) and verify both factors. On balanced inputs the mean is of order \(n\). Achieving \(L_n[1/4,O(1)]\) by this reduction still requires the stated absolute precision on the raw mean.

## Selected normalized modes without an energy reading

Keep both anchors and write \(P(x)=|C_0(x)C_1(x)|^2/Z\). Let \(b_j(x)\) be bit \(j\) of the canonical representative \(0\le x<n\), \(L=\lceil\log_2 n\rceil\), and \(h_j(x)=(-1)^{b_j(x)}\). The functions \(h_j\) and \(h_i h_j\) are Walsh characters of the binary representation. A reading here is the normalized expectation under \(P\), a real number in \([-1,1]\).

After trial division through 64 assume \(p,q>64\). In each local component the mass outside \(\{0,1\}\) is \((r-2)/(r(2r-3))<1/(2r)\). Conditioned on the four corners, \(P\) is uniform there. Thus for any sign function the difference in expectation from the uniform corner law is less than \(1/p+1/q\). Given an additional absolute reading error at most \(1/16\), multiplying the result by four and rounding recovers the **exact** sum of the signs at the four roots, since \(4(1/16+1/p+1/q)<1/2\).

Subtract the two known anchor signs. Denote the resulting sums at the mixed roots by \(m_j\) for \(h_j\) and \(m_{ij}\) for \(h_i h_j\). There is a bit \(i\) with \(m_i=0\), as the mixed roots are distinct. Orient them as \(u,v\) with \(h_i(u)=1\). For each \(j\) we then have \(h_j(u)=(m_j+m_{ij})/2\), using \(m_{ii}=2\). This reconstructs every bit of \(u\). At most \(2L-1\) adaptive readings suffice, or all \(L+\binom L2\) signs may be specified in advance. This formulation uses constant absolute precision on normalized observables and no energy measurement. The Walsh indices refer to the canonical residue.

For a single column, the uniform mean with the anchor set to zero is \(\phi-\phi^2/n=u-u^2/n\), where \(u=p+q-1\). Since \(u/n\le7/15\), consecutive admissible integers are separated in this mean by at least \(1/15\). Absolute error \(1/40\) suffices to recover \(u\) and verify the factors. The local labels give exact samples of corner incidence. The trimmed raw means and the Walsh signs of the canonical mixed root require additional information.

## Finite checks

For anchors 0, 1, 2 on \(n=15,35,77\), enumerate all eight multiplicity vectors in \(\{1,2\}^3\). Normalizing the accepted local proposal masses and multiplying them gave the direct squared-product probability at all 1,016 sites across these fixtures.

Exact enumeration covered 51,359 sites over all moduli from 2 through 320. It checked the cofactor law, local thinning probabilities, the squared product total, both split bounds on 236 moduli with two or more prime bases, and the trimmed mean on 58 distinct odd semiprimes. Perturbing each of those means by \(+7/8\) and \(-7/8\) left the decoded factors unchanged. Four larger comparisons used a known-factor formula for the reference mean. The single-copy implementation drew 1,280 samples from five supplied moduli. On the 92-bit modulus its deterministic random stream produced zero nontrivial cofactors in 256 draws, consistent with the rarity of the correction branches.

For \(67\cdot71,73\cdot79,131\cdot137\), the normalized Walsh readings were evaluated by summing the full native product weights. The decoder saw only the modulus and a reading callback. All twelve runs recovered a mixed corner under zero, positive, negative and alternating \(1/16\)-scale errors. They took 25, 25 and 29 readings respectively for the three moduli. Computing these reference moments required a sum over native sites.
