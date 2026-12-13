# Two shifted copies on the idempotent shell

Alexander Kolpakov — Thanksgiving 2026

Two translates of the same amplitude, multiplied at a shared residue, can concentrate on labels that give factors. Each translate separately admits an exact classical sampler in expected polynomial bit time. For distinct odd semiprimes the columns of an algebraic divisor relation projector give a second realization. A single specified Fourier coefficient of its squared product determines the sum of the primes with constant absolute accuracy. We derive the probability and accuracy contracts for both constructions.

## A shared residue on every composite with two prime bases

For \(x\in\mathbb Z/n\mathbb Z\) take \(g_a(x)=\gcd(x-a,n)\), using \(g_a(a)=n\). The intensity on restricting the tensor of the two translates to its diagonal is
\[
 W(x)=g_0(x)^2g_1(x)^2=\gcd(x(x-1),n)^2.
\]
The equality uses coprimality of consecutive integers. A root \(x^2=x\bmod n\) chooses 0 or 1 on each full prime-power component of \(n\). There are \(R=2^{\omega(n)}\) such roots, all of weight \(n^2\). A mixed choice exposes a proper factor by \(\gcd(x,n)\). Outside the anchors 0 and 1, a site at which either gcd exceeds one also supplies a proper factor. Every remaining site has weight one. If \(n\) has at least two prime bases, the useful mass is at least \(2n^2\), and all unsuccessful sites together weigh at most \(2n^2+n-2\). The probability of a verified split under the normalized \(W\) is therefore greater than \(2n^2/(4n^2+n)\). Deleting the two named anchors after multiplication raises this probability above \(1-1/(2n+1)\). Primality and exact perfect-power recognition cover the other inputs in a reduction for full factorization.

One can also insist that almost all the retained mass lie on the exact shell. Set \(B(x)=(W(x)/n^2)^k\). On a nonroot the gcd divides \(n\) properly, giving \(B(x)\le4^{-k}\). For \(k=\lceil\log_4(16n)\rceil\), the sum of all nonroot weights is at most \(1/16\). Thus, on *every* canonical interval \(I\), an unnormalized reading of \(\sum_{x\in I} B(x)\) to absolute error \(1/4\) rounds to the exact number of roots in that interval. Remove the anchors and bisect. At most \(O(\log n)\) chosen readings locate a mixed root, with verification by gcd. The two-copy split probability needs no powering or interval queries.

## Sampling either shifted input law

Let \(D=n/\gcd(x-a,n)\). There are \(\varphi(D)\) labels of type \(D\). Under the single-copy intensity \(g_a^2\), the cofactor has weights
\[
                   \varphi(D)/D^2,\qquad D\mid n.
\]
Given \(D\), sample a unit \(u\bmod D\) uniformly and set \(x=a+(n/D)u\bmod n\), with the unique residue used when \(D=1\). The following algorithm uses the supplied modulus alone.

Take \(U\) uniformly modulo \(n\). Trial-divide \(\gcd(U,n)\) by consecutive integers starting at two, stripping all occurrences of a discovered prime and stopping at residual one. This produces just the primes of \(n\) dividing \(U\). When the gcd is nontrivial the greatest candidate examined is at most its largest prime factor. Since \(\Pr(p\mid U)=1/p\) for \(p\mid n\), the expected search length is bounded by \(1+\sum_{p\mid n}p/p=1+\omega(n)\); divisions and extraction of powers cost a polynomial in \(\log n\). The discovered prime indicators are independent by the Chinese remainder theorem.

For each proposed \(p\), determine \(e=v_p(n)\) by division. The local cofactor weight at exponent zero is one; the weights at \(1\le j\le e\) are \((1-1/p)p^{-j}\). Their total is \((1-p^{-e})/p\). Hence the required nonzero probability is
\[
 \theta_p=(1-p^{-e})/(p+1-p^{-e})\le1/p .
\]
Keep a proposed \(p\) independently with probability \(p\theta_p\); if kept, sample \(j\) from the indicated positive weights. This constructs the exact cofactor with its factorization. Uniform unit lifts follow from its local unit groups. All local coins have rational parameters of polynomial binary length. This proves the claimed unconditional, expected polynomial bit cost. The probability of \(D=1\) is at least \(1/(1+\log n)\) since \(\sum_{D|n}\varphi(D)/D^2\le\sum_{D=1}^n1/D\). Consequently the individually powered law \(g_a^{2k}\) for the logarithmic \(k\) above is also paid: from the squared law accept with probability \(D^{-2(k-1)}\).

For clarity, multiplying two functions at the same \(x\) changes the sampling problem. Two independent draws conditioned on equality have the normalized product law. On balanced semiprimes the equality probability here is of order \(n^{-2}\). For \(n=pq\), the single-copy total factors into \((p^2+p-1)(q^2+q-1)\); the product total factors into \((2p^2+p-2)(2q^2+q-2)\). Their ratio with the single total squared yields the claim. The section gives an exact supplier for each separate copy.

## Divisors of translated quadratics and one specified mode

Suppose now \(n=pq\) with distinct odd primes, and write \(s=p+q\), \(\phi=(p-1)(q-1)\). For \(f_a(X)=(X-a)(X-a-1)\) on the two projective lines over \(\mathbb F_p,\mathbb F_q\), take integer products of translates and record their principal divisors. In CRT coordinates let \(R_i,C_j\) be the row and column sums of the exponent table. The multiplicity at \(i\) on the first fiber is \(R_i+R_{i-1}\); the odd cycle forces all row sums to vanish when these multiplicities vanish. Similarly all column sums vanish, and the orders at infinity then vanish. The relation lattice is therefore \(A_{p-1}\otimes_{\mathbb Z}A_{q-1}\), where \(A_{r-1}\) is the lattice of \(r\) integers summing to zero. Its elementary rectangles are the alternating four-cycles of the complete bipartite graph. This gives both an algebraic-divisor and a graph description. [R. Bacher, P. de la Harpe and T. Nagnibeda, The lattice of integral flows and the lattice of integral cuts on a finite graph](https://doi.org/10.24033/bsmf.2303).

Let \(\Pi\) denote real orthogonal projection onto its span. The column \(C_a=n\Pi\delta_a\), with \(\delta_a\) the point indicator, is the shifted Ramanujan sum
\[
 C_a(x)=(p{\bf1}_{p\mid x-a}-1)(q{\bf1}_{q\mid x-a}-1).
\]
Indeed the two zero-mean local projections are \(I-\mathbf1\mathbf1^\top/r\), whose tensor product is \(\Pi\). Each squared column also admits an exact unconditioned sampler. Under \(|C_a|^2\), the local probability of a residue different from \(a\bmod r\) is \(1/r\). Draw one uniform \(U\bmod n\), find the primes dividing \(\gcd(U,n)\) by the expected-cost method above, and put their product in \(D\). Choose \(x=a+(n/D)u\bmod n\) for a uniform unit \(u\bmod D\). This has the required independent local choices, and is efficient even though the value \(C_a(a)=\phi\) can be unknown.

In one local field the product at shifts 0 and 1 is \(-(r-1)\) on those two labels and \(+1\) elsewhere. The local squared mass is therefore \(2(r-1)^2+(r-2)=r(2r-3)\). Each of the four CRT corners has product amplitude \(\phi\). Consequently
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
The derivative of the displayed polynomial in \(s\) is \(-2+(4-4s)/n<-2\) throughout the admissible range. An estimate of this **one specified mean** with absolute error at most one therefore identifies the unique integer \(s\) by monotone search over \(2\le s\le n\). Recover \(p,q\) from \(T^2-sT+n=0\) and verify both factors. The precision is additive in the stated normalization; the mean itself is of order \(n\) on balanced inputs. Pointwise evaluation and the two separate exact samplers supply no such mean at the required cost. A classical all-input algorithm at \(L_n[1/4,O(1)]\) still requires an efficient joint measurement or a different source of verified factors.

## Selected normalized modes without an energy reading

Keep both anchors and write \(P(x)=|C_0(x)C_1(x)|^2/Z\). Let \(b_j(x)\) be bit \(j\) of the canonical representative \(0\le x<n\), \(L=\lceil\log_2 n\rceil\), and \(h_j(x)=(-1)^{b_j(x)}\). The functions \(h_j\) and \(h_i h_j\) are Walsh characters of the binary representation. A reading here is the normalized expectation under \(P\), a real number in \([-1,1]\).

After trial division through 64 assume \(p,q>64\). In each local component the mass outside \(\{0,1\}\) is \((r-2)/(r(2r-3))<1/(2r)\). Conditioned on the four corners, \(P\) is uniform there. Thus for any sign function the difference in expectation from the uniform corner law is less than \(1/p+1/q\). Given an additional absolute reading error at most \(1/16\), multiplying the result by four and rounding recovers the **exact** sum of the signs at the four roots, since \(4(1/16+1/p+1/q)<1/2\).

Subtract the two known anchor signs. Denote the resulting sums at the mixed roots by \(m_j\) for \(h_j\) and \(m_{ij}\) for \(h_i h_j\). There is a bit \(i\) with \(m_i=0\), as the mixed roots are distinct. Orient them as \(u,v\) with \(h_i(u)=1\). For each \(j\) we then have \(h_j(u)=(m_j+m_{ij})/2\), using \(m_{ii}=2\). This reconstructs every bit of \(u\). At most \(2L-1\) adaptive readings suffice, or all \(L+\binom L2\) signs may be specified in advance. This formulation uses constant absolute precision on normalized observables and no energy measurement. The supplier must preserve the shared physical label of the two copies.

One anchored-trimmed column also has an informative scalar: \(\mathbb E_x[{\bf1}_{x\ne a} C_a(x)^2]=\phi-\phi^2/n\). Its removed anchor carries probability \(\phi/n\) under the single-column law. In the two-copy Walsh protocol both anchors remain, and no conditioning on a rare deletion from a single column is used.

## Finite checks

Exact enumeration covered 51,359 sites over all moduli from 2 through 320. It checked the cofactor law, local thinning probabilities, the squared product total, both split bounds on 236 moduli with two or more prime bases, and the trimmed mean on 58 distinct odd semiprimes. Perturbing each of those means by \(+7/8\) and \(-7/8\) left the decoded factors unchanged. Four larger comparisons used a known-factor formula for the reference mean. The single-copy implementation drew 1,280 samples from five supplied moduli. On the 92-bit modulus its deterministic random stream produced zero nontrivial cofactors in 256 draws, consistent with the rarity of the correction branches.

For \(67\cdot71,73\cdot79,131\cdot137\), the normalized Walsh readings were evaluated by summing the full native product weights. The decoder saw only the modulus and a reading callback. All twelve runs recovered a mixed corner under zero, positive, negative and alternating \(1/16\)-scale errors. They took 25, 25 and 29 readings respectively for the three moduli. These experiments test the selected-mode decoding. The enumeration of native product moments still has numerical cost in \(n\).
