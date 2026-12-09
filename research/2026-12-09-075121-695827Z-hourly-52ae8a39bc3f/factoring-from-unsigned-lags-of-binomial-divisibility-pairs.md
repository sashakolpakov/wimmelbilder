# Factoring from unsigned lags of binomial divisibility pairs

For an integer \(n\ge2\), put \(L=\lceil\log_2(n+1)\rceil\), \(m=300L\), \(M=2^m\), and \(S=m+1\). The bit at a nonnegative integer \(x\) is
\[
 B_n(x)=\left[n\mid {2x\choose x}\right].
\]
A sample consists of one integer \(d\in[0,M/2]\). Its law uses two independent uniform exponents \(r,s\in\{0,\ldots,m\}\). Set \(H=2^r, W=2^s\), draw \(z\) uniformly modulo \(W\) and draw \(u,v\) independently and uniformly in \([0,H)\). Evaluate the two bits at the least nonnegative residues of \(z+u,z+v\) modulo \(W\). Write \(T=u-v\bmod M\) and \(d=\min(T,M-T)\) using \(0\le T<M\). All random choices are fresh in each proposal.

Each of the following laws for the reported distance suffices for complete factorization in expected polynomial work in \(L\), apart from the cost of obtaining the samples.

1. Fix a table \(w=(w_{ij})_{i,j=0,1}\) of acceptance probabilities in \([0,1]\) with \(|w_{00}-w_{01}-w_{10}+w_{11}|\ge1/4\). Condition the whole proposal on acceptance with probability \(w_{ij}\) for its ordered bits \((i,j)\), and report \(d\). The table can be unknown to the factorization algorithm. It includes selection of any single ordered pair, equality, or disagreement.
2. Flip a fair coin to select equality or disagreement. Draw from the corresponding **conditional law**, keeping the selected class fixed through any retries. Report just \(d\).
3. Use one proposal and the acceptance table from case 1. On acceptance report \(d\). Otherwise report the distance from a fresh independent public proposal, which requires only \(r,u,v\).

The algorithm receives only the distances. There is an absolute \(A\) such that independent samples from any law within total variation \((L+2)^{-A}\) of the stated law suffice. The guarantee applies to each residual modulus at which a split is required. Given the factors, all three laws admit expected polynomial-time sampling for the displayed Boolean selectors, and for a supplied table with efficiently samplable coins.

## A public distribution on lags

Let \(\nu(t)=\Pr(T=t)\). For a centered representative \(t\) its exact value is
\[
 \nu(t)=\frac1S\sum_{r=0}^m\frac{1}{H^2}
                 \sum_{b=-1}^1(H-|t+bM|)_+,\qquad H=2^r .
\]
This even distribution can be evaluated with common denominator \(SM^2\). The term \(H=M\) gives \(\nu(t)\ge 1/(SM)\), and \(H=1\) gives \(\nu(0)\ge1/S\). For \(1\le d=|t|\le M/2\), the least dyadic \(H\ge2d\) satisfies \(H\le M\) and \(H<4d\). Its contribution is at least \(1/(8Sd)\).

For a consecutive interval \(I\) of frequencies modulo \(M\), define
\[
 D_I(t)=\sum_{k\in I}e^{2\pi i kt/M},\qquad
 K_I(d)=\frac{\operatorname{Re}D_I(d)}{M\nu(d)} .
\]
The real part is even, so each unsigned observation supplies exactly the statistic for its oriented lag. The denominator uses the probability of one **oriented** site, including at zero and the antipode. At \(d=0\) the numerator is \(|I|\). Else the geometric series is bounded by \(1/|\sin(\pi d/M)|\le M/(2d)\). Hence \(|K_I|\le 4S\) uniformly.

## The common Fourier measure

Put \(h_s(x)=2B_n(x)-1\) on the representatives of \(\mathbb Z/2^s\), and set
\[
 C(t)=\frac1S\sum_s\mathbb E_{x\bmod 2^s}h_s(x)h_s(x-t),\qquad
 \kappa=\sum_t\nu(t)C(t).
\]
Conditional on \(s,u,v\), the common translate \(z\) gives precisely this cyclic correlation at the chosen scale. On \(\mathbb Z/M\) its Fourier coefficients form the nonnegative measure
\[
 \Lambda=\frac1S\sum_s\sum_{k=0}^{2^s-1}
          |\widehat h_s(k)|^2\,\delta_{Mk/2^s}.
\]
Here the Fourier transform uses normalized counting measure. Parseval gives \(\Lambda(\mathbb Z/M)=1\). Different scales contributing at the same frequency add. For \(0\notin I\), the uniform-lag mean of \(D_I\) is zero and that of \(C\operatorname{Re}D_I\) is \(\Lambda(I)\).

Expand \(w_{ij}\) in the two signs \(2i-1,2j-1\). Its product coefficient is \(\theta=(w_{00}-w_{01}-w_{10}+w_{11})/4\). Both single signs have constant mean given \(T=t\) since \(s\) is independent of \(T\) and \(z\) uniform. Thus the conditional acceptance probability has the form \(a+\theta C(t)\) for a constant \(a\). If its mean is \(Z\), the oriented density relative to \(\nu\) is \((a+\theta C)/Z\) in case 1 and \(a+\theta C+1-Z\) in case 3.

In case 2 the two acceptance probabilities given the lag are \((1\pm C)/2\), with means \((1\pm\kappa)/2\). Averaging their separately normalized densities gives \((1-\kappa C)/(1-\kappa^2)\). Independence of the two offsets given \(s,r,z\) gives
\[
 \kappa=\mathbb E_{s,r,z}\left(\mathbb E_{u<H}h_s(z+u\bmod 2^s)\right)^2\ge1/S .
\]
Indeed the inner square equals one whenever \(r=0\). For every case the ideal output law therefore satisfies
\[
 \mathbb E K_I(d)=\gamma\Lambda(I)\quad(0\notin I),\qquad
 \gamma=\theta/Z,\quad -\kappa/(1-\kappa^2),\quad\text{or}\quad\theta,
 \tag{1}
\]
respectively. The signs and normalizers in (1) can remain unknown to the receiver.

## Event probabilities and the reverse sampler

Write \(\mu_s=\mathbb E_{x<2^s}B_n(x)\). We have \(\mu_0=0\) and \(\mu_m>3/4\) for every \(n\ge2\). For the latter, fix \(p^a\parallel n\), let \(b=\log_p n\), and take \(k=\lfloor\log_p M\rfloor\ge299b\). Under uniform \(x<M\), any residue modulo \(p^k\) has probability at most \(2/p^k\). Under uniform residues the number of digits at least \(p/2\) among the first \(k\) digits is binomial with success probability \(\lfloor p/2\rfloor/p\ge1/3\). Each such digit forces an outgoing carry in \(x+x\), and the carry count equals the binomial valuation by the factorial valuation formula. Since \(a\le b\), Hoeffding bounds local failure by \(2e^{-k/5}\). Its sum over the primes is at most \(2e^{-59}\), since \(b\ge1\), \(e^{-59b}\le e^{-59}/b\), and \(\sum_{p\mid n}1/\log_p n\le1\).

The first scale having \(\mu_s\ge1/4\) has \(\mu_s\le5/8\), because \(\mu_{s+1}\le(1+\mu_s)/2\). At that scale and \(r=m\), both addresses are independent uniforms modulo \(W\). Each ordered mixed cell consequently has unconditional mass at least \(3/(16S^2)\). The cell \(00\) has mass at least \(1/S\) from \(s=0\), and \(11\) at least \(1/(2S)\) from \(s=m\) by the union bound on its two marginals. Some entry of any eligible table is at least \(1/8\). Hence \(Z\ge3/(128S^2)\) in case 1, and both classes in case 2 have probability at least \(3/(8S^2)\) (equality also follows from \(\kappa\ge0\)). In particular all cases obey
\[
              1/(16S)\le |\gamma|\le 100 S^2 .
\]
Known factors evaluate each bit using factorial valuations on \(O(L)\)-bit addresses. Rejection therefore costs \(O(S^2)\) expected proposals per sample in cases 1 and 2. Case 3 always uses one comparison of the endpoint bits with its table.

## Recovering a factor from the unsigned samples

We use the true-bit specialization of the binomial band theorem. After primality and perfect-power tests and trial division through a fixed polynomial in \(L\), it supplies public bounds \(F,Q,e^{-1}=\operatorname{poly}(L)\). For some \(p\mid n\), \(1\le j\le260L\), \(1\le|\ell|\le F\), and one menu scale \(W\), a band about \(\ell/p^j\) of radius \(1/W<\Delta\le Q/p^{j+1}\) has normalized Fourier energy at least \(e\) for \(B_n\) on that scale. We may take \(\Delta<1/16\), \(p>100Q\), and \(p>16F\). The band avoids zero and the centered interval endpoints. Passing to \(h_s\) multiplies its energy by four. In cycles per index the embedding into the master grid preserves the band, which thus has \(\Lambda\)-mass at least \(4e/S\). [Binomial band theorem and integer-root recovery](noisy-central-binomial-decisions-on-random-dyadic-prefixes.md)

Use the dyadic interval tree on \([0,M)\). At some level its cell length in cycles per index is between \(2\Delta\) and \(4\Delta\), since \(M\ge W\). At most three cells meet the band. These cells avoid zero by \(p>100Q\). One has \(\Lambda\)-mass at least \(4e/(3S)\). Thus its absolute mean in (1) and that of every ancestor excluding zero are at least \(4\tau\), with \(\tau=e/(100S^2)\).

Take a single independent bank of \(O(S^2\tau^{-2}\log(8M))\) reported distances. Total variation at most \(\tau/(64S)\) biases each node mean by at most \(\tau/8\). Hoeffding and a union bound over fewer than \(2M\) nodes bound all sampling errors by \(\tau/4\) simultaneously with probability at least \(3/4\). Compute \(K_I\) to absolute error \(\tau/8\) by the geometric quotient, using the exact rational \(\nu(d)\). At \(d\ne0\) its geometric denominator has modulus at least \(4/M\), and \(1/(M\nu(d))\le S\). Reducing phases modulo \(M\) first, \(O(\log M+\log(1/\tau))\) working bits up to an absolute factor suffice. The assumed exponent \(A\) can enforce the required TV accuracy.

Visit the entire path of nodes containing zero, initiating a search at each sibling. On other nodes retain absolute empirical means at least \(2\tau\), descending from retained nodes only. Abort a pass if a level retains more than \(\lceil100S^2/\tau\rceil\) such nodes. On the simultaneous good event, every retained node has true absolute mean above \(\tau\), and disjointness and (1) give the cap. The useful cell survives. Its centered midpoint \(y\) differs from \(\ell/p^j\) by at most \(5\Delta\). Consequently \(|(|\ell|/|y|)^{1/j}-p|\le10Q\) by the relative error bound \(5Q/(|\ell|p)<1/2\).

At each retained midpoint try all \(1\le b\le F\) and \(1\le j\le260L\), using integer roots of \(\lfloor b/|y|\rfloor\) to locate the candidate neighborhoods. Test their integers within radius \(\lceil10Q\rceil+1\) by gcd with \(n\). The bank, tree, and candidate inventory have polynomial cost even on a failed pass. Fresh passes until a verified split cost their unconditional expected work divided by their success probability, including when sample time and success within one pass are correlated. Thus a sampler costing \(T(n)\) in expectation gives a split in \((1+T(n))\operatorname{poly}(L)\) expected work. Recursive splitting uses polynomially many verified nodes and the corresponding sampler at each residual input.

## Sampling marked offsets inside one random window

There is a conditional implementation of the \(11\) law using independent local draws at the same random window. Draw \((s,r,z)\) from its public distribution. Call an offset \(u<H\) marked when \(B_n((z+u)\bmod W)=1\). Suppose the local source draws uniformly from the disjoint union of the marked offsets and \(H\) distinguishable public dummy sites. The observable result is either a dummy or the marked offset. The promise concerns a window drawn from the public distribution, with repeated fresh calls allowed there. Offsets retain their multiplicities when \(H>W\).

Let \(f\) be the unknown marked fraction in that window. A local draw is real with probability \(p=f/(1+f)\le1/2\). To produce one slot, put \(J=L+2\) and choose \(k\) uniformly in \(1,\ldots,J+1\). For \(k\le J\) demand \(k\) successive real draws, keeping the first real offset. Abort the slot at its first dummy. For \(k=J+1\) demand \(J\) successive real draws, then factor \(n\) by trial division and test the bit at a fresh uniform offset in the same window. Keep the first real offset if the fresh bit is one. The final branch uses the known mark definition only on an event of probability at most \(2^{-J}\). Its \(O(\sqrt n\,\operatorname{poly}(L))\) extra bit work thus has bounded polynomial expectation at every window.

The slot succeeds with probability
\[
 \frac{\sum_{k=1}^J p^k+p^J f}{J+1}=\frac f{J+1},
\]
and its returned offset is uniform among the marked offsets on success. Make two independent slots. Accept the window only if both succeed, then output their unsigned master lag. Its window weight is exactly \(f^2/(J+1)^2\). The unconditional mean of \(f^2\) is the proposal probability of \(11\), at least \(1/(2S)\) as shown above. Fresh windows to success therefore have polynomial expected cost, including the inverse acceptance probability. Each slot invokes the local source at most twice in expectation given the window, by the successive-real bound. With independent calls, even a cost correlated with the returned offset gives mean slot work bounded by twice the local mean plus polynomial overhead. Thus it suffices to bound local mean work averaged over public windows. This implementation still requires the calibrated local source; a sampler returning only real offsets does not give the real-versus-dummy observations used here.

The dummy sites can also be realized as ordinary positive binomial addresses for the same modulus. Put \(K=m+2\) and \(P=n^K\). All addresses \(P-v\), \(1\le v\le W\), are positive. Indeed for each \(p^a\parallel n\) and each \((K-1)a<j\le Ka\), the modulus \(p^j\) divides \(P\) and satisfies \(p^j\ge2^K>2W\). The residue of \(P-v\) modulo \(p^j\) is \(p^j-v>p^j/2\). These \(a\) positions each contribute one to the factorial valuation. The anchor \(P\) has \(O(L^2)\) bits and is computable without the factors.

For a public window let \(I\) be its set of endpoint residues \((z+u)\bmod W,\ 0\le u<H\). Take the union \(I\cup(P-W+I)\). These disjoint sets together form at most four ordinary integer intervals. If \(H<W\), every site of \(I\) has one offset representative. If \(H\ge W\), the set \(I\) is the entire prefix and every site has exactly \(H/W\) representatives. A uniform positive address from the union therefore implements a local reservoir draw. Membership in the shifted copy identifies a dummy. In the original copy lift the residue to an offset uniformly among its representatives by elementary interval arithmetic. Thus a sampler for positive addresses on these particular random unions would suffice. Its work must be charged on the displayed \(O(L^2)\)-bit addresses when applying the quarter-exponent target.
