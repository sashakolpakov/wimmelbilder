# Finding frequent harmonic ratios from four binary masks

Let \(N=pq\) with odd primes \(p<q<2p\). Take \(R\ge4\). If \(\sqrt N<32R\), trial division takes \(O(R)\) tests. Otherwise let \(D\) be the largest power of two at most \(\sqrt N/R\) and put \(L=D/2\). Fix one law of odd addresses \(X,Y\bmod D\). In a call we choose two odd-stride half-circle masks on each coordinate before the pair is drawn. The reply gives four signs from this pair, with a fresh pair on every call. Define \(s(z)=1\) for the first half of the \(D\)-cycle and \(s(z)=-1\) for the second.

All ratios \(v\bmod L\) of mass \(\Pr(Y=vX\bmod L)\ge\eta\) can be listed with high probability using \(\operatorname{poly}(\log N,1/\eta)\) calls and bit operations. Accuracy \(O(\eta)\) in the joint law of each quartet is sufficient, with an absolute constant specified below. The masks have individually uniform public offsets. No value of \(X\), \(Y\), or their ratio is returned by the measurement.

In particular, let \(X=pJ,\ Y=qK\bmod D\). It suffices that \(\Pr(J=K\bmod L)\ge\eta\); the other records may obey any joint law and need no identifying flag. The same procedure handles a frequent ratio \(K=aJ\) for a known odd \(a\), or for an \(a\) in a publicly enumerable list by trying every list entry. A further result below allows an unknown additive shift in this relation. These are conditional reductions. Obtaining the four joint readings at the required price is open. The exact shared-ordinal case has a simpler constant-precision lift. [Four-sign lift](four-binary-readings-of-two-factor-harmonics.md) · [Public procedure for three readings](three-odd-stride-readings-of-two-factor-harmonics.md)

## Extracting an additive character using independent offsets

Write \(e_m(z)=\exp(2\pi i z/m)\) and \(S=D^{-1}\sum_{w\bmod D}s(w)e_D(-w)\). A finite geometric sum gives \(|S|=2/(D\sin(\pi/D))\ge2/\pi\). For \(M\mid L\) and any integers \(A,B\), take odd strides
\[
              1,\quad 1+AD/M,\quad 1,\quad 1+BD/M
\]
and independent uniform offsets \(\alpha_1,\ldots,\alpha_4\bmod D\). Apply the first two masks to \(X\) and the last two to \(Y\), adding the corresponding offset before reading the half-circle sign. Let \(P\) be the product of the four signs. Use the complex score
\[
     Z=|S|^{-4}P\,e_D(\alpha_1-\alpha_2+\alpha_3-\alpha_4).
\]
For a fixed \(z\), \(\mathbb E_\alpha s(z+\alpha)e_D(-\alpha)=S e_D(z)\). The conjugate identity handles the first and third masks. Independence of the offsets gives
\[
                \mathbb E[Z\mid X,Y]=e_M(AX+BY),\qquad |Z|<6.1.
\]
For \(A=-hv,B=h\), average over uniform \(h\bmod M\). Orthogonality makes the real mean exactly \(P_M(v)=\Pr(Y=vX\bmod M)\), with the normalization unchanged even at \(h=0\). All the masks act on the original \(D\)-grid.

If the four-output law has total variation error at most \(\eta/100\) at each prescribed quartet, its contribution to the real-mean error is below \(0.122\eta\). Computing the public phase and scale with absolute score error at most \(\eta/100\) costs polynomially many bit operations in \(\log D+\log(1/\eta)\), for example by range reduction and the sine and cosine series. Estimate the real mean to sampling error \(\eta/10\) with fresh bounded scores. The combined error is less than \(\eta/4\).

Start at modulus one. At each doubling, test both children of each retained residue, keeping estimates at least \(\eta/2\). For odd \(X\) the ratios form a probability distribution at every level, and child masses sum to their parent. On simultaneous accuracy every mass at least \(\eta\) survives, and every survivor has mass at least \(\eta/4\). Cap the list at \(\lceil4/\eta\rceil\) and abort the attempt on overflow. Hoeffding's inequality with a union bound over this capped adaptive search gives failure probability at most \(\epsilon\) using \(O((1+\log D)\eta^{-3}\log((2+\log D)/(\eta\epsilon)))\) calls. Testing both children avoids relying on the sign or phase of a contribution from the other records.

For each odd final \(v\) on the list, test the at most four odd roots \(z\) of \(z^2=N a v^{-1}\bmod L\) and their positive lifts up to \(\sqrt{2N}\) by gcd. When \(K=aJ\) on mass \(\eta\), one listed \(v\) is \(a q/p\bmod L\) and the roots include \(p\bmod L\). There are \(O(R)\) lifts per root. Fixing the failure bound below \(1/2\) and repeating yields a verified factor in expected quarter work if \(R,\eta^{-1}\), any multiplier list, and the uniform mean cost per call are all at most \(\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The underlying pair law must be common to the different masks in one inference attempt. Per-query guesses that happen to match individual signs with some probability do not give the needed ratio mass.

## Unknown additive displacement

Here is a sufficient condition for using this same four-bit interface when \(K=aJ+b\bmod L\) on mass at least \(\eta\), with unknown fixed \(b\) and known odd \(a\). Assume the marginal of \(X\) obeys \(\max_u\Pr(X=u\bmod 2^h)\le C/2^h\) at \(h=\lceil\log_2(2C/\eta)\rceil\), for a known \(C\ge2\). Uniform odd \(J\bmod D\) gives \(C=2\); odd \(J\) uniform in \(1,\ldots,p-1\) gives \(C=4\) whenever \(2^h\le p-1\), by counting preimages. If \(2^h\ge L\), direct trial division already costs \(O(RC/\eta)\) tests.

Take two independent records and subtract them, denoting the differences by \(\Delta X,\Delta Y\). Both are inliers with probability at least \(\eta^2\). More precisely, if the inlier probability is \(\eta_0\ge\eta\), the joint mass of two inliers with equal \(X\bmod2^h\) is at most \(\eta_0 C/2^h\le\eta_0^2/2\), by summing the squares of the inlier residue masses. Thus for some \(0\le k<h\), the two-inlier mass where \(v_2(\Delta X)=k\) is at least \(\theta=\eta^2/(2h)\). There \(\Delta Y=(a q/p)\Delta X\bmod L\), and the unknown displacement has disappeared.

For each \(k<h\) and \(1\le t\le\log_2 L-k\), estimate
\[
 B_{k,t}(v)=\Pr\big(v_2(\Delta X)=k,\quad
             \Delta Y-v\Delta X=0\bmod 2^{t+k}\big).
\]
These are the masses of a subprobability distribution of slopes at width \(2^t\). Indeed \(\Delta Y\) must be divisible by \(2^k\), after which \(\Delta X/2^k\) is invertible. The prefix masses add under refinement; one can start by testing both residues modulo two.

To estimate this probability, subtract the two tests with \(2^k\mid\Delta X\) and \(2^{k+1}\mid\Delta X\), respectively, each conjoined with the displayed congruence. For the test at \(2^u\), \(u=k\) or \(k+1\), put \(M=2^{t+k}\), draw independent uniform \(h_1\bmod M,h_2\bmod2^u\), and set \(A=-h_1v+(M/2^u)h_2,\ B=h_1\). For the same public \(A,B\), use **two independent quartets**, one per record with its own offsets. The real part of \(Z_1\overline{Z_2}\) has mean equal to the intersection probability after averaging the public multipliers. This uses the preceding character identity twice. Subtracting two such real scores gives a bounded estimator of magnitude less than 75, using four calls, each with only four bits. A uniform total variation error at most \(\theta/10000\) per quartet changes the mean by at most \(8(6.1)^2\theta/10000<\theta/20\), by coupling the independent calls for each of the two intersection tests. Numerical and statistical errors summing to at most \(\theta/8\) leave the total error below \(\theta/4\).

Apply the same capped prefix search at threshold \(\theta\), for all \(k<h\). At the good \(k\) it lists \(a q/p\bmod (L/2^k)\). Discard even slopes before modular inversion, since the target slope is odd. Root lifting and gcd verification cost \(O(R2^k)\) tests per root, hence \(O(RC/\eta)\). All costs are polynomial in \(R,C,\eta^{-1},\log N\) and the call price, with fixed confidence. In particular an inlier source can allow unknown additive misregistration of its harmonic indices without degrading the exponent if the inlier probability and the required quartet accuracy are inverse-quarter scale. Under the same marginal spread assumption, when only \(|K-J|\le W\) on mass \(\alpha\) is guaranteed in integer representatives, pigeonholing the \(2W+1\) displacements supplies this condition with \(a=1\) and \(\eta=\alpha/(2W+1)\); there is no need to guess the displacement.

## An actual public coupling

One can freely draw a uniform odd \(X\bmod D\) and set \(Y=NX^{-1}\bmod D\). In the latent coordinates \(J=p^{-1}X,\ K=q^{-1}Y\), this gives \(K=J^{-1}\bmod D\) exactly. Both marginals are uniform on the odd grid, and all four masks can be evaluated. Its synchronization probability modulo \(L\ge8\) is exactly \(8/L\), since \(J^2=1\bmod L\) has four solutions. Even allowing an unknown fixed \(b\) and any fixed odd \(a\), the probability of \(K=aJ+b\bmod L\) is \(O(L^{-1/2})\). If \(b\) is odd the match is impossible. For \(b=2c\) it requires \((aJ+c)^2=a+c^2\bmod L\). Modulo \(2^\ell=L\), a square congruence has at most \(4\sqrt L\) solutions: a nonzero square target of valuation \(2d<\ell\) has at most four odd unit roots at the reduced modulus, times \(2^d\) lifts, and a zero target has at most \(2^{\lfloor\ell/2\rfloor}\) roots. Multiplication by odd \(a\) is invertible. Dividing by \(L/2\) proves the claim. On the largest balanced scale these probabilities fall below the inverse-quarter target. This calculation concerns this coupling alone.
