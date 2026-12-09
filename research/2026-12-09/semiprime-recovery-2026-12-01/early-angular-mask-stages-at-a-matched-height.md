# Exact draws at early angular mask stages

Fix a composite integer \(N\ge4\), let \(p\) be its least prime divisor, and take an integer height \(H\le p<2H\). This includes repeated prime factors. Let \(P\ge N^3\) be a public prime and \(1\le U\le P-1\). Set
\[
 B=(P-1)/U,\qquad n=\lceil\log_2(2NP)\rceil,\qquad L=\log(2H).
\]
Draw \(A\) uniformly in \(G=\mathbb F_P^*\). With this same \(A\), draw a fresh pair of Fourier labels \((h,k)\) until the least nonnegative residue of \(Ak\bmod P\) lies in \([0,U]\). Return \(A,h,k\), together with the supplied factorization of \(h\). The multiplier remains exactly uniform, and conditional on each multiplier the returned pair has its exact masked distribution. The procedure uses only the public parameters. The matched-height hypothesis enters its cost bound.

Write \(D_A\) for the probability that one pair passes. There are absolute constants for which
\[
 \Pr_A\!\left\{D_A<\frac{c}{BL}\right\}
       \ll \min\!\left(1,\frac{B^2n^3}{H}\right),\qquad
 \mathbb E_A\frac1{D_A}\ll\min\!\left(H,\ BL+B^2n^3\right).
 \tag{1}
\]
Thus the expected bit work is polynomial in \(B,n\), including failures. In particular, a collection of widths with inverse fractions \(B\le B_0\) can each be realized at this price. A single independent uniform multiplier may be shared across a list of public widths, using fresh draws for each. The sum of the individual expected costs bounds the total by linearity.

## Prime rows contributing to the same mask

Use the publicly samplable joint distribution with unnormalized weights
\[
 w_{h,k}=H^{-2}W(h/H)^2 c_h(N-k)^2\operatorname{sinc}^2(k/h),
 \qquad \mathcal T=\sum_{h,k}w_{h,k}\asymp H.
\]
Here \(h\ge1\), \(k\in\mathbb Z\), \(c_h\) is the Ramanujan sum, \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero, and \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\). Each call draws exactly from \(w/\mathcal T\) in expected bit work polynomial in the bit lengths of \(N,H\). Since \(p\mid N\), the pair \((p,0)\) has probability \(\gg 1/H\) because \(c_p(N)=p-1\) and \(1\le p/H<2\). This pair passes every mask, giving \(D_A\gg1/H\) for every \(A\). [Joint law and exact sampler](joint-angular-and-spatial-fourier-power-sampling.md)

For sufficiently large \(H\), take all primes \(\ell\in[H/2,3H/4]\). Their number is \(\asymp H/L\) by the prime number theorem. Each \(\ell<p\), so
\[
  k_\ell=N-\ell\operatorname{round}(N/\ell)\ne0,
  \qquad |k_\ell|\le\ell/2.
\]
Each distinct pair \((\ell,k_\ell)\) has probability \(\gg1/H\), since \(c_\ell(N-k_\ell)=\ell-1\), \(W\) is bounded below on the indicated band, and \(|\operatorname{sinc}(k_\ell/\ell)|\ge2/\pi\). This uses the single-prime witness from the nearby-products construction only as a contribution to the existing joint law. The prime list is never generated. [Single-prime Fourier witness](nearby-factored-products-for-the-primitive-angular-spectrum.md)

Let \(f(x)=H^{-1}\#\{\ell:k_\ell\equiv x\pmod P\}\) on \(G\). Distinct signed values in this range remain distinct modulo \(P\). For any one such value \(k\), all corresponding primes divide the same positive integer \(N-k\le2N\), so there are \(O(n/L)\) of them. Consequently
\[
 F=\sum_{x\in G}f(x)\asymp L^{-1},\qquad
 \sum_{x\in G}f(x)^2\le \|f\|_\infty F\ll n/(HL^2).
 \tag{2}
\]
Put \(I=\{1,\ldots,U\}\) in \(G\) and \(Y_A=\sum_x f(x)\mathbf1_I(Ax)\). The individual pair probabilities give \(D_A\ge c_1Y_A\) pointwise, including when several pairs have the same angular label.

## Variance over the public multiplier

Set \(g=P-1\). For any multiplicative character \(\chi\) use \(\widehat v(\chi)=g^{-1}\sum_{x\in G}v(x)\overline{\chi(x)}\). Character inversion for \(\mathbf1_I(Ax)\) gives \(\mathbb E_A Y_A=F/B\). Orthogonality in \(A\) gives
\[
 \operatorname{Var}_A Y_A
 =\sum_{\chi\ne1}|\widehat{\mathbf1_I}(\chi)|^2
             \left|\sum_x f(x)\chi(x)\right|^2
 \le \frac{\displaystyle\max_{\chi\ne1}|\sum_{j=1}^U\chi(j)|^2}{g}
          \sum_x f(x)^2 .
 \tag{3}
\]
The last bound uses \(\sum_\chi|\sum_x f(x)\chi(x)|^2=g\sum_x f(x)^2\).

For completeness, extend a nonprincipal character by zero at zero. Its complete additive Fourier sum is zero at frequency zero and has modulus \(\sqrt P\) at every other frequency. Substitution \(x=uy\) in the squared modulus gives an inner sum over \(y\ne0\) equal to \(P-1\) at \(u=1\) and \(-1\) elsewhere, and \(\sum_{u\ne0}\chi(u)=0\). Completing the interval sum by additive Fourier inversion therefore gives
\[
 \left|\sum_{j=1}^U\chi(j)\right|
 \le \frac{\sqrt P}{P}\sum_{b=1}^{P-1}
     \left|\sum_{j=1}^U e^{2\pi i bj/P}\right|\ll\sqrt P\log(2P).
\]
Indeed the geometric sum is bounded by \(1/|\sin(\pi b/P)|\). This is an estimate on the distribution of random multipliers. The sampler performs no character enumeration.

Equations (2) and (3) give \(\operatorname{Var}Y_A\ll n^3/(HL^2)\). Chebyshev at half its mean gives the first assertion in (1), since \(D_A\ge c_1Y_A\). On the complementary event the expected number of trials at that fixed multiplier is \(O(BL)\). On the exceptional event it is still \(O(H)\) by the pair \((p,0)\). Adding the two contributions gives the second assertion. For bounded \(H\), the uniform \(D_A\gg1/H\) suffices for both assertions, after choosing the absolute constants.

## Expected bit cost and the last stage

At fixed \(A\), the per-proposal computation includes the exact joint draw and the modular test. The latter takes polynomial work in \(n\) and the written length of \(k\). The geometric shell construction in the joint sampler bounds every fixed moment of this length polynomially in \(n\). The mean work of one proposal is therefore bounded by a polynomial in \(n\), uniformly in \(A\). A proposal's cost may depend on whether it passes. Its cost is independent of failures of earlier proposals, so summing over trial numbers gives expected total work at most \(\operatorname{poly}(n)/D_A\). Averaging with (1) proves the claim. A deterministic work cap at \(1/\delta\) times this expected-cost upper bound gives failure probability at most \(\delta\) over the multiplier and the proposal tapes. For each fixed \(P\) the proof applies verbatim. If a random public prime is desired, uniformly propose integers in \([N^3,2N^3]\) and retain a prime by exact polynomial-time primality testing. The prime number theorem gives \(O(\log(2N))\) expected proposals.

Keeping the multiplier on rejection is essential to the stated law. Redrawing it along with every pair would return multipliers with probabilities proportional to \(D_A\). For nested masks and a fixed multiplier, recursively rejecting fresh samples from one stage to obtain the next costs the product of the successive inverse conditional probabilities. This telescopes to \(1/D_A\) original draws for the final mask. In particular (1) prices early stages with small numerical \(B\). It supplies no separate transition or mixing bound at widths where \(B\) is large.
