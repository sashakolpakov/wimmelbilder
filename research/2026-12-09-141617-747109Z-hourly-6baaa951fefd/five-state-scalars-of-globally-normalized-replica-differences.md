# Five-state scalars of globally normalized replica differences

Use the globally normalized, shared-unit-low two-replica law of [heavy cofactors in global replicas](heavy-cofactors-in-globally-normalized-same-low-replicas.md). Thus \(n\) is odd, \(L=\lceil\log_2(2n)\rceil\ge8\), every prime divisor exceeds \((2L)^4\), and \(n\) has at least two prime bases. For each whole prime power \(D=p^e\parallel n\), put \(P_D=n/D\). The useful binary power satisfies
\[
 4D_*^2\log(2L)\le m\le8D_*^2\log(2L),\qquad D_*=\max_{D\parallel n}D.
 \tag{1}
\]
The factors are proof coordinates, not input to a factor-free algorithm.

At this power the entire signed-difference distribution is within total variation \((2L)^{-109}\) of a sum of independent five-valued variables
\[
                     S=\sum_{D\parallel n}P_D d_D,\qquad
                     d_D\in\{-2,-1,0,1,2\}.                       \tag{2}
\]
No modular wrap occurs in (2). Consequently, for every written integer \(k\) and recording modulus \(t\ge1\), its scalar characteristic function is within \(2(2L)^{-109}\) of
\[
 \Psi(n,m,t,k)=\prod_{D\parallel n}\Phi_D(e_t(kP_D)),\qquad
 \Phi_D(z)=q_{D,0}+q_{D,1}(z+z^{-1})+q_{D,2}(z^2+z^{-2}),          \tag{3}
\]
where \(q_{D,d}\ge0\) and \(q_{D,0}+2q_{D,1}+2q_{D,2}=1\). The local coefficients admit fine deterministic evaluation with the factors supplied, at polynomial cost in precision bits and written input lengths. The degree in (3) is two regardless of the numerical power \(m\).

This removes the large local support from the scalar interface. It does not supply the product (3) on unfactored \(n\): both the coefficients and the arguments \(P_D\bmod t\) still depend on its hidden prime powers. Compact sampling of Fourier labels is not an evaluation of this positive spatial law.

## Conditioning the ordinary local differences

The exact local variables are a centered unit \(r\bmod D\) and two centered integers \(x,y\bmod D\). With \(\eta=r/D\), their joint weights and normalizer are
\[
 w_D(r,x)w_D(r,y),\quad
 w_D(r,x)=\cos^{2m}\!\left(\frac{\pi(x+\eta)}D\right),\quad
 A_D=\sum_{p\nmid r}\left(\sum_xw_D(r,x)\right)^2.                 \tag{4}
\]
All centered sums use \([-(D-1)/2,(D-1)/2]\). The unit condition is \(p\nmid r\), including for \(e>1\). The components are independent under the global law. Its ordinary lifted difference is \(\sum_D P_D(x_D-y_D)\), reducing to \(2(J_1-J_2)\bmod n\).

Put \(\alpha=m/D^2\), \(S_0=\cos^{4m}(\pi/D^2)\), and \(Q=(x+\eta)^2+(y+\eta)^2\). The global visibility proof supplies
\[
 A_D/S_0\ge\frac{1+D/\sqrt\alpha}{64},\qquad
 \frac{w_D(r,x)w_D(r,y)}{S_0}
       \le e^{-\pi^2\alpha Q+4\pi^2\alpha/D^2}.                   \tag{5}
\]
These comparisons include the possibly tiny unit-low normalizer.

If the **ordinary** difference satisfies \(|x-y|\ge3\), then \(Q\ge(x-y)^2/2\ge9/2\). Since \(D\ge9\), \(\tfrac34Q-4/D^2>3\). Splitting the exponent in (5) bounds its weight by
\[
              e^{-3\pi^2\alpha}e^{-\pi^2\alpha Q/4}.              \tag{6}
\]
For \(|\eta|\le1/2\) and \(\beta\ge1\),
\[
 \sum_{x\in\mathbb Z}e^{-\beta(x+\eta)^2}
 \le e^{-\beta\eta^2}\left(1+2\sum_{j\ge1}e^{-\beta j(j-1)}\right)
 \le4e^{-\beta\eta^2}.
\]
Take \(\beta=\pi^2\alpha/4\ge1\), square, and sum all centered \(r\), admitting nonunits for an upper bound. Gaussian integral comparison gives
\[
 \sum_r\sum_{x,y\in\mathbb Z}e^{-\pi^2\alpha Q/4}
       \le32(1+D/\sqrt\alpha).
\]
Thus
\[
 \Pr_D(|x-y|\ge3)\le2048e^{-3\pi^2\alpha},\qquad
 \epsilon:=\Pr(\exists D:|x_D-y_D|\ge3)
 \le2048L(2L)^{-12\pi^2}<(2L)^{-109}.                             \tag{7}
\]
The last bound uses \(\alpha\ge4\log(2L)\) and \(L\ge8\).

Condition each independent component on \(|x-y|\le2\). Their product is exactly the original joint law conditioned on the intersection, so its total variation distance from that law is \(\epsilon\). Define \(q_{D,d}\) as the resulting probability of \(x-y=d\). Swapping replicas gives \(q_{D,d}=q_{D,-d}\). Furthermore,
\[
 |S|\le2n\sum_{D\parallel n}D^{-1}
       <\frac{2nL}{(2L)^4}<n/2.                                  \tag{8}
\]
Reducing the lifted difference to its least signed representative changes no retained output. Reduction modulo any \(t\) cannot increase total variation, and a unit-modulus character has expectation error at most \(2\epsilon\). This proves (3), with error below the \((2L)^{-90}\) visible cofactor mass.

## Fine coefficients with the factorization supplied

Here \(D=p^e,p,m\) are supplied, with \(D\ge9\) and \(\alpha=m/D^2\ge1\). Given \(b\ge1\), the following deterministic algorithm approximates the five probabilities in total absolute error at most \(2^{-b}\), in time polynomial in \(b,\log D,\log m\). It does not enumerate a numerical number of sites comparable with \(D\) unless \(D\) is already polynomial in those precision parameters.

The global proof gives \(\Pr_D(x\ne y)\le1024e^{-\alpha}\). If \(\alpha\ge b+24\), the retained five-state law has nonzero probability at most \(2048e^{-\alpha}\). Returning the point mass at zero meets the requested total error. This branch avoids subtracting huge nearly equal quantities at very low temperature.

Otherwise \(1\le\alpha<b+24\). For \(d\in\{-2,-1,0,1,2\}\), let \(C_d\) be the unnormalized mass of the ordinary difference \(d\). The map \(z=r+Dx\) is a bijection onto the centered interval of length \(D^2\), and \(p\nmid r\) is equivalent to \(p\nmid z\). Requiring both \(x\) and \(x-d\) to be centered gives
\[
 C_d=\sum_{\substack{a_d\le z\le b_d\\p\nmid z}}
       \cos^{2m}(\pi z/D^2)
       \cos^{2m}(\pi(z-Dd)/D^2),                                 \tag{9}
\]
where
\[
 a_d=-(D^2-1)/2+D\max(d,0),\qquad
 b_d=(D^2-1)/2+D\min(d,0).
\]
Replacing these intervals by a cyclic correlation would include different pairs.

The retained normalizer \(C=\sum_{d=-2}^2C_d\) includes \(r=\pm1,x=y=0\), so
\[
       C\ge2S_0\ge2e^{-40\alpha}.                                \tag{10}
\]
The last bound follows from \(\log\cos v\ge-v^2\) at \(v=\pi/D^2\). Thus active \(\alpha\) needs only polynomially many absolute guard bits.

Choose \(T=b+40\lceil\alpha\rceil+10L+100\), where any public integer \(L\ge\lceil\log_2(2D)\rceil\) suffices here. For the integrand \(f_d(z)\) in (9), the upper cosine bound gives
\[
 f_d(z)\le
 \exp\!\left[-\pi^2\alpha\left(
       2(z-Dd/2)^2/D^2+d^2/2\right)\right].                     \tag{11}
\]
Retain \(|z-Dd/2|\le\lceil D\sqrt{T/\alpha}\rceil\), intersected with \([a_d,b_d]\). Integer square comparisons give its endpoints. The omitted mass is at most \(D^2e^{-2\pi^2T}<2^{-b-20}e^{-40\alpha}\).

If \(D\le64\sqrt T\), enumerate the at most \(D^2\le4096T\) sites, testing divisibility by the supplied \(p\). Compute positive weights by their logarithms, with an absolute exponential cutoff at the requested precision. The bit length of \(m\), rather than its value, pays multiplication of the logarithm.

If \(D>64\sqrt T\), both cosine arguments on the retained interval have magnitude below \(1/4\). Approximate each \(\log\cos v\) there by a rational polynomial to absolute error \(\eta/(8m)\), where
\[
                   \eta=2^{-(b+100\lceil\alpha\rceil+10L+100)}.
\]
Its Taylor series converges geometrically on this fixed smaller interval. Coefficients can be generated by formal division of the sine and cosine series and integration; approximation of \(\pi\) uses the same polynomial bit budget. Degrees and coefficient heights are polynomial in \(b,L,\log m\). Multiplying the two approximants by \(2m\) gives a polynomial approximating \(\log f_d(z)\) to error at most \(\eta\).

On the retained interval this logarithm has magnitude \(O(T)\), by \(\log\cos v\ge-v^2\) and the defining radius. A Taylor polynomial of the exponential of degree \(O(T+\log(1/\eta))\) approximates the weight to absolute error \(O(\eta)\). Compose these polynomials. Sum the resulting rational polynomial exactly on the retained integer interval, and subtract its sum on the progression of multiples of the **known** prime \(p\). Polynomial power sums compute both terms in polynomial bit work, without listing that progression. Cancellation occurs in exact rational polynomial arithmetic. The accumulated pointwise error \(O(D^2\eta)\) and positive tail bound are charged before division by (10).

Each \(C_d\) is therefore known accurately enough that normalization yields total error at most \(2^{-b}\). Tiny negative approximations may be clipped to zero before normalization, using the displayed error slack; the answer may be symmetrized in \(d,-d\). This is the clipped-log interval method applied to written trigonometric factors, with the active-temperature split supplying the mass guard. [Fine sums of binary powers](fine-relative-sums-of-signed-binary-powers-on-an-integer-interval.md) · [Local progression sums for cosine powers](undoubled-coarse-digits-at-intermediate-equality-powers.md)

With a supplied complete factorization and \(\alpha_D\ge1\) for every component, evaluating (3) to absolute error \(2^{-b}\) costs polynomial work. Give each local vector error \(2^{-b}/(2L)\), and evaluate the written roots of unity with the same total error budget. Products of probability characteristic functions have modulus at most one, so telescoping bounds the error by the sum of the local errors. This does not produce the hidden list \(D\), its cofactor arguments modulo \(t\), or their combined product on an unfactored input.

## A uniformly capped scalar source would suffice

The five-state probabilities are defined by conditioning (4) for every positive \(m\), even outside (1). The preceding approximation and fine coefficient algorithm have only their displayed temperature hypotheses. A menu algorithm must not assume that it can recognize (1) from unfactored \(n\).

Here is a precise sufficient additional source. On every rough input \(n\), every power in the public menu of the global visibility proof, every odd prime \(t\le\operatorname{poly}(L)\) requested below, and every \(0\le k<t\), it returns a complex number within \((2L)^{-95}\) of \(\Psi(n,m,t,k)\) whenever (1) holds. Outside (1) its answer may be arbitrary. It must have a uniform public work bound \(T(n)\operatorname{poly}(L)\) on **all** those calls, regardless of whether (1) holds. The first version may be deterministic; a randomized version with arbitrarily amplifiable per-call failure probability and the same bound also suffices.

At a valid power, (7) and (3) imply that normalized inverse DFT of the \(t\) scalar answers gives each true residue probability within \(2(2L)^{-95}\). Put \(\gamma=(2L)^{-90}\). Retain residues with estimated real mass at least \(\gamma/2\), and cap the list at \(\lceil4/\gamma\rceil\), abandoning this menu entry on overflow. At the valid power the fixed cofactor \(P_*=n/D_*\) survives in every list; since the probability errors are below \(\gamma/4\), the cap is not exceeded.

Choose numerical polynomially many recording primes with product \(M\) satisfying \(\log M>C\gamma^{-1}L\), as in the coefficient-lattice readout in [two finite-temperature replicates](factoring-from-two-finite-temperature-replicates-at-a-hidden-low.md). With \(s=\lceil4/\gamma\rceil\) and degree \(2s\), that readout constructs an integer polynomial vanishing on every integer in \([0,n]\) whose residues lie in all the lists. Its determinant and short-vector bounds force the congruences to become an exact integer root at \(P_*\). Extract the integer roots and test their gcds with \(n\). The dimensions, prime menu, arithmetic bit lengths, number of scalar calls, and all work outside the supplier are polynomial in \(L\). Wrong-temperature entries cannot cause an unverified output; caps also bound their work.

For a randomized source, request failure probability below \(1/(10Q)\) per call, where \(Q\) is the public polynomial bound on total calls in one full menu batch. A union bound then gives constant probability that all required answers at the valid power are accurate. Restart on failure to find a verified split. If a source instead provides only a uniform expected-time bound \(T(n)\operatorname{poly}(L)\), run each call with a public timeout \(10Q\) times that bound. Markov's inequality and a union bound charge the additional timeout failure; repeated batches still give polynomial expected overhead. Both requirements are uniform over invalid powers as well. Mere good behavior at the unknown valid power does not provide this contract.

Trial removal, primality and perfect-power tests, followed by verified recursive splitting, yield complete factorization with \(\operatorname{poly}(L)(1+T(n))\) expected work when \(T\) is replaced by a nondecreasing public bound. Hence an actual \(L_n[1/4,O(1)]\) supplier with this original-input contract would preserve that scale. No such factor-free supplier is supplied here.

The unresolved operation can therefore be stated without numerical binomial degree: evaluate the actual weighted product of five-state cofactor characters on an unfactored input, with the uniform cost contract above. Drawing one common Fourier label for all components or substituting coefficient-class guesses does not preserve that product.
