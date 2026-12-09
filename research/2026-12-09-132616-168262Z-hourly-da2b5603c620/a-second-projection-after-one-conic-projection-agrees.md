# A second projection after one conic projection agrees

Let \(n>1\) be odd and let \(\lambda\) be a unit modulo \(n^2\). Write \(T(q)=\{(X,Y):X^2+\lambda Y^2=1\bmod q\}\), and let \(S_q(f)=\sum_{v\in T(q)}e_q(f\cdot v)\), where \(e_q(a)=\exp(2\pi i a/q)\). The frequency \(f\) has probability proportional to \(|S_{n^2}(f)|^2\). Write \(f=w+nx\) with the two low coordinates of \(w\) in \([0,n)\) and the high pair \(x\bmod n\). Fix two primitive rows \(a=(A,B), b=(C,E)\bmod n\), meaning the entries of each generate the unit ideal. Their projections are \(a x,b x\).

Draw the low once, then draw \(m\ge1\) independent high pairs at this low and condition on equality of all \(m\) values of \(a x\). The output is \((w,b x_1)\), the other projection of the *first member* of that experiment. The equality event is normalized separately at each low. The multiplicity is written in binary.

* On the unit-low law, the output has an exact sampler of expected bit cost polynomial in \(\log n,\log(2m)\) for every odd \(n\). If \(AE-BC\) is a unit modulo \(n\), then at **every** unit low the conditional law of \(b x_1\) equals its original one-copy law, for every \(m\).
* For squarefree \(n\), the exact sampling and cost bound extend to the original unrestricted random low. This extension includes draws with zero local low.
* On unit lows, a source returning the full one-copy pair \((w,x)\) and one returning \((w,x_1)\) after the projected equality can each be converted to the other by resampling identified prime-power components in polynomial expected additional work.

The unit-low law draws \(R=(X,Y)\) uniformly on \(T(n)\), independently draws a uniform unit \(u\bmod n\), and puts \(w=u(X,\lambda Y)\bmod n\). Unrestricted lows use uniform \(u\bmod n\). These are the actual conic low laws, the former conditioned on \(w_1^2+\lambda^{-1}w_2^2\) being a unit. A uniform conic point is obtained by dividing a uniform unit by its conjugate in the quadratic algebra. The one-copy source proves the low law, the sampler and the local stationary formulas used below. [One complete high digit of conic Fourier intensity](one-complete-high-digit-of-the-conic-fourier-intensity.md)

## The first member at a fixed unit low

Given any one-copy pair mass \(P(x)\), let \(\mu(l)=\Pr(a x=l)\). Independence gives the first member mass after equality as
\[
            \frac{P(x)\mu(a x)^{m-1}}{\sum_l\mu(l)^m}.                         \tag{1}
\]
Equivalently draw \(l\) with weights \(\mu(l)^m\), then use the **one-copy** fiber law at \(a x=l\). Conditional on \(l\), the members are independent with that fiber law. CRT makes (1) a product over whole \(D=p^e\parallel n\).

At a unit low, the one-copy local density in global high coordinates \(x\bmod D\), relative to their uniform law, has the form
\[
              1+\Re\!\left(e_{D^2}(t) e_D(\gamma R\cdot x)\right),            \tag{2}
\]
where \(\gamma=2(n/D)^{-1}\bmod D\) is a unit. To see the phase explicitly, write \(h=n/D\) and \(\kappa=h^{-2}\bmod D^2\). Lift \(R\bmod D\) to \(\widetilde R\in T(D^2)\) by one linear congruence. The two local stationary points are \(\pm R\), with opposite phases. Squaring their sum gives (2) with \(t=2\kappa w\cdot\widetilde R\bmod D^2\), since the terms with \(nx\) contribute \(2\kappa h R\cdot x/D\). The phase is independent of the tangent lift. For a known \(D\), (2) takes polynomial bit work to evaluate.

The kernel of \(a\) is generated freely by \((-B,A)\) over \(\mathbb Z/D\). Averaging (2) over the fiber \(a x=l\) kills the oscillation unless
\[
                        AY-BX=0\pmod D.                                        \tag{3}
\]
Even a nonzero nonunit value of this determinant kills the character by orthogonality on the whole kernel. Away from (3), \(\mu(l)=1/D\) and (1) preserves the entire one-copy pair. When (3) holds, \(R=v a\bmod D\) with \(v\) a unit because both rows are primitive. Then (2) is a function of \(l\) alone. The first member after equality has a uniform fiber given \(l\), and \(l\) itself has weights
\[
                  \big[1+\Re(e_{D^2}(t)e_D(\gamma v l))\big]^m.               \tag{4}
\]
If \(AE-BC\) is a unit, \(b x\) is uniform on every such fiber. Thus its marginal is unchanged in both cases at every prime power. Multiplication over the components proves the pointwise identity for transverse projections. It gives a direct sampler by using the one-copy projection \(b x\).

## Acquisition for general directions

On a sampled unit low, form the gcd of \(n\) with \((AY-BX)(CY-EX)\). Factor this gcd by trial division, remove the discovered primes to their entire powers in \(n\), and handle each such \(D\) explicitly. Each of the two lines through the origin meets the conic at at most two points modulo \(p\). Uniform reduction to \(T(p)\), of size \(p-\chi_p(-\lambda)\), gives hit probability at most \(4/(p-1)\). The expected sum of the discovered primes is \(O(\log n)\). Trial division stops when the running tested cofactor reaches one. All undiscovered components retain the one-copy pair and have uniform \(b x_1\) by the same kernel average for \(b\). Sample one uniform residue on their entire cofactor.

At a discovered \(D\) satisfying (3), sample (4) and then take a uniform solution to \(a x=l\) by linear arithmetic. At any other discovered \(D\), a uniform proposal for \(x\bmod D\) accepted with one half of (2) returns the one-copy pair, with mean acceptance \(1/2\). Take \(b x\) and combine projected residues by CRT. To sample (4), change coordinates by the known unit \(\gamma v\) and absorb the quotient in \(t/D\) by translation. On signed coordinates the weights are proportional to \(\cos^{2m}(\pi(x+\eta)/D)\) for rational \(|\eta|<1/2\) with denominator dividing \(D\). The shifted cosine sampler gives an exact draw in expected \(\operatorname{poly}(\log D,\log(2m))\) bit operations using a dyadic envelope at width \(\max(1,\lceil D/\sqrt m\rceil)\). The known-factor routine is used only on the discovered prime power. [Binary powers of a shifted cosine](equality-powers-of-centered-digits-and-physical-differences.md)

For the full-pair conversion one needs only the primes that divide \(AY-BX\), and these can be detected from \(w\) alone by the gcd with \(A\lambda^{-1}w_2-Bw_1\). On a known hit prime power find a unit square root of \(w_1^2+\lambda^{-1}w_2^2\bmod D\), by testing the \(p\) residues and successive linear lifts. Either sign gives a valid local \(R\) by division, and the two signs give the same real density (2). At exact alignments refresh the pair from (4) and its uniform fiber for the forward conversion, or from (2) for the reverse. Keep all other components. Given \(w\), CRT independence verifies both conversions. The original low distribution pays the numerical root searches.

## Zero local lows on squarefree inputs

Now take squarefree \(n\) and unrestricted \(u\). Multiply the product in the hit gcd by \(u\). Each \(p\mid n\) incurs additional hit probability \(1/p\). At every local unit scalar the proof just given applies. At a zero local scalar write \(D=p\). The transformed frequency is \(\kappa(w+nx)=p f'\bmod p^2\), where \(f'=\kappa w/p+\kappa h x\bmod p\) is a known affine bijection of the high pair (use \(p\mid w_1,w_2\)). The conic amplitude there is \(pS_p(f')\). Equality of all \(a x\) is equivalent to equality of all \(a f'\). We give an \(O(p\operatorname{poly}(\log n,\log(2m)))\) expected bit routine at this prime.

Let \(\mu(l)\) now be the original marginal at \(a f'=l\). Its characteristic function at \(z\) is the fraction of \(v\in T(p)\) such that \(v+za\in T(p)\), by Fourier orthogonality. At zero it equals one. Put \(Q(s)=s_1^2+\lambda s_2^2\). For \(z\ne0\) use the midpoint \(s=v+za/2\), with \(s\) orthogonal to \(a\) in the conic bilinear form and \(Q(s)=1-z^2 Q(a)/4\). Write \(s=t'(\lambda B,-A)\). If \(Q(a)=0\) there are no such midpoints. Otherwise their number is
\[
       1+\chi_p\big((1-z^2 Q(a)/4)/(\lambda Q(a))\big),
\]
including the zero argument. Thus all \(p\) Fourier inputs are explicit in linear work up to bit factors. One length-\(p\) Fourier transform gives every \(\mu(l)\).

For clarity about binary powering, put \(v_l=p\mu(l)\), whose maximum is at least one. Obtain a rational upper bound \(U\) on that maximum with excess at most \(1/(4m)\). Then \(g_l=(v_l/U)^m\in[0,1]\) and \(\max_l g_l\ge(1+1/(4m))^{-m}\ge e^{-1/4}\). Draw \(l\) from the normalized array \(g\) using cumulative probabilities and a single lazy uniform fraction. To obtain all cumulative values to error \(2^{-b_0}\), \(O(b_0+\log p+\log(2m))\) working bits suffice up to absolute constant factors, since normalized powering on \([0,1]\) is \(m\)-Lipschitz. There are at most \(p\) comparison boundaries. Starting with \(b_0\ge2\log_2(2p)\), subsequent refinements have geometric tails, paying the precision overhead.

Given the selected \(l\), enumerate the \(p\) points of \(a f'=l\) and draw one with weights \(|S_p(f')|^2\). To avoid \(p\) separate length-\(p\) sums, cache every value for nonzero \(f'\) from the primitive Kloosterman formula
\[
   S_p(f')=\chi_p(-\lambda)\sum_{j\ne0}e_p(-j-D(f')/(4j)),\qquad
   D(f')=f_1'^2+\lambda^{-1}f_2'^2 .
\]
Substitute \(v=-(4j)^{-1}\). One transform of the table \(e_p((4v)^{-1})\) at nonzero \(v\), extended by zero at the origin, gives all values indexed by \(D(f')\). At \(f'=0\) use \(|T(p)|\). Both length-\(p\) transforms can be performed by the quadratic chirp identity and a zero-padded power-of-two convolution. There are \(O(p\log(2p))\) bounded-coefficient butterfly operations, with \(O(\log(2p))\) additional guard bits for polynomial error amplification.

The sum of the slice weights is \(p^2|T(p)|\mu(l)\). Under selection proportional to \(\mu(l)^m\), Jensen's bound \(\sum_l\mu(l)^m\ge p^{1-m}\) yields
\[
                    \Pr(p\mu(l)<2^{-b_0})\le 2^{-m b_0}.
\]
A positive lower bound for the selected slice mass can therefore be certified by precision refinement with polynomial expected bit overhead. Once the slice is normalized, the cumulative comparison has the same boundary bound as above. Undo the affine map, retain \(b x_1\), and recombine. The numerical \(p\) work is paid by the zero-low probability \(1/p\), uniformly over the binary exponent. The squarefree extension uses that a nonunit local scalar forces a zero local low at a prime, whereas the unit-low conclusions allow arbitrary exponents in \(n\).
