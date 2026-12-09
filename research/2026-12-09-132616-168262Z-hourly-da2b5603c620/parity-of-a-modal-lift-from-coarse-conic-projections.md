# Parity of a modal lift from coarse conic projections

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(r=\omega(n)\), and \(m=n^3L\) written in binary. At a **written** unit low \(u\in[0,n)\), let \(J\bmod n\) be the common stationary digit after \(m\) independent digits at that low have been conditioned on equality. Thus \(U=u+nJ\) has weights proportional to \(\big|\sum_{z^2=1\bmod n^2}e_{n^2}(zU)\big|^{2m}\) on the lifts of \(u\), where \(e_d(t)=\exp(2\pi it/d)\). A reading of \(J\) to circular error \(n/8\) gives a verified proper divisor of every odd \(n\) with at least two distinct prime factors, with \(2^{O(r)}\operatorname{poly}(L)\) expected calls and additional bit work. A single joint conic bit will also implement the reduction. The parity identity and the conic interfaces arose in joint discussion with ROOT. The Fourier mass argument for constant-density exceptions was contributed in discussion by padding_strategy.

## The sheet of the modal angle

For each whole prime power \(D=p^e\parallel n\), put \(P_D=n/D\) and let \(r_D(u)\) be the least signed residue of \(2P_D^{-2}u\bmod D\). The unique mode \(U_*=u+nJ_*\) satisfies \(2U_*\equiv P_D^2r_D(u)\bmod D^2\) for every \(D\). The probability of a nonmodal common digit is at most \((n-1)e^{-\pi^2 L}\) at each unit low. [Local mode and concentration](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

Define the ordinary integers
\[
 H=\sum_D P_D^2r_D(u),\qquad x=(H-2u)/n .
\]
Every other summand vanishes modulo \(D^2\), giving \(H\equiv 2U_*\bmod n^2\) and \(2J_*\equiv x\bmod n\). The definition makes \(x\) integral for every residue \(u\), since \(H\equiv2u\bmod n\). As \(2^{-1}=(n+1)/2\bmod n\), and \(n\) and the \(P_D\) are odd,
\[
 e_n(J_*)=(-1)^x\exp(\pi i x/n),\qquad
 f(u):=(-1)^x=\prod_D(-1)^{r_D(u)}.                                      \tag{1}
\]
Begin with primality and perfect-power tests and trial division through \(200L\). On remaining composites \(|x|/n\le\frac12\sum_D1/D+2/n<1/16\), since each \(D>200L\), \(n>200L\), and \(r\le L\). In turns, \(J_*/n\) is within \(1/32\) of zero when \(f=1\) and of a half-turn when \(f=-1\). A reading to circular error \(n/8\) therefore gives its sign by choosing the nearer center. The ordinary bin \(\lfloor4[J_*]_n/n\rfloor\) suffices via its real midpoint. Doubling gives \(e_n(2J_*)=\exp(2\pi i x/n)\), near one for both signs. An exact doubled residue is invertible modulo odd \(n\).

## Frequencies giving a proper gcd

Use the normalized transform \(\widehat f(k)=n^{-1}\sum_u f(u)e_n(-ku)\). CRT and the change of variables to \(a=r_D(u)\) give one factor per \(D\),
\[
 C_D(t)=D^{-1}\sum_{a=-(D-1)/2}^{(D-1)/2}(-1)^a e_D(-ta),
                \qquad t=kP_D 2^{-1}\bmod D .
\]
Indeed the original character contributes \(e_D(-kP_D^{-1}u)\) at this component. At \(t=\pm(D-1)/2\), geometric summation gives \(|C_D(t)|=1/[D\sin(\pi/(2D))]\ge2/\pi\), since the geometric numerator in absolute value is \(|\sin(\pi(D/2-t))|=1\). Consequently every one of the \(2^r\) frequencies specified by
\[
                 k\equiv\pm P_D^{-1}\pmod D\quad\text{independently at each }D
                                                                         \tag{2}
\]
has \(|\widehat f(k)|\ge(2/\pi)^r\). For two such frequencies, \(\gcd(k-k',n)\) equals the product of precisely the components with matching signs. If \(r\ge2\), some pair has a nonempty proper match. A list containing all these frequencies suffices by checking every pair.

Use the interval-energy search for a bounded real score at written addresses. With independent calls of mean \(g(u)\) and magnitude at most one, it lists every \(k\) with \(|\widehat g(k)|\ge\gamma\) with probability at least \(9/10\) in expected \(\operatorname{poly}(L,1/\gamma)(1+T)\) bit work, where \(T\) is average score cost at a uniform address. For each interval it uses fresh calls at \(A,A+S\) for a uniform mask \(A\) independent of the offset \(S\) and past rounds. Its cap bounds the number of returned candidates on every attempt. [Masked interval-energy estimator and capped search](mixed-fourier-frequencies-from-uniform-address-scores.md)

At a good unit address assume a fresh reading gives the modal sign with probability at least \(.65\). Exact readings to the stated precision satisfy this by concentration. Probability at least \(2/3\) of circular error at most \(n/8\) from the actual sampled \(J\) also suffices. At any nonunit address compute its gcd with \(n\). A proper gcd ends the search immediately, and at zero \(f(0)=1\) is known. For the analysis one can continue after an early split with the true sign there, thereby defining the scores on the whole cyclic group.

First suppose all unit addresses are good. At stage \(s\) use \(\gamma=2^{-s-2}\). A majority of \(O(s+1)\) independent sign calls per unit address has error at most \(\gamma/4\), by Hoeffding's inequality with a sufficiently large absolute constant. Thus \(|g-f|\le\gamma/2\) and every Fourier coefficient changes by at most \(\gamma/2\). For \(s\ge r\), the amplitudes in (2) are at least \(2^{-r}\ge4\gamma\). Test pairwise gcds in the resulting list.

## A constant fraction of exceptional unit lows

The same cost bound holds if, on a fraction at most \(1/32\) of the unit addresses, bounded sign outputs have arbitrary means. For this extension amplify to sign error at most \(.01\) on good addresses using a fixed number of independent calls. In normalized physical \(L^2\), the score mean then satisfies \(\|g-f\|_2^2\le4/32+.02^2<1/4\), including the true signs on any nonunit continuation.

Write \(w_D(t)=|C_D(t)|^2\). These local weights sum to one by Parseval. For centered \(t\) put \(d=D-2|t|\), an odd integer between one and \(D\). Geometric summation gives \(w_D(t)=1/[D^2\sin^2(\pi d/(2D))]\le d^{-2}\), with at most two sites per \(d\). Moreover \(\max w_D\le4/9\), since \(D\sin(\pi/(2D))\ge3/2\) for \(D\ge3\) by concavity of sine. Hence \(\sum_t w_D(t)^{3/4}\le2\sum_{d\ge1}d^{-3/2}\le6\).

The probability mass \(W(k)=|\widehat f(k)|^2\) is the CRT product of the \(w_D\), with each coordinate permuted by a unit. Put \(\tau_s=(16\cdot6^s)^{-4}\) and \(K_s=\{k:W(k)\ge\tau_s\}\). For \(s\ge r\),
\[
   W(K_s^c)\le\tau_s^{1/4}\sum_k W(k)^{3/4}\le1/16,
       \qquad |K_s|\le1/\tau_s .
\]
Run the search at \(\gamma_s=\sqrt{\tau_s}/8\). Suppose its list \(S\) contains every frequency of \(g\) of magnitude at least \(\gamma_s\). If no pair of distinct frequencies in \(S\) gives a proper gcd, then after fixing all but one CRT coordinate there is at most one choice of the remaining coordinate: two distinct choices would agree on another whole prime power because \(r\ge2\). Independence gives \(W(S)\le4/9\). On \(K_s\setminus S\) the Fourier \(\ell^2\) norm of \(\widehat g\) is at most \(\gamma_s/\sqrt{\tau_s}=1/8\), whereas that of \(\widehat f\) is at least \(\sqrt{15/16-4/9}\). Their difference in norm exceeds \(1/2\), contradicting Parseval and the physical error bound. Thus some tested pair splits \(n\). The set \(K_s\) enters only in the proof.

For either guarantee, try \(s=1,2,\ldots\) until a verified split. A search, including its score amplification and pair tests, costs at most \(2^{as}\operatorname{poly}(L)(1+T_0)\) in expectation for some absolute constant \(a\), with raw mean call cost \(T_0\) over uniform units including exceptional ones. Every fresh mask has uniform marginal at both addresses conditional on the interval being tested. Run a fixed number of independent searches per stage large enough to make stage failure at most \(2^{-a-2}\) once \(s\ge r\). Reaching stage \(r+t\) then has probability at most \(2^{-(a+2)t}\). Summing gives \(2^{O(r)}\operatorname{poly}(L)(1+T_0)\) expected work, with the same bound on call count omitting \(T_0\). For fixed \(r\) the overhead is polynomial. Recursion gives complete factoring if the supplier is available on residual moduli.

## Two conic measurements and one comparison bit

Take the conic Fourier intensity at modulus \(n^2\) for \(X^2+\lambda Y^2=1\), with \(\lambda\) a unit. At the written \(u\), draw a uniform conic angle \((X,Y)\bmod n\) and record its canonical low pair \(w=[u(X,\lambda Y)]_n\). At this fixed full low condition \(m\) independent **full** high pairs on equality, normalized at this low, and denote the common pair by \((i,j)\). Its stationary digit is \(J=c+Xi+Yj\bmod n\) with public carry \(c\). Explicitly,
\[
 c=(2u)^{-1}\frac{w_1^2+\lambda^{-1}w_2^2-u^2}{n}\bmod n ,
\]
where \(\lambda^{-1}\) is taken modulo \(n^2\) and the integer numerator is divided by \(n\) first. The angle follows from \(u,w\). At fixed angle the radial law is the powered law above and the tangent coordinate is conditionally uniform. [Radial carry and full-pair equality at the sampled low](equality-and-two-projections-of-a-conic-fourier-frequency.md)

For known \(d,e\), return the exact residue of \(L_1=(X+d)i+(Y+e)j\bmod n\) and the ordinary bin \(\lfloor4[L_2]_n/n\rfloor\) of \(L_2=di+ej\bmod n\) from the same pair. Subtracting the second bin midpoint from the first residue and adding \(c\) approximates \(J\) to circular error at most \(n/8\). Two ordinary eight-bin indices also suffice: subtract their rational midpoints, each with error at most \(n/16\), and add the carry. With \((d,e)=(-\lambda Y,X)\), the rows \((X,Y),(d,e)\) have determinant one. Consequently \(T=L_2\) is uniform modulo \(n\) independently of \(J\) at this low, also after the full equality conditioning, and \(L_1=T+J-c\) is individually uniform as well. This rule uses the sampled angle in the measurement coefficients.

In fact let \(I=\{0,\ldots,\lfloor n/2\rfloor-1\}\) and return just the bit testing whether \(1_I(T)=1_I(T+J)\). The second test includes the carry **before** quantization, since \(T+J=L_1+c\). Conditional on \(J\), its disagreement probability is \(2\|J\|_n/n\), where \(\|J\|_n\) is the least absolute residue. Indeed an interval of length \(\lfloor n/2\rfloor\) and its translate by circular distance \(d\le\lfloor n/2\rfloor\) differ on exactly \(2d\) sites. At the modal word, agreement denotes \(+1\) and disagreement denotes \(-1\) with conditional correctness at least \(15/16\) by (1). Concentration gives the per-address guarantee above. Each tested residue has an exactly uniform marginal. The agreement bit uses their dependence in one record.

The Fourier search requests two specified lows at a random offset, both individually uniform, and permits fresh angles and independent answers at each. Passive independent records that choose their own lows supply a different access model. An unconditional sampler for this normalized full-pair experiment remains an additional input to the reduction.
