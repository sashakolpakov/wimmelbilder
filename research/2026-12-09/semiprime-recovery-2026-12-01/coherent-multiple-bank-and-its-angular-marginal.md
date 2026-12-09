# A finite bank of input multiples and its exact angular marginal

Let \(N=pq\) with distinct odd primes \(p<q<2p\). Set \(T=\sqrt N\), \(H=\lceil T\rceil\), and \(I=\{h\ge1:N<2h^2,\ h^2<N\}\). Fix an integer \(B\ge H\). Average the primitive angular readings at inputs \(N,2N,\ldots,BN\) before taking Fourier power, and retain the spatial frequencies \(h\in I\). A joint power draw has an absolute positive probability of returning \(h=p\). With an explicit public spatial multiplier, one can draw its angular label **exactly** in expected bit work polynomial in \(\log N\) and \(\log B\). The sampler outputs the actual spatial label on every nonzero angular outcome. Supplying the spatial label also on the prevalent \(p\)-row outcomes at angular label zero remains open.

## Power of the finite average

Write \(e(x)=\exp(2\pi i x)\), \(A_h=\sqrt{h/H}(1+h/H)\exp[-\pi(h/H+H/h)]\), and \(D_B(x)=B^{-1}\sum_{b=1}^Be(bx)\). The bank is the function
\[
 P(u,z)=\sum_{h\in I} A_h e(hz)\,\mathbf1_{(n,h)=1}D_B(Nn/h),
 \qquad n=\lfloor hu\rfloor .
\]
Spatial orthogonality and the \(h\) equal angular cells give the power at spatial \(h\) and angular \(k\) as
\[
 \frac{A_h^2}{h^2}|Q_h(k)|^2\operatorname{sinc}^2(k/h),\qquad
 Q_h(r)=\sum_{n\bmod h}^{*}D_B(Nn/h)e(-rn/h)
       =\frac1B\sum_{b=1}^B c_h(bN-r).
\]
The star denotes unit residues, \(c_h\) is the Ramanujan sum, and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. The cell integration contributes a phase \(e(-k/(2h))\), of modulus one. For each residue \(r\bmod h\), the squared sinc weights on \(k\equiv r\bmod h\) sum to one. The earlier consecutive-power quotient filter uses the order of \(e(N/h)\) to select divisor rows in an infinite power average. Here the finite row energies use the whole set of primitive numerators. [Joint Fourier law and sinc lift](joint-angular-and-spatial-fourier-power-sampling.md) · [Consecutive integer powers](integer-quotient-phases-and-optimal-signed-filter.md)

The inequalities \(T/\sqrt2<p<T<q\) imply \(p\in I\), \(2p>T\), and \((h,N)=1\) for every other \(h\in I\). No closeness assumption beyond \(q<2p\) is needed. At \(p\), \(D_B(Nn/p)=1\), and angular Parseval gives row mass \(A_p^2(1-1/p)\asymp1\). On a coprime row, multiplication by \(N\) permutes the units and Parseval gives mass \(A_h^2 U_h/h\), where
\[
 U_h=\sum_{a\bmod h}^{*}|D_B(a/h)|^2\ll h^2/B^2 .
\]
Indeed \( |D_B(a/h)|\le h/(2B\min(a,h-a))\) for \(1\le a<h\) by geometric summation and the sine bound. Summing the squares uses \(\sum_{j\ge1}j^{-2}<\infty\). Thus the combined coprime mass is \(O(H^2/B^2)\). The probability of \(h=p\) is bounded below by \(1/(1+C H^2/B^2)\) with an absolute \(C\), including \(B=H\). At \(B\gg H\) the coprime mass decreases quadratically in \(H/B\).

For the exact angular sampler, multiply each row's **power** by \(1/[A_h^2(1-1/h)]\) on \(I\). This is a specified change of spatial law. The unnormalized power on residue \(r\bmod h\) is now
\[
                L(h,r)=\frac{|Q_h(r)|^2}{h(h-1)} .
\]
The \(p\)-row has total mass exactly one. The coprime rows have combined mass \(S=\sum_{h\in I,(h,N)=1}U_h/(h-1)=O(H^2/B^2)\). The normalizing constant is \(1+S\), so the proper spatial gcd has exact probability \(1/(1+S)\).

## Sampling the angular marginal

Put \(K=|I|\) and \(E=(1+\lceil\log_2(2H)\rceil)^2\). The integer endpoints are found by square comparisons. Since \(N\ge15\), \(K\le(1-1/\sqrt2)T+1<T/\sqrt2\), so \(K\le h-1\) throughout \(I\), in particular \(K<p\). We have \(K\asymp H\). One trial chooses between the following two proposals with probabilities \(1/(1+E)\) and \(E/(1+E)\).

1. **Mass-one proposal.** Draw a uniform integer \(u\in I\). If \(\gcd(u,N)>1\), necessarily \(u=p\). In that case pass an independent rational coin with probability \(K/u\). Only on passing, draw a uniform nonzero residue \(r\bmod u\) and use the squared-sinc lift below with \(h=u\). In every other case return \(k=0\). This proposal always produces an output. Indeed, \(Q_p(0)=p-1\) and \(Q_p(r)=-1\) at every nonzero residue. Thus the \(p\)-row needs residue zero with probability \(1-1/p\) and otherwise a uniform nonzero residue. The chance of reaching the lift is exactly \((1/K)(K/p)=1/p\). The sinc lift of residue zero has all its mass at \(k=0\).

2. **Coprime-row proposal.** Draw \(h\) uniformly from \(I\) with its factorization, and \(r\) uniformly modulo \(h\). Restart the trial if \((h,N)>1\). Otherwise accept with probability \(K|Q_h(r)|^2/[E(h-1)]\), restarting on rejection. To evaluate this rational coin use the finite divisor formula
   \[
    Q_h(r)=\frac1B\sum_{d\mid h} d\,\mu(h/d)
                          \#\{1\le b\le B:bN\equiv r\bmod d\}.
   \]
   It follows from the divisor expansion of \(c_h\). Here \(N\) is invertible modulo \(d\), so integer division counts one residue progression, including the unrestricted case \(d=1\). This costs \(\tau(h)\) times polynomial bit work, including \(\log B\). The bound on the coin follows from
   \[
   |Q_h(r)|\le\sum_{a\bmod h}^{*}|D_B(a/h)|
            \le (h/B)(1+\log h)\le\sqrt E .
   \]
   The accepted mass of each \((h,r)\) in one trial is exactly \(L(h,r)/(1+E)\). On acceptance use the squared-sinc lift to produce \(k\).

In the lift, write \(r_0\) for a centered representative of \(r\) and draw \(k=r_0+th\) with probability \(\operatorname{sinc}^2(t+r_0/h)\). The earlier algorithm uses a dyadic inverse-square envelope and certified comparisons, with bounded mean proposals and expected polynomial bit work. Combining the two proposals and restarting until success gives exactly the angular marginal, with expected trial count \((1+E)/(1+S)\le1+E\). For each nonzero \(k\), both proposals also know its correct \(h\). [Squared-sinc normalization and exact lift](joint-angular-and-spatial-fourier-power-sampling.md)

To generate a factored row, draw a uniform factored integer up to \(\max I\), and reject outside \(I\). The interval occupies an absolute positive fraction of that range. Also \(\sum_{h\le H}\tau(h)\le H(1+\log H)\), so \(\mathbb E_{h\in I}\tau(h)=O(1+\log H)\). Rational coins use unbiased random bits and exact integer arithmetic; the progression counts and all intermediate integers have polynomial bit lengths in \(\log(2NB)\). The joint cost of fresh trials is their mean cost divided by the trial acceptance probability, since reaching each trial depends only on earlier trials. This accounts for work on all rejected proposals without knowing \(p\) or \(S\). [Kalai's uniform factored integers](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

## The nonzero angular branch at \(B=H\)

For sufficiently large \(N\), use the coprime rows \(0.76H<h<0.84H\), omitting \(p\) if present. All lie in \(I\). Their numerator \(a=1\) has \(|D_H(1/h)|=|\sin(\pi H/h)|/[H\sin(\pi/h)]\gg1\), so these rows contribute \(\gg1\) in total to \(S\). Across all coprime rows the mass at \(k=0\) is at most \(O(\log^2(2H)/H)\), by the bound for \(Q_h(0)\) and the denominator \(h(h-1)\). Thus \(k\ne0\) has probability bounded below at \(B=H\). Finitely many smaller inputs are covered by the positive exceptional mass \(1/p\). Discarding zero outcomes now samples the fully labeled law conditional on \(k\ne0\) in expected polynomial bit work. Its \(p\)-row mass after normalization is \(\Theta(1/p)\). The unconditional angular sampler does not assign a spatial label to the mass-one proposal's zero outputs; doing so on every such output would require obtaining \(p\).
