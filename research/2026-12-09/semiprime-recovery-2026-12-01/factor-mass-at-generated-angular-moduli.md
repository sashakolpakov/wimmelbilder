# Factor probability at a modulus generated with a nonzero angular label

Let \(F(k)\) be the angular marginal of the public Fourier pair \((h,k)\) for integers \(N\ge4\) and \(H\ge1\). For an integer \(X\ge H\), define
\[
 u_D=\sum_{t\ne0}F(tD),\qquad \bar u=\frac1X\sum_{X\le D<2X}u_D,
 \qquad \nu(D)=\frac{u_D}{X\bar u}.
\]
The nonzero-multiple sampler generates a seed \((D,h_*,k_*)\), with a factored \(h_*\), in polynomial expected bit time. Its law is obtained by starting with an independent uniform \(D\) and an original pair and conditioning their joint draw on \(k_*\ne0,\ D\mid k_*\). In particular its modulus has law \(\nu\). A new spatial draw under the **full** mask \(E_D=\{k:D\mid k\}\) would include the zero label. This note gives its proper-factor probability at the generated modulus. [Nonzero-multiple sampler](exact-sampling-of-nonzero-angular-multiples.md) · [Mean nonzero mass \(\bar u\asymp H/X^2\)](random-angular-divisibility-and-zero-label-recovery.md)

On balanced semiprimes \(N=pq,\ p<q<2p\), choose dyadic \(H\le p<2H\). For the generated modulus and \(H\le X\le 2H\log^2(2N)\), the average proper spatial gcd probability in the full posterior is
\[
                 \gg \frac1{1+(H/X)^2\log^3(2N)}.              \tag{1}
\]
At \(X=\lceil H\log^2(2N)\rceil\) it is \(1-O(H^{-1}+1/\log(2N))\). The estimates below also give a sufficient larger scale for every composite input, including prime powers.

## A second moment under uniform integer moduli

In this section \(\mathbb E\) and \(\|\cdot\|_2\) use the uniform measure on \([X,2X)\). For the balanced inputs and all \(X\ge H\), put \(L=\log(2NX)\). We claim that
\[
                         \|u_D\|_2\ll H L^{3/2}/X^2 .           \tag{2}
\]
For \(k\ne0,N\), the unnormalized joint formula, the bound \(|c_h(N-k)|\le(h,N-k)\) on the Ramanujan sum, and the squared sinc bound \(h^2/k^2\) give
\[
                 F(k)\ll H\,\tau(|N-k|)/k^2 .
\]
Indeed, group by \(a=(h,N-k)\) and bound the sum by extending to all \(h=aj\). With \(v=a/H\), the contribution for each \(a\mid |N-k|\), before division by the joint normalization \(\asymp H\), is \(O(H^2/k^2)\) because \(v^2\sum_{j\ge1}(vj)^2W(vj)^2\) is bounded. Here \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\). The sum without \(v^2\) is \(O(1/v)\) for \(v\le1\) and decays exponentially for \(v\ge1\). [Joint power formula](joint-angular-and-spatial-fourier-power-sampling.md)

Fix \(t\ne0\) and put \(Y=|t|X\). Enlarging the list of numbers \(|N-tD|>0\) to ordinary integer intervals gives
\[
       \frac1X\sum_{\substack{X\le D<2X\\tD\ne N}}
                       \tau(|N-tD|)^2
               \ll |t|\,\log^3(2N+12Y).                         \tag{3}
\]
When \(Y\le N/4\), the arguments lie in a length-\(Y\) interval at height \(\asymp N\), with at most an endpoint adjustment of one. They occur without repetition. Shiu's theorem applies at length \(Y\ge X\ge H\gg\sqrt N\) to the nonnegative multiplicative function \(\tau^2\), for example with length exponent \(1/3\). Its prime-power values satisfy \((e+1)^2\le4^e\), it is \(O_\epsilon(m^\epsilon)\) at an integer \(m\), and its value at primes is four. The resulting bound is \(O(Y\log^3(2N))\), using the product \(\prod_{r\le 2N}(1+3/r)\) over primes. When \(Y>N/4\), the arguments are at most \(6Y\), each with multiplicity at most two. The initial-interval estimate \(\sum_{m\le6Y}\tau(m)^2\ll Y\log^3(12Y)\) follows from \(\tau^2\le\tau_4\) and summing the ordered factorizations over their first three factors. Dividing by \(X\) proves (3). This enlargement pays the factor \(|t|\) in (3). [Shiu, Theorem 1](https://doi.org/10.1515/CRLL.1980.313.161) · [Mangerel, Lemma 3.2](https://doi.org/10.1007/s40687-023-00376-0)

For the nonspecial terms, (3) now gives
\[
 \left\|F(tD)\mathbf1_{tD\ne N}\right\|_2
 \ll\frac{H}{X^2|t|^{3/2}}\log^{3/2}(2N+12|t|X).
\]
Minkowski's inequality sums these bounds over both signs of \(t\), since \(\sum_{t\ge1}t^{-3/2}(1+\log t)^{3/2}<\infty\). The result is \(O(HL^{3/2}/X^2)\), first for finite sums and then by monotone convergence of their squares.

The exceptional angular label \(k=N\) contributes \(F(N)\mathbf1_{D\mid N}\) just once. Using \(|c_h(0)|=\varphi(h)\le h\) and summing the elementary fourth moment of \(h\) against \(W(h/H)^2\) gives \(F(N)\ll H^2/N^2\). There are at most four eligible divisors of a balanced semiprime. For \(X\le N\), the exceptional term has norm at most \(2F(N)/\sqrt X\ll H/X^2\), since \(HX^{3/2}\ll N^2\). For \(X>N\) the term vanishes. This completes (2). [Exceptional label estimate](planted-angular-translations-and-key-bias.md)

## Change of modulus law and high success

Size bias changes the mean alias mass to
\[
                \mathbb E_\nu u_D=\frac{\mathbb E u_D^2}{\bar u}
                    \ll \frac{H L^3}{X^2},                      \tag{4}
\]
by (2) and \(\bar u\asymp H/X^2\). Write \(z=\Pr(k=0)\), \(G=\{1<(h,N)<N\}\) and \(g=\Pr(k=0,G)\). At the matched height \(g\gg1/H\), \(g/z\gg1\) and \(z-g=O(H^{-2})\), including on all composite inputs. The atom \((p,0)\) gives the first lower bound. At zero the coprime rows and the multiples of \(N\) give all the improper mass. [Zero-slice proper gcd estimates](random-angular-divisibility-and-zero-label-recovery.md)

For balanced \(N\), Jensen's inequality at (4) gives
\[
 \mathbb E_\nu\Pr(G\mid E_D)
 \ \ge\ \mathbb E_\nu\frac{g}{z+u_D}
 \ \ge\ \frac{g}{z+\mathbb E_\nu u_D}
 \ \gg\ \frac1{1+(H/X)^2L^3}.
\]
The average joint distance from the full-mask posterior to the exact zero-slice law is \(\mathbb E_\nu[u_D/(z+u_D)]\ll (H/X)^2L^3\). Projection gives the same upper bound for the spatial distance. As \(L\asymp\log(2N)\) in the stated near range, these assertions prove (1) and the high-success bound. Ordinary independent rejection at a generated \(D\) still costs \(1/(z+u_D)\) original proposals in expectation. Averaging and applying Jensen gives \(\Omega(H/(1+(H/X)^2L^3))\) on balanced inputs, since their \(z=\Theta(1/H)\).

In this range a proper \((D,N)\) can be output immediately. If a seed construction explicitly restricts to \((D,N)=1\) and samples the corresponding conditional pool, (1) also holds there. Under uniform moduli the nonunit fraction is \(O(1/H)\) because \(p,q\asymp H\) and \(X\ge H\). By Cauchy–Schwarz and (2),
\[
             \nu\{(D,N)>1\}\ll L^{3/2}/\sqrt H=o(1).
\]
Restricting (4) to the unit pool thus costs a bounded factor for sufficiently large balanced \(N\).

## Every composite and the required update

For any \(N,H\) and any \(k\ne0\), use \(|c_h(N-k)|\le h\) even at the exceptional label. The joint normalization, the squared sinc bound and exponential decay give
\[
       F(k)\ll\frac1{H^3 k^2}\sum_{h\ge1} h^4 W(h/H)^2
              \ll H^2/k^2,\qquad u_D\ll H^2/D^2 .
\]
Consequently at the height of the least prime divisor, the joint posterior error \(u_D/(z+u_D)\) is \(O(H^3/D^2)\) for **each** \(D\). With \(X=N^2\) it is \(O(N^{-5/2})\), since \(H\le\sqrt N\). Under any generated law at this scale, an exact spatial draw under the full mask has constant proper-factor probability, and at growing matched heights this probability is \(1-O(H^{-1}+N^{-5/2})\). For the constant bound at bounded heights one may also use \(g/(z+u_D)\gg1\) directly.

A sufficient update can take **one generated seed** \((D,h_*,k_*)\) and produce a row for the full mask at that same \(D\). Its output may depend on the seed. What matters is the output law given \(D\), averaging over the conditional seed and the update's own randomness. If its average spatial total variation error under the generated modulus law is smaller than half the applicable success lower bound, the checked proper-gcd test retains at least half that bound. The update need only meet this guarantee and its work budget on the actual seed distribution. Choosing a uniform modulus independently would impose a different guarantee.

For an all-input reduction use the \(X=N^2\) choice, of polynomial bit length, on the current composite. A quarter-exponent expected update cost on its matched-height seed law would suffice. Try all dyadic heights up to \(\sqrt N\), verify every proposed gcd, and bound per-height work by a sufficiently large constant times the certified matched-height mean, including seed generation. Markov's inequality charges less than half the remaining matched success to a timeout. Each new pass uses fresh seeds and sampler tapes conditional on the current input, so a constant expected number of passes suffices. Direct primality tests and recursion on proper splits cost at most \(O(\log(2N))\) splits. On balanced inputs one can use the near range instead, increasing the cap and number of passes by the inverse success bound if needed. Generating the nonzero seed and returning its original row alone does not perform the required distributional update.
