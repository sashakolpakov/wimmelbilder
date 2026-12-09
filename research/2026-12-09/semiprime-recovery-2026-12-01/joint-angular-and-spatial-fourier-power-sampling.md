# Exact classical sampling of the two Fourier labels

Given an integer \(N\ge3\) and a positive integer height \(H\), there is a classical randomized algorithm that returns a positive spatial frequency \(h\) and a signed angular frequency \(k\) with exactly the joint Fourier-power distribution of the [primitive angular reading](primitive-angular-readings-and-the-factor-coefficient.md). It uses expected bit work polynomial in \(\log(2N)\) and \(\log(2H)\). It also supplies the factorization of the chosen \(h\). All the necessary inputs are public.

For \(N=pq\), \(p<q<2p\) prime and \(H=\lceil\sqrt N\rceil\), the useful slice \(k=0\) has probability \(\Theta(1/H)\). Given this slice, \(\gcd(h,N)\) gives a proper factor with probability \(1-O(1/H)\). Accepting all labels with \(0<|k|\le K\le p/2\) adds only \(\Theta(K/H^3)\) proper-factor probability **per original draw**, for integer \(K\ge1\). These rates refer to the spatial gcd readout.

## The row marginal

Write \(e(t)=\exp(2\pi i t)\), \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\), \(A_h=(h/H)W(h/H)\), and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. For \(h\ge1\) and \(k\in\mathbb Z\) the unnormalized joint power is
\[
 w_{h,k}=H^{-2}W(h/H)^2 c_h(N-k)^2\operatorname{sinc}^2(k/h).
\tag{1}
\]
Here \(c_h\) is the Ramanujan sum. This is the squared modulus of the Fourier coefficient obtained by integrating on the \(h\) constant angular cells of the spatial row. Parseval in the angular variable gives \(\sum_k w_{h,k}=A_h^2\varphi(h)/h\), because the row has modulus \(A_h\) on exactly \(\varphi(h)\) of those cells. [Cell integral and both label conventions](nearby-factored-products-for-the-primitive-angular-spectrum.md)

The total power \(\mathcal T=\sum_h A_h^2\varphi(h)/h\) is \(\Theta(H)\). For the upper bound \(A_h^2\le C\exp(-h/H)\). For the lower bound \(A_h^2\) is bounded below on \(H\le h\le2H\) and
\[
  \sum_{H\le h\le2H}\frac{\varphi(h)}h=H/\zeta(2)+O(\log(2H)).
\]
This follows by summing \(\varphi(h)/h=\sum_{a\mid h}\mu(a)/a\). The finitely many small heights also give positive total power.

Draw \(B\ge0\) with probability \(2^{-B-1}\). Draw a uniform factored integer \(h\) in \(BH<h\le(B+1)H\) by using Kalai's sampler up to \((B+1)H\) and rejecting the first \(BH\) integers. This needs \(B+1\) calls in expectation at a supplied \(B\). Keep \(h\) with probability \(2^B A_h^2\varphi(h)/(C h)\), for a fixed sufficiently large absolute \(C\). This probability is at most one by the exponential upper bound. Its joint proposal and acceptance mass is \(A_h^2\varphi(h)/(2CHh)\), giving the exact row marginal with constant expected proposals. The product formula for \(\varphi(h)\) uses the sampled factorization. [Kalai's uniform factored-integer algorithm](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

## Conditional generation of the angular label

First generate \(y=N-k\bmod h\). For each prime power \(r^a\parallel h\) independently, choose \(y=0\bmod r^a\) with probability \(1-1/r\). In the complementary case take \(y=r^{a-1}u\bmod r^a\), where \(u\) is uniform on \(1,\ldots,r-1\). Combine by the Chinese remainder theorem. At \(h=1\) there is one empty residue. The probability of the resulting residue is \(c_h(y)^2/(h\varphi(h))\). Indeed the prime-power Ramanujan sum takes values \(\varphi(r^a),-r^{a-1},0\) according to these divisibility cases. Both its square and the normalization multiply over prime powers.

Take the centered representative \(r_0\) of \(N-y\bmod h\) with any fixed tie rule and put \(\alpha=r_0/h\). Choose the lift \(k=r_0+th\) with probability \(\operatorname{sinc}^2(t+\alpha)\), \(t\in\mathbb Z\). These weights sum to one by Parseval applied to \(e(\alpha x)\) on the unit interval. Their product with the residue law is exactly (1) divided by the row marginal. When \(\alpha=0\) return \(t=0\).

For the general lift use a proposal with \(q_0=1/2\). Otherwise choose \(b\ge0\) with probabilities \(2^{-b-1}\), a fair sign, and a uniform integer magnitude in \([2^b,2^{b+1}-1]\). This gives \(q_t=2^{-2b-3}\) on those two shells. For \(t\ne0\), the inequality \(|t+\alpha|\ge |t|/2\) gives \(\operatorname{sinc}^2(t+\alpha)\le4/(\pi^2t^2)\le8q_t\). Rejection with probability of acceptance \(\operatorname{sinc}^2(t+\alpha)/(8q_t)\) therefore costs eight proposals on average, uniformly in the residue. The same envelope covers \(t=0\).

For both stages the real acceptance probabilities can be compared exactly with independent uniform random bits. Compute nested enclosures with error \(O(2^{-j})\) at precision stage \(j\). Agreement to the current precision leaves probability \(O(2^{-j})\) of needing finer bits, conditional on the proposal. Exponentials and trigonometric values at the written rational arguments take polynomial bit work in \(\log(2N),\log(2H),B,b,j\), including the envelope rescalings. In particular the sine of \(\pi(t+\alpha)\) only needs the fractional phase and a sign. The geometric variables \(B,b\) have finite moments of every fixed order. This proves the expected bit bound, including the random length required to write \(k\). The algorithm never sums a numerical interval of length \(H\).

## The cost of selecting a factor-revealing label

Fix the balanced semiprime and height in the statement. The \(k=0\) slice has unnormalized power \(Z_0=\Theta(1)\). One lower witness is \(h=p\), where \(c_p(N)=p-1\) and \(p/H\) lies in a fixed compact subset of \((0,\infty)\). For the upper bound group \(h\) by \(a=(h,N)\in\{1,p,q,N\}\), use \(|c_h(N)|\le a\), then sum over all multiples of \(a\). For \(a=1\) this gives \(O(1/H)\). For \(a=p,q\) it gives \(O(1)\) each by exponential decay, and for \(a=N\) it is exponentially small in \(N/H\). The two improper gcds carry only \(O(1/H)\) unnormalized mass. Dividing first by \(\mathcal T\) and then by \(Z_0\) proves the stated occurrence and conditional success probabilities. [Balanced-height zero-mode estimate](asymmetric-neighbor-energy-and-prime-labels.md)

For \(0<|k|\le p/2\) the integer \(N-k\) is coprime to both \(p\) and \(q\). At \(h=rj\) with \(r\in\{p,q\}\) this gives \(|c_h(N-k)|\le(h,N-k)\le j\). The total \(w_{h,k}\) on those multiples at each such \(k\) is \(O(H^{-2})\), using \(\sum_{j\ge1}j^2W(rj/H)^2=O(1)\). For the matching lower bound use just \(h=p\), since \(c_p(N-k)=-1\) and \(|\operatorname{sinc}(k/p)|\ge2/\pi\). Summing over the \(2K\) signed labels and dividing by \(\mathcal T\) gives \(\Theta(K/H^3)\).

Even accepting every angular label gives total spatial proper-gcd probability \(\Theta(1/H)\). Indeed the row marginal already bounds the mass of all multiples of \(p\) or \(q\) by \(O(1/\mathcal T)\), and the single row \(h=p\) gives the matching lower bound. Independent repetitions with direct spatial gcd readout thus take \(\Theta(\sqrt N)\) draws on balanced inputs. Efficiently obtaining the conditional \(k=0\) draw from \(N\), or recovering its factor information by a different use of the labels, remains open.

## How the bound changes with the factor ratio

Let \(p<q\) be any two primes, \(N=pq\). At every public height \(H\), the probability of a proper spatial gcd is \(O(1/p)\). Indeed for either prime \(r\) the row mass on its multiples is at most
\[
    C\sum_{j\ge1} e^{-rj/H}
       = C/(e^{r/H}-1)\le CH/r .
\]
Divide by \(\mathcal T\gg H\). The estimate also holds conditionally when a new height is chosen from previous observations and a fresh draw is made there. In \(T\) such draws the probability of finding a proper divisor as one of the spatial gcds is at most \(O(T/p)\). This statement concerns the indicated readout only.

The bound is sharp at the dyadic height \(H\le p<2H\). Already \((h,k)=(p,0)\) has unnormalized power bounded below, hence probability \(\gg1/p\). In that band the conditional law given \(k=0\) succeeds with probability \(1-O(1/p)\) as \(p\) grows. To see this, the improper gcds are the coprime rows, of total zero-mode power \(O(1/H)\), and the multiples of \(N\), of power \(O(e^{-cN/H})\). Divide their sum by the zero-mode power at \(p\) alone. The public list of powers of two up to \(\sqrt N\) includes the indicated height independent of the factor ratio.

## Taking the gcd of the angular label as well

For the same semiprime, testing both \(\gcd(h,N)\) and \(\gcd(k,N)\) has proper-factor probability at most \(N^{o(1)}/p\) at any height \(1\le H\le N^2\). At the matched dyadic height the spatial test supplies the lower bound \(\gg1/p\). The angular test can also succeed on its own while the spatial gcd is one.

To prove the upper bound let \(Z_k=\sum_h w_{h,k}\). For \(k\ne0,N\), group by \(a=(h,|N-k|)\) and use the two bounds \(1\) and \(h^2/k^2\) on \(\operatorname{sinc}^2(k/h)\). For each \(b=0,2\) we have
\[
 \sup_{v>0}v^2\sum_{j\ge1}(vj)^b W(vj)^2<\infty .
\]
For \(v\le1\) the sum is \(O(1/v)\) by exponential decay and for \(v>1\) it decays exponentially. Putting \(v=a/H\) in the bound for each divisor gives
\[
 Z_k\ll\tau(|N-k|)\min(1,H^2/k^2).
\]
In the range \(0<|k|\le N^4\), \(k\ne N\), the divisor bound \(\tau(|N-k|)\le N^{o(1)}\) holds uniformly. For \(r=p,q\), summing the displayed minimum over all nonzero multiples of \(r\) costs \(O(H/r)\), by splitting at \(|k|=H\). Divide by \(\mathcal T\gg H\). The excluded labels \(0,N\) give angular gcd \(N\).

The whole probability outside that range is \(O(H/N^4)\). In fact for any \(X>0\), the squared sinc lift gives \(\Pr(|k|>X\mid h)\ll\min(1,h/X)\), by summing an inverse-square tail uniformly in the centered residue when \(X\ge2h\). The row marginal gives \(\mathbb E h=O(H)\). Thus for \(X=N^4\) this tail is \(O(N^{-2})\) in the stated height range. Together with the spatial bound this proves the two-label estimate. It also bounds the yield per fresh draw after any history-dependent choice of such a height.

For an explicit angular hit on balanced odd \(p<q<2p\), take \(k=p\) and \(h=2(q-1)\). Then \((h,N)=1\), as \(q-1\) is even and strictly between \(p\) and \(2p\). Write \(q-1=2^a u\), \(u\) odd. The prime-power formula gives \(c_h(p(q-1))=-2^a\varphi(u)=-2\varphi(q-1)\). At \(H=\lceil\sqrt N\rceil\), \(W(h/H)\) is bounded below and \(0<k/h\le1/2\). This single outcome has probability \(\gg1/[p(1+\log N)^2]\), using \(\varphi(q-1)/(q-1)\ge1/(1+\log_2(q-1))\). Consequently the probability of a factor from the angular gcd alone with unit spatial index is \(N^{-1/2+o(1)}\) at the balanced height. These estimates leave open decoding functions of several readings.
