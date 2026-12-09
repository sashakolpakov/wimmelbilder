# A factor-revealing reading at the public angular label \(2N\)

Let \(N=pq\) with distinct odd primes \(p<q<2p\), \(3\nmid N\), and take the public height \(H=\lceil\sqrt N\rceil\). Write \(Z_k=\sum_{h\ge1}w_{h,k}\) for the unnormalized angular mass. In the spatial law conditional on \(k=2N\),
\[
                \Pr(1<(h,N)<N)\ge 1-O(1/H).
\]
At this height the law conditional on \(k=N\) has an exact classical sampler taking a bounded expected number of factored row proposals. There is an exact rejection step from \(k=N\) to \(k=2N\). Its acceptance probability is \(\Theta(1/H)\). These statements distinguish the information carried by the target label from the cost of this particular implementation. Trial division through three handles the excluded small divisors.

## The target and proposal masses

Use \(A(x)=\sqrt{x}(1+x)e^{-\pi(x+1/x)}\). The two row weights are
\[
 w_{h,N}=\frac{A(h/H)^2\varphi(h)^2}{\pi^2N^2}\sin^2(\pi N/h),
 \qquad
 w_{h,2N}=\frac{A(h/H)^2c_h(N)^2}{4\pi^2N^2}\sin^2(2\pi N/h).
\]
At \(h=3p\), the Ramanujan sum is \(-(p-1)\), and the squared sine in the second expression is \(3/4\). Here \(3p/H\) is bounded above and below by positive absolute constants. Thus this single proper-gcd row has weight \(\gg H^2/N^2\). Rows coprime to \(N\) satisfy \(|c_h(N)|\le1\); their total weight is \(O(H/N^2)\). For multiples of \(N\), the bound \(|c_h(N)|\le h\) and the exponential decay of \(A(h/H)\), starting at \(h/H\asymp H\), give \(o(H/N^2)\). Division proves the success bound. For an upper bound on \(Z_{2N}\), the rows \(p\mid h\) or \(q\mid h\) contribute at most \(O(H^2/N^2)\): for \(u=p,q\) substitute \(h=uj\), use \(|c_h|\le h\), and sum \(j^2 A(uj/H)^2\). In particular \(Z_{2N}\asymp H^2/N^2\). [Original joint weights](joint-angular-and-spatial-fourier-power-sampling.md)

At \(k=N\), \(\varphi(h)\le h\) gives \(Z_N\ll H^3/N^2\). To obtain the matching lower bound, consider \(2H\le h\le3H\) for sufficiently large \(N\). The phases \(N/h,N/(h+1)\) differ by \(N/(h(h+1))\), between \(1/12\) and \(1/4\) on consecutive pairs in this interval. Two consecutive phases therefore cannot both have distance less than \(1/30\) from the integers. At least \(H/2-O(1)\) rows have squared sine bounded below.

On that same interval \(\sum h/\varphi(h)\ll H\). Indeed \(h/\varphi(h)=\sum_{d\mid h}\mu(d)^2/\varphi(d)\). Enlarging to all \(h\le3H\) and counting multiples bounds the sum by \(3H\prod_\ell(1+1/(\ell(\ell-1)))=O(H)\), over primes \(\ell\). By discarding at most \(H/4\) rows we can ensure that \(\varphi(h)/h\) exceeds a fixed positive constant on the rest. The intersection supplies \(\gg H\) rows of weight \(\gg H^2/N^2\). Hence \(Z_N\asymp H^3/N^2\).

## Exact sampling and the remaining cost

Propose a factored row \(h\) in \(iH<h\le(i+1)H\), uniform in its block, where \(i\ge0\) has probability \(2^{-i-1}\). Kalai's algorithm samples a factored integer uniformly up to \((i+1)H\); rejection to the block costs \(i+1\) calls in expectation. The point mass is \(\nu(h)=2^{-i-1}/H\). For an explicit envelope use \(x^2 A(x)^2\le4e^{-3x}\), from the displayed profile (for \(x\ge1\), use \(4x^5e^{-3x}\le4\) and \(2\pi-3>3\)). Since \(i\le h/H\), this gives \(w_{h,N}/\nu(h)\le 8H^3/N^2\). The lower bound for \(Z_N\) pays the rejection with bounded mean proposal count. The totient is read from the proposed factorization and the rational phase is reduced by integer division. Comparing certified enclosures to fresh uniform binary digits costs expected polynomially many bit operations in \(\log(2N)\), including the geometric block indices. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

For a draw at \(k=N\), keep it with probability
\[
                     \left(\frac{c_h(N)}{\varphi(h)}\right)^2
                                      \cos^2(\pi N/h).
\]
This is at most one, and the double-angle identity makes it the exact target-to-proposal weight ratio on the proposal support. Every zero of the proposal is also a zero of the target. Compute \(c_h(N)\) from the known primes of \(h\), for instance by \(\mu(e)\varphi(h)/\varphi(e)\) with \(e=h/(h,N)\). The acceptance rate is \(Z_{2N}/Z_N=\Theta(1/H)\). Thus balanced inputs have a specific, public, nonzero factor-revealing angular label. Sampling the indicated target by this rejection method costs \(\Theta(\sqrt N)\) expected outer draws; the proof gives no lower bound on a different implementation.

On this class of inputs an efficient sampler even within total variation \(1/4\) of the \(2N\) law would factor \(N\) with constant probability per call, by the verified gcd test above. Conversely, given the factors of \(N\), the all-frequency spatial sampler can generate the exact \(2N\) law in polynomial expected bit work: its required offset is \(|N-2N|=N\), with just four divisors. This gives reductions in both directions and identifies a single distribution whose efficient classical acquisition would suffice on the balanced branch. [Exact fixed-frequency sampler](high-angular-spatial-refresh-from-factored-offsets.md)
