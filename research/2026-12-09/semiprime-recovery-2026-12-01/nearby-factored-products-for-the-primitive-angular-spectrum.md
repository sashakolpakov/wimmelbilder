# Sampling nearby factored integers and their angular Fourier coefficients

Fix a sufficiently large integer \(N\), put \(H=\lceil\sqrt N\rceil\), and use \(e(x)=\exp(2\pi i x)\). A classical randomized procedure samples a signed nonzero integer \(k\) with \(|k|\le 3H/8\), the complete factorization of \(N-k\), and a prime spatial frequency where the angular mode \(k\) has a coefficient of absolute size bounded below by a positive constant. Its expected bit work is polynomial in \(\log N\). There are \(\gg H/\log H\) distinct possible offsets for **each fixed input**. Given a sample, we can also evaluate its entire spatial waveform at any specified rational label, to additive error \(\epsilon\), at polynomial expected cost in the input length and \(1/\epsilon\).

For a balanced semiprime the target is angular mode zero. At each of its two prime spatial frequencies, *every* nonzero angular mode has coefficient \(O(1/H)\). We give the exact coefficient and two resulting bounds on linear reconstruction. The two coordinates, angular \(k\) and spatial \(h\), have distinct roles in these statements.

## Sampling and the exact law

1. Draw an integer \(d\) uniformly from \([H,3H]\) with its prime factorization. Draw a uniform factored integer up to \(3H\) and reject the complement of the interval. This takes expected polynomial bit work. [Kalai, *Generating Random Factored Numbers, Easily*](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)
2. Put \(\ell=\operatorname{round}(N/d)\). Require that \(\ell\) be a prime in \([H/2,3H/4]\) and that \(d=\operatorname{round}(N/\ell)\). Use a fixed tie convention and exact integer arithmetic. Primality testing has polynomial bit cost.
3. Put \(k=N-d\ell\). If \(k=0\), then \(\ell\) is a proper divisor of \(N\). For the law on nonzero modes, discard this case and repeat. On acceptance, multiplication of the supplied factorization by \(\ell\) gives the full factorization of \(N-k\).

For each prime \(\ell\) in the interval the nearest integer \(d=\operatorname{round}(N/\ell)\) lies in \([H,3H]\) for all sufficiently large \(N\), and \(d>\ell\). Thus
\[
 \left|N/d-\ell\right|=\frac{\ell}{d}\left|N/\ell-d\right|<\tfrac12.
\]
This proves both that \(d\) passes the tests and that distinct primes yield distinct proposals. Odd \(\ell\) precludes a tie in rounding \(N/\ell\). The accepted prime is exactly uniform on the primes in that interval which do not divide \(N\). There are \(\asymp H/\log H\) such primes by the prime number theorem, with at most two removed since \((H/2)^3>N\). A raw proposal therefore succeeds with probability \(\asymp1/\log H\). Independence of successive proposals gives polynomial expected bit work including rejected draws. [Prime number theorem](https://dlmf.nist.gov/27.11)

We have \(|k|\le\ell/2\). A given \(N-k\le N+3H/8\) has at most two distinct prime factors of size at least \(H/2\) for sufficiently large \(N\). This gives the claimed support size and the pointwise atom bound \(O(\log H/H)\). If uniformity on the *distinct offsets* is desired, use the factorization of \(N-k\) to count its prime divisors \(\ell'\) that reproduce this record's offset under both rounding tests. Accept with probability the reciprocal of this count, either \(1\) or \(1/2\). Conditioning on this second acceptance gives the uniform law on the support.

## The coefficient that each sample supplies

Use the primitive angular reading
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)},\qquad
 P(u,z)=\sum_{h\ge1}(h/H)W(h/H)e(hz+\lfloor hu\rfloor N/h)
                      \mathbf1_{(\lfloor hu\rfloor,h)=1}.
\]
Let \(F_k(z)=\int_0^1P(u,z)e(-ku)\,du\) and let \([F_k]_h\) denote its coefficient at spatial frequency \(h\). Write
\[
 b_k(h)=e(-k/(2h))\,\frac{\sin(\pi k/h)}{\pi k/h},\qquad b_0(h)=1.
\]
Integrating on each constant step \([n/h,(n+1)/h)\) gives
\[
 [F_k]_h=\frac{W(h/H)}{H}\,b_k(h)c_h(N-k),\qquad
 c_h(m)=\sum_{a\mid(h,m)}a\mu(h/a).
 \tag{1}
\]
Absolute convergence permits the termwise integration. The divisor formula follows by expanding the coprimality indicator in the sum over numerators. [Angular reading and the zero mode](primitive-angular-readings-and-the-factor-coefficient.md) [Ramanujan sums](https://dlmf.nist.gov/27.10)

At the supplied prime \(h=\ell\), the Ramanujan sum is \(\ell-1\) and \(|b_k(\ell)|\ge 2/\pi\). Hence every sampled offset has an explicit witness for
\[
 |[F_k]_\ell|\ \ge\ \frac{\ell-1}{H}\,\frac2\pi
       \min_{1/2\le x\le3/4}W(x)\ \gg 1.
\]
Parseval in \(z\) and the support size give \(\sum_{k\ {\rm in\ support}}\|F_k\|_2^2\gg H/\log H\). The whole angular and spatial squared norm is \(O(H)\) by summing \((h/H)^2 W(h/H)^2\) over \(h\). The sampled family therefore accounts for at least a constant times \(1/\log H\) of the total energy. Generating one record exposes one of those modes.

## Evaluating a sampled mode at a prescribed label

Set \(m=N-k\). Enumerate its \(D=\tau(m)\) divisors from the factorization. From (1),
\[
 F_k(z)=\sum_{a\mid m}\frac aH\sum_{j\ge1}
        \mu(j)W(aj/H)b_k(aj)e(ajz).
 \tag{2}
\]
Fix \(0<\epsilon,\delta<1/2\). Take \(R=C\log(2D/\epsilon)\) with sufficiently large absolute \(C\). For \(v=a/H\) truncate at \(M=\lfloor R/v\rfloor\). The discarded tail of each divisor sum is \(O(e^{-cR})\) uniformly in \(v\). Indeed \(W(x)\ll e^{-2x}\) for \(x\ge1\), and at \(vj>R\) the remaining bound after extracting \(e^{-R}\) is \(v\sum_{j\ge1}e^{-vj}=v/(e^v-1)\le1\). Choose \(C\) so the combined tail is at most \(\epsilon/4\).

If \(M>0\), draw \(j\) uniformly from \([1,M]\) with its factorization. Multiply the summand in (2), including \(v\), by \(M\). Its modulus is at most \(R\sup W\) and its expectation is exactly the truncated divisor sum. Hoeffding's inequality applied to its real and imaginary parts gives additive error \(\epsilon/(2D)\) for each divisor with joint failure probability at most \(\delta\), using \(O(R^2 D^2\epsilon^{-2}\log(4D/\delta))\) samples per divisor with an absolute constant. For \(M=0\) the truncated sum is empty. The integer phases reduce modulo their periods using exact rational arithmetic. Since \(aj/H\le R\) and \(H/(aj)\le H\), evaluating \(W\) and the sinc factor to the required absolute error has polynomial bit cost in \(\log N,\log(D/\epsilon)\), and the bit length of \(z\). Exponentially small real exponentials may be truncated at the requested absolute precision. Reserve \(\epsilon/4\) for rounding over all divisors. This proves the stated accuracy conditional on each returned record and label.

The work so far is polynomial in \(D,\log N,\epsilon^{-1},\log(1/\delta)\) and the label length. For every fixed integer \(b\ge1\), \(D^b\le 2^b\tau(d)^b\). For a uniform proposed \(d\), \(\mathbb E\tau(d)^b\ll_b(1+\log H)^{2^b-1}\). To see this, use \(\tau(d)^b\le\tau_{2^b}(d)\) prime by prime. At exponent \(a\), a tuple of \(b\) divisor exponents is recovered from the counts, over levels \(1,\ldots,a\), of each of the \(2^b\) subsets of coordinates that reach the level. The counts sum to \(a\). Finally \(\sum_{d\le X}\tau_t(d)\le X(1+\log X)^{t-1}\) by summing over the first \(t-1\) factors. Conditioning on acceptance costs \(O(\log H)\) in each moment, and the optional correction for duplicate offsets costs at most another factor of two. This proves the expected polynomial bit bound for (2), including acquisition of the record.

## Response at the two true factors

Let \(N=pq\), with primes \(p<q<2p\), and take \(r=p\) or \(q\). At that spatial frequency the angular function is exactly
\[
 A_r\,\mathbf1_{[1/r,1)}(u),\qquad A_r=(r/H)W(r/H).
\]
Here the phase is one because \(r\mid N\), and precisely the zero numerator fails the primitive gate. Its mean is \(A_r(1-1/r)\asymp1\), while for every \(k\ne0\)
\[
 [F_k]_r=-A_r\int_0^{1/r}e(-ku)\,du,\qquad
 |[F_k]_r|\le A_r/r,\qquad
 \sum_{k\ne0}|[F_k]_r|^2=A_r^2(1/r-1/r^2).
 \tag{3}
\]
If a scalar linear combination \(\sum_{k\ne0}t_kF_k(z)\) attains even half the modulus of the target coefficient at \(r\), (3) gives
\[
 \sum|t_k|\ge(r-1)/2,\qquad
 \big(\sum|t_k|^2\big)^{1/2}\ge\sqrt{r-1}/2 .
\]
The two inequalities apply whenever the respective coefficient norm is finite, with weights independent of the spatial label \(z\). They also apply to any realized selection of modes. The first bound requires amplification on the order of \(\sqrt N\) even if many of the sampled \(k\)'s lie very close to zero. It constrains linear reconstruction from nonzero modes. Whether other uses of labeled readings can acquire the zero mode at the desired cost remains open.
