# Updating the spatial Fourier frequency at a factored angular offset

Let \(N\ge3\), \(H\ge1\) be integers, fix \(k\in\mathbb Z\) with \(|k|\le H/2\), and supply the full factorization of \(m=|N-k|>0\). An exact spatial frequency \(h\) conditional on this angular label can be drawn in expected bit time polynomial in the input bit lengths. This holds separately for every supplied factorization, at every height, including integers \(m\) with more than polynomially many divisors. The sampler also returns the factorization of \(h\).

Write \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\) and \(\operatorname{sinc}(x)=\sin(\pi x)/(\pi x)\) with value one at zero. The target on \(h\ge1\) has weights \(W(h/H)^2 c_h(m)^2\operatorname{sinc}^2(k/h)/H^2\) and total mass \(Z\). Earlier sampling at a known offset used an asymmetrically sized prime and a small cofactor. The construction below uses the nonnegative divisor expansion from the angular update and a dynamic program for the opposite conditional law. [Original joint power](joint-angular-and-spatial-fourier-power-sampling.md) · [Asymmetric factored offsets](asymmetric-neighbor-energy-and-prime-labels.md) · [Nonnegative Ramanujan expansion](angular-congruence-conditioned-on-a-factored-row.md)

## Positive branches and their mass

The prime-power identity \(c_{p^e}(x)^2=p^{2e-2}(\mathbf1_{p^{e-1}\mid x}+p(p-2)\mathbf1_{p^e\mid x})\) gives the divisor expansion
\[
 c_h(m)^2=\sum_{\substack{aj=h\\a\mid m}}a^2\mu(j)^2\rho_a(j),\qquad
 \rho_a(j)=\prod_{\substack{r\mid a,\ r\ {\rm prime}\\r\nmid j}}(1-2/r).
\]
Taking the upper exponent \(p^e\) in \(a\) contributes \(p^{2e}(1-2/p)\). Taking the lower exponent \(p^{e-1}\) puts one \(p\) into \(j\). The expansion includes all contributing representations of \(h\). For fixed \(a\mid m\) write \(v=a/H\) and let \(z(a,j)\) be the unnormalized weight
\[
       v^2\mu(j)^2\rho_a(j)W(vj)^2\operatorname{sinc}^2(k/(aj)).
\]
Define \(z_a=\sum_{j\ge1}z(a,j)\), so \(\sum_{a\mid m}z_a=Z\).

For even squarefree \(j\), \(\rho_a(j)\gg(1+\log(2m))^{-2}\). Indeed the prime 2 is absent from the product, and the \(i\)-th of the remaining distinct primes is at least \(i+2\). The product of \(i/(i+2)\) for \(1\le i\le t\) is \(2/((t+1)(t+2))\).

The following two lower bounds will pay for all ordinary proposal branches.

* For \(v\le2\), put \(J=\lceil1/v\rceil\). There are \(\gg J\) even squarefree integers \(j\) in \([J,16J]\). To see this write \(j=2u\). The interval \([J/2,8J]\) contains at least \(15J/4-1\) odd integers. Among positive integers up to \(8J\) the total divisible by the square of any odd prime is at most \(8J\sum_{i\ge1}(2i+1)^{-2}\le2J\), using \((2i+1)^2\ge4i(i+1)\). These choices have \(1\le vj\le48\), so \(W(vj)\) is bounded below and \(|k|/(aj)\le1/2\). We get \(z_a\gg v/(1+\log(2m))^2\). For \(a=1\) there is no product loss, giving \(z_1\gg1/H\).
* For \(v\ge1/2\), let \(j_0=1\) for odd \(a\) and \(j_0=2\) for even \(a\). For \(v\ge 3/4\) the single term at \(j_0\) gives
\[
 z_a\gg v^3\exp(-2\pi j_0v)/(1+\log(2m))^2 .
\]
Indeed \(\rho_a(j_0)\) has no factor at 2, \(W(x)^2=(x+2+x^{-1})e^{-2\pi(x+1/x)}\gg x e^{-2\pi x}\) for \(x\ge3/4\), and \(|k|/(aj_0)\le2/3\). Also \(z(a,j)=0\) when \(j<j_0\).

## Choosing a divisor with polynomially many groups

Put \(n=\lceil\log_2(2mH(1+|k|))\rceil+2\), \(L=16n\), and \(D=256nL\). For each prime power choice \(r^e\) in a divisor, compute the integer \(g(r^e)=\lfloor D\log_2(r^e)\rfloor\) from the bit length of \((r^e)^D\). A dynamic program over the prime factors of \(m\) counts all exponent choices by their total score \(\sum_r g(r^{e_r})\) and the parity of their product. At each prime add one transition for each allowed exponent, including zero. There are \(O(Dn)\) possible scores, and the counts are at most \(m\). Backtracking using the predecessor counts samples a uniform divisor conditional on the group. Backtracking any occupied path also gives one representative \(a_*\) per group.

For every member \(a\) of that group put \(w=a_*/H\). The values \(v=a/H\) and \(w\) have ratio in either direction at most \(2^{n/D}\le1+1/(128L)\), since the sum of the errors from the floors is at most the number of prime factors counted. All score calculations, counts, and representatives take polynomial bit work in \(n\).

Each group will receive a positive rational weight \(E\) per divisor. Choose a group proportionally to its count times \(E\), then choose a uniform member \(a\) as above. Draw \(j\) from its proposed distribution \(\nu_a\) below. Accept with probability \(z(a,j)/(E\nu_a(j))\), starting over on rejection. Thus a pair \((a,j)\) has one-trial accepted mass \(z(a,j)/\sum_{a\mid m}E(a)\). Returning \(h=aj\) adds the positive branches exactly.

## Envelopes for \(j\) and the retry cost

Draw geometric variables \(t\ge0\) with probabilities \(2^{-t-1}\).

1. **Groups with \(w\le1\).** Use \(B=\lceil1/v\rceil\); given \(t\), draw a uniform factored integer \(tB<j\le(t+1)B\). Use \(E=48w\). Here \(W(x)^2\le4e^{-x}\) and \(vj\ge t\). Hence \(z(a,j)/\nu_a(j)\le8Bv^2\le48w\), using \(v\le2\) and the closeness of \(v,w\). The small-\(v\) lower bound shows \(E\ll(1+\log(2m))^2 z_a\).
2. **Groups with \(1<w\le L\).** Propose \(j=j_0+t\), determined by the parity of the group. Take \(E=512w^3 U\) where \(e^{-2\pi j_0w}\le U\le2e^{-2\pi j_0w}\) is rational. A dyadic approximation with \(32L+O(1)\) absolute bits suffices. Here \(v>0.9\), \(|v-w|\le1/128\), and \(W(x)^2\le9x e^{-2\pi x}\) for \(x\ge0.9\). Since \((j_0+t)e^{-2\pi v t}\le2\cdot2^{-t}\), we have \(z(a,j)/\nu_a(j)\le36v^3e^{-2\pi j_0v}\le E\). The single-term lower bound gives \(E\ll(1+\log(2m))^2z_a\).
3. **Groups with \(w>L\).** Propose \(j=j_0+t\) as in the second case, with \(E=1/(mH)\). Here \(v\ge L/2\), so \(36v^3e^{-2\pi j_0v}\le36 e^{-3v}\le2^{-n}\le E\). The combined weight of all these proposals is at most \(\tau(m)/(mH)\le1/H\). The \(a=1\) branch of the actual law pays for them, however small their acceptance probability.

It follows that \(\sum_{a\mid m}E(a)\ll(1+\log(2m))^2 Z\), a bound valid for every supplied factored \(m\). The same proposal works for arbitrary \(k\) with \(m>0\), with expected retries \(\sum E/Z\) whenever \(Z>0\). The uniform logarithmic retry bound uses the central-label assumption or a separate lower bound for \(Z\).

The first interval draw uses a uniform factored integer up to \((t+1)B\) and rejects values at most \(tB\). Its expected number of calls is \(t+1\). In the other two cases \(j\le t+2\) can even be factored by trial division. The factorization of \(a\) is already supplied by the backward draw, so \(\mu(j)^2\), \(\rho_a(j)\), and the factorization of \(h\) are available. Finite rational sampling costs polynomially many bits. To implement the real acceptance probability, compare a uniform binary real with certified approximations at increasing precision \(s\). Conditional on a proposal, the probability of ambiguity is \(O(2^{-s})\). The envelope and \(\nu_a(j)\) cost polynomially many guard bits in \(n,t\). The sine argument reduces exactly modulo its period and its removable zero is tested by integer arithmetic. At very large \(vj\) a certified exponential upper bound already decides the requested absolute precision. Consequently each trial has polynomial expected bit cost over \(t\), the factored-integer draws, and the real comparison. Independent retries cost their mean per-trial work divided by the acceptance probability. [Factored-integer algorithm used for the interval](https://mit6875.github.io/FA23HANDOUTS/adam-kalai-generating-factored-numbers.pdf)

For \(k=0\) the required factorization is that of \(N\). For a previously generated neighboring record with \(k\ne0\), repeated use with fresh randomness gives independent spatial draws conditional on that \(k\). Selecting only the records whose factorizations were available can change the distribution of \(k\). This operation alone gives no mixing or factor-success bound for an alternating sequence of the two conditional updates.
