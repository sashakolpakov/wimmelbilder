# Laurent tests of replicas with the common low revealed

Let \(n>1\) be odd, \(m,s\ge1\), and \(e_N(x)=\exp(2\pi i x/N)\). For \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}e_{n^2}(\sigma v)\), give a unit \(u\in[0,n)\) and \(2s\) digits \(J_j\bmod n\) joint weight \(\prod_{j=1}^{2s}|F_n(u+nJ_j)|^{2m}\), normalized over all records. Put
\[
 W_i=2(J_{2i-1}-J_{2i}),\qquad Y=u^2,\qquad \Delta_i=uW_i\pmod n .
\]
Here \(Y\) is a unit on every record, so its negative powers are defined. The ordinary polynomial result concerns tests of quadratic observables at this same low. [Approximate polynomial tests of replicas at one common low](approximate-polynomial-tests-of-replicas-at-one-common-low.md)

**Theorem.** Reveal the entire \(u\). On the same record answer a tree of at most \(d\) successive interval queries of the form \([\beta+aH(Y,\Delta)]_n\in I\). Each \(H\) is an integer combination of monomials \(Y^j\Delta^\alpha\) with \(j\in\mathbb Z\), \(\alpha\in\mathbb Z_{\ge0}^s\), and \(|j|+|\alpha|\le b\), where \(|\alpha|=\sum_i\alpha_i\) and \(b\ge1\). Fix an independent policy tape. On each answer path the symbolic polynomial and integer stride \(a\) are fixed independently of \(u\). The offset \(\beta\) and both endpoints of the cyclic interval may be arbitrary functions of the revealed \(u\) and earlier answers.

For any supplied rational \(0<\epsilon\le1\), there is a sampler whose **joint law of the full low and the transcript** is within \(\epsilon\) in total variation of the true experiment. The low marginal is exact. For fixed \(s,d\), the expected bit work is polynomial in numerical \(b,m,1/\epsilon\), in \(L=\lceil\log_2(2n)\rceil\), and in the written input lengths, plus the cost of the policy and query evaluations.

## One surrogate record

Let \(B=1+\lceil2\sqrt m\rceil\). Use the integer cutoff
\[
 T=\max\left\{2m,4b+1,\left\lceil
       \big[8b\,2^d(1+2L)^d B^s/\epsilon\big]^2
       \right\rceil\right\}.
\]
Remove and factor the whole powers of bases \(p\le T\) by trial division. On these known powers use the exact local draws of the globally normalized record, including the row-sum power \(2s\). On the remaining modulus draw a uniform unit low and \(s\) independent uniform residues for the \(W_i\). Combine the coordinates by CRT, reveal \(u\), and use this one record for every answer. Modular inversion suffices to evaluate \(Y^{-1}\). The exact small-component draws and their precision bounds give the stated work with \(O(T)\) trial divisors. [Common-low construction and costs](approximate-quadratic-tests-of-replicas-at-one-common-low.md#constructing-the-record)

For every untouched \(D=p^e\parallel n\), the true local low is also uniform on units. Conditional on it the true \(W_i\) are independent with density \(f_D(P^{-1}W_i)\) relative to uniform, where \(P=n/D\) and
\[
 f_D(x)=\sum_{t=-m}^{m} h_t^2 e_D(tx),\qquad
 h_t=\binom{2m}{m+t}/\binom{2m}{m},\qquad \sum_t h_t^2\le B .
\]
These coefficients come from taking differences in disjoint pairs. At \(p>T\), the row normalizer is constant and the shift phase cancels in each pair. In both experiments, conditioning on the entire \(u\) preserves independence between distinct whole powers. [Local difference coefficients](quadratic-phase-coins-and-interval-bins-of-a-squared-replica-lag.md#quadratic-fourier-coefficients-on-the-rough-components)

## Conditional character comparison

Fix a linear combination of the symbolic test polynomials with integer coefficients, including their strides. After substitution it has the form \(G_0(u)+\sum_{\alpha\ne0} A_\alpha(u)W^\alpha\). The Laurent exponents in each \(A_\alpha\) are \(2j+|\alpha|\), between \(-2b\) and \(2b\). In particular, a coefficient of a monomial linear in \(W\) uses only **odd** powers of \(u\). The pure-low term gives a fixed phase conditional on \(u\).

At \(D=p^e\) absorb the CRT unit \(P^{-1}\) into these coefficients. Call the power active if some coefficient of a collected \(W\)-dependent Laurent monomial is nonzero modulo \(D\). At an inactive power the two conditional characteristics agree. At an active untouched power, let \(p^c\), \(c<e\), be the common \(p\)-power content of just the \(W\)-dependent coefficients. Expand the local density. A Fourier term adds a fixed linear mark \(\ell(W)\), with no dependence on \(u\). The sum of absolute weights is at most \(B^s\). The surrogate uses only the zero mark with weight one.

For a fixed mark, summing over the lifts of \(W\bmod p^{e-c}\) gives zero unless every coefficient of \(\ell\) is divisible by \(p^c\). When the divisibility holds, divide the marked \(W\)-dependent phase by \(p^c\), at modulus \(p^v=p^{e-c}\). In its reduction modulo \(p\), at least one \(W\)-coefficient is a nonzero Laurent polynomial in \(u\). A surviving term of \(W\)-degree at least two is unaffected by the mark. If only linear terms survive, some coefficient before adding the mark has a nonzero odd Laurent power. A constant linear mark cannot cancel that coefficient identically. Multiplication by \(u^{2b}\) makes the selected coefficient a nonzero polynomial of degree at most \(4b\). It vanishes on at most \(4b\) of the \(p-1\) possible unit residues. The exceptional set may depend on the mark.

Outside that set the reduced polynomial in \(W\), at fixed \(u\), has degree \(1\le j'\le b<p\). For \(v=1\), its top homogeneous part is nonzero on some direction over \(\mathbb F_p\), by the polynomial grid zero bound. Every parallel line then gives a polynomial of degree \(j'\) in its line coordinate. The normalized line sum is zero for \(j'=1\) and has modulus at most \((j'-1)/\sqrt p\) by the additive Weil bound otherwise. For \(v\ge2\), summation over the last base-\(p\) digit of each \(W_i\) annihilates points where the gradient of the reduced polynomial is nonzero modulo \(p\). Some partial derivative is a nonzero polynomial of degree at most \(j'-1\), since \(j'<p\). Its zero fraction is at most \((j'-1)/p\). These arguments use polynomial sums only in \(W\). [Weil, *On Some Exponential Sums*](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), [polynomial grid and prime-power bounds](approximate-polynomial-tests-of-replicas-at-one-common-low.md#the-prime-power-estimate)

Consequently the modulus of the conditional average for each mark, averaged over the unit low, is at most \(4b/(p-1)+(b-1)/\sqrt p\le5b/\sqrt p\). If some untouched power is active, choose one such power before drawing \(u\). In each global CRT product every other conditional characteristic has modulus at most one. Expand and bound the marks at the selected power only. This shows that the **expected absolute difference** of the true and surrogate global conditional characteristics is at most \(5b(1+B^s)/\sqrt T\). If no untouched power is active, the difference is zero. Pure-low phases of any size preserve these bounds.

## The transcript with the low attached

Fix the independent policy tape and a leaf. On that path take the Fourier expansion of each cyclic interval indicator, using the cyclic complement for a negative answer. At fixed \(u\), the coefficient of frequency \(k\) has modulus at most \(w(0)=1\) for \(k=0\), or \(w(k)=1/(2|k|)\) for nonzero signed \(k\bmod n\). The offset contributes a unit phase. These same bounds hold for every \(u\), even when the endpoints depend on it, and \(\sum_k w(k)\le1+2L\). For each fixed frequency tuple the combined symbolic phase is independent of the choice of endpoints. Applying the conditional comparison termwise shows that the expected absolute change of the conditional leaf probability is at most \(5b(1+B^s)(1+2L)^d/\sqrt T\). The low has the same marginal in the two experiments. Their joint total variation is therefore half the sum over leaves of these expected absolute changes. There are at most \(2^d\) leaves, so the cutoff gives the required \(\epsilon\). The bound is uniform in the tape, hence also holds after averaging the policy randomness.

The restriction on the symbolic coefficients matters for this surrogate. Take \(n=p>T\) prime, \(s=m=1\), and choose the stride \(a(u)=u^{-1}\) after seeing \(u\). One test of \(a(u)\Delta_1=W_1\) in the arc of signed residues \(|w|\le\lfloor p/4\rfloor\) has a probability gap
\[
   \frac1{2p}\sum_{|w|\le\lfloor p/4\rfloor}\cos(2\pi w/p)
       =\frac1{2\pi}+O(p^{-1}).
\]
Indeed the true density is \(1+\tfrac12\cos(2\pi w/p)\), while the substitute \(W_1\) is uniform. For fixed \(b,d,\epsilon\), arbitrarily large primes exceed the displayed cutoff since it grows polynomially in \(\log p\). Thus this extra stride choice distinguishes the two records at constant advantage.
