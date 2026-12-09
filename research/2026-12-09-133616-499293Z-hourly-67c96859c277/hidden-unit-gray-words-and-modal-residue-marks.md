# Gray words and residue marks at one hidden uniform unit

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(u\) a uniform unit modulo \(n\). For each whole prime power \(D=p^e\parallel n\) put \(P_D=n/D\) and let \(r_D(u)\) be the least signed residue of \(2P_D^{-2}u\bmod D\). Write \(f(u)=\prod_D(-1)^{r_D(u)}\). For \(K\ge1\) and \(t\ge1\) coprime to \(n\), consider the word and mark at this same low,
\[
  (-1)^{W_i}=f(2^iu)\quad(0\le i<K),\qquad
  Z=\sum_D P_D^2 r_D(u)\pmod t .
\]
The integer in the last reduction equals \(nx+2u\) for the sheet integer \(x=(\sum_D P_D^2r_D(u)-2u)/n\). The hidden-unit Gray law, the residue-mark extension and the prescribed-core application arose in discussion with ROOT. [Modal parity and the sheet integer](parity-of-a-modal-lift-from-coarse-conic-projections.md)

**Exact joint sampler.** Put \(Q=2^{K+1}\), \(t_0=t/\gcd(2,t)\) and \(B=Q t_0\). Given \(n,K,t\), an algorithm samples \((W,Z)\) in \(O(B^2)\operatorname{poly}(L,K,\log(2t))\) expected bit work. Thus a hidden-unit word of \(K=O(\log L)\) bits has a polynomial sampler, and the residue mark alone costs \(O(t^2)\operatorname{poly}(L,\log(2t))\) by taking \(K=1\). With a supplied upper bound \(R\ge\omega(n)\) satisfying \((3B)^R\le\sqrt n\), the joint cost is polynomial in \(L,K,\log(2t)\), even for numerical \(B\) larger than every polynomial in \(L\). The construction accounts for the exact constraint \(Z\bmod2=W_0\) when \(t\) is even.

## The local prefix and its mark

Let \(z=[P_D^{-2}u]_D\) in \([0,D)\), and put \(b_j=\lfloor 2^j z/D\rfloor\bmod 2\), the \(j\)th fractional binary digit. The \(z\)'s are independent uniform units at their respective moduli, by CRT. The unsigned residue of \(2^{i+1}z\bmod D\) has parity \(b_{i+1}\), since \(D\) is odd. Its conversion to the signed representative changes parity exactly when the next fractional digit \(b_{i+2}\) is one. Thus the local word is \((b_1\oplus b_2,\ldots,b_K\oplus b_{K+1})\). The observed word is the XOR of the local words. In particular it recovers the XOR of the local raw prefixes up to bitwise complementation.

Set \(A=\lfloor Qz/D\rfloor\), the raw \((K+1)\)-bit prefix, and \(b=z\bmod t_0\). The integer \(c=\lfloor 2z/D+1/2\rfloor\) is constant on each prefix bin. It equals zero in the first quarter, one in the two middle quarters and two in the last quarter. Denote it by \(c(A)\). The signed lift is \(2z-Dc(A)\), so the local output from \((A,b)\) is its Gray word and
\[
                        P_D^2(2b-Dc(A))\pmod t.                       \tag{1}
\]
All occurrences of \(P_D\) refer to the original modulus \(n\), including in computations after some prime powers have been removed.

Uniform \((A,b)\) on the \(B\) boxes maps to uniform measure \(U_G\) on an explicitly known group \(G\). For odd \(t\), this is \(\mathbb F_2^K\times\mathbb Z/t\). For even \(t\), it is the subgroup of pairs \((w,v)\) with \(v\bmod2=w_0\). Indeed the Gray map has two preimages for every word. At either preimage, uniform \(b\bmod t_0\) makes (1) uniform on all residues for odd \(t\), or all residues of parity \(c(A)\bmod2=w_0\) for even \(t\). This uses \(\gcd(P_D,t)=1\). A global \(U_G\) draw needs only \(K\) fair bits and a uniform choice among the permitted mark residues.

## Unit-grid counts and residual draws

Put \(D'=D/p\). Each box contains at least
\[
   m_D=\max(0,\lfloor D/B\rfloor-\lceil D'/B\rceil)
\]
units. In fact its representatives lie in the half-open interval \([DA/Q,D(A+1)/Q)\) and one class \(b\bmod t_0\). It contains at least \(\lfloor D/B\rfloor\) integers. Those divisible by \(p\), on dividing by \(p\), lie in the corresponding \(D'\)-interval and the class \(p^{-1}b\bmod t_0\), containing at most \(\lceil D'/B\rceil\) integers. For \(t_0=1\) the residue condition is vacuous.

Remove \(m_D\) copies from every box. The remainder has \(s_D=\varphi(D)-Bm_D\) points with multiplicity, where \(0\le s_D\le2B\). Local output has the exact positive mixture \((1-\xi_D)U_G+\xi_D V_D\), with \(\xi_D=s_D/\varphi(D)\le\min(1,3B/D)\) and \(V_D\) the image of the remaining box weights. A zero remainder needs no draw. These inequalities use \(\varphi(D)\ge2D/3\).

Given the prime power, a residual draw costs polynomially many bit operations in \(L,K,\log(2t)\) in expectation. The total residual weight in raw prefixes \(A<j\) is
\[
                  \lceil Dj/Q\rceil-\lceil D'j/Q\rceil-jt_0m_D.      \tag{2}
\]
Draw an integer uniformly below \(s_D\) and invert (2) by bisection to obtain \(A\) and a uniform rank within its residual weight. For fixed \(A\), count the residual weight in \(b<v\) as follows. Count integers \(z\) in the \(D\)-interval with \([z]_{t_0}<v\), subtract integers \(z'\) in the \(D'\)-interval with \([p z']_{t_0}<v\), and subtract \(v m_D\). Each integer interval has endpoints given by ceilings, with upper endpoint excluded. Bisect this cumulative count, then apply (1) and the Gray map. The counts also apply at \(D'=1\), where the excluded point lies in prefix zero.

For completeness, the class test uses
\[
 {\bf1}_{[z]_h<v}=1+\lfloor z/h\rfloor-\lfloor(z+h-v)/h\rfloor
 \qquad(0\le v\le h).
\]
To sum a floor over an interval, write it as \(F(N;a,b,h)=\sum_{i=0}^{N-1}\lfloor(ai+b)/h\rfloor\). Strip integer quotients from \(a,b\), using \(\sum i=N(N-1)/2\). For \(N>0,\ 0<a<h,\ 0\le b<h\), put \(Y=\lfloor(a(N-1)+b)/h\rfloor\). Counting the \(Y\) horizontal levels gives \(F=NY-F(Y;h,h-b+a-1,a)\). Zero length or zero reduced slope is immediate. The moduli follow Euclidean remainders, giving polynomial bit cost even when a bin contains numerically many integers. Uniform integer ranks and rational coins throughout can be generated exactly by fair-bit rejection with expected polynomial cost in their bit lengths.

## Paying for the unknown components

The output adds in \(G\), so one independent \(U_G\) term makes the sum uniform. For any nonempty set of unknown components with product \(N\), their total contribution is therefore \(U_G\) with mixture weight \(1-\theta\), and a sum of independent \(V_D\)'s with weight \(\theta=\prod_{D\parallel N}\xi_D\), where the product runs over whole prime powers.

Trial-divide \(n\) through \((3B)^2\), removing whole prime powers as they are found. One may stop early when the untested remainder is certified prime by the trial bound. For each exposed \(D\), draw a uniform \(z\bmod D\) conditioned on \(p\nmid z\), at acceptance at least \(2/3\), and compute its actual output. If \(N=1\), their sum finishes. Otherwise each unexposed \(D\) exceeds \((3B)^2\), so \(\xi_D\le D^{-1/2}\) and \(\theta\le N^{-1/2}\).

Open a gate with probability \(\eta=1/\lfloor\sqrt N\rfloor\). If it stays closed draw \(U_G\) for the unknown sum. When open, factor \(N\) by ordinary trial division, compute \(\theta\), and with probability \(\theta/\eta\) sum the residual outputs from (2) and its second bisection. Otherwise draw \(U_G\). Add the exposed outputs in all cases. The gate pays for its \(O(\sqrt N)\operatorname{poly}(L)\) factor search in expectation. The product coin has bit length polynomial in \(L,K,\log(2t)\), since each numerator \(s_D\) is at most \(\varphi(D)\) and the product of the denominators is at most \(N\). With the supplied support bound in the theorem, skip the initial trial range and use \(\theta\le(3B)^R/n\le n^{-1/2}\) for \(N=n\). All cost bounds count the work on open gates.

## A certificate for long exactly uniform words

If even one \(p\mid n\) satisfies \(p\equiv1\bmod B\), every box at that component contains exactly \(\varphi(D)/B\) units. Indeed \(p\equiv1\bmod t_0\) makes the subtracted class the same \(b\). Writing \(D-D'=\ell B\), the two endpoints of the \(A\)th interval shift by \(\ell A t_0\) and \(\ell(A+1)t_0\). The difference in its count in any fixed class is exactly \(\ell\). Consequently the whole joint output is exactly \(U_G\).

For the word alone take \(t=1\). A supplied integer \(a\) with \(a^{2^K}\equiv-1\bmod n\) certifies that every \(p\mid n\) has \(2^{K+1}\mid p-1\), by its order in \(\mathbb F_p^\times\). Verification costs \(K\) modular squarings, and the entire length-\(K\) word is then a string of independent fair bits. More generally, with the distinct prime divisors of \(B\) certified, \(a^B\equiv1\bmod n\) and \(\gcd(a^{B/\ell}-1,n)=1\) for every prime \(\ell\mid B\) certify order \(B\) modulo every \(p\mid n\).

## A prescribed core and one hidden padding coordinate

Suppose \(n=gP\) with \(P\) a supplied odd prime coprime to \(g\). Prescribe any unit \(u_g\bmod g\), and take \(u\bmod P\) fresh and uniform among units. The core contributes a fixed element of \(G\) for this \(u_g\). At \(D=P\) the known mixture above contributes an independent \(U_G\) with weight \(1-\xi_P\). Translating that uniform draw by the core leaves its law invariant. Thus one can draw a coin of probability \(\xi_P\le\min(1,3B/P)\), immediately return \(U_G\) on failure, and on success factor \(g\), compute its contribution at \(u_g\) with the original \(P_D=gP/D\), and add an independent residual draw at \(P\). With a correct factor algorithm of expected cost \(F(g)\), the expected bit work is
\[
             \operatorname{poly}(L,K,\log(2t))+\xi_P F(g).
\]
In particular \(P\equiv1\bmod B\) permits a direct uniform draw by the preceding exact count. One can also draw and return the core low itself uniformly by ordinary gcd rejection before applying the conditional algorithm. This costs expected polynomial time since \(g/\varphi(g)=\prod_{j=1}^{\omega(g)}p_j/(p_j-1)\le\prod_{j=1}^{\omega(g)}(j+1)/j=1+\omega(g)\) for the primes in increasing order.

The joint output retains all correlations between the word and its mark at one hidden uniform unit, or at the specified core with one hidden prime coordinate. Pairing an independent uniform word with the full returned \(u\) would give probability exactly \(2^{-K}\) of agreement with the true word there, even in the certified uniform case. The padded construction uses fresh hidden randomness each time. Measurements sharing a padding coordinate require its joint law across those measurements.
