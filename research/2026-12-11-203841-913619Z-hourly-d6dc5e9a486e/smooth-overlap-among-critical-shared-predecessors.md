# Smooth overlap among critical shared predecessors

Among balanced prime pairs whose common predecessor divisor is near the fourth-root scale, almost all of its logarithmic mass is absent from a quarter-scale small-prime search. This is a conditional counting statement about a specified population of actual semiprimes. It applies simultaneously to every choice of subproduct of the acquired smooth part, including input-dependent choices. It is not a lower bound for factoring or for other uses of the full input.

All arguments below are static. No arithmetic experiments are used. The all-input classical expected \(L_N[1/4,O(1)]\) factoring objective remains open.

## 1. The critical population and the result

Fix \(A\ge0\), put \(L=\log X\), and use the constant \(C_A\) and scale

\[
 R=\frac{\sqrt X}{L^{C_A}},\qquad K=L^{2A+4}
\]

from [the large-common-prime construction](https://github.com/sashakolpakov/wimmelbilder/blob/33aaf2a9b697fd6c088202fb7ce5f29864b515d1/research/2026-12-11-202232-017080Z-hourly-c471a1a37f92/balanced-prime-pairs-with-a-large-common-predecessor-prime.md). For any \(W\le L^A\) and units \(a,b\bmod W\), let \(\mathcal C=\mathcal C(X,W,a,b)\) be the set of all pairs of primes satisfying

\[
 X<p\le5X/4,\quad 3X/2<q\le7X/4,\quad
 p\equiv a\pmod W,\quad q\equiv b\pmod W,
 \qquad R\le G:=\gcd(p-1,q-1)\le2RK.
\]

That construction proves, uniformly in the stated choices,

\[
 |\mathcal C|\gg_A
 \frac{X^2}{R\varphi(W)^2L^3}.                              \tag{1}
\]

The population here is the **entire** displayed critical set, not just the subfamily constructed by specifying a large common prime. The latter already has small smooth overlap pointwise; the argument below extends a quantitative conclusion to almost all of the entire critical set. The separated intervals identify each pair uniquely with its product \(N=pq\).

For \(B\ge e^4\), write \(g_B\) for the full \(B\)-smooth part of an integer \(g\), with prime-power multiplicities retained. There is an absolute constant in the numerator estimate below, and a constant \(M_A\) depending only on the denominator in (1), such that for every \(u\ge0\),

\[
 \Pr_{(p,q)\in\mathcal C}
       \{\log G_B\ge u\log B\}
 \le \min\{1,M_A\varphi(W)^2 L^3 e^{-u}\}.                 \tag{2}
\]

In particular, for any fixed \(D>0\), outside a proportion \(O_A(L^{-D})\),

\[
 \log G_B\le (2A+D+4)\log B\log L.                        \tag{3}
\]

No prime-distribution theorem beyond the cited denominator is needed for the numerator. Its proof counts all integer pairs, so imposing the stated prime and residue conditions cannot increase it.

When \(W=1\), a refinement using Brun--Titchmarsh removes the logarithmic prefactor altogether. On this same critical population, for an absolute constant depending at most on the fixed band parameters,

\[
 \Pr_{\mathcal C}\{G_B\ge B^u\}\ll e^{-u}
 \qquad(u\ge0).                                            \tag{4}
\]

The same tail holds for \(((N-1)/G)_B\) whenever \(B^{u+1}\le X^{1/10}\). Sections 4 and 5 prove these stronger assertions, including the denominator they require.

## 2. A uniform moment of the smooth part

Set \(\lambda=1/\log B\), so \(0<\lambda\le1/4\). Define a positive multiplicative function on the \(B\)-smooth integers by

\[
 J_\lambda(1)=1,\qquad
 J_\lambda(\ell^j)=\ell^{\lambda j}-\ell^{\lambda(j-1)}
 \quad(j\ge1,\ \ell\le B).
\]

Telescoping at each prime gives the exact identity

\[
 g_B^\lambda
   =\sum_{\substack{d\mid g\\P^+(d)\le B}}J_\lambda(d).
\]

Consequently, for every real \(z\ge1\), positivity gives

\[
 \begin{aligned}
 \sum_{g\le z}g_B^\lambda
 &\le z\sum_{P^+(d)\le B}\frac{J_\lambda(d)}d\\
 &=z\prod_{\ell\le B}
       \left(1+\frac{\ell^\lambda-1}{\ell-\ell^\lambda}\right)
 \ll z.                                                   \tag{5}
 \end{aligned}
\]

The last constant is independent of \(B\). Indeed,
\(\ell^\lambda\le e\),
\(\ell-\ell^\lambda\ge(1-2^{-3/4})\ell\), and
\(\ell^\lambda-1\le e\lambda\log\ell\). The logarithm of the product is therefore at most an absolute constant times

\[
 \lambda\sum_{\ell\le B}\frac{\log\ell}{\ell}=O(1).
\]

The elementary estimate used here follows from Chebyshev's bound \(\vartheta(v)=O(v)\) by partial summation. For completeness, the primes in \((n,2n]\) divide \(\binom{2n}{n}\), whose logarithm is at most \(2n\log2\); summing over dyadic intervals gives \(\vartheta(v)=O(v)\), and then
\(\sum_{\ell\le B}(\log\ell)/\ell=\vartheta(B)/B+\int_2^B\vartheta(v)v^{-2}\,dv=O(\log B)\).
The Euler factors converge because \(\lambda<1\); no truncated multiplicity or squarefree assumption is involved.

Applying (5) on successive dyadic intervals beginning at \(R\ge1\) yields

\[
 \sum_{g\ge R}\frac{g_B^\lambda}{g^2}\ll\frac1R.           \tag{6}
\]

## 3. Counting the actual common divisor

For a fixed integer \(g\), the number of pairs of integers \(p,q\) in the specified bands with \(g\mid p-1\) and \(g\mid q-1\) is at most \(4X^2/g^2\). This bounds, in particular, the pairs whose **actual** common predecessor divisor equals \(g\). For any \(T\ge1\), sum by that actual value and use (6):

\[
 \begin{aligned}
 \#\{(p,q):G\ge R,\ G_B\ge T\}
 &\le4X^2\sum_{\substack{g\ge R\\g_B\ge T}}\frac1{g^2}\\
 &\le4X^2T^{-\lambda}
       \sum_{g\ge R}\frac{g_B^\lambda}{g^2}
 \ll\frac{X^2}{R}T^{-\lambda}.                            \tag{7}
 \end{aligned}
\]

The upper bound includes all integer pairs in the bands. There is no need to assert independence of smoothness and primality. Divide (7) by (1) and put \(T=B^u\) to obtain (2). Since \(\varphi(W)\le W\le L^A\), substituting \(u=(2A+D+4)\log L\) proves (3), with room in the logarithmic exponent.

## 4. Removing the logarithmic loss when no residues are prescribed

For \(W=1\), use all integers \(t\in[R,2R]\) in the Bombieri--Vinogradov argument, rather than just prime \(t\). There are \(\gg R\) good moduli, each giving at least a constant times \(X^2/(R^2L^2)\) prime pairs with both predecessors divisible by \(t\). We claim that a fixed constant \(k_0\) suffices to retain a positive proportion with

\[
 \gcd((p-1)/t,(q-1)/t)\le k_0.                            \tag{8}
\]

Here is the required uniform deletion bound. For \(k_0<d\le X^{1/4}\), Brun--Titchmarsh on modulus \(td\le X^{3/4+o(1)}\) bounds the number of prime pairs with both predecessors divisible by \(td\) by
\(O(X^2/(\varphi(td)^2L^2))\). Since \(\varphi(td)\ge\varphi(t)\varphi(d)\), summing over \(t\in[R,2R]\) and these \(d\) gives

\[
 O\!\left(\frac{X^2}{RL^2 k_0}\right).                   \tag{9}
\]

We used \(\sum_{n\ge z}1/\varphi(n)^2=O(1/z)\); a proof is included below. For \(d>X^{1/4}\), count all integer pairs instead. Summing \(4X^2/(t^2d^2)\) gives \(O(X^2/(R X^{1/4}))\), negligible relative to \(X^2/(RL^2)\). Choose \(k_0\) sufficiently large in (9). Every retained pair has \(G=t h\), \(h\le k_0\), and is counted at most \(k_0\) times, since \(t=G/h\). It belongs to the original critical window once \(X\) is large. Thus

\[
 |\mathcal C(X,1,0,0)|\gg\frac{X^2}{RL^2}.                \tag{10}
\]

The labels \(0,0\) denote the unique residue classes modulo one.

The weighted moment needed for the numerator is

\[
 \sum_{n\le z}\left(\frac n{\varphi(n)}\right)^2n_B^\lambda
       \ll z,                                               \tag{11}
\]

uniformly in \(B\ge e^4\). To prove it, call the summand \(f(n)\). It is multiplicative, \(f(1)=1\), and its local values are nondecreasing with the exponent. Hence \(f(n)=\sum_{d\mid n}a(d)\), where \(a\) is multiplicative and
\(a(\ell^j)=f(\ell^j)-f(\ell^{j-1})\ge0\). As in (5), the mean is at most \(z\prod_\ell(1+\sum_{j\ge1}a(\ell^j)/\ell^j)\). For \(\ell>B\) the logarithm of the local factor is \(O(\ell^{-2})\). For \(\ell\le B\), summing its geometric series bounds that logarithm by

\[
 O\!\left(\ell^{-2}+\frac{\ell^\lambda-1}{\ell}\right)
 =O\!\left(\ell^{-2}+\lambda\frac{\log\ell}{\ell}\right).
\]

The total is \(O(1)\), proving (11). Taking the same argument without \(n_B^\lambda\), and then dyadically summing, proves the reciprocal-totient estimate used in (9). Equation (11) likewise gives

\[
 \sum_{g\ge R}\frac{g_B^\lambda}{\varphi(g)^2}\ll\frac1R.
\]

Throughout the critical window, \(g\le2RK=X^{1/2+o(1)}\), so Brun--Titchmarsh bounds the prime-pair count with actual common divisor \(g\) by \(O(X^2/(\varphi(g)^2L^2))\). Weight by \(g_B^\lambda\), sum, and divide by (10). Markov's inequality proves (4). The classical Brun--Titchmarsh bound used here is its usual \(O(x/(\varphi(m)\log(x/m)))\) form; all of these moduli remain below a fixed power of \(X\) less than one. [Montgomery and Vaughan, *The large sieve*, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

## 5. The smooth part of the remaining predecessor cofactor

Continue with \(W=1\), and set \(H=(N-1)/G\). For \(u\ge0\) satisfying
\(B^{u+1}\le X^{1/10}\), we prove

\[
 \Pr_{\mathcal C}\{H_B>B^u\}\ll e^{-u}.                   \tag{12}
\]

Fix an integer \(g\) in the critical window and a prime \(p\) in the first band with \(p\equiv1\pmod g\). For the proof write \(H_g=(pq-1)/g\), and allow every prime \(q\equiv1\pmod g\) in the second band, dropping the requirement that its actual common divisor equal \(g\).

If \((H_g)_B>B^u\), greedily multiplying its prime factors, with repetitions, gives a divisor \(v\mid H_g\) with
\(B^u<v\le B^{u+1}\). The telescoping identity gives
\(\sum_{d\mid v}J_\lambda(d)=v^\lambda>e^u\). Therefore its indicator is at most

\[
 e^{-u}\!
 \sum_{\substack{d\le B^{u+1},\ P^+(d)\le B\\d\mid H_g}}
 J_\lambda(d).
\]

For each such \(d\), divisibility means \(pq\equiv1\pmod{gd}\). The prime \(p>X\) is coprime to \(gd\le X^{3/5+o(1)}\), and the congruence is one unit class \(q\equiv p^{-1}\pmod{gd}\). Brun--Titchmarsh bounds its prime count by \(O(X/(\varphi(gd)L))\). Using \(\varphi(gd)\ge\varphi(g)\varphi(d)\), the exceptional count for this held \(p,g\) is at most

\[
 \frac{O(X)e^{-u}}{\varphi(g)L}
   \sum_{P^+(d)\le B}\frac{J_\lambda(d)}{\varphi(d)}
 \ll\frac{X e^{-u}}{\varphi(g)L}.                         \tag{13}
\]

The local Euler factor in the sum is exactly

\[
 1+\frac{\ell^\lambda-1}
          {(\ell-1)(1-\ell^{\lambda-1})},
\]

whose product is uniformly bounded by the same Chebyshev argument as (5). Sum (13) over \(p\), again using Brun--Titchmarsh modulo \(g\), and over \(g\) in the critical window. The estimate \(\sum_{g\ge R}\varphi(g)^{-2}\ll1/R\) gives numerator \(O(e^{-u}X^2/(RL^2))\). Division by (10) proves (12).

The fixed-partner estimate (13) was proposed and independently checked in the collaborating discussion, *Smooth factors of the residual in a common prime progression*, SHA-256 `8edfc9e2aac9a08c794545056a820262fea254d74d2ad1523af7eaa04c8b14ed`. The present argument records its summation over the actual critical population. No conditional primality-independence premise is used.

Take \(\log B=cQ\) as below and \(u=\sqrt{L/\log B}\). For large \(X\) the restriction in (12) holds. Outside probability \(O(e^{-u})\), both \(\log G_B\) and \(\log H_B\) are at most \(u\log B=\sqrt{L\log B}=o(L)\). Smooth parts multiply with their full valuations, so

\[
 (N-1)_B=G_B H_B,\qquad \log (N-1)_B=o(\log N).           \tag{14}
\]

Any residual obtained solely by deleting small-prime factors from \(N-1\) consequently has \(\log S=(1-o(1))\log N\). Even granting all of \(G\) as its common overlap, its window in the overlapping-multiple contractor is at most

\[
 \exp\!\left(\left(\tfrac18+o(1)\right)\log N\right),
\]

because \(\log G=(1/4+o(1))\log N\). Thus merely keeping the large residual, rather than the small smooth part, also does not supply a quarter-cost guarantee from that contractor on this population. This does not restrict an operation that separates or transforms factors of that residual.

## 6. Quarter-scale cutoffs and simultaneous subproduct choices

Put

\[
 Q=L^{1/4}(\log(2+L))^{3/4},\qquad B=\exp(cQ)
\]

for a fixed \(c>0\). This is the same quarter scale, up to fixed constants, as using \(\log N\), since \(N\asymp X^2\). Equation (3) says that for each fixed \(D>0\), outside \(O_A(L^{-D})\) of the critical population,

\[
 \log G_B=O_{A,D,c}(Q\log L),\qquad
 \log(G/G_B)\ge\tfrac12L-O_{A,D,c}(Q\log L).               \tag{15}
\]

Thus almost all common logarithmic mass is absent from the smooth part. The conclusion holds pointwise on each surviving input for **every** multiple \(S\) dividing the acquired \(B\)-smooth part of \(N-1\):

\[
 \gcd(G,S)\le G_B.
\]

There is no union cost for a large or input-dependent family of such \(S\). Radicalization, deletion of known prime factors, and arbitrary choices of their exponents within that smooth part cannot increase this common overlap. More generally, the same inequality holds for any \(B\)-smooth integer, though the exact factor-sum gcd identity in the companion requires \(S\mid N-1\).

For the [unfactored-overlap completion](https://github.com/sashakolpakov/wimmelbilder/blob/33aaf2a9b697fd6c088202fb7ce5f29864b515d1/research/2026-12-11-202232-017080Z-hourly-c471a1a37f92/factor-sum-recovery-from-an-unfactored-shared-predecessor-multiple.md), put \(x=\log\gcd(G,S)\). Even granting this hidden value as a threshold, the displayed logarithmic window satisfies

\[
 \frac{2x^2}{\log S}\le2x\le2\log G_B=O(Q\log L).
\]

At the critical scale a quarter-cost guarantee from that window requires \(\log Y\ge\tfrac12\log N-O(Q)=L-O(Q)\). Thus these small-prime-only families do not supply the overlap premise needed by that guarantee on the typical inputs in (15). The analogous supplied common sub-divisor cannot exceed \(G_B\), either.

There is an exact rejection statement for the particular checked routine in the companion. Before returning a factor sum \(s\), it requires \(\gcd(S^2,N+1-s)\ge D^2\). For \(S\mid N-1\) and the unique true proper factor sum, this is equivalent to \(\gcd(G,S)\ge D\). If its threshold is chosen so that the advertised full-interval window count is at quarter cost, but exceeds this actual overlap, that routine rejects the true sum. This applies to the smooth-supported choices above, and to the insufficient-overlap large residual in Section 5. It is not a runtime lower bound for another threshold with a larger nominal window count, guessed sums, a routine omitting the check, or a different use of the input. Multiples not dividing \(N-1\) also lie outside this exact-identity conclusion.

The exponentially small version follows directly from (2). For every fixed \(c'>0\),

\[
 \Pr_{\mathcal C}\{G_B\ge R\exp(-c'Q)\}
       \le\exp\{-\Omega_{A,c,c'}(L/Q)\}.                  \tag{16}
\]

Indeed the corresponding \(u\) is \((\log R-c'Q)/(cQ)\), while the prefactor in (2) has logarithm \(O_A(\log L)\). For any fixed \(0<\kappa<1\), the larger missing-mass threshold also satisfies

\[
 \Pr_{\mathcal C}\!
 \left\{G_B\ge R\exp\!\left(-\kappa\frac{\log R}{\log B}\right)\right\}
       \le\exp\{-\Omega_{A,c,\kappa}(L/Q)\}.              \tag{17}
\]

Here \(u=\log R/\log B-\kappa\log R/(\log B)^2\); its leading term remains \(\log R/\log B\). The moment argument in fact works for any fixed \(\kappa>0\) once the threshold is positive and \(X\) is sufficiently large.

## 7. A useful selector would reveal the large prime on the marked subfamily

There is a small positive consequence on the large-prime subfamily used in the companion. There \(G=t h\), with \(h\le K\), \(t>R\), and \(t\asymp N^{1/4}\) up to powers of \(\log N\). Suppose a written integer \(S\) satisfies both critical overlap-loss bounds

\[
 \log\frac{G}{\gcd(G,S)}=O(Q),\qquad
 \log\frac{S}{\gcd(G,S)}=O(Q),
\]

with public constants. Necessarily \(t\mid S\): otherwise \(\gcd(G,S)\le h\), losing \(\log t\), which is much larger than \(Q\). Also \(S/t\le h\exp(O(Q))=\exp(O(Q))\). Trial stripping \(S\) through that bound therefore returns exactly \(t\), because \(t\) itself exceeds the bound for large inputs. This costs \(\exp(O(Q))\) bit work. The factor-sum residue modulo \(t^2\) then factors \(N\) in polynomial bit work on this family.

Conversely, the factors of \(N\) give \(G\), and trial stripping its polylogarithmic cofactor recovers \(t\). Thus on this subfamily acquiring a qualified multiple, acquiring \(t\), and factoring are equivalent up to the target-cost completion steps. This is an explicit reduction for a promised subfamily, not a generic equivalence between arbitrary predecessor factoring and the all-input target.

## 8. What this does and does not add

The large-common-prime companion gives the positive denominator (1), with prescribed factor residues and a concrete subfamily missed by every cutoff below its large common prime. This note gives an exponential tail for the smooth overlap over the entire critical population. Without prescribed residues, counting all common divisors strengthens the denominator and gives a constant-prefactor exponential tail for both the common part and its complementary predecessor cofactor.

The result does not show that the critical population has positive density among all balanced semiprimes. Nor does it bound an operation that acquires a larger prime factor of \(N-1\), an arithmetic transformation producing a nonsmooth overlapping multiple, or a source using information beyond these smooth-supported candidates. Acquiring a useful multiple throughout the critical population, together with a separate method for inputs outside that class, or another acquired all-input route to \(L_N[1/4,O(1)]\), remains unresolved.
