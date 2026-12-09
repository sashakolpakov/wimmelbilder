# Joint hard cusp sums over divisors of a resonant integer

An interval next to a cusp has a useful arithmetic simplification when its denominator divides \(2N-jq\). The projector then varies slowly with the reduced numerator on an interval of length \(1/(8|j|)\). A sum over an entire family of such denominators can be computed using its prime powers. The work does not depend on the number of divisors represented by the family.

## The inputs and the sum

Let \(q=2^m,\ m\ge12,\ 0<N\le q/(64m),\ X=\sqrt{q/m}\). Use the native height \(V=2\pi m/\log 2\), lying between \(8m\) and \(16m\), and set \(\lambda=2\pi V/q\). Write \(e(w)=\exp(2\pi i w)\) and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). Choose a nonzero signed integer \(j\) and put \(T=8|j|\). Supply a factored odd integer \(S\mid |2N-jq|\) with \((S,j)=1\). One possible input-dependent choice extracts just the primes through a numerical bound \(B\) by trial division, discarding \(2\) and the primes dividing \(j\). [Divisor selection from the actual input](selecting-smooth-divisors-for-resonant-hard-cusp-rows.md)

Let \(H=\operatorname{bitlen}(S)\), \(w_p=\lfloor 8H\log_2 p\rfloor=\operatorname{bitlen}(p^{8H})-1\), and \(s(c)=\sum_{p^a\parallel c} a w_p\). Supply any set of integer scores in \(0,\ldots,8H^2\), for example an interval. The family consists of all divisors \(c>1\) of \(S\) having one of these scores. It is also possible to prescribe permitted exponents separately for each prime. The inequalities
\[
 2^{s(c)/(8H)}\le c\le 2^{s(c)/(8H)+1/8}
\]
follow from \(\sum_{p^a\parallel c}a\le H\). They certify upper and lower size cutoffs on a whole score interval. Raising positive rational or square-root endpoints to powers \(16H\) gives exact integer comparisons. The operation here uses the chosen scores as its actual definition. The companion gives exact endpoint tests for listing a requested number of individual divisors.

For each reduced \(h\bmod c\) put \(u=\{(q/2)h/c\}\). Fix an integer \(0\le l<T\). Retain \(l/T<u\le(l+1)/T\). Use the single odd address \(a\) with \(a-qh/c=1-2u\), taking \(h\) in \(0,\ldots,c-1\). This is a hard interval with a specified boundary convention. A union of \(T\) or fewer such intervals is allowed. The normalized full summand is
\[
 \frac{2e^{\lambda N}}{q}\,e(-Na/q)\,A((a+iV)/q).
\]
The elementary summand replaces \(A\) by its exact elementary modular term
\[
 B_c(z)=\frac1{24}\left(1-\frac{6iq}{\pi(z+iV)}
                       -\frac{q^2}{c^2(z+iV)^2}\right),\qquad z=1-2u.
\]
The corresponding total over all selected \(c,h\) is computable to absolute error \(2^{-b}\) in deterministic bit work polynomial in \(m,H,b,T\) and the written inputs for every \(b\ge0\). The same bound applies to the **full** sum when the selected denominators satisfy
\[
           c^2\le\frac{X^2}{340(b+m+4)}.                         \tag{1}
\]
This last accuracy is relative to an absolute unit in the normalized sum. The numerical costs of \(B\) and \(T\) enter when obtaining \(S\) by trial division and when varying \(j\). [Exact modular term and hard-window convention](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md)

## Two common analytic weights

Since \(N\equiv j(q/2)\pmod c\), the phase factors exactly as \(e(-ju)e(-Nz/q)\). The values \(u\) run through \(a'/c,\ 1\le a'<c,\ (a',c)=1\), once each. Put \(w=Tu-l\). On \(0<w\le1\), the normalized elementary summand is \(f_0(w)+c^{-2}f_2(w)\), where
\[
 \begin{aligned}
 P(w)&=\frac{2e^{\lambda N}}{24q}\,
             e(-j(w+l)/T)\, e(-Nz/q),\quad z=1-2(w+l)/T,\\
 f_0(w)&=P(w)\left(1-\frac{6iq}{\pi(z+iV)}\right),&
 f_2(w)&=-P(w)\frac{q^2}{(z+iV)^2}.
 \end{aligned}
\]
For \(|w|\le2\), the imaginary part of \(z\) has magnitude at most \(4/T\), \(|j|/T=1/8\), and \(N/q=O(1/m)\). Both functions are analytic there with modulus at most \(Cq^2\). Taylor expansion at zero gives error at most \(C' q^2 2^{-n}\) through degree \(n\), uniformly on the real interval. Across all panels there are at most \(\sum_{c\mid S} c\le S^2\) sites for \(S>1\); \(S=1\) gives an empty sum. Thus \(n=C''(m+H+b+1)\) suffices. Rounded Taylor coefficients of absolute precision \(b+O(m+H+\log(n+2))\) also suffice for use with the exact \(w\)-moments, each of magnitude at most \(S^2\). They can be computed by power series division and multiplication of the two affine reciprocal factors and the exponential of an affine function. Their constant exponential phase may be reduced modulo one before evaluation. The argument lengths and the precision for the elementary constants have polynomial bit cost. Under a direct bound per panel one may include an additional \(O(\log(T+1))\) guard throughout.

## Exact marked sums across denominators

For each \(0\le k\le n\) and exponent \(g=0,-2\), compute the exact rational moment of \(c^g w^k\) on the selected family and panel. Remove the coprimality test at numerator \(a'\) by writing \(d\mid(a',c)\) with weight \(\mu(d)\). With \(v=c/d\), the remaining indices \(a'=da''\) range over
\[
   \left\lfloor lv/T\right\rfloor < a'' \le
   \left\lfloor(l+1)v/T\right\rfloor,\qquad
   w=Ta''/v-l .
\]
There is no surviving zero numerator. When the last panel includes \(u=1\), the temporarily included endpoint cancels for every \(c>1\) by \(\sum_{d\mid c}\mu(d)=0\). This explains the exclusion of \(c=1\) throughout.

For fixed \(r=v\bmod T\), the sum of \((Ta''/v-l)^k\) between these endpoints is a Laurent polynomial in \(v\) with powers from \(-k\) through \(1\). Indeed, expand by the binomial formula and apply the degree-\((h+1)\) polynomial for \(\sum_{a''=1}^{M}(a'')^h\) at \(M=\lfloor zv/T\rfloor=(zv-[zr]_T)/T\), for \(z=l,l+1\) and \(0\le h\le k\). Finite differences give the power-sum polynomial in its binomial basis from \(h+2\) integer values. All coefficient heights in these computations are polynomial in \(n,\log(T+1)\); factorial denominators and powers of \(T\) explicitly suffice. These are small *bit lengths* even when terms cancel.

The needed statistics are therefore rational sums of \(\mu(d)c^g v^i\) indexed by \(s(c)\) and \(v\bmod T\), for \(-n\le i\le1\). Initialize at \(c=v=1\) with weight one, score zero and residue \(1\bmod T\). For each \(p^E\parallel S\) choose an allowed exponent \(a\in[0,E]\) for \(c\) and an exponent \(\delta\in\{0,1\}\), \(\delta\le a\), for \(d\). Add the score \(aw_p\), multiply the old residue by \(p^{a-\delta}\bmod T\), and multiply the old statistic by
\[
               (-1)^\delta p^{ag+(a-\delta)i}.
\]
Merge by exact addition at the same score and residue. Unique factorization gives every required term with the correct multiplicity and sign. Drop score zero at the output. Each table has \(O((H+1)^2 T)\) entries. A common denominator at every stage divides \(S^{n+2}\): each term involves \(c^{-2}\) at worst and \(v^{-n}\) at worst. There are at most \(S^2\) pairs \((c,d)\), with positive powers at most \(S\) per term. Thus the exact intermediate rational heights are polynomial in \(H,n\). The remaining Laurent coefficients, sum sizes, and arithmetic operations have polynomial bit cost, including signed cancellation. The only floating arithmetic enters after obtaining the exact moments or in the earlier certified Taylor coefficients. This computation sums over the represented divisor family without listing its squarefree subproducts.

## The full modular value on the high rows

Under (1) the transformed height \(Y=qV/[c^2(z^2+V^2)]\) on every admitted address is at least \(X^2/(17c^2)\ge20(b+m+4)\). The full modular remainder at one unnormalized address is at most \(2q^2 e^{-2\pi Y}\), from \(\sigma_1(n)\le n^2\) in the transformed series. There are at most \(q\) addresses counted with multiplicity, since \(c\le X\) and \(\sum_{c\le X} c\le q\). The normalization is \(O(1/q)\), with \(tN\) bounded for \(t=\lambda\). The resulting error is below \(2^{-b-2}\); reserving two further bits for the elementary calculation proves the claim.

The family also describes an actual subset of native addresses under (1). Two distinct reduced centers differ, modulo \(q\), by at least \(q/(cc')\), which exceeds two at these sizes. Each retained address lies within one unit of its center. Within a fixed center the panels are disjoint. For a search over \(0<|j|\le J\), imposing \(c>2J\) additionally prevents the same denominator from belonging to two searches, because such a \(c\) would divide \(q(j-j')\) and is odd. Separate error guards of \(O(\log(2J))\) suffice when adding several searches, with the same guard in the height condition (1).

For a fixed family, (1) states the precision supported by dropping the nonconstant transformed terms. Selecting smaller denominators for a larger \(b\) can change the family. Within its stated range the algorithm acquires a signed sum over target-dependent hard intervals at cost polynomial in the numerical trial bound and resonance index. Extracting an additional large prime factor of \(2N-jq\), controlling the omitted addresses, and recovering \(\sigma_1(N)\) from these partial sums each require further arithmetic information.
