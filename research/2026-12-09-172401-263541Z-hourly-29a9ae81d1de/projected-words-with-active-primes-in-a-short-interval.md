# Projected words with active primes in a short interval

Let \(n>1\), \(L=\lfloor\log_2 n\rfloor+1\), and \(1\le k<n\). A pair \((x,y)\bmod n\) is drawn uniformly subject to \((y\prod_{j=1}^{k}(x-j))^L=0\bmod n\). Project the pair to \(w=x+cy\bmod n\), where \(c\) is a supplied unit, and condition \(b\) independent records on having the same projected word. Call a prime divisor \(p\mid n\) active if \(p>k\). Supply an integer \(D\ge0\) such that **every active prime lies in \((k,k+D]\)**. Replace \(D\) by \(\min(D,n-k)\).

For any fixed positive integer \(C\) and \(1\le b\le Ck\), the complete common word can be sampled exactly in expected bit work
\[
  \left[1+\min(1,3^C L D/k)\left(1+D/X\right)\right]
       \operatorname{poly}_C(L),\qquad
  X=2^{h^2/L},\quad h=\lfloor\log_2(k+1)\rfloor.                 \tag{1}
\]
The bound is uniform in the exponents of the prime divisors. For \(k+1\ge n^\beta\), \(0<\beta\le1\), one has \(X\gg n^{\beta^2}\), with an absolute implied constant. The promise concerns only prime divisors above \(k\).

## How often the prime interval must be searched

Put \(t=(k/(k+1))^b\), \(v=t^{-1}-1\), and let \(O_p\) mean that the canonical residue of \(w\bmod p\) lies outside \([1,k]\). On fixing a projected word at an active prime, \(x\bmod p\) may be any of \(1,\ldots,k\), together with \([w]_p\) if it lies outside that range. For \(p\le k\) all residues for \(x\) are allowed. At \(p^e\parallel n\), the equation depends only on reduction modulo \(p\) and each allowed residue for \(x\) has exactly \(p^{e-1}\) lifts. Consequently the powered word has density proportional to \(\prod_{p>k,\,p\mid n}(1+v\,\mathbf1_{O_p})\) with respect to a uniform word. [Projected fiber sizes and replication](full-projected-words-at-square-root-replication.md)

Write \(s_p=(p-k)/p\). The normalizing constant for this form of the density is \(Z=\prod_p(1+v s_p)\), with products henceforth over active primes. Select primes independently with probabilities \(a_p=v s_p/(1+v s_p)\), then draw a uniform word satisfying \(O_p\) at each selected prime. Locally the unselected distribution contributes density \(1/(1+v s_p)\) everywhere. The selected distribution adds \(v/(1+v s_p)\) on \(O_p\). Independence of the reductions of a uniform word gives the product identity. In particular the probability of a nonempty selection satisfies
\[
     \eta=1-Z^{-1}\ \le\ \sum_p a_p\ \le\ v\, L D/k .
\]
Here \(v\le e^{b/k}-1<3^C\). The algorithm opens a search with rational probability \(R=\min(1,3^C LD/k)\). If the search stays closed, return a uniform word modulo \(n\). If \(D=0\) this finishes every draw.

On opening, list the active primes by the procedure below. If the list is empty, return a uniform word. Otherwise select the nonempty branch with probability \(\eta/R\), returning a uniform word on the other branch. In the nonempty branch the first selected prime in a fixed order has probabilities \(a_p\prod_{q<p}(1-a_q)/\eta\). After choosing it, sample the remaining selections independently at their original rates. For each selected prime draw a uniform residue in \(\{0,k+1,\ldots,p-1\}\). Combine these residues by CRT modulo their squarefree product \(M\mid n\), and add a uniform multiple of \(M\) among the \(n/M\) lifts. This draws the required full word including the higher digits. The unconditional nonempty-branch probability is exactly \(\eta\).

For a nonempty list, \(v\ge 1/k\), \(s_p\ge1/n\), and \(\eta\ge a_p\ge 1/((1+3^C)kn)\). Also \(R\ge\eta\). Clipped binary powering for \(t\in[e^{-C},1]\) and the products of probabilities needs \(O_C(L+\log(2L))\) guard bits for the counts and divisions above. Comparing successively refined enclosures to fresh uniform binary tapes implements the exact choices in polynomial expected work.

## Listing every prime in the supplied interval

At the start \(a\) of a block, any required prime \(p=a+z\) divides \(a+z\) and satisfies \(p\ge2^h\). Use dimension \(m=8L\), exponent \(u=8h\), and block length \(V=2^{\lfloor h^2/L\rfloor-5}\) when this is at least one. Use rows \(n^{u-i}(a+z)^i\) for \(0\le i<u\), and \(z^{i-u}(a+z)^u\) for \(u\le i<m\). Their coefficients after substituting \(Vz\) have determinant \(V^{m(m-1)/2}n^{u(u+1)/2}\). Every unscaled row evaluates to a multiple of \(p^u\) at the target. The base-two logarithm of the LLL evaluation bound at \(0\le z<V\), divided by \(p^u\), is at most
\[
 \tfrac12\log_2 m+\tfrac{m-1}{4}
 +\tfrac{m-1}{2}(h^2/L-5)+\tfrac{Lu(u+1)}{2m}-hu
 =\tfrac12\log_2 m-\tfrac94(m-1)+\tfrac h2-\tfrac{h^2}{2L}<0 .
\]
Thus the nonzero output polynomial vanishes at every target. Factor it over the rationals, take the integer roots in the block, and retain \(a+z\) only after testing its primality and divisibility into \(n\). For widths below one test singleton candidates directly. These checks list exactly the active primes under the supplied promise and cost \(O((1+D/X)\operatorname{poly}(L))\). Multiplying by \(R\) gives (1). The estimate at \(k+1\ge n^\beta\) follows by rounding both logarithms in \(h^2/L\), which costs at most a constant in the exponent. [Complete linear divisor windows](divisor-windows-for-polynomial-residue-rows.md#a-uniform-mixed-radius)

## A near-square modulus

If \(n=pq\) for distinct primes \(p<q\), take \(k=\lfloor\sqrt n\rfloor\). Then \(p\le k<q\) and \(q-k\le q-p\). A supplied upper bound \(D\ge q-p\) gives \(X\gg n^{1/4}\) and hence expected cost
\[
      \left[1+(D+1)^2/n^{3/4}\right]\operatorname{poly}_C(L).
\]
In particular \(D=O(n^{3/8})\) gives polynomial expected work for the full word at \(b=k\). The search for \(q\) can take numerical work on an individual open branch. Its frequency falls with the width of the complement modulo \(q\). For \(T\) independent draws on the same promised input, the prime list can be cached after the first opening. The expected search charge then has factor \(1-(1-R)^T\), while word generation costs \(T\operatorname{poly}_C(L)\). Each draw uses fresh independent randomness. The interval bound is input information, and a failed search of a smaller trial interval need not establish it.
